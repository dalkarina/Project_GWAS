"""
Downloads a subset of paired sequencing reads (the first N pairs) for selected
samples from the ERP014555 study.

The script:
- Creates or loads a TSV manifest of all study samples.
- Keeps only one run per unique sample and selects the largest available run.
- Uses a fixed random seed to consistently select 55 samples.
- Downloads up to 1,000,000 read pairs per sample.
- Processes up to 2 samples concurrently.
- Tries NCBI as the primary source and can optionally try EBI first.
- Saves paired FASTQ.GZ files in ENA_data/fastq/.
- Verifies that R1 and R2 have the same number and IDs of read pairs.
- Skips valid existing downloads and trims files that contain too many pairs.
- Cleans temporary files after interrupted or failed runs.

Run from the project directory (the directory containing the ENA_data folder):
    nohup python scripts/download.py > download.log 2>&1 &
    tail -f download.log

Stop the script and its download processes:
    pkill -f download.py; pkill -f fastq-dump; pkill -f "curl -sSL"
"""
import csv
import gzip
import os
import random
import shlex
import shutil
import subprocess
import sys
import time
import urllib.parse
import urllib.request
from concurrent.futures import ThreadPoolExecutor, as_completed

# ---------------- SETTINGS ----------------
from pathlib import Path
ROOT = Path(__file__).resolve().parent.parent          # project catalog

STUDY = "ERP014555"
MANIFEST = str(ROOT / "samples" / "samples.tsv")         # full manifest (918 samples)
SELECTED = str(ROOT / "samples" / "selected_samples.tsv")
OUTPUT_DIR = str(ROOT / "ENA_data" / "fastq")

N_SAMPLES = 55          # number of samples to download (first N from a random order)
SEED = 42               # fixed seed -> always the same samples
N_PAIRS = 1_000_000     # number of read pairs per sample
N_WORKERS = 2           # number of samples processed concurrently (2–3 is safe for NCBI)
USE_EBI = False         # True = try EBI first, NCBI as fallback
# ---------------------------------------------

ZIP = "pigz -1" if shutil.which("pigz") else "gzip -1"
os.makedirs(os.path.dirname(MANIFEST), exist_ok=True)
os.makedirs(OUTPUT_DIR, exist_ok=True)

if not shutil.which("fastq-dump"):
    sys.exit("No fastq-dump: conda install -c bioconda sra-tools")


def log(msg):
    print(time.strftime("%H:%M:%S"), msg, flush=True)


# ---------- 1. Manifest (created only once) ----------
def build_manifest():
    params = {
        "accession": STUDY,
        "result": "read_run",
        "fields": ("run_accession,sample_accession,sample_alias,study_accession,"
                   "scientific_name,instrument_model,read_count,base_count,"
                   "fastq_ftp,fastq_md5,fastq_bytes"),
        "format": "tsv",
    }
    url = "https://www.ebi.ac.uk/ena/portal/api/filereport?" + urllib.parse.urlencode(params)
    req = urllib.request.Request(url, headers={"User-Agent": "YeastGWAS-data-retrieval/1.0"})
    with urllib.request.urlopen(req, timeout=120) as r:
        runs = list(csv.DictReader(r.read().decode().splitlines(), delimiter="\t"))

    candidates = []
    for run in runs:
        ftp = [x for x in (run.get("fastq_ftp") or "").split(";") if x]
        md5 = (run.get("fastq_md5") or "").split(";")
        sizes = (run.get("fastq_bytes") or "").split(";")
        idx1 = next((i for i, f in enumerate(ftp) if f.endswith("_1.fastq.gz")), None)
        idx2 = next((i for i, f in enumerate(ftp) if f.endswith("_2.fastq.gz")), None)
        if idx1 is None or idx2 is None:
            continue
        run["fastq_1"] = "https://" + ftp[idx1]
        run["fastq_2"] = "https://" + ftp[idx2]
        run["md5_1"], run["md5_2"] = md5[idx1], md5[idx2]
        try:
            run["total_bytes"] = int(sizes[idx1]) + int(sizes[idx2])
        except (ValueError, IndexError):
            run["total_bytes"] = 0
        candidates.append(run)

    best = {}
    for run in sorted(candidates, key=lambda x: -x["total_bytes"]):
        best.setdefault(run["sample_accession"], run)
    selected = sorted(best.values(), key=lambda x: x["sample_alias"])

    columns = ["sample_id", "sample_alias", "sample_accession", "run_accession",
               "study_accession", "instrument_model", "read_count",
               "fastq_1", "fastq_2", "md5_1", "md5_2", "total_bytes"]
    with open(MANIFEST, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=columns, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        for i, run in enumerate(selected, 1):
            w.writerow({**run, "sample_id": f"sample_{i:04d}"})
    log(f"Manifest: {len(runs)} runs, {len(selected)} unique samples -> {MANIFEST}")


if not os.path.exists(MANIFEST):
    build_manifest()
else:
    log(f"Using existing {MANIFEST}")

with open(MANIFEST) as f:
    all_samples = list(csv.DictReader(f, delimiter="\t"))

order = all_samples.copy()
random.Random(SEED).shuffle(order)
samples = sorted(order[:N_SAMPLES], key=lambda s: s["sample_id"])

with open(SELECTED, "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(samples[0].keys()), delimiter="\t")
    w.writeheader()
    w.writerows(samples)
log(f"Chose {len(samples)} from {len(all_samples)} samples -> {SELECTED}")


# ---------- 2. Functions ----------
def check_pair(r1, r2):
    """(ok, n_pair): R1 & R2 have the same number of records and matching name of the last read."""
    def tail_info(p):
        n, last = 0, None
        try:
            with gzip.open(p, "rt") as f:
                for i, line in enumerate(f):
                    if i % 4 == 0:
                        if not line.startswith("@"):      # faulty file
                            return -1, None
                        last = line.split()[0].rsplit("/", 1)[0]
                    n += 1
        except (OSError, EOFError, UnicodeDecodeError):
            return -1, None
        return n, last
    n1, h1 = tail_info(r1)
    n2, h2 = tail_info(r2)
    ok = n1 == n2 and n1 > 0 and n1 % 4 == 0 and h1 == h2
    return ok, max(n1, 0) // 4


def trim(path, n_pairs):
    tmp = path + ".tmp"
    subprocess.run(f"gzip -dc {shlex.quote(path)} | head -n {n_pairs*4} | {ZIP} > {shlex.quote(tmp)}",
                   shell=True, check=True)
    os.replace(tmp, path)


def download_subset(url, out_path, n_pairs, attempts=3):
    cmd = (f"curl -sSL --fail --connect-timeout 60 {shlex.quote(url)} "
           f"| gzip -dc | head -n {n_pairs*4} | {ZIP} > {shlex.quote(out_path)}; "
           f"echo PIPESTATUS ${{PIPESTATUS[@]}} >&2")
    curl_rc, err = None, ""
    for attempt in range(1, attempts + 1):
        r = subprocess.run(["bash", "-c", cmd], capture_output=True, text=True)
        codes = [l for l in r.stderr.splitlines() if l.startswith("PIPESTATUS")][-1].split()[1:]
        curl_rc = int(codes[0])
        if curl_rc in (0, 23):          # 23 = head closed the pipeline, its OK
            return None
        err = r.stderr.replace("\n", " ")[:300]
        time.sleep(60 * attempt)
    if os.path.exists(out_path):
        os.remove(out_path)
    return f"EBI curl {curl_rc}: {err}"


def download_sra(sample, n_pairs, r1, r2):
    """First n_pairs pairs from NCBI SRA. None = success, text = error."""
    acc = sample["run_accession"]
    tmp = os.path.join(OUTPUT_DIR, "tmp_" + sample["sample_id"])
    shutil.rmtree(tmp, ignore_errors=True)
    os.makedirs(tmp)
    try:
        r = subprocess.run(["fastq-dump", "-X", str(n_pairs), "--split-files", "-O", tmp, acc],
                           capture_output=True, text=True)
        if r.returncode != 0:
            return f"NCBI fastq-dump: {r.stderr[-300:]}"
        for i, out in ((1, r1), (2, r2)):
            src = os.path.join(tmp, f"{acc}_{i}.fastq")
            if not os.path.exists(src):
                return f"NCBI: brak pliku {src}"
            subprocess.run(f"{ZIP} -c {shlex.quote(src)} > {shlex.quote(out)}",
                           shell=True, check=True)
        return None
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


def process_sample(sample):
    sid = sample["sample_id"]
    r1 = os.path.join(OUTPUT_DIR, f"{sid}_R1.fastq.gz")
    r2 = os.path.join(OUTPUT_DIR, f"{sid}_R2.fastq.gz")

    if os.path.exists(r1) and os.path.exists(r2):
        ok, n = check_pair(r1, r2)
        if ok and n > N_PAIRS:
            trim(r1, N_PAIRS)
            trim(r2, N_PAIRS)
            return f"{sid}: był ({n:,} par), przycięty do {N_PAIRS:,}"
        if ok:
            return f"{sid}: już jest ({n:,} par), pomijam"

    for p in (r1, r2):                  # delete incomplete remains
        if os.path.exists(p):
            os.remove(p)

    t0 = time.time()
    source, err = None, None
    try:
        if USE_EBI:
            e1 = download_subset(sample["fastq_1"], r1, N_PAIRS)
            e2 = download_subset(sample["fastq_2"], r2, N_PAIRS) if not e1 else "pominięte"
            if not e1 and not e2 and check_pair(r1, r2)[0]:
                source = "EBI"
            else:
                err = f"R1: {e1} | R2: {e2}"
        if source is None:
            e = download_sra(sample, N_PAIRS, r1, r2)
            if e:
                raise RuntimeError(e)
            source = "NCBI"
    except Exception as ex:
        for p in (r1, r2):
            if os.path.exists(p):
                os.remove(p)
        return f"{sid}: BŁĄD | {err or ''} | {ex}"

    ok, n = check_pair(r1, r2)
    if not ok:
        for p in (r1, r2):
            os.remove(p)
    return (f"{sid} ({sample['run_accession']}): {'OK' if ok else 'BŁĄD PARY (usunięte)'} "
            f"({n:,} par, {source}, {time.time()-t0:.0f} s)")


# ---------- 3. Downloading ----------
if __name__ == "__main__":
    for d in os.listdir(OUTPUT_DIR):                # Cleaning interrupted processes
        if d.startswith("tmp_"):
            shutil.rmtree(os.path.join(OUTPUT_DIR, d), ignore_errors=True)

    t_start = time.time()
    n_ok = 0
    with ThreadPoolExecutor(N_WORKERS) as ex:
        futures = [ex.submit(process_sample, s) for s in samples]
        for i, fut in enumerate(as_completed(futures), 1):
            msg = fut.result()
            n_ok += "BŁĄD" not in msg
            log(f"[{i}/{len(samples)}] {msg}")

    log(f"Koniec: {n_ok}/{len(samples)} OK, {(time.time()-t_start)/60:.0f} min")
    if n_ok < len(samples):
        log("Exxecute the script again - it will download the missing strains only.")
