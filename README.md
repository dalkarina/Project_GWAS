# Project_GWAS: a Nextflow GWAS pipeline for *Saccharomyces cerevisiae*

A reproducible, parallel Nextflow pipeline that turns raw paired-end sequencing reads of yeast strains into a genome-wide association study (GWAS): read QC, mapping, joint variant calling, population-structure correction, association testing and Manhattan / QQ plots.

Course project for *Potoki obliczeniowe w bioinformatyce* (Computational Pipelines in Bioinformatics), Jagiellonian University.  
Authors: Karina Dal, Hanna Milnikel, Agata Zając.

## Table of contents

- [Pipeline overview](#pipeline-overview)
- [Repository structure](#repository-structure)
- [Requirements](#requirements)
- [Quick start](#quick-start)
  - [1. Get the reference genome](#1-get-the-reference-genome)
  - [2. Download the reads](#2-download-the-reads)
  - [3. Prepare the phenotypes](#3-prepare-the-phenotypes)
  - [4. Run the pipeline](#4-run-the-pipeline)
  - [5. Look at the results](#5-look-at-the-results)
- [Pipeline steps in detail](#pipeline-steps-in-detail)
- [Configuration](#configuration)
- [Outputs](#outputs)
- [Data sources](#data-sources)
- [Limitations](#limitations)

---

## Pipeline overview

```mermaid
flowchart LR
    subgraph S0["Preparation (scripts)"]
        M[samples.tsv<br/>918 strains] --> N[download.py<br/>55 strains, 1M read pairs]
        P[Table S1 + phenotype matrix] --> Q[build_phenotypes.py]
    end
    subgraph S1["Stage I: per sample (parallel)"]
        A[FASTQ R1/R2] --> B[fastp]
        B --> C[BWA-MEM + samtools sort]
        C --> D[BAM + BAI]
    end
    subgraph S2["Stage II: whole cohort"]
        D --> E["bcftools joint calling<br/>(per chromosome)"]
        E --> F[plink2: QC to pgen]
        F --> G[LD pruning]
        G --> H[PCA]
        F --> I["plink2 --glm<br/>(phenotype ~ genotype + PCs)"]
        H --> I
        I --> J["R / qqman<br/>QQ + Manhattan"]
    end
    N --> A
    Q --> I
```

Stage I runs independently for every sample. Stage II needs all samples at once, so the per-sample BAMs are gathered with `.collect()` before variant calling.

---

## Repository structure

```text
Project_GWAS/
├── main.nf                   # Nextflow workflow (all processes + workflow block)
├── nextflow.config           # parameters, resources, conda settings
├── yeast-gwas.yml            # conda environment for the helper scripts and Nextflow
├── envs/                     # one conda environment file per pipeline process
├── data/
│   ├── 41586_2018_30_MOESM3_ESM.xls                  # Supplementary Table 1 of Peter et al. 2018
│   ├── phenoMatrix_35ConditionsNormalizedByYPD.tab.gz # growth phenotypes of the 1011 strains
│   └── genome_normalized.fa (+ indexes)              # reference genome, generated (see step 1)
├── samples/
│   ├── samples.tsv           # full ENA manifest of ERP014555: 918 strains, one run each
│   ├── selected_samples.tsv  # the 55 strains selected for this analysis
│   ├── ena_metadata.tsv      # ENA metadata used to identify strain names
│   ├── selected_strains.tsv  # mapping: sample_id <-> ENA accessions <-> strain name
│   └── phenotypes.tsv        # phenotype file used in the GWAS (plink2 format)
├── scripts/
│   ├── download.py           # selects the strains and downloads the first N read pairs of each
│   ├── strains.py             # extracts strain names from ENA metadata
│   ├── pheno_choose.py       # helps choosing the growth condition (trait) to analyse
│   ├── build_phenotypes.py   # builds the phenotype file for plink2
│   └── plot_gwas.R           # QQ and Manhattan plots (called by the PLOT_GWAS process)
├── projekt_GWAS.ipynb        # notebook: reference preparation and exploratory steps
├── results/                  # pipeline outputs (published by Nextflow)
└── README.md
```

Generated, not versioned (see `.gitignore`):

- `ENA_data/fastq/`: downloaded FASTQ files (created by `download.py`)
- the reference genome and its indexes in `data/`
- `work/` and `.nextflow*`: Nextflow cache

---

## Requirements

- Linux, macOS or WSL2 (Nextflow does not run natively on Windows)
- conda or mamba
- About 15 GB of free disk space for 55 samples (FASTQ, BAM and Nextflow work files)

All tools are installed from conda. Create the main environment once:

```bash
conda env create -f yeast-gwas.yml
conda activate yeast-gwas
```

It provides Nextflow (with Java), `sra-tools` (`fastq-dump`), `pigz`, `bwa`, `samtools`, and Python with `pandas` and `xlrd` (needed to read the `.xls` Table S1). The pipeline processes build their own environments from `envs/` when run with `-with-conda`.

The workflow uses the typed Nextflow syntax (`nextflow.enable.types = true`), which requires a recent Nextflow version (tested with 26.10.8).

Tip: on WSL, run the project from the native Linux filesystem (e.g. `~/Project_GWAS`), not from `/mnt/c/`. It is much faster.

---

## Quick start

All commands are run from the project root.

### 1. Get the reference genome

The reference is the *S. cerevisiae* S288C genome, assembly R64 (NCBI RefSeq GCF_000146045.2), restricted to the 16 nuclear chromosomes, named `1` to `16` (plink2 needs numeric chromosome names; the mitochondrial genome is not included). The notebook `projekt_GWAS.ipynb` (section 1.1) downloads the assembly and writes `data/genome_normalized.fa`. Then index it once:

```bash
bwa index data/genome_normalized.fa
samtools faidx data/genome_normalized.fa
```

### 2. Download the reads

The full manifest `samples/samples.tsv` lists the 918 unique strains of ENA study [ERP014555](https://www.ebi.ac.uk/ena/browser/view/ERP014555) (1011 Yeast Genomes). `scripts/download.py`:

1. shuffles the manifest with a fixed seed (`SEED = 42`) and takes the first `N_SAMPLES = 55` strains, saved in `samples/selected_samples.tsv`. Because the shuffled order is fixed, increasing `N_SAMPLES` keeps the strains already selected and only adds new ones;
2. downloads only the first `N_PAIRS = 1,000,000` read pairs of each strain (~17–25× coverage of the 12 Mb genome instead of 100–300× in the full files) from NCBI SRA with `fastq-dump -X`, or optionally from ENA (`USE_EBI = True`);
3. checks every pair of files (both decompress fully, same number of reads in R1 and R2, identical name of the last read) and deletes incomplete ones.

Output: `ENA_data/fastq/sample_XXXX_R1.fastq.gz` and `sample_XXXX_R2.fastq.gz`.

```bash
nohup python scripts/download.py > download.log 2>&1 &
tail -f download.log
```

The script is resumable: run it again and it downloads only the missing samples. Run only one copy at a time; two copies writing to the same files corrupt them. Downloading 55 samples takes a few hours.

If `samples/samples.tsv` is missing, the script rebuilds it from the ENA Portal API, but the numbering and therefore the random selection could then differ from ours.

### 3. Prepare the phenotypes

**Where the phenotypes come from.** Growth phenotypes of the 1011 strains in 35 conditions (stress agents, carbon sources, drugs), each normalised by growth in YPD, are published by the authors of the 1011 Yeast Genomes project in the file `phenoMatrix_35ConditionsNormalizedByYPD.tab.gz`, available at <http://1002genomes.u-strasbg.fr/files/>. The matrix uses three-letter standardised strain names (e.g. `AAA`), while ENA uses submitter aliases (e.g. `sample_BCM_4932_OS_1057`). The link between both naming systems is Supplementary Table 1 of Peter et al. (2018).

**Copies in this repository.** For convenience and reproducibility, both files are included in `data/`:

- `data/phenoMatrix_35ConditionsNormalizedByYPD.tab.gz`
- `data/41586_2018_30_MOESM3_ESM.xls`

They are unmodified copies of the original files. If you use them, cite the original publication (see [Data sources](#data-sources)).

**Strain mapping.** `samples/selected_strains.tsv` maps each selected sample to its strain name. It is generated by combining `samples/selected_samples.tsv` with metadata from ENA. The strain name is extracted from the `sample_title` column, which contains descriptions such as:

```text
1002 Saccharomyces cerevisiae genomes project, sample CEY622
```

The script removes the common project description and keeps the strain name (`CEY622` in this example).

The file `samples/ena_metadata.tsv` is already included in the repository. Alternatively, it can be downloaded directly from the ENA Portal API for study `ERP014555`:

```bash
curl -s "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=ERP014555&result=read_run&fields=run_accession,sample_accession,sample_alias,sample_title,run_alias,experiment_title&format=tsv" \
-o samples/ena_metadata.tsv
```

To generate the strain mapping, run:

```bash
python scripts/strains.py
```

The script joins the selected samples with ENA metadata using `run_accession`, removes the common project description from `sample_title` and saves the following columns to `samples/selected_strains.tsv`:

- `sample_id`
- `run_accession`
- `sample_accession`
- `sample_alias`
- `strain_name`

It also checks for missing strain names and reports duplicated strain names.

**Choosing the trait.** `scripts/pheno_choose.py` prints, for every condition, the number of strains with a value, the spread of the phenotype (`sd`) and the share of its variance explained by the clade (`clade_R2`). Conditions with a large spread and a lower `clade_R2` are the most promising for a small cohort.

```bash
python scripts/pheno_choose.py
```

**Phenotype file.** `scripts/build_phenotypes.py` writes `samples/phenotypes.tsv` in plink2 format: a `#IID` column equal to our `sample_id` (the sample name in the VCF) and one column with the chosen trait.

```bash
python scripts/build_phenotypes.py --condition YPDCUSO410MM
```

`YPDCUSO410MM` is growth in YPD with 10 mM CuSO₄ (copper tolerance).

### 4. Run the pipeline

```bash
nextflow run main.nf -with-conda -resume
```

`-resume` reuses everything that is already computed, so you can safely re-run after changing a later step. Any parameter can be overridden on the command line (`--maf 0.05`, `--window 50`, ...).

### 5. Look at the results

Plots and tables appear in `results/` (see [Outputs](#outputs)).

---

## Pipeline steps in detail

| # | Process | Tool | What it does | Why |
|---|---------|------|--------------|-----|
| 1 | `FASTP` | fastp | Adapter removal, quality and length filtering; HTML and JSON report per sample | Bad reads and adapters create false mismatches and false variants |
| 2 | `BWA` | BWA-MEM, samtools | Maps clean reads to the reference, sorts and indexes the BAM. A read group `SM:<sample_id>` is added | The read group becomes the sample name in the VCF, which is how genotypes are matched to phenotypes |
| 3 | `BCFTOOLS_JOINT` | bcftools | `mpileup` + `call -m` on all BAMs together (diploid model), one chromosome per job in parallel, keeps biallelic SNPs only, concatenates chromosomes | Joint calling gives every sample a genotype at every site, also `0/0` |
| 4 | `VCF_TO_PFILE` | plink2 | Imports the VCF into plink2 format, assigns variant IDs (`chr:pos:ref:alt`), filters by minor allele frequency (`--maf 0.05`) and missing genotypes (`--geno 0.1`) | Quality control of variants before any statistics |
| 5 | `LD_PRUNING` | plink2 | `--indep-pairwise` produces a list of approximately independent SNPs | Needed for an unbiased PCA |
| 6 | `EXTRACT_SNP` | plink2 | Subsets the QC-ed dataset to the pruned SNPs | Input for the PCA |
| 7 | `PCA` | plink2 | Principal components of the pruned genotypes | Describes population structure (yeast strains come from distinct clades) |
| 8 | `GWAS` | plink2 | `--glm` linear regression: phenotype ~ genotype + PC1..PC4, then `--adjust` (Bonferroni, FDR) | PCs as covariates reduce false positives caused by population structure |
| 9 | `PLOT_GWAS` | R (dplyr, qqman) | QQ and Manhattan plots from raw p-values, with the Bonferroni threshold; table of top hits with adjusted p-values | Visual check of the model and of the signals |

Notes:

- **Why joint calling.** Calling each sample separately and merging the VCFs afterwards does not work: a per-sample VCF contains only the sites where that sample differs from the reference, so after merging, "reference allele" and "no data" both become `./.`. Every variant then looks monomorphic. In an earlier version of this pipeline, LD pruning removed all 608,213 variants for this reason.
- **Ploidy.** Most strains in the collection are diploid, so genotypes are called with the default diploid model. Haploid strains simply get homozygous genotypes.
- LD pruning is used **only** for the PCA. The association test runs on the full QC-ed variant set, because pruning could remove the causal variant.
- Do not set `--pfilter` (or keep it at `1`), otherwise plink2 drops non-significant variants from the result file and the QQ plot becomes meaningless.
- Manhattan and QQ plots use raw p-values. Adjusted p-values only shift the plot (Bonferroni) or flatten it (FDR); the significance threshold is drawn as a line instead.
- LD-based operations in plink2 require at least 50 samples.

---

## Configuration

Parameters are set in `nextflow.config` and can be overridden with `--name value`.

| Parameter | Default | Meaning |
|-----------|---------|---------|
| `fastq_dir` | `ENA_data/fastq` | Directory with `sample_*_R1.fastq.gz` / `sample_*_R2.fastq.gz` |
| `reference` | `data/genome_normalized.fa` | Reference FASTA (BWA index files must sit next to it) |
| `pheno` | `samples/phenotypes.tsv` | Phenotype file for plink2 (`#IID` + trait column) |
| `maf`, `geno` | `0.05`, `0.1` | QC thresholds: minor allele frequency and missing-genotype rate |
| `window`, `max_cor` | `100`, `0.8` | LD pruning: window size (variants) and r² threshold |
| `outdir` | `results` | Output directory |

Per-process CPU counts are set in the `process` block of the same file.

---

## Outputs

| Directory | Content |
|-----------|---------|
| `results/fastp/` | Cleaned reads, fastp HTML and JSON reports |
| `results/bam/` | Sorted BAM files and indexes |
| `results/vcf_merge/` | `filtered.vcf.gz`: joint, biallelic-SNP VCF for all samples |
| `results/ld_pruning/` | plink2 pruning result (`*.prune.in`, `*.prune.out`) |
| `results/ld_passed/` | Dataset restricted to pruned SNPs |
| `results/pca_out/` | Principal components (`*.eigenvec`, `*.eigenval`) |
| `results/gwas_out/` | `*.glm.linear` (all tests) and `*.glm.linear.adjusted` (Bonferroni, FDR, ...) |
| `results/plots/` | `qq_<trait>.png`, `manhattan_<trait>.png`, `top_hits_<trait>.tsv` |

---

## Results for copper tolerance

Trait: `YPDCUSO410MM`, 53 strains with a phenotype, ~148,000 SNPs after QC.

- One SNP passes the Bonferroni threshold: **chr XIII:206,481** (G>A), p = 1.5 × 10⁻⁷, Bonferroni-adjusted p = 0.023. Neighbouring SNPs (206,449 and 195,860) also have low p-values, so the signal comes from a region rather than a single site.
- The minor allele (A, frequency ~9%) is carried by 6 strains from four different clades (Asian fermentation, Mosaic region 3, Mixed origin, African palm wine), none from the Wine/European clade. Within each clade the carriers are among the most tolerant strains, so the association is not explained by clade membership alone.
- A cluster of suggestive SNPs lies on chr VII around 654.5–655.3 kb.
- No signal at *CUP1* (chr VIII), the main known determinant of copper tolerance: its effect comes from copy-number variation, which SNP calling does not detect.
- The QQ plot follows the diagonal up to −log10(p) ≈ 1 and then deviates upwards, which points to residual population structure not fully corrected by 4 PCs.

---

## Data sources

- Sequencing data: 1011 Yeast Genomes, ENA study [ERP014555](https://www.ebi.ac.uk/ena/browser/view/ERP014555) (also available in NCBI SRA under the same run accessions)
- Phenotype matrix and the 1011 genomes resource: <http://1002genomes.u-strasbg.fr/files/>
- Reference genome: *S. cerevisiae* S288C, assembly R64, NCBI RefSeq GCF_000146045.2
- Peter, J., De Chiara, M., Friedrich, A. et al. *Genome evolution across 1,011 Saccharomyces cerevisiae isolates.* Nature 556, 339–344 (2018). doi:10.1038/s41586-018-0030-5

---

## Limitations

- **Small cohort:** 55 strains (53 with a phenotype). Statistical power is low, effects of rare alleles are overestimated, and signals should be treated as candidates, not confirmed associations. The top SNP is carried by only 6 strains.
- **Reduced coverage:** only the first 1,000,000 read pairs per sample are used (~17–25×), enough for genotyping but with less sensitivity than the full data.
- **SNPs only:** copy-number changes, indels and genes absent from the S288C reference are not analysed, although they explain a large part of phenotypic variation in yeast (e.g. *CUP1* copy number for copper tolerance).
- **Population structure:** linear regression with 4 PCs does not fully correct it. A linear mixed model with a kinship matrix (e.g. GEMMA) is the planned next step.
- **One trait per run:** to analyse another condition, rebuild the phenotype file and re-run with `-resume`.
