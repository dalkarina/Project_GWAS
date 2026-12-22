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
```

Stage I runs independently for every sample. Stage II needs all samples at once, so the per-sample BAMs are gathered with `.collect()` before variant calling.

---

## Repository structure

```text
Project_GWAS/
├── main.nf                   # Nextflow workflow (all processes + workflow block)
├── nextflow.config           # parameters, resources, conda settings
├── envs/                     # one conda environment file per tool group
├── data/
│   ├── 41586_2018_30_MOESM3_ESM.xls   # Supplementary Table 1 of Peter et al. 2018
│   └── genome_original.fa(+ indexes)   # reference genome and BWA index (see below)
├── samples/
│   ├── selected_samples.tsv  # ENA manifest of the selected runs (FASTQ URLs, md5, read counts)
│   └── selected_strains.tsv  # mapping: sample_id <-> ENA accessions <-> strain name
├── scripts/
│   ├── download.py           # downloads the first N read pairs of each selected sample
│   ├── build_phenotypes.py   # builds the phenotype file for plink2 from the 1011 Genomes matrix
│   ├── pheno_choose.py       # helps choosing the growth condition (trait) to analyse
│   └── plot_gwas.R           # QQ and Manhattan plots (called by the PLOT_GWAS process)
├── projekt_GWAS.ipynb        # notebook: reference preparation and exploratory steps
├── results/                  # pipeline outputs (published by Nextflow)
└── README.md
```

Generated, not versioned: `fastq/` (downloaded FASTQ), `work/` and `.nextflow*` (Nextflow cache).

---

## Requirements

- Linux or WSL2 (Nextflow does not run natively on Windows)
- Java 17 or newer
- [Nextflow](https://www.nextflow.io/) (the workflow uses typed syntax: `nextflow.enable.types = true`)
- conda or mamba (every process builds its own environment from `envs/`, no manual installation of tools is needed)
- For downloading data: `sra-tools` (`fastq-dump`), optionally `pigz`
- Python 3 with `pandas` for the helper scripts

Tip: run the project from the native WSL filesystem (e.g. `~/Project_GWAS`), not from `/mnt/c/`. It is much faster.

---

## Quick start

### 1. Get the reference genome

The reference is the *S. cerevisiae* nuclear genome with chromosomes named `1` to `16` (plink2 needs this naming; the mitochondrial genome is not included). The notebook `projekt_GWAS.ipynb` shows how to produce `data/genome_original.fa`. Then index it once:

```bash
bwa index data/genome_original.fa
samtools faidx data/genome_original.fa
```

### 2. Download the reads

`samples/selected_samples.tsv` is the manifest of the selected runs from study [ERP014555](https://www.ebi.ac.uk/ena/browser/view/PRJEB13017) (1011 Yeast Genomes). `scripts/download.py` takes the first 1,000,000 read pairs of each sample (to keep the data small and the download fast) and writes `fastq/sample_XXXX_R1.fastq.gz` / `_R2.fastq.gz`:

```bash
nohup python scripts/download.py > download.log 2>&1 &
tail -f download.log
```

The script is resumable: run it again and it downloads only the missing samples.

### 3. Prepare the phenotypes

Phenotypes come from the 1011 Genomes growth matrix `phenoMatrix_35ConditionsNormalizedByYPD.tab.gz` (35 conditions, normalised to YPD), available at <http://1002genomes.u-strasbg.fr/files/>. The matrix uses three-letter standard strain names, while ENA uses its own aliases. The mapping between them comes from Supplementary Table 1 of the paper (`data/41586_2018_30_MOESM3_ESM.xls`) and is stored in `samples/selected_strains.tsv`.

- `scripts/pheno_choose.py`: shows how many of our samples have a value for each condition, to choose the trait to analyse
- `scripts/build_phenotypes.py`: writes the phenotype file in plink2 format, with a `#IID` column equal to our `sample_id` and one column with the chosen trait

### 4. Run the pipeline

```bash
nextflow run main.nf -with-conda --pheno phenotypes.tsv -resume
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
| 3 | `BCFTOOLS_JOINT` | bcftools | `mpileup` + `call` on all BAMs together, one chromosome per job in parallel, keeps biallelic SNPs only, concatenates chromosomes | Joint calling gives every sample a genotype at every site (also 0/0), unlike per-sample calling |
| 4 | `VCF_TO_PFILE` | plink2 | Imports the VCF into plink2 format, assigns variant IDs, filters by minor allele frequency (`--maf`) and missing genotypes (`--geno`) | Quality control of variants before any statistics |
| 5 | `LD_PRUNING` | plink2 | `--indep-pairwise` produces a list of approximately independent SNPs | Needed for an unbiased PCA |
| 6 | `EXTRACT_SNP` | plink2 | Subsets the QC-ed dataset to the pruned SNPs | Input for the PCA |
| 7 | `PCA` | plink2 | Principal components of the pruned genotypes | Describes population structure (yeast strains come from distinct clades) |
| 8 | `GWAS` | plink2 | `--glm` linear regression: phenotype ~ genotype + PC1..PC4, then `--adjust` (FDR, Benjamini-Hochberg) | PCs as covariates reduce false positives caused by population structure |
| 9 | `PLOT_GWAS` | R (dplyr, qqman) | QQ plot from raw p-values, Manhattan plot from FDR-adjusted p-values | Visual check of the model and of the signals |

Notes:

- LD pruning is used **only** for the PCA. The association test runs on the full QC-ed variant set.
- Keep `--pfilter 1` (or do not set it), otherwise plink2 drops non-significant variants from the result file and the QQ plot becomes meaningless.
- LD estimation in plink2 requires at least 50 samples.

---

## Configuration

Parameters are set in `nextflow.config` and can be overridden with `--name value`.

| Parameter | Meaning |
|-----------|---------|
| `fastq_dir` | Directory with `sample_*_R1.fastq.gz` / `sample_*_R2.fastq.gz` |
| `reference` | Reference FASTA (BWA index files must sit next to it) |
| `pheno` | Phenotype file for plink2 (`#IID` + trait column) |
| `maf`, `geno` | QC thresholds: minor allele frequency and missing-genotype rate |
| `window`, `max_cor` | LD pruning: window size and r² threshold |
| `pfilter` | p-value filter for the plink2 report (use `1`) |
| `outdir` | Output directory (`results`) |

Per-process CPU counts are set in the `process` block of the same file. Conda is enabled for all processes.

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
| `results/gwas_out/` | `*.glm.linear` (all tests) and `*.glm.linear.adjusted` (FDR, Bonferroni, ...) |
| `results/plots/` | `qq_plot.png`, `manhattan_plot.png` |

`results/vcf/` is a leftover of an earlier per-sample calling version and is not produced by the current workflow.

---

## Data sources

- Sequencing data: 1011 Yeast Genomes, ENA study ERP014555 / PRJEB13017
- Phenotypes and the 1011 genomes resource: <http://1002genomes.u-strasbg.fr/>
- Peter, J., De Chiara, M., Friedrich, A. et al. *Genome evolution across 1,011 Saccharomyces cerevisiae isolates.* Nature 556, 339-344 (2018). doi:10.1038/s41586-018-0030-5

---

## Limitations

- Only the first 1,000,000 read pairs per sample are used, so coverage is limited to what the subset gives.
- Statistical power depends on the number of samples (currently around 50, target 100). Signals from a small cohort should be treated as candidates, not as confirmed associations.
- One trait is analysed per run. To analyse another condition, rebuild the phenotype file and re-run with `-resume`.