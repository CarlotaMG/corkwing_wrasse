# Read Quality Control

## Overview

Raw whole-genome sequencing reads were checked before mapping: read quality with FastQC and MultiQC, read and base counts with SeqKit, and the raw sequencing depth per sample relative to the reference genome size (fSymMel2.1, GCF_947650265.1).

The same QC was run on the three WGS datasets, which were sequenced with different technologies:

| Dataset | Samples | Platform | Reads |
|---|---|---|---|
| 2015 | 56: Western Norway, Southern Norway, Scotland | HiSeq 2500 | 2×125 bp |
| 2021 | 45: mesocosm experiment (breeders and juveniles) | NovaSeq 6000 (Novogene) | 2×150 bp |
| UM6P (2026) | 5 from Morocco | NovaSeq X Plus, PCR-free | 2×150 bp |

The UM6P delivery contains SMMT01A and SMMT04A (expected *Symphodus melops*) and SBMCS01A–03A (expected *Symphodus bailloni*, Baillon's wrasse). Field identifications were confirmed by competitive mapping to Symphodus mitogenomes (see `scripts/species_id/`).

Each dataset gets its own MultiQC report, and one combined MultiQC report and depth table compare all three, to spot differences between sequencing batches before mapping.

Scripts are modular and take command-line arguments, so they can be applied to any set of FASTQ files.

---

## Workflow

1. [FastQC](#1-fastqc)
2. [MultiQC](#2-multiqc)
3. [Read statistics](#3-read-statistics)
4. [Raw sequencing depth](#4-raw-sequencing-depth)

The execution environment used to run these steps is described in the [Execution Environment](#execution-environment) section.

---

## Directory Structure

```
scripts/qc/
├── fastQC.sh
├── multiQC.sh
├── read_stats.sh
└── estimate_coverage.py

results/qc/
├── fastQC/
│   ├── 2015/  2021/  UM6P/          # FastQC reports per FASTQ file
├── multiQC/
│   ├── 2015/  2021/  UM6P/          # MultiQC report per dataset
│   └── all_datasets/                # MultiQC report across datasets
├── read_stats/                      # Read/base counts per file and raw depth per sample, per dataset
└── all_datasets_raw_depth.tsv       # Raw depth of all samples
```

Directories are created by the scripts during execution. All scripts are designed to be executed from the `chapter2_wgs/` directory, and all paths shown here are relative to that location.

The delivery was received as one zip file and its integrity was checked with the md5 sums provided by the sequencing facility before QC:

```bash
cd data/raw_fastq/UM6P
unzip download_2026-11-21_10-58-22.zip
cd "261110_Achraf_Allali(5)_NSX"
md5sum -c md5sum.txt
```

---

## 1. FastQC

[fastQC.sh](https://github.com/CarlotaMG/corkwing_wrasse/blob/main/chapter2_wgs/scripts/qc/fastQC.sh)

Runs FastQC on all FASTQ files in a directory and its subdirectories (folder names may contain spaces). All files are passed to FastQC in one call, so the number of threads is the number of files processed in parallel. An optional third argument sets the number of threads (default: 4), and an optional fourth argument skips subfolders whose name matches a pattern.

#### Inputs
- FASTQ files (*.fastq.gz or *.fq.gz)
#### Outputs
- FastQC reports (*.html, *.zip)
#### Usage
```bash
bash scripts/qc/fastQC.sh <input_dir> <output_dir> [threads] [exclude_dir]
```
#### Example
```bash
bash scripts/qc/fastQC.sh \
"data/raw_fastq/UM6P/261110_Achraf_Allali(5)_NSX" \
results/qc/fastQC/UM6P \
10
```
The optional fourth argument skips subfolders whose name matches a pattern, for example `"__*"` for duplicate folders left by a failed download.

⸺

## 2. MultiQC

[multiQC.sh](https://github.com/CarlotaMG/corkwing_wrasse/blob/main/chapter2_wgs/scripts/qc/multiQC.sh)

Aggregates FastQC reports into a single summary using MultiQC. MultiQC searches subdirectories, so giving the parent `fastQC/` folder produces one report across all datasets.

#### Inputs
- Directory containing FastQC output files (*.zip, *.html)
#### Outputs
- MultiQC summary report (multiqc_report.html) and associated files
#### Usage
```bash
bash scripts/qc/multiQC.sh <input_dir> <output_dir>
```
#### Example
```bash
bash scripts/qc/multiQC.sh \
results/qc/fastQC/UM6P \
results/qc/multiQC/UM6P
```
```bash
bash scripts/qc/multiQC.sh \
results/qc/fastQC \
results/qc/multiQC/all_datasets
```

⸺

## 3. Read statistics

[read_stats.sh](https://github.com/CarlotaMG/corkwing_wrasse/blob/main/chapter2_wgs/scripts/qc/read_stats.sh)

Counts reads and bases for every FASTQ file in a directory and its subdirectories with `seqkit stats`, and writes one table with a row per file. R1 and R2 of the same sample should have the same number of reads. An optional third argument sets the number of threads (default: 4), and an optional fourth argument skips subfolders whose name matches a pattern.

#### Inputs
- FASTQ files (*.fastq.gz or *.fq.gz)
#### Outputs
- Tab-separated table with, per file, the number of reads (`num_seqs`), bases (`sum_len`), read length summary and Q20/Q30 percentages
#### Usage
```bash
bash scripts/qc/read_stats.sh <input_dir> <output_tsv> [threads] [exclude_dir]
```
#### Example
```bash
bash scripts/qc/read_stats.sh \
"data/raw_fastq/UM6P/261110_Achraf_Allali(5)_NSX" \
results/qc/read_stats/UM6P_read_stats.tsv \
10
```

⸺

## 4. Raw sequencing depth

[estimate_coverage.py](https://github.com/CarlotaMG/corkwing_wrasse/blob/main/chapter2_wgs/scripts/qc/estimate_coverage.py)

Sums the bases of all FASTQ files of a sample (R1 + R2, all lanes) and divides by the genome size to give the raw sequencing depth. The sample name is the part of the file name before the first underscore, which works for the three naming styles: `SMMT01A_S134_L007_R1_001.fastq.gz` → `SMMT01A`, `AR64_GCCAAT_L007_R1_001.fastq.gz` → `AR64`, `M154_HWW2GDSX2_L2_1.fq.gz` → `M154`. Samples sequenced on several lanes are summed. An optional fourth argument adds a dataset label as the first column, so the tables of several datasets can be combined. The genome size is taken from the reference FASTA used for mapping (or its `.fai` index), or can be given directly in bp.

The three Baillon's wrasse samples (SBMCS01A–03A, see `scripts/species_id/`) were recalculated with the genome size of the *S. bailloni* assembly fSymBai1.1 (GCA_977007755.1, 627,942,181 bp) as the third argument:
```bash
python3 scripts/qc/estimate_coverage.py \
results/qc/read_stats/UM6P_read_stats.tsv \
627942181 \
results/qc/read_stats/UM6P_raw_depth_bailloni.tsv \
UM6P
```
Only the SBMCS rows of that table are used (11.1x, 13.3x, 11.8x).

This is the depth before trimming, duplicate removal and mapping, so the depth after mapping will be lower. It is used to check the delivery, not as the final depth of each sample.

#### Inputs
- Read statistics table from `read_stats.sh`
- Reference FASTA, its index (`.fai`), or genome size in bp
#### Outputs
- Tab-separated table with, per sample, the dataset label, the number of FASTQ files, reads, bases, genome size and raw depth
#### Usage
```bash
python3 scripts/qc/estimate_coverage.py <read_stats.tsv> <genome.fasta | genome.fai | genome_size_bp> <output_tsv> [dataset]
```
#### Example
```bash
python3 scripts/qc/estimate_coverage.py \
results/qc/read_stats/UM6P_read_stats.tsv \
resources/ref_genome.fasta \
results/qc/read_stats/UM6P_raw_depth.tsv \
UM6P
```
The per-dataset tables were combined with:
```bash
awk 'FNR > 1 || NR == 1' results/qc/read_stats/*_raw_depth.tsv > results/qc/all_datasets_raw_depth.tsv
```

---

## Storage of results

QC results are not tracked by git (`results/` is in `.gitignore`). On Saga, `chapter2_wgs/results` is a link to the work area (`/cluster/work/users/carlota/chapter2_wgs/results`). After the QC jobs, results were copied from Saga with `rsync`, run from `chapter2_wgs/` in each copy of the repository:

- the external data disk keeps a full copy of `results/qc/` (FastQC, MultiQC, read statistics);
- the local PC keeps only the MultiQC reports and read statistics tables (a few MB), to view the reports.

```bash
SAGA=carlota@saga.sigma2.no:/cluster/work/users/carlota/chapter2_wgs/results/qc

# External disk: full QC results (-rt, not -a: the disk does not keep Linux permissions)
mkdir -p results/qc
rsync -rtv "$SAGA"/ results/qc/

# Local PC: MultiQC reports and read statistics only
mkdir -p results/qc
rsync -rtv --include='multiQC/***' --include='read_stats/***' --include='*_raw_depth.tsv' --exclude='*' "$SAGA"/ results/qc/
```

Add `-n` to either `rsync` command for a dry run that only lists the files to copy.

---

## Execution Environment

All steps were run on the Saga (Sigma2) HPC cluster using SLURM, with the following modules:

- FastQC/0.12.1-Java-11
- SeqKit/2.3.1
- MultiQC/1.22.3-foss-2023b (also provides Python 3 for `estimate_coverage.py`, which uses only the standard library)

SLURM job scripts are not included in the repository. Steps 1–4 were run in one job per dataset with 10 CPUs and 2 GB of memory per CPU, followed by one job for the combined MultiQC report and depth table.
