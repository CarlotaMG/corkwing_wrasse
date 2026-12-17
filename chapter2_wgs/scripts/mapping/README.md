# Mapping

## Overview

Whole-genome sequencing reads are mapped to the corkwing wrasse reference genome (fSymMel2.1) with BWA-MEM. This document describes the preparation of the reference; mapping steps will be added here.

All scripts are designed to be executed from the `chapter2_wgs/` directory, and all paths shown here are relative to that location.

---

## 1. Reference indexing

[indexing.sh](https://github.com/CarlotaMG/corkwing_wrasse/blob/main/chapter2_wgs/scripts/mapping/indexing.sh)

Creates the indexes needed for mapping and variant calling: a FASTA index with `samtools faidx` and a BWA index with `bwa index`. The RNA-seq STAR index from chapter 1 cannot be reused, because BWA and GATK need their own index files. The indexes are written next to the reference FASTA and only need to be created once.

#### Inputs
- Reference genome FASTA (uncompressed)
#### Outputs
- `<ref>.fai` (FASTA index, also used by `scripts/qc/estimate_coverage.py`)
- `<ref>.amb`, `<ref>.ann`, `<ref>.bwt`, `<ref>.pac`, `<ref>.sa` (BWA index)
#### Usage
```bash
bash scripts/mapping/indexing.sh <reference.fasta>
```
#### Example
```bash
bash scripts/mapping/indexing.sh resources/ref_genome.fasta
```

---

## Execution Environment

Run on the Saga (Sigma2) HPC cluster using SLURM with 1 CPU and 8 GB of memory, with the following modules:

- SAMtools/1.18-GCC-12.3.0
- BWA/0.7.17-GCCcore-12.3.0

SLURM job scripts are not included in the repository.
