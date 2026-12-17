# Species Identification

## Overview

The field identification of the Moroccan samples sequenced at UM6P is uncertain, so species identity was checked with the mitochondrial genome before the samples were used.

| Sample | Expected species |
|---|---|
| SMMT01A, SMMT04A | *Symphodus melops* (corkwing wrasse) |
| SBMCS01A, SBMCS02A, SBMCS03A | *Symphodus bailloni* (Baillon's wrasse) |

A subsample of reads from each individual was mapped competitively to a panel of mitogenomes from seven species (six *Symphodus* species and *Labrus bergylta* as outgroup), and the proportion of uniquely mapped reads per species was used to assign each sample.

All field identifications were confirmed:

| Sample | Assigned species | Reads on best species | Mismatch rate |
|---|---|---|---|
| SBMCS01A–03A | *S. bailloni* | 98.8–99.1% | 0.26–0.36% |
| SMMT01A | *S. melops* | 97.8% | 0.55% |
| SMMT04A | *S. melops* | 95.3% | 0.51% |

Scripts are modular and take command-line arguments, so they can be applied to any set of samples.

---

## Workflow

1. [Mitogenome reference panel](#1-mitogenome-reference-panel)
2. [Build and index the panel](#2-build-and-index-the-panel)
3. [Competitive mapping](#3-competitive-mapping)

The execution environment used to run these steps is described in the [Execution Environment](#execution-environment) section.

---

## Directory Structure

```
scripts/species_id/
├── get_mitogenomes.sh
├── build_mito_panel.sh
└── competitive_mapping.sh

resources/species_id/
├── species_list.txt                     # Species searched on NCBI
├── mito_panel.tsv                       # Name and accession of the mitogenome chosen per species
├── mito_panel.fasta                     # Reference panel (+ .fai and bwa index files)
└── mitogenomes/
    ├── <Genus_species>.fasta            # Candidate mitogenomes per species
    └── mitogenome_candidates.tsv        # Accession, length and title of all candidates

results/species_id/
└── competitive_mapping/
    ├── <sample>.bam (+ .bai)            # Mapped subsample reads per sample
    ├── <sample>.bwa.log                 # bwa mem log per sample
    └── species_counts.tsv               # Reads and mismatch rate per sample and reference
```

Directories are created by the scripts during execution. All scripts are designed to be executed from the `chapter2_wgs/` directory, and all paths shown here are relative to that location.

---

## 1. Mitogenome reference panel

[get_mitogenomes.sh](https://github.com/CarlotaMG/corkwing_wrasse/blob/main/chapter2_wgs/scripts/species_id/get_mitogenomes.sh)

Searches NCBI nuccore for mitochondrial records of 14–20 kb (complete or near-complete mitogenomes) for each species in a list, using the NCBI E-utilities, and downloads them as FASTA. An optional third argument sets the maximum number of records per species (default: 5). All records are listed in a summary table so that one mitogenome per species can be chosen for the panel, preferring the one from the species' reference genome assembly where available.

The script needs internet access, so on Saga it is run on a login node rather than as a SLURM job.

#### Inputs
- Text file with one species name per line
#### Outputs
- Candidate mitogenomes per species (`<Genus_species>.fasta`)
- Summary table of all candidates (`mitogenome_candidates.tsv`)
#### Usage
```bash
bash scripts/species_id/get_mitogenomes.sh <species_list> <output_dir> [max_per_species]
```
#### Example
```bash
bash scripts/species_id/get_mitogenomes.sh \
resources/species_id/species_list.txt \
resources/species_id/mitogenomes \
5
```

No mitogenome-length record was found for *S. roissali*, *S. ocellatus* or *S. tinca* (December 2026), so these species are not in the panel. Their absence would show as a high mismatch rate on the best species, which was not seen.

---

## 2. Build and index the panel

[build_mito_panel.sh](https://github.com/CarlotaMG/corkwing_wrasse/blob/main/chapter2_wgs/scripts/species_id/build_mito_panel.sh)

Takes one mitogenome per species, as listed in a two-column table (name, accession), from the downloaded candidates, renames each sequence to its species name and writes them to one FASTA, which is indexed with `samtools faidx` and `bwa index`. The mitogenome from each species' reference genome assembly was chosen:

| Name | Accession |
|---|---|
| Symphodus_melops | OX393548.1 |
| Symphodus_bailloni | OZ346077.1 |
| Symphodus_cinereus | OZ376175.1 |
| Symphodus_rostratus | OZ464526.1 |
| Symphodus_doderleini | OZ412298.1 |
| Symphodus_mediterraneus | OZ413844.1 |
| Labrus_bergylta | OZ005733.1 |

The panel is about 115 kb, so this runs in seconds on a Saga login node.

#### Inputs
- Directory with the downloaded mitogenomes (`*.fasta`)
- Table of name and accession per species (`mito_panel.tsv`)
#### Outputs
- Reference panel FASTA with `samtools` and `bwa` index files
#### Usage
```bash
bash scripts/species_id/build_mito_panel.sh <mitogenome_dir> <panel_tsv> <output_fasta>
```
#### Example
```bash
bash scripts/species_id/build_mito_panel.sh \
resources/species_id/mitogenomes \
resources/species_id/mito_panel.tsv \
resources/species_id/mito_panel.fasta
```

---

## 3. Competitive mapping

[competitive_mapping.sh](https://github.com/CarlotaMG/corkwing_wrasse/blob/main/chapter2_wgs/scripts/species_id/competitive_mapping.sh)

For every sample in a directory of paired FASTQ files, maps the first read pairs (default: 2,000,000) with `bwa mem` to the mitogenome panel and keeps the mapped reads as a sorted, indexed BAM. Because all species are in one reference, each read is placed on the mitogenome it fits best; reads that fit two species equally get a low mapping quality. Primary alignments with MAPQ ≥ 20 are counted per reference, together with their mismatch rate (edit distance divided by aligned bases). A correctly identified sample is expected to have most reads on one species with a mismatch rate well below 1%; a high mismatch rate on the best species points to a species missing from the panel. Optional fourth and fifth arguments set the number of read pairs and threads (default: 4).

The sample name is taken from the FASTQ file name up to the first `_`, and each `*_R1*` file must have a matching `*_R2*` file.

#### Inputs
- Paired FASTQ files (*_R1*.fastq.gz, *_R2*.fastq.gz)
- Indexed mitogenome panel (`mito_panel.fasta`)
#### Outputs
- Sorted, indexed BAM of mapped reads per sample
- Read counts and mismatch rate per sample and reference (`species_counts.tsv`)
#### Usage
```bash
bash scripts/species_id/competitive_mapping.sh <fastq_dir> <panel_fasta> <output_dir> [n_pairs] [threads]
```
#### Example
```bash
bash scripts/species_id/competitive_mapping.sh \
"data/raw_fastq/UM6P/261110_Achraf_Allali(5)_NSX" \
resources/species_id/mito_panel.fasta \
results/species_id/competitive_mapping \
2000000 \
8
```

---

## Execution Environment

Step 1 uses only `curl` and standard Unix tools; no modules are needed.

Steps 2 and 3 use the following modules on Saga:

```bash
module purge
module load SAMtools/1.18-GCC-12.3.0
module load BWA/0.7.17-GCCcore-12.3.0
```
