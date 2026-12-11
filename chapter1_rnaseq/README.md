# Corkwing Wrasse RNA-seq Analysis

This repository contains scripts and results for RNA-seq analysis of *Symphodus melops* (corkwing wrasse) from southern and western Norwegian populations and their hybrids. Individuals were experimentally exposed to three temperature treatments (12°C, 15°C, and 18°C) to assess transcriptional responses to temperature across populations.

---

## Analysis Overview

This chapter includes:

- Genome-guided de novo transcriptome assembly using Trinity  
- PCA of sample structure and its association with body size and condition
- Model selection, variance partitioning and family effects to guide the differential expression framework
- Definition of gene sets representing conserved temperature responses, population divergence and thermal local adaptation candidates (Tiers 1, 2 and 2b) using DESeq2
- Classification of hybrid expression inheritance (Tier 3)
- Pairwise differential expression within origins and temperatures
- Functional annotation combining transcriptome-based approaches and genome-based annotation
- Functional enrichment (GO and KEGG) of the gene sets
- Expression trajectory analyses of thermal responses across origins and gene sets

See the [Gene Set Framework](scripts/DE/README.md#gene-set-framework) for definitions of the gene sets.

![Chapter 1 analysis workflow](../docs/chapter1_rnaseq/chapter1_workflow.png)

*Overview of the Chapter 1 analysis workflow. Letters correspond to the sections in the table of contents below.*

---

## Table of Contents

- **A. [Transcriptome Assembly and Quantification](scripts/assembly/README.md)** (including read quality control)
- **B. [Sample Clustering](scripts/sample_clustering/README.md)**
- **C–F. [Differential Expression](scripts/DE/README.md)**: model assessment (C), differential expression (D), gene-set derivation (E) and [size of the hybrid temperature response](scripts/DE/README.md#size-of-the-hybrid-temperature-response) (F)
- **G. [Functional Annotation](scripts/annotation/README.md)**
- **H. [Functional Enrichment](scripts/functional_enrichment/README.md)**
- **I. [Expression Trajectories](scripts/expression_trajectories/README.md)**

### Order of analyses

The table of contents groups the analyses by directory. Because several analyses use outputs of others, they were run in the following order:

1. Transcriptome assembly and quantification: read quality control and trimming → genome mapping → genome-guided Trinity assembly → assembly evaluation → transcript quantification
2. Transcriptome annotation pipelines (Trinotate, eggNOG-mapper, InterProScan and transcriptome–genome intersection), which only require the assembly
3. R-based analyses: sample clustering → model comparison → Tier 1/2 gene sets → Tier 3 hybrid inheritance → annotation integration → pairwise differential expression → functional enrichment and expression trajectories

The annotation integration uses the Tier gene sets and produces the annotation table used by the pairwise and trajectory analyses, which is why it falls between the differential expression analyses.

All R reports and manuscript figures can be re-rendered in this order with [`scripts/knit_all.R`](scripts/knit_all.R) (run as an RStudio background job from the `chapter1_rnaseq` folder). All gene-level analyses use the same expression filter (at least 10 reads in at least 2 samples, the size of the smallest group), defined in [`scripts/DE/DE_filters.R`](scripts/DE/DE_filters.R).

---

## Project Structure

The repository is organized into modular components corresponding to each analysis step:

```
chapter1_rnaseq/
│
├── data/                     # Input data (metadata, raw and intermediate files)
│
├── resources/                # Reference genome, adapters, and external resources
│
├── results/                  # Outputs generated across analysis stages
│   ├── assembly/             # Transcriptome assembly and quantification outputs
│   ├── annotation/           # Functional annotation outputs (Trinotate, eggNOG-mapper, etc.)
│   ├── DE/                   # Differential expression results (tables and visualizations)
│   ├── sample_clustering/    # PCA and clustering results (plots and distance metrics)
│   ├── functional_enrichment/ # Functional enrichment results (tables and visualizations)
│   └── expression_trajectories/ # Expression trajectories results (tables and plots)
│
├── scripts/                  # Modular analysis workflows
│   ├── assembly/             # Transcriptome assembly
│   ├── annotation/           # Functional annotation (Trinotate, eggNOG-mapper, etc.)
│   ├── DE/                   # Differential expression analysis
│   ├── sample_clustering/    # PCA analysis
│   ├── functional_enrichment/ # Functional enrichment
│   └── expression_trajectories/ # Expression trajectory analysis

```

All paths in this chapter assume `chapter1_rnaseq/` as the working directory. Scripts are designed to be run from this location using relative paths to ensure reproducibility across systems.

---

### Working Environment
This analysis was conducted in a mixed computational environment combining HPC modules, containerized tools, and R-based analyses. Transcriptome assembly and annotation steps were performed each within their own Singularity container to ensure reproducibility.
Most scripts in this repository are modular and can be executed locally or on Unix-based systems. However, several computationally intensive steps were run on the Saga (Sigma2) HPC cluster using SLURM and may require similar resources to reproduce.

> SLURM job scripts used during analysis are not included in the repository to maintain clarity. Instead, modular scripts are documented with usage examples and can be integrated into SLURM workflows as needed.

This design reflects the actual workflow used during analysis and supports reproducibility across HPC systems.
This modular design also facilitates adaptation of individual components of the workflow to other RNA-seq studies, allowing reuse of scripts and analytical steps beyond this specific dataset.

#### HPC Modules
The following environment modules were loaded on Saga (Sigma2 cluster):
- FastQC/0.12.1-Java-11
- MultiQC/1.22.3-foss-2023b
- Trimmomatic/0.39-Java-11
- STAR/2.7.10b-GCC-11.3.0
- minimap2/2.26-GCCcore-12.3.0
- BEDTools/2.30.0-GCC-12.2.0
- SAMtools/1.18-GCC-12.3.0
- BUSCO/5.5.0-foss-2022b
- HMMER/3.4-gompi-2023a
- BLAST+/2.14.1-gompi-2023a
- Python/3.10.8-GCCcore-12.2.0
- InterProScan/5.62-94.0-foss-2022a
- R-bundle-Bioconductor/3.22-foss-2025b-R-4.5.2
#### Special tools
SignalP 6.0 (licensed DTU distribution) and DeepTMHMM (Apptainer image) were integrated into annotation workflows.
#### R-based analyses
All downstream analyses following assembly and annotation were conducted in R, with results documented in rendered HTML reports including visualizations, tables, and summary outputs

Details of container setup, module usage, external data resources and R sessions are documented in each section README.

---

## Results

Analysis reports, including quality control summaries and downstream results, are available at:

[carlotamg.github.io/corkwing_wrasse](https://carlotamg.github.io/corkwing_wrasse)

---

## Data Availability

Raw RNA-seq data generated for this study are available at the European Nucleotide Archive (ENA) under accession:

**PRJEBXXXXX**.

Processed data supporting the findings of this study are available at Zenodo:

https://doi.org/XXXXX

---

## Citation

If you use this workflow, any of its components, or its results, please cite:
*Waiting on publication*
