# Corkwing Wrasse Genomics and Transcriptomics

This repository accompanies a PhD project on the genomics and transcriptomics of the corkwing wrasse (*Symphodus melops*), a temperate marine fish. The project combines RNA-seq of a common-garden temperature experiment with whole-genome sequencing (WGS) to study thermal responses, population divergence and hybridisation between southern and western Norwegian populations.

---

## Chapter 1: Temperature-Dependent Gene Expression

This chapter explores gene expression responses to temperature in *Symphodus melops* from southern and western Norwegian populations and their hybrids, based on RNA-seq data from fish exposed to three temperature conditions.
It includes:

- Guided de novo transcriptome assembly using Trinity
- Transcript and gene annotation using transcriptome-based and genome-based annotation tools
- Comparison of annotation sources
- PCA and clustering to visualize sample structure
- Model comparison to evaluate differential expression patterns and select models for defining biologically meaningful gene sets
- Differential expression analysis across temperature and origin contrasts using DESeq2
- Gene set selection to identify temperature-responsive, population-divergent, and hybrid gene expression inheritance patterns
- Functional enrichment of gene sets to identify associated biological processes and pathways
- Gene expression trajectory analyses to characterize thermal response dynamics across populations and gene sets.

See full details in the [Chapter 1 README](https://github.com/CarlotaMG/corkwing_wrasse/tree/main/chapter1_rnaseq).

---

## Chapter 2: Population Genomic Divergence from Whole-Genome Sequencing *(in progress)*

This chapter uses whole-genome sequencing (WGS) data to characterise genomic divergence between corkwing wrasse populations, with a focus on large differentiated genomic regions. Analyses include:

- Read mapping to the *S. melops* reference genome and SNP calling
- Population structure analyses
- Chromosome-level genome scans of differentiation and linkage disequilibrium to identify large differentiated haplotype blocks, such as putative chromosomal inversions
- Integration with the differentially expressed genes from Chapter 1

This chapter is currently under development.

---

## Chapter 3 *(planned)*

This chapter will also be based on whole-genome sequencing data. Its scope is still to be defined.

---

## Results

Reproducible analysis reports are available at:

https://carlotamg.github.io/corkwing_wrasse/

## Repository Structure

```
corkwing_wrasse/
├── chapter1_rnaseq/     # RNA-seq analysis and transcriptome assembly
├── chapter2_wgs/        # Whole-genome sequencing: variant calling and population genomics (in progress)
├── chapter3_wgs/        # Whole-genome sequencing (planned)
├── docs/                # Rendered HTML reports
├── LICENSE              # MIT license
└── README.md            # Project overview (this file)
```
## Resources

### Reference Genome

This project uses the publicly available *Symphodus melops* reference genome (fSymMel2) from the [Darwin Tree of Life Project](https://www.darwintreeoflife.org/) hosted by the Sanger Institute. The genome is scaffolded into 23 chromosomal pseudomolecules and is used throughout the project for guided de novo transcriptome assembly, annotation, mapping, and integration with genomic analyses.

**Citation**:
Howe *et al.* (2023). *The genome sequence of the corkwing wrasse, Symphodus melops*. *Wellcome Open Research*, 8:301. 
https://doi.org/10.12688/wellcomeopenres.19398.1

**Data Access**:
European Nucleotide Archive (ENA) Project: PRJEB58352
Genome Assembly Accession: CANSXB010000000
