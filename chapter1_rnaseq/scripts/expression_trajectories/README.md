# Expression Trajectories

This step investigates how gene expression changes across temperatures in Southern, Western and hybrid corkwing wrasse, using the gene sets defined in the [differential expression analyses](../DE/README.md#gene-set-framework).

Variance-stabilized counts are corrected for body length before analysis. PCA trajectories describe how each origin moves through expression space across temperatures, for the whole transcriptome and for each gene set, with individual samples shown alongside group centroids. South–West expression divergence is quantified at each temperature with bootstrap confidence intervals. Genes with similar temperature profiles are grouped by hierarchical clustering, with the number of clusters evaluated using silhouette widths.

Sensitivity analyses test the influence of the two Southern individuals reared at 18°C (L1158 and L1126) on the Southern trajectory and on South–West divergence at 18°C. Variability among individuals within groups is compared among origins at 12°C (permutation test), and between hybrids and Western fish at each temperature (exact permutation tests).

## Inputs

- Gene-level abundance matrix
- Sample metadata
- Gene sets from the differential expression analyses
- Integrated annotation table

## Outputs

- PCA trajectory plots and trajectory geometry summaries
- South–West divergence estimates with bootstrap confidence intervals
- Sensitivity analyses for the Southern 18°C individuals
- Gene expression clusters, cluster profiles and annotated cluster membership tables
- Individual gene trajectory plots
- Within-group variability tests (12°C among origins; hybrids vs Western fish at 12, 15 and 18°C)

## Results

Full analysis report (code, plots, and summary tables): [Expression Trajectories](https://carlotamg.github.io/corkwing_wrasse/chapter1_rnaseq/expression_trajectories.html)

## Environment

Required libraries and package versions are documented in the analysis report.
