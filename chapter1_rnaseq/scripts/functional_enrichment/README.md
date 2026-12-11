# Functional Enrichment

This step identifies biological processes and pathways associated with the gene sets defined in the [differential expression analyses](../DE/README.md#gene-set-framework).

Trinity genes are mapped to human orthologs using eggNOG-mapper annotations, and enrichment of GO terms (Biological Process, Molecular Function, Cellular Component) and KEGG pathways is tested with g:Profiler. Custom backgrounds are used: Trinity genes retained after expression filtering in the gene-level DESeq2 models for gene-level sets, and Trinity genes retained in the isoform-level Tier 3 analysis for Tier 3 sets. P-values are corrected for multiple testing (FDR). Gene sets with fewer than 15 orthologs are listed with their annotations instead.

---

## Gene sets

Main gene sets:

- Tier 1, Tier 2 and Tier 2b
- Interaction genes
- Tier 3 inheritance categories (South-dominant, West-dominant, misexpressed; per temperature and combined)
- Intersections between Tier 1 or Tier 2b and Tier 3
- Selected pairwise contrasts (shared and origin-specific temperature responses; South–West divergence at 18°C, including sets robust to the exclusion of L1158)

All 18 pairwise contrasts are additionally analysed as exploratory sets.

---

## Inputs

- Gene sets from the differential expression analyses
- eggNOG-mapper annotation table
- Background gene lists

---

## Outputs

- Ortholog coverage of each gene set
- GO and KEGG enrichment results for all gene sets
- Summary of enrichment across gene sets
- Dotplots of enriched terms

---

## Results

Full analysis report (code, plots, and interpretation): [Functional Enrichment of Differential Expression Gene Sets](https://carlotamg.github.io/corkwing_wrasse/chapter1_rnaseq/functional_enrichment.html)

---

## Environment

Required packages and versions, including the g:Profiler database version, are documented in the analysis report.
