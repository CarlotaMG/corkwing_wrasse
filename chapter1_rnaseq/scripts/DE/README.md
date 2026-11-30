# Differential Expression

This step identifies gene expression patterns associated with temperature, population origin and hybrid inheritance in *Symphodus melops*.

The workflow consists of four analyses, run in this order because each uses gene sets produced by the previous ones:

1. [Model selection, sample structure and family effects](#1-model-selection-sample-structure-and-family-effects)
2. [Gene set definition (Tiers 1, 2 and 2b)](#2-gene-set-definition-tiers-1-2-and-2b)
3. [Hybrid inheritance (Tier 3)](#3-hybrid-inheritance-tier-3)
4. [Pairwise differential expression](#4-pairwise-differential-expression)

All analyses use DESeq2.

---

## Gene Set Framework

Differential expression results are interpreted using gene sets defined by their expression patterns across temperatures and origins:

- **Tier 1: Conserved temperature-responsive genes**  
  Genes differentially expressed in all temperature contrasts of the additive model, excluding genes with significant origin × temperature interactions. They represent a temperature response shared by all origins.

- **Tier 2: Constitutive population divergence**  
  Genes differentially expressed between Southern and Western fish in the additive model, excluding interaction genes.

- **Tier 2b: Thermal local adaptation candidates**  
  Genes differentially expressed between Southern and Western fish that also show significant origin × temperature interactions, i.e. population divergence that depends on temperature.

- **Tier 3: Hybrid expression inheritance**  
  Isoforms classified at each temperature by how hybrid expression relates to the parental populations: conserved, additive, parent-like (South-like or West-like) or misexpressed (differentially expressed from both parents, either between the parental values or outside the parental range). Classified isoforms are collapsed to Trinity genes to obtain gene-level Tier 3 sets.

---

## 1. Model Selection, Sample Structure and Family Effects

Compares condition, additive (`~ temperature + origin + length`) and interaction (`~ length + origin * temperature`) models using likelihood ratio tests. Body length, used as a proxy for developmental stage, is tested as a covariate, and its association with origin and temperature is assessed. The analysis also quantifies the variance explained by each factor (variance partitioning), and examines sample structure (MDS, sample distance heatmap, individuals clustering outside their temperature treatment) and the influence of family structure (male and female breeders). Genes with significant interaction effects are exported for downstream analyses.

### Inputs
- Gene-level abundance matrix
- Sample metadata (including parental identities)

### Outputs
- Likelihood ratio test results and overlaps between model comparisons
- Variance partitioning summaries, with and without breeders
- Sample clustering plots
- Genes with significant interaction effects

### Results
Full analysis report (code, plots, and summary tables): [Model Selection, Sample Structure and Family Effects](https://carlotamg.github.io/corkwing_wrasse/chapter1_rnaseq/DE_reports/DE_model_comparison.html)

---

## 2. Gene Set Definition (Tiers 1, 2 and 2b)

Gene-level differential expression with the additive model selected in Step 1. Temperature contrasts (across origins) and origin contrasts (across temperatures) are used to define Tier 1, Tier 2 and Tier 2b gene sets.

### Inputs
- Gene-level abundance matrix
- Sample metadata
- Interaction genes (Step 1)

### Outputs
- Differential expression results for all contrasts
- MA plots and Venn diagrams
- Tier 1, Tier 2 and Tier 2b gene sets

### Results
Full analysis report (code, plots, and summary tables): [Differential Expression Analysis and Gene Set Definition (Tiers 1, 2 and 2b)](https://carlotamg.github.io/corkwing_wrasse/chapter1_rnaseq/DE_reports/Tier_1_2_DE.html)

---

## 3. Hybrid Inheritance (Tier 3)

Isoform-level differential expression between hybrids and each parental population at each temperature, followed by classification of hybrid expression into inheritance categories. Overlaps with Tier 1 and Tier 2b are reported.

Because only two Southern individuals were available at 15°C and 18°C, a robustness analysis repeats the 12°C classification after reducing the Southern 12°C group to two individuals (all ten possible pairs). This computationally demanding analysis is run separately with [`downsample_S12_fullmodel.R`](downsample_S12_fullmodel.R), and its results are summarised in the report.

### Inputs
- Isoform-level abundance matrices (counts and TPM)
- Sample metadata
- Tier 1 and Tier 2b gene sets (Step 2)

### Outputs
- Isoform-level differential expression results
- Inheritance classification tables per temperature
- Gene-level Tier 3 gene sets and their overlaps with Tier 1 and Tier 2b
- Robustness analysis of Southern sample size

### Results
Full analysis report (code, plots, and summary tables): [Tier 3 Differential Expression Analysis (Hybrid Inheritance)](https://carlotamg.github.io/corkwing_wrasse/chapter1_rnaseq/DE_reports/Tier3_DE.html)

---

## 4. Pairwise Differential Expression

Gene-level differential expression with the interaction model. Temperature contrasts within each origin and origin contrasts within each temperature characterize origin-specific temperature responses, their overlap and persistence across temperatures, and the distribution of the Tier gene sets across contrasts. Sensitivity analyses test the influence of one Southern individual reared at 18°C (L1158). Gene sets from selected contrasts are exported for functional enrichment.

### Inputs
- Gene-level abundance matrix
- Sample metadata
- Interaction genes (Step 1)
- Tier 1, 2, 2b (Step 2) and Tier 3 (Step 3) gene sets
- Integrated annotation table

### Outputs
- Differential expression results for pairwise contrasts
- MA plots and Venn diagrams
- Distribution of Tier gene sets across contrasts
- Sensitivity analyses excluding L1158
- Gene sets for functional enrichment

### Results
Full analysis report (code, plots, and summary tables): [Pairwise Differential Expression (Interaction Model)](https://carlotamg.github.io/corkwing_wrasse/chapter1_rnaseq/DE_reports/pairwise_contrast.html)

---

## Environment

Required libraries and package versions are documented in each analysis report.
