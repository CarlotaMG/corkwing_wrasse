# Differential Expression

This step identifies gene expression patterns associated with temperature, population origin and hybrid inheritance in *Symphodus melops*.

The workflow consists of four analyses, run in this order because each uses gene sets produced by the previous ones:

1. [Model selection, sample structure and family effects](#1-model-selection-sample-structure-and-family-effects)
2. [Gene set definition (Tiers 1, 2 and 2b)](#2-gene-set-definition-tiers-1-2-and-2b)
3. [Hybrid inheritance (Tier 3)](#3-hybrid-inheritance-tier-3)
4. [Pairwise differential expression](#4-pairwise-differential-expression)

All analyses use DESeq2. All gene-level analyses keep genes with at least 10 reads in at least 2 samples (the size of the smallest group, Southern fish at 15°C and 18°C); in pairwise comparisons between groups, calls driven by one or two individuals when the other group has zero reads are removed (see section 4). Both rules are defined once in [`DE_filters.R`](DE_filters.R). Hybrid inheritance (Tier 3) is classified at gene level ([`Tier3_gene_DE.Rmd`](Tier3_gene_DE.Rmd)); the gene sets it writes are used by the downstream reports, while the isoform-level analysis ([`Tier3_DE.Rmd`](Tier3_DE.Rmd)) writes its gene sets to separate `*_isoform` folders.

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
  Trinity genes classified at each temperature by how hybrid expression relates to the parental populations (Coolon et al., 2014): conserved (hybrids differ from neither parent), South- or West-dominant (hybrids differ from one parent only), additive (hybrids differ from both parents and lie between them) or misexpressed (hybrids differ from both parents and lie outside the parental range). The classification was also run for isoforms, for comparison.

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

### Gene-level classification

[Tier3_gene_DE.Rmd](Tier3_gene_DE.Rmd) repeats the inheritance classification for Trinity genes instead of isoforms, with the same model (`~ length + condition`) and classification rules. At isoform level, most South-dominant, West-dominant and misexpressed isoforms had zero reads in every individual of one group while their gene was expressed in all of these individuals, consistent with allelic variants assembled as separate isoforms; summing the isoforms of each gene removes this effect. Expression filters are in [`DE_filters.R`](DE_filters.R). The report includes a sensitivity analysis at 18°C without the Southern individual L1158 and a comparison with the isoform-level classification. Render with `knit_Tier3_gene.R`.

#### Inputs
- Gene-level abundance matrix
- Sample metadata
- Tier 1 and Tier 2b gene sets (Step 2)
- Isoform-level misexpressed, South-dominant and West-dominant isoforms (above), for comparison
#### Outputs
- Gene-level inheritance classification per temperature (all individuals, and 18°C without L1158)
- Summary of inheritance categories per temperature
- Misexpressed, South-dominant and West-dominant gene lists per temperature

---

## 4. Pairwise Differential Expression

Gene-level differential expression with the interaction model. Temperature contrasts within each origin and origin contrasts within each temperature characterize origin-specific temperature responses, their overlap and persistence across temperatures, and the distribution of the Tier gene sets across contrasts. Sensitivity analyses test the influence of one Southern individual reared at 18°C (L1158). A robustness analysis repeats the 15°C vs 12°C contrasts with the Western 15°C group reduced to two individuals (all ten possible pairs), matching the Southern design; it is run separately with [`downsample_W15_overlap.R`](downsample_W15_overlap.R), and its results are summarised in the report. A second robustness analysis repeats the 18°C vs 15°C contrasts with both Western groups reduced to two individuals (see below). Gene sets from selected contrasts are exported for functional enrichment.

Genes are retained if they have at least 10 reads in at least 2 samples (the size of the smallest group, Southern fish at 15°C and 18°C). In each contrast, a gene with zero reads in every individual of one group is not counted as differentially expressed unless the other group has reads in at least 3 of its individuals (both, for groups of two), which removes calls driven by one or two individuals. The thresholds are report parameters (`min_count`, `min_samples`, `min_detect`), and the same filters are used by the downsampling scripts through [`DE_filters.R`](DE_filters.R).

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

### Robustness analysis: Western sample size between 15°C and 18°C

Repeats the temperature contrasts with both the Western 15°C and 18°C groups reduced to two individuals, matching the Southern design (n = 5 at 12°C, n = 2 at 15°C and 18°C), for all 100 combinations of Western pairs, plus a reference run with all individuals. Model, filtering and significance criteria are identical to the pairwise report. Because each run refits the full DESeq2 model, the runs are designed to be executed in parallel on an HPC cluster (for example as a SLURM array job); their results are summarised in the report.

[downsample_W1518_array.R](https://github.com/CarlotaMG/corkwing_wrasse/blob/main/chapter1_rnaseq/scripts/DE/downsample_W1518_array.R)

Runs one task and writes one table per task (task 0 = reference run with all individuals; tasks 1–100 = combinations of Western 15°C and 18°C pairs, in a fixed random order). The task number is given as the optional fourth argument or, if omitted, read from `SLURM_ARRAY_TASK_ID`. The filter thresholds can be changed with the optional `--min-count`, `--min-samples` and `--min-detect` arguments (defaults 10, 2 and 3, as in the pairwise report); the script sources [`DE_filters.R`](DE_filters.R), so it must be run from the `chapter1_rnaseq` folder.

#### Inputs
- Gene-level abundance matrix
- Sample metadata (.xlsx)
#### Outputs
- One CSV per task with the number of differentially expressed genes per contrast and origin, and their overlaps
#### Usage
```bash
Rscript scripts/DE/downsample_W1518_array.R <abundance_matrix> <sample_metadata.xlsx> <output_dir> [task_id] [--min-count=10] [--min-samples=2] [--min-detect=3]
```
#### Example
```bash
Rscript scripts/DE/downsample_W1518_array.R \
data/DE/abundance_matrix.txt \
data/sample_conditions_rnaseq.xlsx \
results/DE/temperature_contrast_interaction_model/robustness/downsample_W1518 \
0
```

[combine_downsample_W1518.R](https://github.com/CarlotaMG/corkwing_wrasse/blob/main/chapter1_rnaseq/scripts/DE/combine_downsample_W1518.R)

Combines the per-task tables into one summary table and reports whether the reference run reproduces the main analysis.

#### Inputs
- Directory of per-task CSVs
#### Outputs
- Summary table of all runs (read by the pairwise report)
#### Usage
```bash
Rscript scripts/DE/combine_downsample_W1518.R <task_csv_dir> <summary_csv>
```
#### Example
```bash
Rscript scripts/DE/combine_downsample_W1518.R \
results/DE/temperature_contrast_interaction_model/robustness/downsample_W1518 \
results/DE/temperature_contrast_interaction_model/robustness/downsample_W1518_overlap_summary.csv
```

### Size of the hybrid temperature response

The report compares the size of the temperature response of hybrids and Western fish gene by gene (unshrunken log2 fold changes from the interaction model, noise-corrected root mean square ratio hybrid / Western, for 15 vs 12°C, 18 vs 15°C and 18 vs 12°C), lists genes whose response differs between hybrids and Western fish (interaction contrast), and gives an exploratory comparison with Southern fish for 15 vs 12°C. The calculations are in [`hybrid_magnitude_functions.R`](hybrid_magnitude_functions.R), which is sourced by the report and by the leave-one-out script below. Outputs: `results/DE/hybrid_response_magnitude/` and `results/figures/manuscript/fig_hybrid_response_magnitude.png`.

[hybrid_magnitude_leave_one_out.R](https://github.com/CarlotaMG/corkwing_wrasse/blob/main/chapter1_rnaseq/scripts/DE/hybrid_magnitude_leave_one_out.R)

Refits the interaction model 31 times (run 0 = all fish; runs 1–30 = one Western or hybrid fish left out) and recomputes the response-size ratio, giving its range across runs and an approximate stratified jackknife standard error. Each run writes one table; the run number is the optional fourth argument or, if omitted, read from `SLURM_ARRAY_TASK_ID`. Running the script without a run number does all missing runs and writes the combined summary. It sources [`DE_filters.R`](DE_filters.R) and [`hybrid_magnitude_functions.R`](hybrid_magnitude_functions.R), so it must be run from the `chapter1_rnaseq` folder.

#### Usage

```bash
Rscript scripts/DE/hybrid_magnitude_leave_one_out.R <abundance_matrix> <sample_metadata.xlsx> <output_dir> [run_id]
```

#### Outputs
- `<output_dir>/leave_one_out/run_XX.csv` (one per run)
- `<output_dir>/leave_one_out_all_runs.csv` and `<output_dir>/leave_one_out_summary.csv`

### Results
Full analysis report (code, plots, and summary tables): [Pairwise Differential Expression (Interaction Model)](https://carlotamg.github.io/corkwing_wrasse/chapter1_rnaseq/DE_reports/pairwise_contrast.html)

---

## Environment

Required libraries and package versions are documented in each analysis report.
