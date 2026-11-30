# Sample Clustering

This step explores global transcriptional variation across samples using principal component analysis (PCA).

Gene-level counts are filtered and variance-stabilized (DESeq2 VST) before PCA. Principal components are then related to temperature, origin and morphometric variables (body length, weight and Fulton's condition factor, K = 100 × weight / length³, an index of body condition relative to size), using Spearman correlations and linear models adjusted for temperature and origin. A sensitivity analysis tests the influence of one Southern individual reared at 18°C (L1158) on the association between PC1 and body length.

---

## Inputs

- Gene-level abundance matrix
- Sample metadata

---

## Outputs

- PCA plots and variance explained
- PCA score tables
- Correlations and partial residual plots of principal components against morphometric variables
- Sensitivity analysis excluding L1158

---

## Results

Full analysis report (code, plots, and summary tables): [Sample Clustering (PCA) and Morphometric Associations](https://carlotamg.github.io/corkwing_wrasse/chapter1_rnaseq/DE_reports/PCA.html)

---

## Environment

Required libraries and package versions are documented in the analysis report.
