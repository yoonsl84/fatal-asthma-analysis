# Fatal Asthma Analysis

Analysis code for the fatal asthma donor cohort study. This repository
combines the following sub-projects:

- **[`igg-iga-ige-multivariate-analysis/`](igg-iga-ige-multivariate-analysis/)**
  — Serum IgG/IgA/IgE ANCOVA/MANCOVA analysis across donor groups (ctr/hst/ftl),
  adjusting for BMI, sex, age, ethnicity, smoking, and cause of death.
- **[`cytokine-multivariate-analysis/`](cytokine-multivariate-analysis/)**
  — Multi-batch cytokine panel normalization, outlier screening, and
  covariate-adjusted multivariate group comparison pipeline.

Each sub-project keeps its own `README.md` with setup and usage instructions.
Neither sub-project includes raw donor-level data (privacy-restricted); each
contains only analysis code and, where applicable, aggregate outputs.
