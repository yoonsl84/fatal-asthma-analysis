# IgG / IgA / IgE Multivariate Analysis

Statistical analysis of serum IgG, IgA, and IgE levels across three donor groups
(`ctr`, `hst`, `ftl`), adjusting for BMI, sex, age, ethnicity, smoking, and cause
of death (`cod`).

**Raw donor-level data is not included in this repository** (individual age,
sex, ethnicity, smoking, and cause-of-death fields are potentially identifying
and are restricted — see the data availability statement in the manuscript).
This repo contains only the analysis code and the aggregate outputs (heatmaps,
summary statistics) it produces.

## Reproducing the analysis

1. Install dependencies: `pip install -r requirements.txt`
2. Place the source file `20260406_IgG_IgA_IgE_result.xlsx` in the repository
   root. It must contain a `Sheet1` with at least these columns:
   `Donor, BMI, sex, age, group, ethnicity, smoking, cod, IgG, IgA, IgE`, where
   `group` is one of `ctr`, `hst`, `ftl`.
3. Run any script in `scripts/` from the repo root, e.g. `python scripts/ig_mancova.py`.
   Each script writes its PDF/CSV outputs into `output/`.

## Scripts

- **`ig_mancova.py`** — Between-group comparison (ctr vs hst, hst vs ftl, ctr vs
  ftl). Per-analyte ANCOVA (`ln(concentration) ~ group + covariates`) plus a
  joint MANCOVA (Wilks' lambda) across all three analytes per comparison.
  Produces `output/IgG_IgA_IgE_MANCOVA_heatmap.pdf` / `_stats.csv`.

- **`ig_cross_analyte.py`** — Within-group comparison of the three Ig classes
  against each other (IgG vs IgA, IgG vs IgE, IgA vs IgE), separately for
  ctr/hst/ftl. Uses GEE (donor as cluster, exchangeable correlation, robust SE)
  since IgG/IgA/IgE are repeated measures on the same donor. Run both with and
  without the covariate set for comparison. Produces per-group heatmaps
  (`output/IgG_IgA_IgE_{group}_heatmap_{adjusted,unadjusted}.pdf`) and stats CSVs.

- **`ig_cross_analyte_unpaired.py`** — Same cross-analyte comparison, but
  ignores the donor pairing and treats each IgG/IgA/IgE reading as an
  independent sample (plain OLS ANCOVA, no clustering). Included to show how
  p-values change when the repeated-measures structure is ignored; point
  estimates (% differences) are identical to the paired version by
  construction. Produces `output/IgG_IgA_IgE_{group}_heatmap_unpaired.pdf`.

## Output files

All files live in `output/`:

| File | Description |
|---|---|
| `IgG_IgA_IgE_MANCOVA_heatmap.pdf` / `_stats.csv` | ctr vs hst vs ftl, adjusted |
| `IgG_IgA_IgE_within_group_heatmap.pdf` | Combined IgG/IgA/IgE cross-comparison, all 3 groups |
| `IgG_IgA_IgE_{ctr,hst,ftl}_heatmap_adjusted.pdf` | Per-group cross-comparison, covariate-adjusted |
| `IgG_IgA_IgE_{ctr,hst,ftl}_heatmap_unadjusted.pdf` | Per-group cross-comparison, no covariates |
| `IgG_IgA_IgE_{ctr,hst,ftl}_heatmap_unpaired.pdf` | Per-group cross-comparison, donor pairing ignored |
| `IgG_IgA_IgE_within_group_stats_{adjusted,unadjusted}.csv` | Underlying statistics |
| `IgG_IgA_IgE_unpaired_stats.csv` | Underlying statistics for the unpaired analysis |
