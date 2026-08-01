# Cytokine multivariate analysis pipeline

Scripts for combining multiple batches of a Luminex-style multiplex cytokine
panel (tested against Eve Technologies' 71-Plex Discovery Assay report
format) into one cross-run comparable dataset, and running covariate-adjusted
group comparisons on it.

**No data is included in this repo** — only the processing/analysis code.
Point each script at your own exported files.

## Pipeline

| Script | Input | Output | What it does |
|---|---|---|---|
| `00_merge_donor_info.py` | a donor-metadata workbook with two sheets (per-sample tracking sheet + per-donor wide sheet, possibly different donor-ID zero-padding) | same workbook, tracking sheet filled in | Matches donor IDs across sheets, copies demographic/clinical fields across, and derives `obesity` (BMI ≥ 35) and `age_range` (`yng` / `med` / `old`) categorical covariates. Preserves any formulas already in the workbook (loads once `data_only=True` to read cached values, once `data_only=False` to write and save — saving a `data_only=True` load discards formulas). |
| `01_normalize_batches.py` | two (or more) raw assay report `.xlsx` files from different run dates | one combined workbook (`Normalized` + `Raw_Obs_Conc` + `Correction_Factors` sheets) | Cross-batch normalization using each run's own standard curve. For every analyte, computes `median(Expected / Observed)` across that batch's standard points as a correction factor, then rescales every sample's value by it. Flags analytes where the correction factor is large or the underlying standard-curve ratios were unstable (high CV) — the method assumes a stable multiplicative shift across the assay's dynamic range, which doesn't hold equally well for every analyte. |
| `02_find_outliers.py` | output of `01_normalize_batches.py` | same workbook + outlier sheets | Per-analyte outlier screen using a robust modified z-score (Iglewicz & Hoaglin) on log10-transformed values, run on both the normalized and raw data so you can tell whether an outlier is a batch-correction artifact or a genuine extreme value. Also reports, per sample, how many analytes it was flagged an outlier on — a sample flagged broadly across the panel is a stronger candidate for exclusion than one flagged on a single analyte. |
| `03_exclude_and_winsorize.py` | output of `01_normalize_batches.py`, plus a manually-curated exclusion list (informed by `02`) | winsorized workbook | Drops the excluded samples, then winsorizes each analyte at the 5th/95th percentile across the pooled cohort (values outside the percentile are capped to it, not deleted — this trims the influence of extreme values while keeping every sample's row intact). |
| `04_multivar_analysis.py` | donor-metadata workbook + winsorized cytokine workbook | one results workbook | Merges on sample ID and fits, per analyte and per pairwise group comparison: `log10(concentration) ~ group + sex + obesity + smoker + age_range` (OLS). Reports every term's coefficient (as a fold-change), SE, t, p-value, and a Benjamini–Hochberg FDR q-value computed separately per term across all analytes. |

## Method notes / caveats

- **No bridging sample.** The batch-normalization method (`01`) assumes no
  sample was run in both batches to compute a direct correction ratio, so it
  falls back to each batch's own standard curve as the calibration anchor.
  That's a weaker assumption than a shared reference sample would give you —
  check the `Correction_Factors` sheet's flags before trusting an analyte's
  cross-batch comparison.
- **Outlier screen, not automatic exclusion.** `02` only flags candidates;
  which ones actually get dropped in `03` is a manual decision informed by
  those flags (and any QC notes from the assay vendor).
- **FDR correction is per-term, not global.** In `04`, the group comparison
  and each covariate (sex, obesity, smoker, two age contrasts) each get their
  own Benjamini–Hochberg correction across all analytes, rather than one
  correction across every test in the model. This keeps the covariate
  columns from diluting the power of the primary group comparison, but means
  the q-values aren't comparable to a single global correction.
- **Small strata are noisy.** Any comparison or covariate level with very
  few samples (e.g. an underrepresented age bracket) will have an unstable
  coefficient estimate for that term — check the N per group/stratum before
  reading much into it.

## Requirements

```
pip install openpyxl pandas numpy statsmodels
```

Tested with Python 3.11+, openpyxl 3.x, pandas 2.x, statsmodels 0.14.
