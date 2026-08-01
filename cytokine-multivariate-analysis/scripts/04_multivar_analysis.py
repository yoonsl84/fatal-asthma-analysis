# -*- coding: utf-8 -*-
"""
Covariate-adjusted pairwise group comparisons for a multiplex cytokine panel.

For each analyte and each pairwise group comparison, fits:
    log10(concentration) ~ group + sex + obesity + smoker + age_range
and reports every term's coefficient (log10 fold-change), SE, t, p, plus a
Benjamini-Hochberg FDR q-value computed separately per term/contrast across
all analytes. See ../README.md for the full write-up.
"""
import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from statsmodels.stats.multitest import multipletests
import openpyxl
from openpyxl.styles import PatternFill, Font

# ---- EDIT: paths and the donor-metadata columns feeding the two source sheets ----
DONOR_PATH = "./data/donor_info_summary.xlsx"
CYTO_PATH = "./data/combined_normalized_winsorized.xlsx"
OUT_PATH = "./data/multivariate_analysis.xlsx"

COMPARISONS = [
    ("control", "history", "control_vs_history"),
    ("history", "fatal", "history_vs_fatal"),
    ("control", "fatal", "control_vs_fatal"),
]
# -----------------------------------------------------------------------------


def load_data():
    donor = pd.read_excel(DONOR_PATH, sheet_name="Sheet1")
    donor = donor[donor["sample_ID"].notna()].copy()

    cyto = pd.read_excel(CYTO_PATH, sheet_name="Winsorized")
    cyto = cyto.rename(columns={"Sample_ID": "sample_ID"})
    analyte_cols = list(cyto.columns[3:])

    df = donor.merge(cyto, on="sample_ID", how="inner")

    df["sex"] = df["sex"].astype(str).str.upper()
    df["obesity"] = df["obesity"].astype(str).str.lower()
    df["smoker"] = df["Smoker"].astype(str).str.upper()
    df["age_range"] = df["age_range"].astype(str).str.lower()
    df["group"] = df["group"].astype(str).str.lower()

    # listwise-delete rows with an unusable covariate value (e.g. an
    # "unknown" smoking status) rather than let the model silently drop them
    n_before = len(df)
    df = df[df["smoker"].isin(["YES", "NO"])].copy()
    n_dropped = n_before - len(df)

    return df, analyte_cols, n_dropped


def term_label(term_str, ref, other):
    """Map a patsy term name to a short (Term, Contrast) pair for reporting."""
    if term_str.startswith("C(group"):
        return ("Group", f"{other} vs {ref}")
    if term_str.startswith("C(sex)"):
        return ("Sex", "MALE vs FEMALE")
    if term_str.startswith("C(obesity)"):
        return ("Obesity", "obese vs normal")
    if term_str.startswith("C(smoker)"):
        return ("Smoker", "YES vs NO")
    if term_str.startswith("C(age_range)[T.old]"):
        return ("Age", "old vs med")
    if term_str.startswith("C(age_range)[T.yng]"):
        return ("Age", "yng vs med")
    return (term_str, term_str)


def run_comparison(df, analyte_cols, ref, other, sheet_key):
    sub = df[df["group"].isin([ref, other])].copy()
    sub["group"] = pd.Categorical(sub["group"], categories=[ref, other])

    n_ref = (sub["group"] == ref).sum()
    n_other = (sub["group"] == other).sum()

    formula_rhs = (f"C(group, Treatment(reference='{ref}')) + C(sex) + "
                   f"C(obesity) + C(smoker) + C(age_range)")

    # long-format: one row per (analyte, term) covering the group effect AND
    # every covariate (sex, obesity, smoker, age_range) from the same model
    long_records = []
    for analyte in analyte_cols:
        vals = sub[analyte]
        model_df = sub[["group", "sex", "obesity", "smoker", "age_range"]].copy()
        model_df["y"] = np.log10(vals.astype(float))
        model_df = model_df.replace([np.inf, -np.inf], np.nan).dropna()

        try:
            res = smf.ols(f"y ~ {formula_rhs}", data=model_df).fit()
            terms = [c for c in res.params.index if c != "Intercept"]
            for term_str in terms:
                term, contrast = term_label(term_str, ref, other)
                coef = res.params[term_str]
                long_records.append({
                    "Analyte": analyte, "Term": term, "Contrast": contrast,
                    "log10_FoldChange": coef,
                    "FoldChange": (10 ** coef) if pd.notna(coef) else np.nan,
                    "SE": res.bse[term_str], "t": res.tvalues[term_str],
                    "p_value": res.pvalues[term_str], "Note": "",
                })
        except Exception as e:
            for term, contrast in [("Group", f"{other} vs {ref}"), ("Sex", "MALE vs FEMALE"),
                                    ("Obesity", "obese vs normal"), ("Smoker", "YES vs NO"),
                                    ("Age", "old vs med"), ("Age", "yng vs med")]:
                long_records.append({
                    "Analyte": analyte, "Term": term, "Contrast": contrast,
                    "log10_FoldChange": np.nan, "FoldChange": np.nan,
                    "SE": np.nan, "t": np.nan, "p_value": np.nan, "Note": str(e)[:200],
                })

    long_df = pd.DataFrame(long_records)
    long_df["q_value"] = np.nan
    # FDR correction is done separately per term/contrast (its own analyte-wide family)
    for (term, contrast), grp in long_df.groupby(["Term", "Contrast"]):
        valid = grp["p_value"].notna()
        if valid.sum() > 0:
            _, qvals, _, _ = multipletests(grp.loc[valid, "p_value"], method="fdr_bh")
            long_df.loc[grp.loc[valid].index, "q_value"] = qvals
    long_df["significant_q<0.05"] = long_df["q_value"] < 0.05

    # a group-only wide sheet, for a quick look at just the primary comparison
    group_only = long_df[long_df["Term"] == "Group"].copy()
    group_only[f"N_{ref}"] = n_ref
    group_only[f"N_{other}"] = n_other
    group_only = group_only.sort_values("p_value", na_position="last").reset_index(drop=True)
    group_cols = ["Analyte", f"N_{ref}", f"N_{other}", "log10_FoldChange", "FoldChange",
                  "SE", "t", "p_value", "Note", "q_value", "significant_q<0.05"]
    group_only = group_only[group_cols]

    long_df["N_ref"] = n_ref
    long_df["N_other"] = n_other
    long_df["Comparison"] = sheet_key
    long_df = long_df.sort_values(["Term", "Contrast", "p_value"], na_position="last").reset_index(drop=True)

    return group_only, long_df, sub


def main():
    df, analyte_cols, n_dropped = load_data()
    print(f"Merged dataset: {len(df)} samples (dropped {n_dropped} with an unusable smoking-status value)")

    out_wb = openpyxl.Workbook()
    out_wb.remove(out_wb.active)

    hdr_fill = PatternFill(start_color="D9E1F2", end_color="D9E1F2", fill_type="solid")
    sig_fill = PatternFill(start_color="C6EFCE", end_color="C6EFCE", fill_type="solid")

    summary_lines = []
    all_long = []
    for ref, other, key in COMPARISONS:
        result_df, long_df, sub = run_comparison(df, analyte_cols, ref, other, key)
        all_long.append(long_df)
        n_sig = int(result_df["significant_q<0.05"].sum())
        n_sig_cov = int(long_df[long_df["Term"] != "Group"]["significant_q<0.05"].sum())
        summary_lines.append((key, ref, other, len(sub), n_sig, n_sig_cov))
        print(f"{key}: n={len(sub)} ({ref} vs {other}), significant group (q<0.05) = {n_sig}, "
              f"significant covariate terms (q<0.05) = {n_sig_cov}")

        ws = out_wb.create_sheet(key[:31])
        cols = list(result_df.columns)
        ws.append(cols)
        for c in range(1, len(cols) + 1):
            ws.cell(row=1, column=c).fill = hdr_fill
            ws.cell(row=1, column=c).font = Font(bold=True)
        for _, row in result_df.iterrows():
            vals = [row[c] for c in cols]
            vals = [None if isinstance(v, float) and np.isnan(v) else v for v in vals]
            ws.append(vals)
            if row["significant_q<0.05"] is True:
                for c in range(1, len(cols) + 1):
                    ws.cell(row=ws.max_row, column=c).fill = sig_fill
        widths = [22, 10, 10, 16, 12, 10, 8, 12, 12, 16, 40]
        for i, w in enumerate(widths[:len(cols)], start=1):
            ws.column_dimensions[ws.cell(row=1, column=i).column_letter].width = w

    # long-format sheet with EVERY term (group + sex + obesity + smoker + age_range)
    # from all three models
    all_long_df = pd.concat(all_long, ignore_index=True)
    all_long_cols = ["Comparison", "Term", "Contrast", "Analyte", "N_ref", "N_other",
                      "log10_FoldChange", "FoldChange", "SE", "t", "p_value", "q_value",
                      "significant_q<0.05", "Note"]
    ws_all = out_wb.create_sheet("All_Terms")
    ws_all.append(all_long_cols)
    for c in range(1, len(all_long_cols) + 1):
        ws_all.cell(row=1, column=c).fill = hdr_fill
        ws_all.cell(row=1, column=c).font = Font(bold=True)
    for _, row in all_long_df[all_long_cols].iterrows():
        vals = [row[c] for c in all_long_cols]
        vals = [None if isinstance(v, float) and np.isnan(v) else v for v in vals]
        ws_all.append(vals)
        if row["significant_q<0.05"] is True:
            for c in range(1, len(all_long_cols) + 1):
                ws_all.cell(row=ws_all.max_row, column=c).fill = sig_fill
    for i, w in enumerate([20, 10, 18, 22, 8, 8, 16, 12, 10, 8, 12, 12, 16, 40], start=1):
        ws_all.column_dimensions[ws_all.cell(row=1, column=i).column_letter].width = w

    # merged input data sheet, for reproducibility
    ws_in = out_wb.create_sheet("Input_data")
    keep_cols = ["sample_ID", "group", "sex", "obesity", "smoker", "age_range"] + analyte_cols
    ws_in.append(keep_cols)
    for _, row in df[keep_cols].iterrows():
        ws_in.append(list(row))

    ws_r = out_wb.create_sheet("README", 0)
    lines = [
        "Multivariate cytokine comparison across pairwise group contrasts.",
        "",
        f"Sources: {DONOR_PATH.split('/')[-1]} (Sheet1) + {CYTO_PATH.split('/')[-1]} (Winsorized), merged on sample_ID.",
        "",
        f"{n_dropped} sample(s) with an unusable covariate value were dropped (listwise deletion).",
        "",
        "Method:",
        "For each analyte and each pairwise group comparison, fit an OLS regression:",
        "   log10(concentration) ~ group + sex + obesity + smoker + age_range",
        "The reported effect for the 'Group' term is the group coefficient (log10 fold-change of the",
        "non-reference group vs the reference group, adjusted for the four covariates), FoldChange = 10^coef.",
        "P-values are from the OLS t-test on each coefficient; q-values are Benjamini-Hochberg FDR-corrected",
        "across all analytes, done SEPARATELY per term/contrast (Group, Sex, Obesity, Smoker, Age old-vs-med,",
        "Age yng-vs-med each get their own correction family). Rows with q < 0.05 are highlighted green.",
        "",
        "Sheets named '<a>_vs_<b>' report only the Group term. 'All_Terms' reports every term from the same",
        "three models in long format, including the sex/obesity/smoker/age_range covariate effects.",
        "",
        "Comparison group sizes:",
    ]
    for key, ref, other, n, n_sig, n_sig_cov in summary_lines:
        lines.append(f"  - {key}: n={n} ({ref} vs {other}), {n_sig} analytes significant (group, q<0.05), "
                      f"{n_sig_cov} covariate-term tests significant (q<0.05)")
    lines += [
        "",
        "Caveats:",
        "- Small covariate strata (e.g. very few 'old' samples in a given comparison) will have noisy",
        "  coefficient estimates for that term; check N per stratum before trusting a covariate effect.",
        "- This is a new output file; source files are not modified.",
    ]
    for i, line in enumerate(lines, start=1):
        ws_r.cell(row=i, column=1, value=line)
    ws_r.column_dimensions["A"].width = 110

    out_wb.save(OUT_PATH)
    print("Saved:", OUT_PATH)


if __name__ == "__main__":
    main()
