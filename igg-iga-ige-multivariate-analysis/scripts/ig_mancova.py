import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from statsmodels.multivariate.manova import MANOVA
from statsmodels.stats.multitest import multipletests
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages

from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DATA_PATH = ROOT / "20260406_IgG_IgA_IgE_result.xlsx"
OUT_PDF = ROOT / "output" / "IgG_IgA_IgE_MANCOVA_heatmap.pdf"
OUT_CSV = ROOT / "output" / "IgG_IgA_IgE_MANCOVA_stats.csv"

df = pd.read_excel(DATA_PATH, sheet_name="Sheet1")
df = df[df["group"].isin(["ctr", "hst", "ftl"])].copy()

analytes = ["IgG", "IgA", "IgE"]
for a in analytes:
    df[f"log_{a}"] = np.log(df[a])

covariates = "BMI + age + C(sex) + C(ethnicity) + C(smoking) + C(cod)"

comparisons = [("ctr", "hst"), ("hst", "ftl"), ("ctr", "ftl")]
comp_labels = [f"{a} vs {b}" for a, b in comparisons]

beta_mat = pd.DataFrame(index=analytes, columns=comp_labels, dtype=float)
p_mat = pd.DataFrame(index=analytes, columns=comp_labels, dtype=float)
se_mat = pd.DataFrame(index=analytes, columns=comp_labels, dtype=float)
n_mat = pd.DataFrame(index=analytes, columns=comp_labels, dtype=float)

records = []
manova_results = {}

for ref, tgt in comparisons:
    label = f"{ref} vs {tgt}"
    sub = df[df["group"].isin([ref, tgt])].copy()
    sub["group"] = pd.Categorical(sub["group"], categories=[ref, tgt])

    # Joint multivariate test (MANCOVA) across the three log-transformed analytes
    manova_formula = f"log_IgG + log_IgA + log_IgE ~ C(group, Treatment('{ref}')) + {covariates}"
    mv = MANOVA.from_formula(manova_formula, data=sub)
    mv_res = mv.mv_test()
    group_key = f"C(group, Treatment('{ref}'))"
    wilks_row = mv_res.results[group_key]["stat"].loc["Wilks' lambda"]
    manova_results[label] = {
        "wilks_lambda": wilks_row["Value"],
        "F": wilks_row["F Value"],
        "p": wilks_row["Pr > F"],
        "n": len(sub),
    }

    # Per-analyte ANCOVA for the heatmap
    for a in analytes:
        formula = f"log_{a} ~ C(group, Treatment('{ref}')) + {covariates}"
        model = smf.ols(formula, data=sub).fit()
        term = f"C(group, Treatment('{ref}'))[T.{tgt}]"
        beta = model.params[term]
        se = model.bse[term]
        p = model.pvalues[term]
        beta_mat.loc[a, label] = beta
        se_mat.loc[a, label] = se
        p_mat.loc[a, label] = p
        n_mat.loc[a, label] = len(sub)
        records.append({
            "comparison": label, "analyte": a, "reference": ref, "target": tgt,
            "n": len(sub), "log_beta": beta, "se": se, "p_value": p,
            "pct_change": (np.exp(beta) - 1) * 100,
        })

# FDR correction across all 9 univariate tests
rec_df = pd.DataFrame(records)
rej, q, _, _ = multipletests(rec_df["p_value"], method="fdr_bh")
rec_df["q_value"] = q
rec_df["significant_fdr"] = rej
rec_df.to_csv(OUT_CSV, index=False)

q_mat = rec_df.pivot(index="analyte", columns="comparison", values="q_value").loc[analytes, comp_labels]

def stars(p):
    if p < 0.001:
        return "***"
    if p < 0.01:
        return "**"
    if p < 0.05:
        return "*"
    return ""

# ---- Plot heatmap ----
vmax = np.nanmax(np.abs(beta_mat.values))
vmax = max(vmax, 0.05)

fig, ax = plt.subplots(figsize=(10, 7))
cmap = plt.get_cmap("RdBu_r")
im = ax.imshow(beta_mat.values.astype(float), cmap=cmap, vmin=-vmax, vmax=vmax, aspect="auto")

ax.set_xticks(range(len(comp_labels)))
ax.set_xticklabels(comp_labels, fontsize=11)
ax.set_yticks(range(len(analytes)))
ax.set_yticklabels(analytes, fontsize=12, fontweight="bold")

# gridlines between cells
ax.set_xticks(np.arange(-0.5, len(comp_labels), 1), minor=True)
ax.set_yticks(np.arange(-0.5, len(analytes), 1), minor=True)
ax.grid(which="minor", color="white", linewidth=3)
ax.tick_params(which="minor", bottom=False, left=False)
for spine in ax.spines.values():
    spine.set_visible(False)

for i, a in enumerate(analytes):
    for j, label in enumerate(comp_labels):
        beta = beta_mat.loc[a, label]
        p = p_mat.loc[a, label]
        qv = q_mat.loc[a, label]
        pct = (np.exp(beta) - 1) * 100
        txt_color = "white" if abs(beta) > 0.6 * vmax else "black"
        cell_text = (
            f"{pct:+.0f}%\n"
            f"p={p:.3g}{stars(p)}\n"
            f"q={qv:.3g}"
        )
        ax.text(j, i, cell_text, ha="center", va="center", fontsize=9.5, color=txt_color)

cbar = fig.colorbar(im, ax=ax, shrink=0.85, pad=0.03)
cbar.set_label("Adjusted log mean difference (β, target vs reference)", fontsize=10)

title_lines = ["ANCOVA-adjusted group differences in circulating Ig levels"]
subtitle = "Covariates: BMI, sex, age, ethnicity, smoking, cause of death  |  outcome: ln(concentration)"
ax.set_title(title_lines[0] + "\n" + subtitle, fontsize=12, pad=14)

# Footnote with joint MANCOVA (Wilks' lambda) results per comparison
footnote_parts = []
for label in comp_labels:
    r = manova_results[label]
    footnote_parts.append(f"{label}: Wilks' λ={r['wilks_lambda']:.3f}, F={r['F']:.2f}, p={r['p']:.3g} (n={r['n']})")
footnote_lines = ["Joint MANCOVA (IgG+IgA+IgE) group effect:"] + footnote_parts
sig_note = "Cell labels: adjusted % difference (target vs reference), p-value (*p<.05 **p<.01 ***p<.001), q = FDR-adjusted p (BH, across 9 tests)"
footnote_lines.append(sig_note)
footnote = "\n".join(footnote_lines)
fig.text(0.06, 0.01, footnote, ha="left", va="bottom", fontsize=7.8, color="dimgray")

plt.tight_layout(rect=[0, 0.14, 1, 1])

with PdfPages(OUT_PDF) as pdf:
    pdf.savefig(fig)

plt.close(fig)

print("Saved:", OUT_PDF)
print("Saved:", OUT_CSV)
print()
print("Beta matrix (log scale):")
print(beta_mat)
print()
print("P-value matrix:")
print(p_mat)
print()
print("Q-value (FDR) matrix:")
print(q_mat)
print()
print("MANCOVA (joint) results:")
for k, v in manova_results.items():
    print(k, v)
