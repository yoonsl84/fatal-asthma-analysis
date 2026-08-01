import numpy as np
import pandas as pd
import statsmodels.api as sm
import statsmodels.formula.api as smf
from statsmodels.stats.multitest import multipletests
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages

from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DATA_PATH = ROOT / "20260406_IgG_IgA_IgE_result.xlsx"
OUT_DIR = ROOT / "output"

df = pd.read_excel(DATA_PATH, sheet_name="Sheet1")
df = df[df["group"].isin(["ctr", "hst", "ftl"])].copy()

analytes = ["IgG", "IgA", "IgE"]
for a in analytes:
    df[f"log_{a}"] = np.log(df[a])

all_covariates = ["BMI", "age", "sex", "ethnicity", "smoking", "cod"]
groups = ["ctr", "hst", "ftl"]
pairs = [("IgG", "IgA"), ("IgG", "IgE"), ("IgA", "IgE")]
pair_labels = [f"{a} vs {b}" for a, b in pairs]


def stars(p):
    if p < 0.001:
        return "***"
    if p < 0.01:
        return "**"
    if p < 0.05:
        return "*"
    return ""


def run_analysis(use_covariates):
    beta_mat = pd.DataFrame(index=pair_labels, columns=groups, dtype=float)
    p_mat = pd.DataFrame(index=pair_labels, columns=groups, dtype=float)
    records = []
    omnibus = {}
    dropped_covs = {}

    for g in groups:
        sub = df[df["group"] == g].copy()

        long = sub.melt(
            id_vars=["Donor"] + all_covariates,
            value_vars=[f"log_{a}" for a in analytes],
            var_name="analyte", value_name="log_value",
        )
        long["analyte"] = long["analyte"].str.replace("log_", "", regex=False)
        long["analyte"] = pd.Categorical(long["analyte"], categories=["IgG", "IgA", "IgE"])

        keep_cov, dropped = [], []
        if use_covariates:
            for c in all_covariates:
                if sub[c].nunique() < 2:
                    dropped.append(c)
                else:
                    keep_cov.append(c)
        dropped_covs[g] = dropped

        cov_terms = [c if c in ("BMI", "age") else f"C({c})" for c in keep_cov]
        formula = "log_value ~ C(analyte, Treatment('IgG'))" + (" + " + " + ".join(cov_terms) if cov_terms else "")

        model = smf.gee(
            formula, groups="Donor", data=long,
            cov_struct=sm.cov_struct.Exchangeable(), family=sm.families.Gaussian(),
        )
        result = model.fit()

        t_IgA = "C(analyte, Treatment('IgG'))[T.IgA]"
        t_IgE = "C(analyte, Treatment('IgG'))[T.IgE]"

        b_IgA = result.params[t_IgA]
        b_IgE = result.params[t_IgE]
        cov = result.cov_params()
        var_IgA = cov.loc[t_IgA, t_IgA]
        var_IgE = cov.loc[t_IgE, t_IgE]
        cov_IgA_IgE = cov.loc[t_IgA, t_IgE]

        contrasts = {
            "IgG vs IgA": (b_IgA, np.sqrt(var_IgA)),
            "IgG vs IgE": (b_IgE, np.sqrt(var_IgE)),
            "IgA vs IgE": (b_IgE - b_IgA, np.sqrt(var_IgA + var_IgE - 2 * cov_IgA_IgE)),
        }

        for label, (beta, se) in contrasts.items():
            z = beta / se
            p = 2 * stats.norm.sf(abs(z))
            beta_mat.loc[label, g] = beta
            p_mat.loc[label, g] = p
            records.append({
                "group": g, "comparison": label, "log_beta": beta, "se": se,
                "z": z, "p_value": p, "pct_change": (np.exp(beta) - 1) * 100,
                "n_donors": sub.shape[0], "dropped_covariates": ",".join(dropped) if dropped else "-",
            })

        idx_IgA = list(result.params.index).index(t_IgA)
        idx_IgE = list(result.params.index).index(t_IgE)
        k = len(result.params)
        R = np.zeros((2, k))
        R[0, idx_IgA] = 1
        R[1, idx_IgE] = 1
        wt = result.wald_test(R, use_f=False, scalar=True)
        omnibus[g] = {"chi2": float(wt.statistic), "df": 2, "p": float(wt.pvalue), "n": sub.shape[0]}

    rec_df = pd.DataFrame(records)
    rej, q, _, _ = multipletests(rec_df["p_value"], method="fdr_bh")
    rec_df["q_value"] = q
    rec_df["significant_fdr"] = rej
    q_mat = rec_df.pivot(index="comparison", columns="group", values="q_value").loc[pair_labels, groups]

    return beta_mat, p_mat, q_mat, omnibus, dropped_covs, rec_df


def make_heatmaps(beta_mat, p_mat, q_mat, omnibus, dropped_covs, use_covariates, out_paths):
    vmax = max(np.nanmax(np.abs(beta_mat.values)), 0.05)
    cmap = plt.get_cmap("RdBu_r")
    group_names = {"ctr": "Control (ctr)", "hst": "HST (hst)", "ftl": "FTL (ftl)"}
    cov_line = (
        "Covariates: BMI, sex, age, ethnicity, smoking, cod"
        if use_covariates else
        "No covariates (crude / unadjusted comparison)"
    )
    cbar_label = "Adjusted log mean\ndifference (β)" if use_covariates else "Crude log mean\ndifference (β)"

    for g in groups:
        fig, ax = plt.subplots(figsize=(5.4, 6.6))
        col = beta_mat[[g]].values.astype(float)
        im = ax.imshow(col, cmap=cmap, vmin=-vmax, vmax=vmax, aspect="auto")

        ax.set_xticks([0])
        ax.set_xticklabels([g], fontsize=13, fontweight="bold")
        ax.set_yticks(range(len(pair_labels)))
        ax.set_yticklabels(pair_labels, fontsize=11)

        ax.set_xticks(np.arange(-0.5, 1, 1), minor=True)
        ax.set_yticks(np.arange(-0.5, len(pair_labels), 1), minor=True)
        ax.grid(which="minor", color="white", linewidth=3)
        ax.tick_params(which="minor", bottom=False, left=False)
        for spine in ax.spines.values():
            spine.set_visible(False)

        for i, label in enumerate(pair_labels):
            beta = beta_mat.loc[label, g]
            p = p_mat.loc[label, g]
            qv = q_mat.loc[label, g]
            pct = (np.exp(beta) - 1) * 100
            txt_color = "white" if abs(beta) > 0.6 * vmax else "black"
            cell_text = f"{pct:+.0f}%\np={p:.3g}{stars(p)}\nq={qv:.3g}"
            ax.text(0, i, cell_text, ha="center", va="center", fontsize=10, color=txt_color)

        cbar = fig.colorbar(im, ax=ax, shrink=0.85, pad=0.08)
        cbar.set_label(cbar_label, fontsize=9)

        o = omnibus[g]
        ax.set_title(
            f"Ig class differences within {group_names[g]}\n"
            "GEE (repeated measures/donor, exchangeable corr., robust SE)\n"
            f"{cov_line}",
            fontsize=10.5, pad=14,
        )

        footnote_lines = [
            f"Omnibus test (Ig class effect, 2 df Wald χ²): χ²={o['chi2']:.2f}, p={o['p']:.3g} (n donors={o['n']})"
        ]
        if dropped_covs[g]:
            footnote_lines.append(f"Dropped invariant covariate(s): {', '.join(dropped_covs[g])}")
        footnote_lines.append(
            "Labels: % difference (second Ig vs first Ig), p-value\n"
            "(*p<.05 **p<.01 ***p<.001), q = FDR-adjusted p (BH, across all 9 tests\n"
            "in ctr+hst+ftl)"
        )
        footnote = "\n".join(footnote_lines)
        fig.text(0.05, 0.01, footnote, ha="left", va="bottom", fontsize=7.3, color="dimgray")

        plt.tight_layout(rect=[0, 0.18, 1, 0.97])

        with PdfPages(out_paths[g]) as pdf:
            pdf.savefig(fig)
        plt.close(fig)
        print("Saved:", out_paths[g])


# ---- adjusted (with covariates) ----
beta_adj, p_adj, q_adj, omni_adj, dropped_adj, rec_adj = run_analysis(use_covariates=True)
rec_adj.to_csv(f"{OUT_DIR}/IgG_IgA_IgE_within_group_stats_adjusted.csv", index=False)
make_heatmaps(beta_adj, p_adj, q_adj, omni_adj, dropped_adj, True, {
    g: f"{OUT_DIR}/IgG_IgA_IgE_{g}_heatmap_adjusted.pdf" for g in groups
})

# ---- unadjusted (no covariates) ----
beta_raw, p_raw, q_raw, omni_raw, dropped_raw, rec_raw = run_analysis(use_covariates=False)
rec_raw.to_csv(f"{OUT_DIR}/IgG_IgA_IgE_within_group_stats_unadjusted.csv", index=False)
make_heatmaps(beta_raw, p_raw, q_raw, omni_raw, dropped_raw, False, {
    g: f"{OUT_DIR}/IgG_IgA_IgE_{g}_heatmap_unadjusted.pdf" for g in groups
})

print()
print("=== ADJUSTED beta (log scale) ===")
print(beta_adj)
print()
print("=== UNADJUSTED beta (log scale) ===")
print(beta_raw)
print()
print("=== Difference (unadjusted - adjusted) ===")
print(beta_raw - beta_adj)
print()
print("=== ADJUSTED p-values ===")
print(p_adj)
print()
print("=== UNADJUSTED p-values ===")
print(p_raw)
print()
print("Omnibus adjusted:", omni_adj)
print("Omnibus unadjusted:", omni_raw)
