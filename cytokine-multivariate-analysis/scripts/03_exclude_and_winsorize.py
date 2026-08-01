# -*- coding: utf-8 -*-
"""
Drop a set of manually-reviewed outlier samples (see 02_find_outliers.py),
then winsorize each analyte at the 5th/95th percentile across the pooled,
batch-normalized cohort. See ../README.md.
"""
import openpyxl
from openpyxl.styles import PatternFill

# ---- EDIT: input/output paths and the samples to exclude ----
SRC_PATH = "./data/combined_normalized.xlsx"
OUT_PATH = "./data/combined_normalized_winsorized.xlsx"

# sample_id -> reason, populated from reviewing 02_find_outliers.py's output
# (e.g. a sample flagged as a modified-Z outlier on a large fraction of the
# panel, or independently flagged by the assay vendor for an interference).
EXCLUDED_SAMPLES = {
    # "SAMPLE_ID": "reason",
}
# ---------------------------------------------------------------

LOWER_PCT = 0.05
UPPER_PCT = 0.95


def percentile_linear(sorted_vals, p):
    """Excel PERCENTILE.INC / numpy default linear-interpolation percentile."""
    n = len(sorted_vals)
    if n == 0:
        return None
    if n == 1:
        return sorted_vals[0]
    idx = p * (n - 1)
    lo = int(idx)
    hi = min(lo + 1, n - 1)
    frac = idx - lo
    return sorted_vals[lo] + (sorted_vals[hi] - sorted_vals[lo]) * frac


def main():
    wb_src = openpyxl.load_workbook(SRC_PATH, data_only=True)
    ws = wb_src["Normalized"]
    header = [c.value for c in ws[1]]
    analyte_names = header[3:]

    all_rows = list(ws.iter_rows(min_row=2, values_only=True))
    kept_rows = [r for r in all_rows if r[0] not in EXCLUDED_SAMPLES]
    excluded_rows = [r for r in all_rows if r[0] in EXCLUDED_SAMPLES]

    n_analytes = len(analyte_names)
    bounds = []  # (analyte, p5, p95, n_valid, n_capped_low, n_capped_high)
    winsorized_rows = [list(r) for r in kept_rows]

    for a_i, analyte in enumerate(analyte_names):
        col_i = 3 + a_i
        vals = sorted(r[col_i] for r in kept_rows if isinstance(r[col_i], (int, float)))
        p5 = percentile_linear(vals, LOWER_PCT)
        p95 = percentile_linear(vals, UPPER_PCT)
        n_low = n_high = 0
        if p5 is not None:
            for row in winsorized_rows:
                v = row[col_i]
                if isinstance(v, (int, float)):
                    if v < p5:
                        row[col_i] = p5
                        n_low += 1
                    elif v > p95:
                        row[col_i] = p95
                        n_high += 1
        bounds.append((analyte, round(p5, 4) if p5 is not None else None,
                        round(p95, 4) if p95 is not None else None,
                        len(vals), n_low, n_high))

    out = openpyxl.Workbook()

    ws_readme = out.active
    ws_readme.title = "README"
    lines = [
        "Winsorized, batch-normalized, cross-run cytokine dataset.",
        "",
        f"Source: {SRC_PATH.split('/')[-1]} (sheet 'Normalized')",
        "",
        "Step 1 - Exclusion:",
        "The following samples were removed before winsorizing (broad, likely technical outliers",
        "identified by a modified-Z outlier screen; see 02_find_outliers.py):",
    ]
    for sid, reason in EXCLUDED_SAMPLES.items():
        lines.append(f"  - {sid}: {reason}")
    lines += [
        "",
        f"Step 2 - Winsorization ({int(LOWER_PCT*100)}% / {int(UPPER_PCT*100)}%):",
        f"For each analyte, values below the {int(LOWER_PCT*100)}th percentile (across the remaining",
        f"{len(kept_rows)} samples, pooled across both batches) were capped up to that percentile value;",
        f"values above the {int(UPPER_PCT*100)}th percentile were capped down to that percentile value.",
        "Percentiles use linear interpolation (Excel PERCENTILE.INC / numpy default).",
        "",
        "Sheets:",
        "  - Winsorized: final analysis-ready values",
        "  - Excluded_Samples: samples removed and why",
        "  - Percentile_Bounds: per-analyte 5th/95th percentile cutoffs and how many values were capped",
        "",
        "This is a NEW file; none of the source files were modified.",
    ]
    for i, line in enumerate(lines, start=1):
        ws_readme.cell(row=i, column=1, value=line)
    ws_readme.column_dimensions["A"].width = 110

    ws_w = out.create_sheet("Winsorized")
    ws_w.append(["Sample_ID", "Batch", "Dilution_Factor"] + analyte_names)
    for row in winsorized_rows:
        ws_w.append(list(row))

    ws_ex = out.create_sheet("Excluded_Samples")
    ws_ex.append(["Sample_ID", "Batch", "Reason"])
    for row in excluded_rows:
        ws_ex.append([row[0], row[1], EXCLUDED_SAMPLES.get(row[0], "")])
    ws_ex.column_dimensions["A"].width = 12
    ws_ex.column_dimensions["B"].width = 26
    ws_ex.column_dimensions["C"].width = 100

    ws_b = out.create_sheet("Percentile_Bounds")
    ws_b.append(["Analyte", f"P{int(LOWER_PCT*100)}", f"P{int(UPPER_PCT*100)}",
                 "N_valid_samples", "N_capped_low", "N_capped_high"])
    fill = PatternFill(start_color="D9E1F2", end_color="D9E1F2", fill_type="solid")
    for b in bounds:
        ws_b.append(list(b))
        if b[4] > 0 or b[5] > 0:
            r_idx = ws_b.max_row
            for c in range(1, 7):
                ws_b.cell(row=r_idx, column=c).fill = fill

    out.save(OUT_PATH)
    print("Saved:", OUT_PATH)
    print("Kept samples:", len(kept_rows), "| Excluded:", len(excluded_rows))
    total_capped = sum(b[4] + b[5] for b in bounds)
    print("Total values capped:", total_capped, f"out of {len(kept_rows)*n_analytes} cells")
    print()
    print("Analytes with the most values capped:")
    for b in sorted(bounds, key=lambda x: -(x[4] + x[5]))[:10]:
        print(" ", b[0], "capped_low=", b[4], "capped_high=", b[5])


if __name__ == "__main__":
    main()
