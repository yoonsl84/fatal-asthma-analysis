# -*- coding: utf-8 -*-
"""
Per-analyte outlier screen on the normalized cytokine table using a robust
modified z-score (Iglewicz & Hoaglin) on log10-transformed values. Run on
both the normalized and raw sheets so batch-correction artifacts can be told
apart from genuine extreme values. See ../README.md.
"""
import math
import statistics
import openpyxl
from openpyxl.styles import PatternFill

# ---- EDIT: path to the output of 01_normalize_batches.py ----
OUT_PATH = "./data/combined_normalized.xlsx"
# ---------------------------------------------------------------

Z_THRESHOLD = 3.5  # Iglewicz & Hoaglin recommended cutoff for modified z-score


def modified_z_scores(values):
    """values: list of (idx, x) with x already log10-transformed. Returns dict idx->z."""
    xs = [x for _, x in values]
    med = statistics.median(xs)
    mad = statistics.median([abs(x - med) for x in xs])
    if mad == 0:
        # fall back to mean absolute deviation to avoid div-by-zero when many ties
        mad = statistics.mean([abs(x - med) for x in xs]) or 1e-9
        scale = 1.0  # can't use the 0.6745 constant meaningfully here
    else:
        scale = 0.6745
    return {idx: (scale * (x - med) / mad) for idx, x in values}, med, mad


def run_for_sheet(wb, source_sheet_name, out_suffix, value_label):
    ws = wb[source_sheet_name]
    header = [c.value for c in ws[1]]
    analyte_names = header[3:]

    rows = list(ws.iter_rows(min_row=2, values_only=True))
    sample_ids = [r[0] for r in rows]
    batches = [r[1] for r in rows]

    outlier_records = []
    per_sample_flag_count = {sid: 0 for sid in sample_ids}

    for a_i, analyte in enumerate(analyte_names):
        col_i = 3 + a_i
        values = []
        for r_i, row in enumerate(rows):
            v = row[col_i]
            if isinstance(v, (int, float)) and v > 0:
                values.append((r_i, math.log10(v)))
        if len(values) < 5:
            continue
        zscores, med, mad = modified_z_scores(values)
        for r_i, z in zscores.items():
            if abs(z) >= Z_THRESHOLD:
                sid = sample_ids[r_i]
                batch = batches[r_i]
                norm_val = rows[r_i][col_i]
                log_val = [x for idx, x in values if idx == r_i][0]
                outlier_records.append((sid, batch, analyte, norm_val, round(log_val, 4),
                                         round(med, 4), round(mad, 4), round(z, 2)))
                per_sample_flag_count[sid] += 1

    outlier_records.sort(key=lambda r: -abs(r[7]))

    sheet_name = f"Outliers_modifiedZ{out_suffix}"
    if sheet_name in wb.sheetnames:
        del wb[sheet_name]
    ws_out = wb.create_sheet(sheet_name)
    ws_out.append(["Sample_ID", "Batch", "Analyte", f"{value_label}(pg/mL)",
                    "log10(value)", "analyte_median_log10", "analyte_MAD_log10", "Modified_Z"])
    fill_hi = PatternFill(start_color="FFC7CE", end_color="FFC7CE", fill_type="solid")
    fill_lo = PatternFill(start_color="FFEB9C", end_color="FFEB9C", fill_type="solid")
    for rec in outlier_records:
        ws_out.append(list(rec))
        r_idx = ws_out.max_row
        fill = fill_hi if rec[7] > 0 else fill_lo
        for c in range(1, 9):
            ws_out.cell(row=r_idx, column=c).fill = fill
    for i, w in enumerate([12, 26, 16, 20, 14, 18, 16, 10], start=1):
        ws_out.column_dimensions[ws_out.cell(row=1, column=i).column_letter].width = w

    sum_sheet_name = f"Outlier_Sample_Summary{out_suffix}"
    if sum_sheet_name in wb.sheetnames:
        del wb[sum_sheet_name]
    ws_sum = wb.create_sheet(sum_sheet_name)
    ws_sum.append(["Sample_ID", "Batch", "N_analytes_flagged_outlier", "Flagged_analytes"])
    batch_by_id = dict(zip(sample_ids, batches))
    flagged_analytes_by_sample = {}
    for rec in outlier_records:
        flagged_analytes_by_sample.setdefault(rec[0], []).append(f"{rec[2]}(z={rec[7]})")
    summary_rows = [(sid, batch_by_id[sid], cnt, "; ".join(flagged_analytes_by_sample.get(sid, [])))
                     for sid, cnt in per_sample_flag_count.items() if cnt > 0]
    summary_rows.sort(key=lambda r: -r[2])
    for row in summary_rows:
        ws_sum.append(list(row))
    ws_sum.column_dimensions["A"].width = 12
    ws_sum.column_dimensions["B"].width = 26
    ws_sum.column_dimensions["C"].width = 24
    ws_sum.column_dimensions["D"].width = 100

    print(f"=== {source_sheet_name} ===")
    print("Total outlier flags:", len(outlier_records))
    print("Samples with >=1 flag:", len(summary_rows))
    print("Top 15 most extreme (sample, batch, analyte, value, mod_z):")
    for rec in outlier_records[:15]:
        print(" ", rec[0], rec[1], rec[2], rec[3], rec[7])
    print("Samples flagged on the most analytes:")
    for row in summary_rows[:10]:
        print(" ", row[0], row[1], row[2])
    print()

    return outlier_records, summary_rows


def main():
    wb = openpyxl.load_workbook(OUT_PATH, data_only=True)
    run_for_sheet(wb, "Normalized", "", "Normalized_Conc")
    run_for_sheet(wb, "Raw_Obs_Conc", "_Raw", "Raw_Obs_Conc")
    wb.save(OUT_PATH)


if __name__ == "__main__":
    main()
