# -*- coding: utf-8 -*-
"""
Cross-batch normalization for two Eve Technologies 71-Plex Discovery Assay
reports run on different dates, using each batch's own standard-curve
performance (Standard 1-8: Observed vs Expected) as a per-analyte correction
factor. See ../README.md for the full method and its caveats.
"""
import openpyxl
import statistics
from openpyxl.styles import PatternFill

# ---- EDIT THESE: point at your own exported Eve Technologies report files ----
FILE_1 = "./data/batch1_report.xlsx"
FILE_2 = "./data/batch2_report.xlsx"
BATCH_LABELS = {FILE_1: "Batch1", FILE_2: "Batch2"}
OUT_PATH = "./data/combined_normalized.xlsx"
# --------------------------------------------------------------------------


def parse_file(path):
    wb = openpyxl.load_workbook(path, data_only=True)
    ws = wb["Results"]

    # Row 16 (analyte names) uses merged cells spanning FI/Obs/Exp columns;
    # openpyxl's normal mode returns None for non-anchor cells in a merge, so
    # read this row via read_only mode instead, where merges resolve fine.
    wb_ro = openpyxl.load_workbook(path, read_only=True, data_only=True)
    ws_ro = wb_ro["Results"]
    header_vals = list(ws_ro.iter_rows(min_row=16, max_row=16, values_only=True))[0]
    wb_ro.close()

    # Analytes are not evenly spaced every 3 columns (there's a spacer gap
    # between the two sub-panels, e.g. after VEGF-A), so scan for every
    # non-empty header cell rather than assuming a fixed stride.
    analytes = [
        (header_vals[c], c + 1)  # c+1 = 1-indexed FI column; +1/+2 = Obs/Exp
        for c in range(3, len(header_vals))
        if header_vals[c] not in (None, "")
    ]

    # standards: rows 18-25 (Standard 1..8), label in column B
    std_rows = []
    r = 18
    while True:
        label = ws.cell(row=r, column=2).value
        if not label or not str(label).startswith("Standard"):
            break
        std_rows.append(r)
        r += 1

    # find first blank row after standards -> samples start after that
    sample_start = std_rows[-1] + 1
    while True:
        label = ws.cell(row=sample_start, column=2).value
        if label not in (None, ""):
            break
        sample_start += 1

    samples = []
    r = sample_start
    while r <= ws.max_row:
        label = ws.cell(row=r, column=2).value
        if label in (None, ""):
            r += 1
            continue
        dil = ws.cell(row=r, column=3).value
        samples.append((label, dil, r))
        r += 1

    return ws, analytes, std_rows, samples


def correction_factors(ws, analytes, std_rows):
    """Per analyte: median(Exp/Obs) across usable standard points, plus CV of ratios."""
    factors = {}
    for name, col in analytes:
        ratios = []
        for r in std_rows:
            obs = ws.cell(row=r, column=col + 1).value
            exp = ws.cell(row=r, column=col + 2).value
            if isinstance(obs, (int, float)) and isinstance(exp, (int, float)) and obs > 0 and exp > 0:
                ratios.append(exp / obs)
        if len(ratios) >= 2:
            factor = statistics.median(ratios)
            cv = (statistics.stdev(ratios) / statistics.mean(ratios)) * 100
        elif len(ratios) == 1:
            factor = ratios[0]
            cv = None
        else:
            factor = None
            cv = None
        factors[name] = (factor, cv, len(ratios))
    return factors


def main():
    data = {}
    for path in (FILE_1, FILE_2):
        ws, analytes, std_rows, samples = parse_file(path)
        factors = correction_factors(ws, analytes, std_rows)
        data[path] = dict(ws=ws, analytes=analytes, std_rows=std_rows, samples=samples, factors=factors)

    analyte_names = [n for n, c in data[FILE_1]["analytes"]]
    assert analyte_names == [n for n, c in data[FILE_2]["analytes"]], "Analyte panel/order mismatch between files"

    out = openpyxl.Workbook()

    # ---- Sheet: Normalized ----
    ws_norm = out.active
    ws_norm.title = "Normalized"
    ws_norm.append(["Sample_ID", "Batch", "Dilution_Factor"] + analyte_names)

    # ---- Sheet: Raw ----
    ws_raw = out.create_sheet("Raw_Obs_Conc")
    ws_raw.append(["Sample_ID", "Batch", "Dilution_Factor"] + analyte_names)

    for path in (FILE_1, FILE_2):
        d = data[path]
        batch_label = BATCH_LABELS[path]
        for label, dil, r in d["samples"]:
            raw_row = [label, batch_label, dil]
            norm_row = [label, batch_label, dil]
            for name, col in d["analytes"]:
                obs = d["ws"].cell(row=r, column=col + 1).value
                raw_val = obs if isinstance(obs, (int, float)) else None
                raw_row.append(raw_val)
                factor, cv, n = d["factors"][name]
                if raw_val is not None and factor is not None:
                    norm_row.append(round(raw_val * factor, 4))
                else:
                    norm_row.append(None)
            ws_raw.append(raw_row)
            ws_norm.append(norm_row)

    # ---- Sheet: Correction_Factors ----
    ws_cf = out.create_sheet("Correction_Factors")
    ws_cf.append(["Analyte", "Batch", "Correction_Factor(Exp/Obs median)", "CV_of_ratios(%)", "N_standards_used", "Flag"])
    flag_fill = PatternFill(start_color="FFF2CC", end_color="FFF2CC", fill_type="solid")
    for path in (FILE_1, FILE_2):
        d = data[path]
        batch_label = BATCH_LABELS[path]
        for name, col in d["analytes"]:
            factor, cv, n = d["factors"][name]
            flag = ""
            if factor is not None and (factor > 1.3 or factor < 0.77):
                flag = "large shift"
            if cv is not None and cv > 15:
                flag = (flag + "; " if flag else "") + "unstable ratio"
            row_idx = ws_cf.max_row + 1
            ws_cf.append([
                name, batch_label,
                round(factor, 4) if factor is not None else None,
                round(cv, 2) if cv is not None else None,
                n, flag
            ])
            if flag:
                for c in range(1, 7):
                    ws_cf.cell(row=row_idx, column=c).fill = flag_fill

    # ---- Sheet: README ----
    ws_readme = out.create_sheet("README", 0)
    readme_text = [
        "Combined & normalized cytokine data from two separate Eve Technologies 71-Plex runs.",
        "",
        f"Source file 1: {FILE_1.split('/')[-1]}  -> {BATCH_LABELS[FILE_1]}",
        f"Source file 2: {FILE_2.split('/')[-1]}  -> {BATCH_LABELS[FILE_2]}",
        "",
        "Method: standard-curve ratio correction.",
        "For each analyte and each batch, a correction factor = median(Expected/Observed) was computed",
        "across that batch's own Standard 1-8 points (points with missing/'---' values excluded).",
        "Each sample's raw Obs Conc. was then multiplied by its batch+analyte correction factor to produce",
        "the 'Normalized' sheet. 'Raw_Obs_Conc' sheet has the un-corrected values for comparison.",
        "",
        "IMPORTANT CAVEATS:",
        "- No sample was run in both batches (no bridging/overlap control), so this correction relies on the",
        "  assumption that standard-curve deviation is a stable multiplicative shift across the whole assay range.",
        "- See 'Correction_Factors' sheet: rows flagged 'large shift' (factor >1.3x or <0.77x) or 'unstable ratio'",
        "  (CV of the per-standard ratios > 15%) indicate analytes where this assumption is shakier.",
        "- This file is a NEW output; the original source files were not modified.",
    ]
    for i, line in enumerate(readme_text, start=1):
        ws_readme.cell(row=i, column=1, value=line)
    ws_readme.column_dimensions["A"].width = 110

    out.save(OUT_PATH)
    print("Saved:", OUT_PATH)

    # quick summary of flags
    flagged = []
    for path in (FILE_1, FILE_2):
        d = data[path]
        for name, col in d["analytes"]:
            factor, cv, n = d["factors"][name]
            if factor is not None and (factor > 1.3 or factor < 0.77):
                flagged.append((BATCH_LABELS[path], name, round(factor, 3)))
    print("Large-shift flags (n={}):".format(len(flagged)))
    for b, n, f in flagged:
        print(" ", b, n, f)


if __name__ == "__main__":
    main()
