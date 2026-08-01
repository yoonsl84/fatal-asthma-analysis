# -*- coding: utf-8 -*-
"""
Merge a donor-metadata sheet (arbitrary donor-ID format, e.g. "D081") into a
per-sample tracking sheet (donor IDs in a different zero-padding, e.g.
"D0081") by donor number, and derive two categorical covariates:
  - obesity: BMI >= 35 -> "obese", else "normal"
  - age_range: age <= 40 -> "yng", 40 < age <= 65 -> "med", age > 65 -> "old"

Written for openpyxl. If the metadata sheet has any formula cells (as ours
did), load it TWICE: once with data_only=True purely to read cached values,
and once with data_only=False to write into and save -- saving a workbook
that was opened with data_only=True permanently discards its formulas.
"""
import re
import shutil
import datetime
import openpyxl

# ---- EDIT: path to your workbook, and the two sheet names ----
PATH = "./data/donor_info_summary.xlsx"
SAMPLE_SHEET = "Sheet1"    # sample_ID, donor, group, ... covariate columns to fill
DONOR_SHEET = "Sheet2"     # one row per donor, wide format
BACKUP_PATH = PATH.replace(".xlsx", f"_backup_{datetime.datetime.now():%Y%m%d_%H%M%S}.xlsx")
# ---------------------------------------------------------------


def norm_donor(d):
    """Normalize donor IDs like 'D081' / 'D0081' to a plain int for matching."""
    if d is None:
        return None
    m = re.match(r"D0*([0-9]+)", str(d).strip())
    return int(m.group(1)) if m else None


def main():
    shutil.copy2(PATH, BACKUP_PATH)
    print("Backup created:", BACKUP_PATH)

    # Read cached values (safe to use data_only=True here since we never save this instance)
    wb_val = openpyxl.load_workbook(PATH, data_only=True)
    ws2_val = wb_val[DONOR_SHEET]
    header2 = [c.value for c in ws2_val[1]]
    col2 = {name: i for i, name in enumerate(header2) if name is not None}

    donor_rows = {}
    for row in ws2_val.iter_rows(min_row=2, values_only=True):
        did = norm_donor(row[0])
        if did is not None and did not in donor_rows:
            donor_rows[did] = row

    # Load with formulas intact so saving doesn't destroy them
    wb = openpyxl.load_workbook(PATH, data_only=False)
    ws1 = wb[SAMPLE_SHEET]
    header1 = [c.value for c in ws1[1]]
    col1 = {name: i + 1 for i, name in enumerate(header1)}  # 1-indexed column numbers

    def get2(row, name):
        return row[col2[name]] if name in col2 else None

    unmatched = []
    filled = 0
    for r in range(2, ws1.max_row + 1):
        sample_id = ws1.cell(row=r, column=col1["sample_ID"]).value
        donor_raw = ws1.cell(row=r, column=col1["donor"]).value
        if donor_raw is None:
            continue
        did = norm_donor(donor_raw)
        src = donor_rows.get(did)
        if src is None:
            unmatched.append((sample_id, donor_raw))
            continue

        age = get2(src, "Age (yr):")
        bmi = get2(src, "BMI (kg/m^2):")

        ws1.cell(row=r, column=col1["Age (yr)"], value=age)
        ws1.cell(row=r, column=col1["sex"], value=get2(src, "Sex:"))
        ws1.cell(row=r, column=col1["ethnicity"], value=get2(src, "Ethnicity:"))
        ws1.cell(row=r, column=col1["obesity"],
                 value=("obese" if isinstance(bmi, (int, float)) and bmi >= 35 else
                         ("normal" if isinstance(bmi, (int, float)) else None)))
        ws1.cell(row=r, column=col1["Smoker"], value=get2(src, "Smoker:"))
        ws1.cell(row=r, column=col1["Ab CMV"], value=get2(src, "Ab CMV:"))
        ws1.cell(row=r, column=col1["Ab EBV"], value=get2(src, "Ab EBV (IgG):"))
        ws1.cell(row=r, column=col1["Ab Toxo"], value=get2(src, "Ab Toxo:"))
        if isinstance(age, (int, float)):
            age_range = "yng" if age <= 40 else ("med" if age <= 65 else "old")
        else:
            age_range = None
        ws1.cell(row=r, column=col1["age_range"], value=age_range)
        ws1.cell(row=r, column=col1["COPD"], value=get2(src, "COPD"))
        ws1.cell(row=r, column=col1["Cause of Death"], value=get2(src, "Cause of Death:"))
        filled += 1

    wb.save(PATH)
    print("Filled rows:", filled)
    print("Unmatched donors:", unmatched)


if __name__ == "__main__":
    main()
