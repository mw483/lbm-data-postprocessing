"""
Convert the AIJ Case H spreadsheet (validation_data/aij_case_h/CaseHIso_1_1_2.xlsx) to plain CSV files.

The CSV files are committed, so the analysis needs no Excel reader; run this only to regenerate them
(needs openpyxl):  python tools/aij_xlsx_to_csv.py

Writes, in validation_data/aij_case_h/:
  inflow.csv             sheet "inflow": approach-flow profile at x/H = -2.465, y/H = 0 (17 heights)
  plane_y0.csv           sheet "y=0H": vertical centre plane
  plane_z0.0625.csv,
  plane_z0.25.csv,
  plane_z0.5.csv         sheets "z=0.0625H", "z=0.25H", "z=0.5H": horizontal planes
Column names are cleaned (spaces, <>, units) but the values are unchanged; empty cells stay empty.
"""
import csv
import re
from pathlib import Path

HERE = Path(__file__).resolve().parents[1] / "validation_data" / "aij_case_h"
SHEETS = {"inflow": "inflow.csv", "y=0H": "plane_y0.csv", "z=0.0625H": "plane_z0.0625.csv",
          "z=0.25H": "plane_z0.25.csv", "z=0.5H": "plane_z0.5.csv"}
# header text (after cleaning) -> column name used by data_loaders/aij_case_h.py
RENAME = {"#": "id", "x(mm)": "x_mm", "y(mm)": "y_mm", "z(mm)": "z_mm", "x/H": "x_H", "y/H": "y_H", "z/H": "z_H",
          "u/uH": "u_uH", "v/uH": "v_uH", "w/uH": "w_uH", "urms/uH": "urms_uH", "vrms/uH": "vrms_uH",
          "wrms/uH": "wrms_uH", "urms_v/uH": "urms_v_uH", "urms_w/uH": "urms_w_uH", "wrms_u/uH": "wrms_u_uH",
          "uwR/uH^2": "uw_uH2", "uvR/uH^2": "uv_uH2", "uw_wR/uH^2": "uw_w_uH2", "k/uH^2": "k_uH2",
          "k/uH2": "k_uH2", "uref-u": "uref_u", "uref-v": "uref_v", "uref-w": "uref_w",
          "c(ppm)": "c_ppm", "c/Co": "c_C0", "σC(ppm)": "sigma_c_ppm", "sC(ppm)": "sigma_c_ppm",
          "σC/Co": "sigma_c_C0", "sC/Co": "sigma_c_C0"}


def clean(h):
    return re.sub(r"[<>\s]", "", str(h)) if h is not None else ""


def main():
    import openpyxl
    wb = openpyxl.load_workbook(HERE / "CaseHIso_1_1_2.xlsx", read_only=True, data_only=True)
    for sheet, name in SHEETS.items():
        rows = list(wb[sheet].iter_rows(values_only=True))
        header = [clean(h) for h in rows[1]]
        keep = [i for i, h in enumerate(header) if h in RENAME]
        with open(HERE / name, "w", newline="", encoding="utf-8") as f:
            w = csv.writer(f)
            w.writerow([RENAME[header[i]] for i in keep])
            n = 0
            for r in rows[2:]:
                if not isinstance(r[0], (int, float)):
                    continue
                w.writerow(["" if r[i] is None else r[i] for i in keep])
                n += 1
        print(f"{sheet} -> {name}: {n} rows, {len(keep)} columns")


if __name__ == "__main__":
    main()
