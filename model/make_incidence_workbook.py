#!/usr/bin/env python3
"""Assemble Output/incidence_allsites.xlsx from the CSVs written by
incidence_allsites.R. Run that script first.

    python3 -I make_resistance_workbook.py
"""
import csv, os, sys
from openpyxl import Workbook
from openpyxl.styles import Font, Alignment, PatternFill
from openpyxl.utils import get_column_letter
from openpyxl.drawing.image import Image as XLImage

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "Output")

NOTES = {
    "cheongyang_2024": "leaf wetness recorded for 8 % of hours; see CALIBRATION.md",
    "chuncheon_2024": "leaf wetness recorded for 5 % of hours; see CALIBRATION.md",
}

def read(name):
    with open(os.path.join(OUT, name), newline="", encoding="utf-8") as f:
        return list(csv.reader(f))

def put(ws, rows, widths=None, freeze="A2"):
    for r in rows:
        ws.append([_n(v) for v in r])
    for c in ws[1]:
        c.font = Font(bold=True)
        c.alignment = Alignment(horizontal="center", vertical="center", wrap_text=True)
        c.fill = PatternFill("solid", fgColor="DDE6F2")
    ws.freeze_panes = freeze
    for i, w in enumerate(widths or [], start=1):
        ws.column_dimensions[get_column_letter(i)].width = w

def _n(v):
    try:
        f = float(v)
        return int(f) if f.is_integer() and abs(f) < 1e15 and "." not in v else f
    except (ValueError, AttributeError):
        return v

wb = Workbook()

ws = wb.active; ws.title = "README"
put(ws, [["item", "description"]] + [
 ["purpose", "Every site-year in which disease incidence on pepper fruit was assessed, "
             "with the incidence simulated by the calibrated model paired against the "
             "observed one. The companion of resistance_allsites.xlsx."],
 ["model", "Calibrated jointly on resistant-strain frequency and disease incidence at "
           "Suwon 2024 and Jeonju 2024. rho_base 0.1435, kappa 44.81, p 2.443, "
           "beta 0.11 and half-life 75 held fixed."],
 ["pairing rule", "Suwon, Jeonju and Busan 2024 and Suwon 2025 are paired at the last "
                  "assessment. Every other site-year is paired on the date its "
                  "RESISTANT-STRAIN pair was taken on, read from "
                  "Output/resistance_allsites_paired.csv, so the two scatters describe the "
                  "same moment of the same season. That date is the one of the highest "
                  "observed frequency, which is not in general the date of the highest "
                  "observed incidence: at Chuncheon 2024 it is three weeks earlier, and "
                  "incidence there was still 0.29 rather than the 0.98 it reached later."],
 ["observations sheet", "Each site-year stops at the assessment it is paired at, so "
                        "Chuncheon 2024 ends at its third."],
 ["not simulated", "cheongyangR, jeonjuR and suwonR 2024 are the resistant-CULTIVAR plots. "
                   "The growth curve, the inoculated area, rho and the incidence link were "
                   "estimated on the susceptible cultivar, so the model does not apply to "
                   "them. They are in the observation sheet, not in the pairs. No incidence "
                   "was assessed in 2023."],
 ["caution", "Cheongyang and Chuncheon 2024 report leaf wetness for 8 % and 5 % of hours "
             "against 28-36 % everywhere else. Infection risk accrues only in wet hours, so "
             "their epidemics barely start and the model puts incidence near zero against an "
             "observed 0.98. They carry the whole-set statistics on their own, which is why "
             "the statistics sheet reports the set without them as well."],
 ["source", "Input/obs_total_info.csv, taken from "
            "2024_2025_병진전_저항성균주비율_살포일_기상_데이터_v5.xlsx."],
 ["written by", "model/incidence_allsites.R, then model/make_incidence_workbook.py."],
], widths=[18, 110])
for row in ws.iter_rows(min_row=2):
    row[1].alignment = Alignment(wrap_text=True, vertical="top")
    ws.row_dimensions[row[0].row].height = 58

rows = read("incidence_allsites_observations.csv")
put(wb.create_sheet("observations"), rows, widths=[14, 8, 12, 13, 20])


rows = read("incidence_allsites_paired.csv")
rows[0].append("note")
for r in rows[1:]:
    r.append(NOTES.get(r[2], ""))
put(wb.create_sheet("paired"), rows,
    widths=[12, 7, 17, 18, 12, 12, 13, 12, 20, 9, 10, 10, 10, 46])

put(wb.create_sheet("statistics"), read("incidence_allsites_stats.csv"),
    widths=[26, 14])

ws = wb.create_sheet("scatter")
png = os.path.join(OUT, "incidence_allsites_scatter.png")
if os.path.exists(png):
    img = XLImage(png); img.width, img.height = 612, 612
    ws.add_image(img, "B2")
ws["A1"] = "Simulated against observed disease incidence, one point per site-year."
ws["A1"].font = Font(bold=True)

path = os.path.join(OUT, "incidence_allsites.xlsx")
wb.save(path)
print("written:", path)
