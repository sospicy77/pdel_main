#!/usr/bin/env python3
"""Assemble Output/resistance_allsites.xlsx from the CSVs written by
resistance_allsites.R. Run that script first.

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
    "chuncheon_2024": "leaf wetness recorded for 5 % of hours; reading dates ignored",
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
 ["purpose", "Every site-year in which the frequency of the G143A-resistant strain of "
             "Colletotrichum scovillei was assessed, with the frequency simulated by the "
             "calibrated model paired against the observed one."],
 ["model", "Calibrated jointly on resistant-strain frequency and disease incidence at "
           "Suwon 2024 and Jeonju 2024. rho_base 0.1435, kappa 44.81, p 2.443, "
           "beta 0.11 and half-life 75 held fixed."],
 ["pairing rule", "Suwon, Jeonju and Busan 2024 and Suwon 2025 are paired at the last "
                  "assessment of the season. Every other site-year is run only as far as "
                  "the date of its HIGHEST observed frequency and paired there, so that "
                  "the late falls seen at some sites do not enter the comparison."],
 ["theta", "The initial frequency of the resistant strain is an initial condition, not a "
           "process parameter. Sheet 'paired' uses the value fitted in the calibration at "
           "the two calibration sites and the first observed frequency elsewhere, as "
           "Sections 3.2 and 3.3 of the manuscript do. Sheet 'paired_uniform_theta' uses "
           "the first observed frequency everywhere. A first observation of zero is "
           "floored at 0.001, since theta = 0 excludes the resistant strain for good."],
 ["not simulated", "jeonjuR and suwonR 2024 are the resistant-CULTIVAR plots; the growth "
                   "curve, the inoculated area and rho were estimated on the susceptible "
                   "cultivar, so the model does not apply to them. Chuncheon 2023 has six "
                   "assessments in the source workbook but no hourly weather."],
 ["observations sheet", "The record as the project keeps it, held in "
                        "Input/resistant_ratio_observations.csv: each site-year runs to the "
                        "assessment it is paired at, and suwonR 2024 is left out. The model "
                        "is still driven from the full raw record in Input/obs_total_info.csv, "
                        "and every pair was checked against this sheet."],
 ["caution", "Cheongyang and Chuncheon 2024 report leaf wetness for 8 % and 5 % of hours "
             "against 28-36 % everywhere else. Infection risk accrues only in wet hours, "
             "so their simulations are driven by a weather record that is probably wrong."],
 ["source", "Input/resistant_ratio_observations.csv and Input/obs_total_info.csv, taken from "
            "2024_2025_병진전_저항성균주비율_살포일_기상_데이터_v5.xlsx."],
 ["written by", "model/resistance_allsites.R, then model/make_resistance_workbook.py."],
], widths=[18, 110])
for row in ws.iter_rows(min_row=2):
    row[1].alignment = Alignment(wrap_text=True, vertical="top")
    ws.row_dimensions[row[0].row].height = 58

rows = read("resistance_allsites_observations.csv")
put(wb.create_sheet("observations"), rows, widths=[13, 8, 12, 13, 16])


for sheet, fn in [("paired", "resistance_allsites_paired.csv"),
                  ("paired_uniform_theta", "resistance_allsites_paired_uniformTheta.csv")]:
    rows = read(fn)
    rows[0].append("note")
    for r in rows[1:]:
        r.append(NOTES.get(r[2], ""))
    put(wb.create_sheet(sheet), rows,
        widths=[12, 7, 16, 18, 12, 12, 13, 12, 9, 20, 10, 10, 10, 46])

put(wb.create_sheet("statistics"), read("resistance_allsites_stats.csv"),
    widths=[26, 14])

ws = wb.create_sheet("scatter")
png = os.path.join(OUT, "resistance_allsites_scatter.png")
if os.path.exists(png):
    img = XLImage(png); img.width, img.height = 612, 612
    ws.add_image(img, "B2")
ws["A1"] = "Simulated against observed frequency of the resistant strain, one point per site-year."
ws["A1"].font = Font(bold=True)

path = os.path.join(OUT, "resistance_allsites.xlsx")
wb.save(path)
print("written:", path)
