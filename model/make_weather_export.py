#!/usr/bin/env python3
"""Package the Cheongyang and Chuncheon 2024 weather for sharing.

    python3 -I make_weather_export.py

Writes Output/weather_export/: the two hourly records in both the form
they are stored in and the form the model reads, the dates that drive
each site-year, and one workbook holding all of it with a README sheet.
Run it after make_weather_from_workbook.py, and after any run that
refreshes Input/hourly_*.csv, since those are the repaired records.
"""
import csv, os, shutil
from openpyxl import Workbook
from openpyxl.styles import Alignment

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "Output", "weather_export")
SITES = ("cheongyang", "chuncheon")
YEAR = 2024

README = [
    ["item", "description"],
    ["purpose", "The hourly weather and the application dates used to run the fungicide "
                "resistance model for Cheongyang and Chuncheon, 2024."],
    ["weather source", "Each record carries the site's own temperature and rain with the "
                       "humidity of the nearby station, as supplied in the January 2027 "
                       "workbook. The on-site wetness sensors were withdrawn, both having "
                       "been found faulty."],
    ["lwet", "Estimated, not measured: 1 where relative humidity is at least 90 % or rain "
             "exceeds 0.1 mm in the hour, else 0. The rule was chosen on the seven "
             "site-years whose sensors are sound, as the one whose hour-by-hour agreement "
             "with them is highest (0.877 overall, 0.832 at its worst site, wet-fraction "
             "bias -0.030)."],
    ["columns, hourly_raw sheets", "datetime (local), prec (mm in the hour), temp (deg C), "
                                   "rhum (%), lwet (0 or 1, estimated)."],
    ["columns, model_input sheets", "What the model actually reads, after the timestamp "
                                    "repair below: year, mon, day, hour, temp, lwet."],
    ["timestamp repair", "In all nine site-year records the 15:00 observation was stamped "
                         "00:00 of the following day on many days, which removed an "
                         "afternoon hour and duplicated a midnight hour. Such rows are "
                         "moved back to 15:00 of their own day before degree-days and wet "
                         "hours are accumulated. The model_input sheets are after this "
                         "repair; the hourly_raw sheets are before it."],
    ["degree-days", "Accumulated hourly from the first row of each record as "
                    "(temp - 11.1) / 24, with no upper cut-off."],
    ["spray dates", "Not recorded at either site. They are the assessment dates treated as "
                    "application dates, the final assessment excluded. Chuncheon's first "
                    "was dated 2024-07-09 rather than 2024-07-13, the schedule having run "
                    "at about seven-day intervals."],
    ["caution", "Neither site-year is used in the analysis. Cheongyang's simulated epidemic "
                "saturates before its first assessment and Chuncheon's never leaves the "
                "floor; see CALIBRATION.md."],
]

LABELS = {"artificialInoculationDate": "artificial inoculation",
          "endDate": "end of season",
          "fungicideTreatmentDate": "fungicide application",
          "samplingDate": "assessment (sampling)",
          "readDate": "assessment (reading)",
          "numFruit": "fruit assessed"}

def main():
    os.makedirs(OUT, exist_ok=True)
    obs = {}
    with open(os.path.join(HERE, "Input", "obs_total_info.csv"), encoding="utf-8") as f:
        for r in csv.reader(f):
            if len(r) == 5 and r[1] == str(YEAR) and r[2] in SITES:
                obs.setdefault((r[2], r[0]), []).append(r[4])

    wb = Workbook()
    ws = wb.active
    ws.title = "README"
    for row in README:
        ws.append(row)
    ws.column_dimensions["A"].width = 26
    ws.column_dimensions["B"].width = 120
    for c in ws["B"]:
        c.alignment = Alignment(wrap_text=True, vertical="top")

    ws = wb.create_sheet("dates")
    ws.append(["site", "year", "item", "n", "date"])
    for site in SITES:
        for key in ("artificialInoculationDate", "fungicideTreatmentDate",
                    "samplingDate", "readDate", "endDate", "numFruit"):
            for i, v in enumerate(obs.get((site, key), []), 1):
                ws.append([site, YEAR, LABELS[key], i, v])
    for col, w in zip("ABCDE", (12, 7, 24, 5, 14)):
        ws.column_dimensions[col].width = w

    for site in SITES:
        for tag, path in (("hourly_raw",
                           os.path.join(HERE, "Input", "raw_hourly", f"{site}_{YEAR}.csv")),
                          ("model_input",
                           os.path.join(HERE, "Input", f"hourly_{site}_{YEAR}.csv"))):
            if not os.path.exists(path):
                raise SystemExit(f"missing {path}; run the model once to build it")
            shutil.copy(path, os.path.join(OUT, os.path.basename(path)))
            ws = wb.create_sheet(f"{site}_{tag}")
            with open(path, encoding="utf-8-sig") as f:
                for row in csv.reader(f):
                    ws.append(row)

    dst = os.path.join(OUT, f"cheongyang_chuncheon_{YEAR}_weather.xlsx")
    wb.save(dst)
    print("written:", os.path.relpath(dst, HERE))
    for n in sorted(os.listdir(OUT)):
        print("  ", n)

if __name__ == "__main__":
    main()
