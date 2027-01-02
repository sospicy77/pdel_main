#!/usr/bin/env python3
"""Rebuild Cheongyang and Chuncheon 2024 hourly weather from the workbook.

    python3 -I make_weather_from_workbook.py <workbook.xlsx>

Both sheets now carry datetime, prec, temp and rhum and **no lwet**: the
wetness sensors were found faulty and the column was removed at source.
Wetness is estimated here instead, as RH >= 90 % or raining, the rule
that agrees best hour by hour with the seven sound sensors (0.877
overall, 0.832 at its worst site, wet-fraction bias -0.030); see
CALIBRATION.md. The estimated column is written as lwet so that the rest
of the pipeline, which reads only temp and lwet, needs no change.
"""
import csv, os, sys
from openpyxl import load_workbook

HERE = os.path.dirname(os.path.abspath(__file__))
RAW = os.path.join(HERE, "Input", "raw_hourly")
SHEETS = {"2024_청양": "cheongyang_2024", "2024_춘천": "chuncheon_2024"}

def main(path):
    wb = load_workbook(path, data_only=True)
    for sheet, site in SHEETS.items():
        ws = wb[sheet]
        head = [c.value for c in ws[1]]
        if "lwet" in head:
            sys.exit(f"{sheet} still carries lwet; this script is for the "
                     "sheets the column was removed from")
        rows = []
        for r in ws.iter_rows(min_row=2, values_only=True):
            if r[0] is None:
                continue
            dt = str(r[0])[:19].replace("T", " ")
            if len(dt) == 16:
                dt += ":00"
            prec, temp, rhum = (float(r[1]), float(r[2]), float(r[3]))
            rows.append({"datetime": dt, "prec": prec, "temp": temp,
                         "rhum": rhum,
                         "lwet": 1 if (rhum >= 90 or prec > 0.1) else 0})
        dst = os.path.join(RAW, site + ".csv")
        with open(dst, "w", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, ["datetime", "prec", "temp", "rhum", "lwet"])
            w.writeheader()
            w.writerows(rows)
        print(f"{site}: {len(rows)} hours {rows[0]['datetime']} -> "
              f"{rows[-1]['datetime']}, max RH {max(r['rhum'] for r in rows):.1f}, "
              f"{100 * sum(r['lwet'] for r in rows) / len(rows):.1f}% wet "
              f"(estimated) -> {os.path.basename(dst)}")

if __name__ == "__main__":
    main(sys.argv[1])
