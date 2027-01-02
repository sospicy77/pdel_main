#!/usr/bin/env python3
"""Turn the two proxy station workbooks into raw_hourly CSVs.

    python3 -I make_proxy_weather.py <Y25O011.xlsx> <Y25O004.xlsx>

Y25O011 is Cheongyang and Y25O004 is Chuncheon: the assignment was not
taken from the file names but from hourly temperature, which correlates
0.973 and 0.956 with the respective on-site records and less well with
every other site-year.

The proxy carries data_dt_str, ta, hm and rn_60m and no leaf wetness, so
wetness is estimated here exactly as chuncheon_rh.R does it: RH >= 90 %
or raining, the rule that agrees best with the seven sound sensors. Each
file is trimmed to the window its on-site record covers, so that
degree-days still start where they did.
"""
import csv, os, sys
from openpyxl import load_workbook

HERE = os.path.dirname(os.path.abspath(__file__))
RAW = os.path.join(HERE, "Input", "raw_hourly")
PAIR = {"Y25O011": "cheongyang_2024", "Y25O004": "chuncheon_2024"}

def span(site):
    with open(os.path.join(RAW, site + ".csv"), encoding="utf-8-sig") as f:
        r = list(csv.DictReader(f))
    return r[0]["datetime"], r[-1]["datetime"]

def main(paths):
    for p in paths:
        tag = next((k for k in PAIR if k in os.path.basename(p)), None)
        if tag is None:
            sys.exit("cannot tell which station: " + p)
        site = PAIR[tag]
        lo, hi = span(site)
        ws = load_workbook(p, data_only=True)["Sheet1"]
        out, skipped = [], 0
        for i, row in enumerate(ws.iter_rows(values_only=True)):
            if i == 0:
                continue
            s = str(row[0])
            dt = f"{s[0:4]}-{s[4:6]}-{s[6:8]} {s[8:10]}:00:00"
            if dt < lo or dt > hi:
                continue
            try:
                ta, hm, rn = float(row[1]), float(row[2]), float(row[3])
            except (TypeError, ValueError):
                skipped += 1
                continue
            wet = 1 if (hm >= 90 or rn > 0.1) else 0
            out.append({"datetime": dt, "prec": rn, "temp": ta,
                        "rhum": hm, "lwet": wet})
        dst = os.path.join(RAW, site.replace("_2024", "Proxy_2024") + ".csv")
        with open(dst, "w", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, ["datetime", "prec", "temp", "rhum", "lwet"])
            w.writeheader()
            w.writerows(out)
        wetpct = 100 * sum(r["lwet"] for r in out) / len(out)
        print(f"{site}: {len(out)} hours {out[0]['datetime']} -> {out[-1]['datetime']}"
              f", {wetpct:.1f}% wet, {skipped} unreadable -> {os.path.basename(dst)}")

if __name__ == "__main__":
    main(sys.argv[1:])
