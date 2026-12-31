"""Temporal validation of the 2026 vulnerability model on the 2025 survey (validation only, no refitting).

The model is frozen as in vulnerability_calculator.py: coefficients, practice-score anchors (2026 5th/95th
percentiles), farm-size standardisation and the sensitivity maximum all come from the 2026 fit. Occurrence in
2025 is defined exactly as in 2026 (total severity > 3%).

Outputs: discrimination (AUC with bootstrap 95% CI), Brier score, calibration-in-the-large and slope,
calibration bins, intercept-only recalibration, the equal-weight indices (frozen with 2026 scaling), single
components, and subsets (fields not in the 2026 data; exact spray dates; regular-interval estimates;
fields without chemical sprays).

Usage: python run_external_2025.py <2025 excel> <2026 excel> <output folder>
"""
import json
import os
import sys
import warnings

import numpy as np
import pandas as pd
import statsmodels.api as sm
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import brier_score_loss, roc_auc_score

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import vulnerability_calculator as VC  # noqa: E402

warnings.filterwarnings("ignore")
THR = 0.03
N_BOOT = 2000


def calib(y, p):
    p = np.clip(p, 1e-4, 1 - 1e-4)
    lg = np.log(p / (1 - p))
    slope = LogisticRegression(C=1e6).fit(lg.reshape(-1, 1), y).coef_[0, 0]
    it = sm.GLM(y, np.ones((len(y), 1)), family=sm.families.Binomial(), offset=lg).fit().params[0]
    return float(it), float(slope)


def boot_auc(y, s, seed=0):
    rng = np.random.default_rng(seed)
    out = []
    n = len(y)
    while len(out) < N_BOOT:
        i = rng.integers(0, n, n)
        if 0 < y[i].sum() < n:
            out.append(roc_auc_score(y[i], s[i]))
    return [float(np.percentile(out, 2.5)), float(np.percentile(out, 97.5))]


def equal_weight(x, a_spray, size_min, size_max):
    """Same construction as run_ms_analyses.equal_weight, with farm-size scaling frozen at the 2026 range."""
    z = (x["log_성묘개수"] - VC.SIZE_MEAN) / VC.SIZE_SD
    zmin, zmax = (size_min - VC.SIZE_MEAN) / VC.SIZE_SD, (size_max - VC.SIZE_MEAN) / VC.SIZE_SD
    size01 = ((z - zmin) / (zmax - zmin)).clip(0, 1)
    S_eq = np.column_stack([x["작년_탄저발생"], x["연작"], x["인근고추밭_50m"], 1 - size01]).mean(1)
    A_eq = np.column_stack([a_spray, x["제초매트"]]).mean(1)
    E = x["노출값"].values
    return E * S_eq * (1 - A_eq), (E + S_eq + (1 - A_eq)) / 3


def summarise(y, p, v):
    it, sl = calib(y, p)
    return {"n": int(len(y)), "events": int(y.sum()), "AUC": float(roc_auc_score(y, p)),
            "AUC_ci": boot_auc(y, p), "AUC_V": float(roc_auc_score(y, v)),
            "brier": float(brier_score_loss(y, p)), "brier_null": float(brier_score_loss(y, np.full(len(y), y.mean()))),
            "mean_pred": float(p.mean()), "obs_rate": float(y.mean()), "cal_intercept": it, "cal_slope": sl}


def main(x25, x26, out):
    os.makedirs(out, exist_ok=True)
    d = pd.read_excel(x25, sheet_name="모델링_데이터셋")
    d26 = pd.read_excel(x26, sheet_name="모델링_데이터셋")
    y = (d["Y2 피해도_전체"] > THR).astype(int).values
    res = pd.DataFrame([VC.vulnerability(r) for _, r in d.iterrows()])
    p, v = res["예측_발생확률"].values, res["취약성"].values
    out_j = {"all": summarise(y, p, v)}

    # intercept-only recalibration (season-level shift in incidence)
    lg = np.log(np.clip(p, 1e-4, 1 - 1e-4) / (1 - np.clip(p, 1e-4, 1 - 1e-4)))
    b0 = sm.GLM(y, np.ones((len(y), 1)), family=sm.families.Binomial(), offset=lg).fit().params[0]
    p_re = 1 / (1 + np.exp(-(lg + b0)))
    out_j["recalibrated_intercept"] = {"shift_logit": float(b0), "brier": float(brier_score_loss(y, p_re))}

    # calibration bins (fifths of predicted probability)
    q = pd.qcut(p, 5, labels=False, duplicates="drop")
    out_j["calib_bins"] = [{"pred": float(p[q == k].mean()), "obs": float(y[q == k].mean()), "n": int((q == k).sum())}
                           for k in sorted(set(q))]

    # equal weights and single components (same frozen scaling)
    eq_m, eq_a = equal_weight(d, res["점수_7~8월_사전경과_최대"].values, d26["log_성묘개수"].min(), d26["log_성묘개수"].max())
    out_j["equal_weight_auc"] = {"multiplicative": float(roc_auc_score(y, eq_m)), "additive": float(roc_auc_score(y, eq_a)),
                                 "multiplicative_ci": boot_auc(y, eq_m, 1)}
    E = d["노출값"].values
    out_j["component_auc"] = {"E": float(roc_auc_score(y, E)), "1 − A": float(roc_auc_score(y, 1 - res["적응력"].values)),
                              "E × (1 − A)": float(roc_auc_score(y, E * (1 - res["적응력"].values))),
                              "S": float(roc_auc_score(y, res["민감도"].values))}

    # subsets
    base = d["ID"].str.replace(r"_25$", "", regex=True)
    in26 = base.isin(set(d26["ID"])).values
    exact = (d["살포날짜확인"] == 1).values
    regular = (d["정기살포확인"] == 1).values
    nospray = d["살포날짜확인"].isna().values
    subsets = {"not_in_2026": ~in26, "in_2026": in26, "exact_dates": exact, "regular_interval": regular,
               "no_chemical_spray": nospray, "with_spray_timing_flag": exact | regular}
    out_j["subsets"] = {}
    for k, m in subsets.items():
        if 0 < y[m].sum() < m.sum():
            out_j["subsets"][k] = {"n": int(m.sum()), "events": int(y[m].sum()), "AUC": float(roc_auc_score(y[m], p[m])),
                                   "AUC_ci": boot_auc(y[m], p[m]) if m.sum() >= 30 else None,
                                   "mean_pred": float(p[m].mean()), "obs_rate": float(y[m].mean())}
        else:
            out_j["subsets"][k] = {"n": int(m.sum()), "events": int(y[m].sum())}

    # case mix: 2025 vs 2026
    cols = ["노출값", "작년_탄저발생", "연작", "인근고추밭_50m", "log_성묘개수", "7~8월_사전경과_최대", "제초매트"]
    y26 = (d26["Y2 피해도_전체"] > THR).astype(int)
    out_j["case_mix"] = {"2025": {**d[cols].mean().round(3).to_dict(), "occurrence": float(y.mean()),
                                  "days_median": float(d["7~8월_사전경과_최대"].median()),
                                  "days_le2": int((d["7~8월_사전경과_최대"] <= 2).sum())},
                         "2026": {**d26[cols].mean().round(3).to_dict(), "occurrence": float(y26.mean()),
                                  "days_median": float(d26["7~8월_사전경과_최대"].median()),
                                  "days_le2": int((d26["7~8월_사전경과_최대"] <= 2).sum())}}
    out_j["air_s"] = {"median": float(d["기상위험도"].median()), "min": float(d["기상위험도"].min()),
                      "max": float(d["기상위험도"].max())}
    json.dump(out_j, open(f"{out}/external_2025.json", "w"), ensure_ascii=False, indent=1)
    pd.concat([d[["ID"] + cols], res, pd.Series(y, name="발생")], axis=1).round(4).to_csv(
        f"{out}/external_2025_farms.csv", index=False, encoding="utf-8-sig")
    print(json.dumps(out_j, ensure_ascii=False, indent=1))


if __name__ == "__main__":
    main(*sys.argv[1:4])
