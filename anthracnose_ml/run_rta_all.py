"""Rerun every analysis the manuscript reports on a new version of the data (resumable: finished steps are skipped).

Order: threshold screen → occurrence label (3%) → vulnerability model → adaptive-set comparison →
manuscript analyses (P2/P3, P1) → occurrence models with selection inside CV (exposure only, all variables,
no exposure, exposure + 2 pre-specified weather variables) → final exposure-only model (SHAP, Fig. 2) →
nested weather-pair check → Firth odds ratios of exposure with and without the two weather variables.

Usage: python run_rta_all.py <excel> <output folder>
"""
import json
import os
import subprocess
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from run_v4 import run  # noqa: E402

T = 0.03


def pick(f):
    s = pd.read_csv(f)
    s = s[s.strategy != "boruta"].assign(k=lambda x: x.k.astype(int))
    r = s[s.AUC_mean >= s.AUC_mean.max() - 0.005].sort_values(["k", "AUC_mean"], ascending=[True, False]).iloc[0]
    return {"strategy": r.strategy, "model": r.model, "k": int(r.k), "auc": float(r.AUC_mean),
            "auc_sd": float(r.AUC_std), "best_any_k": float(s.AUC_mean.max())}


def firth_or(lab, out):
    import statsmodels.api as sm
    from scipy.stats import norm
    import common as C
    from run_effects import design
    from run_prespec import SPEC, firth
    d = C.load(lab)
    y = d[C.Y1].values.astype(float)
    res = {}
    for name in ("noweather", "all"):
        cols = SPEC[name]
        Z, _ = design(d[cols])
        b, se = firth(sm.add_constant(Z).values, y)
        i = cols.index("노출값") + 1
        res[name] = {c: {"OR": float(np.exp(b[j + 1])), "lo": float(np.exp(b[j + 1] - 1.96 * se[j + 1])),
                         "hi": float(np.exp(b[j + 1] + 1.96 * se[j + 1])), "p": float(2 * norm.sf(abs(b[j + 1] / se[j + 1])))}
                     for j, c in enumerate(cols)}
        print(name, "exposure OR %.2f p=%.3f" % (np.exp(b[i]), 2 * norm.sf(abs(b[i] / se[i]))), flush=True)
    json.dump(res, open(f"{out}/firth_exposure.json", "w"), ensure_ascii=False, indent=1)


def main(xlsx, out):
    os.makedirs(out, exist_ok=True)
    py = sys.executable
    run(f"{out}/log_screen.txt", "run_threshold.py", xlsx, "screen", out)
    s = pd.read_csv(f"{out}/thr_screen_summary.csv")
    sb = s[s.set == "B"]
    best_t = float(sb.loc[sb.AUC_mean.idxmax(), "threshold"])
    print("best threshold (set B):", best_t, "— label stays at", T, flush=True)
    lab = f"{out}/labeled_t{T}.xlsx"
    if not os.path.exists(lab):
        subprocess.run([py, os.path.join(HERE, "run_threshold.py"), xlsx, "label", str(T), lab], check=True)
    run(f"{out}/log_vulnerability.txt", "run_vulnerability.py", lab, f"{out}/vulnerability")
    run(f"{out}/log_adapt.txt", "run_adapt_compare.py", lab, f"{out}/vulnerability")
    run(f"{out}/log_ms.txt", "run_ms_analyses.py", lab, f"{out}/ms", "p1,p23")
    cfg = {"best_threshold_B": best_t}
    for name, sname, extra in [("noweather", "A", ""), ("all", "B", ""), ("all_ne", "B_ne", ""),
                               ("pre_pair", "A_plus", "6월_평균기온,7~8월_누적강수량")]:
        od = f"{out}/{name}"
        os.makedirs(od, exist_ok=True)
        os.environ["EXTRA_WEATHER"] = extra
        run(f"{od}/log_s2.txt", "run_selection2.py", lab, "cls", sname, od)
        cfg[name] = pick(f"{od}/cls_{sname}_sel2_summary.csv")
        json.dump(cfg, open(f"{out}/configs.json", "w"), ensure_ascii=False, indent=1)
    os.environ["EXTRA_WEATHER"] = ""
    c = cfg["noweather"]
    run(f"{out}/noweather/log_final.txt", "run_final.py", lab, "cls", "A", c["strategy"], str(c["k"]), c["model"],
        f"{out}/noweather")
    run(f"{out}/log_pairs.txt", "run_weather_pairs.py", lab, f"{out}/noweather", f"{out}/weather_pairs")
    if not os.path.exists(f"{out}/firth_exposure.json"):
        firth_or(lab, out)
    print("RTADONE", json.dumps(cfg, ensure_ascii=False), flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:3])
