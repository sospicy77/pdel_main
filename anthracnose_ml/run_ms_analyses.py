"""Analyses added for the manuscript (Agricultural Systems), on the vulnerability model of run_vulnerability.

P1  Sensitivity-set comparison: drop-one and add-one candidate sets in the same multiplicative model
    (CV AUC, AIC, bootstrap intervals of the sensitivity coefficients).
P2  Equal-weight benchmark: indicator indices with equal weights (multiplicative and additive), no fitting.
P3  Out-of-fold performance of the vulnerability index V and of the model probability P, with the specification
    fixed and with the adaptive set re-selected by AIC inside every training fold (full pipeline);
    discrimination (AUC), Brier score, calibration intercept and slope, calibration plot.

Unsupervised transforms (practice-score anchors, farm-size standardisation, spray-intensity PCA) use all farms;
everything that uses the outcome is refitted inside each training fold.

Usage: python run_ms_analyses.py <labeled excel> <output folder>
"""
import json
import os
import sys
import warnings

import numpy as np
import pandas as pd
from joblib import Parallel, delayed, parallel_config
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import brier_score_loss, roc_auc_score
from sklearn.model_selection import RepeatedStratifiedKFold

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common as C  # noqa: E402
import run_vulnerability as V  # noqa: E402
from run_adapt_compare import SETS, intensity_index  # noqa: E402

warnings.filterwarnings("ignore")
BASE_S = ["작년_탄저발생", "연작", "인근고추밭_50m"]          # 작년 발생 must stay first (θx uses column 0)
BASE_P = [("7~8월_사전경과_최대", -1), ("제초매트", +1)]
N_REP, N_BOOT = 10, 200


def z(x):
    x = x.fillna(x.median()).astype(float)
    return (x - x.mean()) / x.std()


def add_oriented(d):
    """Continuous sensitivity candidates, oriented so that a higher value means a priori higher risk."""
    d["s_저항성낮음"] = -z(d["품종저항성_ord"])          # lower resistance class → higher risk
    d["s_재식밀도"] = z(d["재식밀도_주m2"])               # denser canopy → wetter, higher risk
    return d


def design(d, s_cols, prs, use_size=True):
    V.S_COLS, V.PRACTICES, V.P_NAMES = s_cols, prs, [p for p, _ in prs]
    E, S, size, a, _ = V.prepare(d)
    if not use_size:
        size = np.zeros_like(size)
    return E, S, size, a


def fit(y, E, S, size, a, seed=0):
    return V.Mult().fit(y, E, S, size, a, seed=seed)


def index_V(m, E, S, size, a):
    """Vulnerability index with the fitted weights (scaling by the maximum does not change rankings)."""
    p = m.params()
    E_eff = np.power(np.clip(E, 1e-6, 1), p["alpha"]) * np.exp(p["theta_x"] * S[:, 0] * E)
    S_rest = np.exp(S @ np.array(list(p["theta"].values())) + p["beta_size"] * size)
    A = V.Mult.adapt(a, np.array(list(p["w"].values())), [], [])
    return E_eff * S_rest * (1 - A)


# ---------------- P1 ----------------
SENS_SETS = {
    "T0 selected: last year, continuous cropping, nearby field + size": (BASE_S, True),
    "T1 without continuous cropping": (["작년_탄저발생", "인근고추밭_50m"], True),
    "T2 without nearby field": (["작년_탄저발생", "연작"], True),
    "T3 without farm size": (BASE_S, False),
    "T4 last year only + size": (["작년_탄저발생"], True),
    "T5 + low cultivar resistance": (BASE_S + ["s_저항성낮음"], True),
    "T6 + planting density": (BASE_S + ["s_재식밀도"], True),
    "T7 + both": (BASE_S + ["s_저항성낮음", "s_재식밀도"], True),
}


def boot_theta(b, d, y, s_cols, use_size):
    E, S, size, a = design(d, s_cols, BASE_P, use_size)
    rng = np.random.default_rng(700 + b)
    i = rng.integers(0, len(y), len(y))
    p = fit(y[i], E[i], S[i], size[i], a[i], seed=b).params()
    return {**p["theta"], "θx": p["theta_x"], "β": p["beta_size"]}


def p1(d, y):
    out = {}
    for name, (s_cols, use_size) in SENS_SETS.items():
        E, S, size, a = design(d, s_cols, BASE_P, use_size)
        m = fit(y, E, S, size, a)
        # workers must see this set's module globals: use threads, as run_adapt_compare does
        with parallel_config(backend="threading", n_jobs=4):
            cv = V.cv_compare(y, E, S, size, a, pairs=[], n_rep=N_REP)["B 곱셈형"]
        boots = Parallel(n_jobs=4)(delayed(boot_theta)(b, d, y, s_cols, use_size) for b in range(N_BOOT))
        keys = list(boots[0])
        ci = {k: [float(np.percentile([bt[k] for bt in boots], q)) for q in (2.5, 97.5)] for k in keys}
        p = m.params()
        k_eff = m.k - (0 if use_size else 1)
        out[name] = {"s_cols": s_cols, "size": use_size, "theta": p["theta"], "theta_x": p["theta_x"],
                     "beta": p["beta_size"] if use_size else None, "AIC": float(2 * k_eff - 2 * m.loglik),
                     "cv_auc": cv["AUC"], "cv_logloss": cv["logloss"], "ci": ci}
        print(name, "| CV AUC %.3f" % cv["AUC"][0], "| AIC %.1f" % out[name]["AIC"],
              "| θ", {k: round(v, 2) for k, v in p["theta"].items()}, flush=True)
    return out


# ---------------- P2 / P3 ----------------
def equal_weight(d, E, S, size, a):
    """Equal weights within and across components, same indicators and directions as the framework."""
    size01 = (size - size.min()) / (size.max() - size.min())
    S_eq = np.column_stack([S, 1 - size01]).mean(1)        # last year, continuous cropping, nearby field, small farm
    A_eq = a.mean(1)
    return {"Equal weights, multiplicative E × S × (1 − A)": E * S_eq * (1 - A_eq),
            "Equal weights, additive mean(E, S, 1 − A)": (E + S_eq + (1 - A_eq)) / 3}


def fold_job(k, tr, te, d, y):
    res = {}
    # fixed specification
    E, S, size, a = design(d, BASE_S, BASE_P)
    m = fit(y[tr], E[tr], S[tr], size[tr], a[tr], seed=k)
    res["fixed_P"] = m.predict(E[te], S[te], size[te], a[te])
    res["fixed_V"] = index_V(m, E[te], S[te], size[te], a[te])
    # full pipeline: adaptive set chosen by AIC in the training fold
    best = None
    for name, prs in SETS.items():
        Ek, Sk, zk, ak = design(d, BASE_S, prs)
        mk = fit(y[tr], Ek[tr], Sk[tr], zk[tr], ak[tr], seed=k)
        aic = 2 * mk.k - 2 * mk.loglik
        if best is None or aic < best[0]:
            best = (aic, name, mk)
    _, name, mk = best
    # the model reads the practice list from module globals: restore the chosen set before predicting
    Ek, Sk, zk, ak = design(d, BASE_S, SETS[name])
    res["pipe_P"] = mk.predict(Ek[te], Sk[te], zk[te], ak[te])
    res["pipe_V"] = index_V(mk, Ek[te], Sk[te], zk[te], ak[te])
    res["pipe_set"] = name
    return te, res


def calib(y, p):
    p = np.clip(p, 1e-4, 1 - 1e-4)
    lg = np.log(p / (1 - p)).reshape(-1, 1)
    slope = LogisticRegression(C=1e6).fit(lg, y).coef_[0, 0]
    # calibration-in-the-large: intercept with logit(p) as offset
    import statsmodels.api as sm
    it = sm.GLM(y, np.ones((len(y), 1)), family=sm.families.Binomial(), offset=lg[:, 0]).fit().params[0]
    return float(it), float(slope)


def p23(d, y):
    cv = list(RepeatedStratifiedKFold(n_splits=5, n_repeats=N_REP, random_state=11).split(d, y))
    res = Parallel(n_jobs=4)(delayed(fold_job)(k, tr, te, d, y) for k, (tr, te) in enumerate(cv))
    keys = ["fixed_P", "fixed_V", "pipe_P", "pipe_V"]
    oof = {k: np.zeros((N_REP, len(y))) for k in keys}
    chosen = {}
    for k, (te, r) in enumerate(res):
        for kk in keys:
            oof[kk][k // 5, te] = r[kk]
        chosen[r["pipe_set"]] = chosen.get(r["pipe_set"], 0) + 1
    out = {"oof_auc": {}, "chosen_sets": chosen}
    for kk in keys:
        aucs = [roc_auc_score(y, o) for o in oof[kk]]
        out["oof_auc"][kk] = [float(np.mean(aucs)), float(np.std(aucs))]
    for kk in ("fixed_P", "pipe_P"):
        pm = oof[kk].mean(0)
        it, sl = calib(y, pm)
        out[kk + "_calibration"] = {"brier": float(np.mean([brier_score_loss(y, o) for o in oof[kk]])),
                                    "brier_null": float(brier_score_loss(y, np.full(len(y), y.mean()))),
                                    "intercept": it, "slope": sl}
    # calibration plot data (quintiles of the averaged out-of-fold probability, fixed specification)
    pm = oof["fixed_P"].mean(0)
    q = pd.qcut(pm, 5, labels=False, duplicates="drop")
    out["calib_bins"] = [{"pred": float(pm[q == g].mean()), "obs": float(y[q == g].mean()), "n": int((q == g).sum())}
                         for g in sorted(set(q))]
    # equal weights (no fitting: computed once on all farms)
    E, S, size, a = design(d, BASE_S, BASE_P)
    eq = equal_weight(d, E, S, size, a)
    out["equal_weight_auc"] = {k: float(roc_auc_score(y, v)) for k, v in eq.items()}
    m = fit(y, E, S, size, a)
    out["training_auc"] = {"V (estimated weights)": float(roc_auc_score(y, index_V(m, E, S, size, a))),
                           "P (model)": float(roc_auc_score(y, m.predict(E, S, size, a)))}
    out["component_auc"] = {"E": float(roc_auc_score(y, E)), "1 − A_eq": float(roc_auc_score(y, 1 - a.mean(1)))}
    return out


def main(xlsx, out, parts="p1,p23"):
    os.makedirs(out, exist_ok=True)
    d = add_oriented(C.load(xlsx))
    d["방제강도_지수"], _, _ = intensity_index(d)
    y = d[C.Y1].values.astype(float)
    f = f"{out}/ms_analyses.json"
    res = json.load(open(f)) if os.path.exists(f) else {}
    if "p23" in parts:
        res["P2_P3"] = p23(d, y)
        print(json.dumps(res["P2_P3"], ensure_ascii=False, indent=1, default=float)[:3000], flush=True)
        json.dump(res, open(f, "w"), ensure_ascii=False, indent=1, default=float)
    if "p1" in parts:
        res["P1"] = p1(d, y)
        json.dump(res, open(f, "w"), ensure_ascii=False, indent=1, default=float)
    print("MSDONE", flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:4])
