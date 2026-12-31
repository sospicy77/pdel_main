"""Manuscript figures, drawn from a results folder (default ../results_rta). White background; PNG (300 dpi) + SVG.

  fig1_flow             copy of the flow chart (no numbers)
  fig2_shap_screening   mean |SHAP| of the final exposure-only occurrence model (top 15)   noweather/cls_final.json
  fig3_scenarios        g-computation scenarios by disease last year                      vulnerability/vulnerability.json
  fig4_effect_curve     reduction in occurrence probability, worst → best practice         vulnerability/vulnerability.json
  fig5_shapley          mean |probability-scale Shapley value| of the vulnerability model  vulnerability/vulnerability.json
  fig6_calibration      calibration: 2026 out-of-fold and 2025 temporal validation         ms/ms_analyses.json, external_2025/

Usage: python make_figures.py [results folder]   (run from anthracnose_ml/manuscript)
"""
import json
import os
import shutil
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(HERE, "..")
sys.path.insert(0, SRC)
import i18n_en  # noqa: E402
import scenario_chart  # noqa: E402

OUT = os.path.join(HERE, "figures")
INK, INK2, GRID = "#111111", "#555555", "#e2e2e2"
COL = {"up": "#c8553d", "down": "#2a78d6", "flat": "#9a9a9a"}
LAB = {"up": "Higher value → higher risk", "down": "Higher value → lower risk", "flat": "Non-monotone"}
VLAB = {"7~8월_사전경과_최대": "Days since spray before rain", "log_성묘개수": "Farm size (no. of plants)",
        "노출값": "Exposure", "작년_탄저발생": "Disease last year", "제초매트": "Weed mat",
        "인근고추밭_50m": "Nearby pepper field", "연작": "Continuous cropping"}
# direction of each vulnerability-model variable, fixed by the model structure
VDIR = {"노출값": "up", "작년_탄저발생": "up", "연작": "up", "인근고추밭_50m": "up", "log_성묘개수": "down",
        "제초매트": "down", "7~8월_사전경과_최대": "up"}
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 11, "axes.edgecolor": GRID,
                     "xtick.color": INK2, "ytick.color": INK2, "axes.labelcolor": INK2})


def save(fig, name):
    for ext in ("png", "svg"):
        fig.savefig(os.path.join(OUT, f"{name}.{ext}"), dpi=300, facecolor="white", bbox_inches="tight")
    plt.close(fig)


def style(ax):
    ax.tick_params(length=0)
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)


def bars(rows, xlabel, name, fmt):
    """rows: (label, value, direction) from top to bottom."""
    fig, ax = plt.subplots(figsize=(7.2, 0.36 * len(rows) + 1.0), facecolor="white")
    y = list(range(len(rows)))[::-1]
    ax.barh(y, [r[1] for r in rows], color=[COL[r[2]] for r in rows], height=0.62)
    for yi, r in zip(y, rows):
        ax.text(r[1], yi, " " + fmt.format(r[1]), va="center", fontsize=10, color=INK)
    ax.set_yticks(y)
    ax.set_yticklabels([r[0] for r in rows], color=INK)
    ax.set_xlabel(xlabel)
    ax.set_xlim(0, max(r[1] for r in rows) * 1.18)
    ax.grid(axis="x", color=GRID, lw=0.8)
    ax.set_axisbelow(True)
    style(ax)
    used = [k for k in ("up", "down", "flat") if any(r[2] == k for r in rows)]
    ax.legend([Patch(color=COL[k]) for k in used], [LAB[k] for k in used], loc="lower right", frameon=False, fontsize=9.5)
    save(fig, name)


def main(rd):
    os.makedirs(OUT, exist_ok=True)
    vul = json.load(open(os.path.join(rd, "vulnerability", "vulnerability.json")))
    # Fig. 2: SHAP screening of the exposure-only occurrence model
    j = json.load(open(os.path.join(rd, "noweather", "cls_final.json")))
    imp = sorted([r for r in j["importance"] if r.get("mean_abs_shap") == r.get("mean_abs_shap") and r.get("mean_abs_shap")],
                 key=lambda r: -r["mean_abs_shap"])[:15]
    dirc = lambda rho: "up" if rho > 0.2 else ("down" if rho < -0.2 else "flat")
    bars([(i18n_en.tr(r["var"]), r["mean_abs_shap"], dirc(r.get("direction_rho", 0))) for r in imp],
         "Mean |SHAP| (occurrence probability)", "fig2_shap_screening", "{:.3f}")
    # Fig. 5: Shapley-based variable importance of the vulnerability model
    sh = vul["shapley"]["평균|기여|"]
    bars([(VLAB[k], v * 100, VDIR[k]) for k, v in sorted(sh.items(), key=lambda kv: -kv[1])],
         "Mean |Shapley value| (percentage points)", "fig5_shapley", "{:.1f}")
    # Fig. 4: practice effect across exposure
    grid = vul["curve_grid"]
    names = {"모든 관행": ("Both practices", "#1baf7a", "D"), "7~8월_사전경과_최대": ("Days since spray before rain", "#2a78d6", "s"),
             "제초매트": ("Weed mat", "#eb6834", "^")}
    fig, ax = plt.subplots(figsize=(7.2, 4.4), facecolor="white")
    for k in ("모든 관행", "7~8월_사전경과_최대", "제초매트"):
        lab, c, mk = names[k]
        ys = [v * 100 for v in vul["curve"][k]]
        ax.plot(grid, ys, color=c, lw=2, marker=mk, ms=5, mec="white", mew=1.2, markevery=2)
        ax.annotate(lab, (grid[-1], ys[-1]), xytext=(8, 0), textcoords="offset points", va="center", fontsize=10.5, color=INK)
    ax.set_xlim(-0.02, 1.38)
    ax.set_ylim(0, max(60, max(v * 100 for v in vul["curve"]["모든 관행"]) * 1.1))
    ax.set_xticks([0, 0.2, 0.4, 0.6, 0.8, 1.0])
    ax.set_xlabel("Exposure")
    ax.set_ylabel("Reduction in occurrence probability (pp)")
    ax.grid(axis="y", color=GRID, lw=0.8)
    style(ax)
    save(fig, "fig4_effect_curve")
    # Fig. 3: scenarios by disease last year (same layout as scenario_chart.py)
    sp, ci = vul["scenarios_prev"], vul["scenarios_prev_ci"]
    lv = list(sp["1"])
    scenario_chart.E = [float(e) for e in lv]
    scenario_chart.N_FARMS = vul["n"]
    data = {}
    for prev, panel in (("1", "Farms with anthracnose last year"), ("0", "Farms without anthracnose last year")):
        g = lambda key: [sp[prev][e][key] * 100 for e in lv]
        data[panel] = {"Current practice": (g("현재 관행"), [tuple(x * 100 for x in ci[prev][e]["현재 관행"]) for e in lv]),
                       "Spray ≤ 2 days before rain": g("7~8월_사전경과_최대 최선"),
                       "Use weed mat": g("제초매트 최선"), "Both at best": g("모두 최선 관행")}
    scenario_chart.DATA = data
    scenario_chart.main(os.path.join(OUT, "fig3_scenarios"))
    # Fig. 6: calibration
    ms = os.path.join(rd, "ms", "ms_analyses.json")
    if os.path.exists(ms):
        r = json.load(open(ms))["P2_P3"]
        b, cal = r["calib_bins"], r["fixed_P_calibration"]
        ext = os.path.join(rd, "external_2025", "external_2025.json")
        ex = json.load(open(ext)) if os.path.exists(ext) else None
        fig, ax = plt.subplots(figsize=(5.4, 5.0), facecolor="white")
        ax.plot([0, 1], [0, 1], color=GRID, lw=1.5, zorder=1)
        series = [("2026, out-of-fold", b, "#2a78d6", "o",
                   f"AUC {r['oof_auc']['fixed_P'][0]:.2f} · slope {cal['slope']:.2f}")]
        if ex:
            series.append(("2025, temporal validation", ex["calib_bins"], "#eb6834", "s",
                           f"AUC {ex['all']['AUC']:.2f} · slope {ex['all']['cal_slope']:.2f}"))
        top = max(0.8, max(max(x["pred"], x["obs"]) for _, bb, *_ in series for x in bb) + 0.05)
        for i, (lab, bb, c, mk, note) in enumerate(series):
            ax.plot([x["pred"] for x in bb], [x["obs"] for x in bb], color=c, lw=2, marker=mk, ms=8, mec="white", mew=1.5,
                    zorder=3)
            ax.text(0.03, top - 0.05 - 0.085 * i, f"{lab}\n{note}", fontsize=9.5, color=c, va="top", fontweight="bold")
        ax.set_xlim(0, top)
        ax.set_ylim(0, top)
        ax.set_xlabel("Predicted occurrence probability")
        ax.set_ylabel("Observed occurrence rate")
        ax.grid(color=GRID, lw=0.8)
        ax.set_axisbelow(True)
        ax.tick_params(length=0)
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
        save(fig, "fig6_calibration")
    for src, dst in [("vuln_flow.svg", "fig1_flow.svg"), ("vuln_flow.png", "fig1_flow.png")]:
        shutil.copy(os.path.join(SRC, src), os.path.join(OUT, dst))
    print("figures written to", OUT, "from", rd)


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else os.path.join(SRC, "results_rta"))
