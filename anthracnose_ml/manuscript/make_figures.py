"""Manuscript figures rebuilt from the values embedded in the committed report (report_v4_en.html), plus copies of
the flow chart and scenario chart. White background, publication style; PNG (300 dpi) + SVG.

  fig2_shap_screening   mean |SHAP| of the exposure-only occurrence model (ML screening, top 15)
  fig4_effect_curve     reduction in occurrence probability (worst → best practice) across exposure
  fig5_shapley          mean |probability-scale Shapley value| of the vulnerability model
  fig6_calibration      calibration of out-of-fold occurrence probabilities (needs results_v4/ms)

Usage: python make_figures.py   (run from anthracnose_ml/manuscript)
"""
import html
import os
import re
import shutil

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(HERE, "..")
OUT = os.path.join(HERE, "figures")
INK, INK2, GRID = "#111111", "#555555", "#e2e2e2"
UP, DOWN, FLAT = "#c8553d", "#2a78d6", "#9a9a9a"      # risk ↑, risk ↓, non-monotone
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 11, "axes.edgecolor": GRID,
                     "xtick.color": INK2, "ytick.color": INK2, "axes.labelcolor": INK2})


def tips(i):
    t = open(os.path.join(SRC, "report_v4_en.html")).read()
    fig = re.findall(r"<figure[^>]*>(.*?)</figure>", t, flags=re.S)[i]
    return [html.unescape(x) for x in re.findall(r"<title>(.*?)</title>", fig)]


def save(fig, name):
    for ext in ("png", "svg"):
        fig.savefig(os.path.join(OUT, f"{name}.{ext}"), dpi=300, facecolor="white", bbox_inches="tight")
    plt.close(fig)


def bars(rows, xlabel, name, fmt):
    """rows: (label, value, direction) top to bottom."""
    fig, ax = plt.subplots(figsize=(7.2, 0.36 * len(rows) + 1.0), facecolor="white")
    y = range(len(rows))[::-1]
    col = {"up": UP, "down": DOWN, "flat": FLAT}
    ax.barh(list(y), [r[1] for r in rows], color=[col[r[2]] for r in rows], height=0.62)
    for yi, r in zip(y, rows):
        ax.text(r[1], yi, " " + fmt.format(r[1]), va="center", fontsize=10, color=INK)
    ax.set_yticks(list(y))
    ax.set_yticklabels([r[0] for r in rows], color=INK)
    ax.set_xlabel(xlabel)
    ax.set_xlim(0, max(r[1] for r in rows) * 1.18)
    ax.grid(axis="x", color=GRID, lw=0.8)
    ax.set_axisbelow(True)
    ax.tick_params(length=0)
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)
    from matplotlib.patches import Patch
    used = [k for k in ("up", "down", "flat") if any(r[2] == k for r in rows)]
    lab = {"up": "Higher value → higher risk", "down": "Higher value → lower risk", "flat": "Non-monotone"}
    ax.legend([Patch(color=col[k]) for k in used], [lab[k] for k in used], loc="lower right", frameon=False, fontsize=9.5)
    save(fig, name)


def parse_bar(t):
    m = re.match(r"(.*?): ([\d.]+) · (.*?) \(", t)
    d = "up" if "increase" in m.group(3) else ("down" if "decrease" in m.group(3) else "flat")
    return m.group(1), float(m.group(2)), d


def main():
    os.makedirs(OUT, exist_ok=True)
    # Fig. 2: ML screening (exposure-only occurrence model, report Fig. index 4)
    bars([parse_bar(t) for t in tips(4)], "Mean |SHAP| (occurrence probability)", "fig2_shap_screening", "{:.3f}")
    # Fig. 6: Shapley-based variable importance of the vulnerability model (report Fig. index 7)
    bars([parse_bar(t) for t in tips(7)], "Mean |Shapley value| (percentage points)", "fig5_shapley", "{:.1f}")
    # Fig. 4: practice effect across exposure (report Fig. index 6)
    series = {}
    for t in tips(6):
        m = re.match(r"(.*?) · k=([\d.]+): reduction in probability ([\d.]+)", t)
        series.setdefault(m.group(1), []).append((float(m.group(2)), float(m.group(3)) * 100))
    fig, ax = plt.subplots(figsize=(7.2, 4.4), facecolor="white")
    style = {"Both practices": ("#1baf7a", "D"), "Days since spray before rain": ("#2a78d6", "s"), "Weed mat": ("#eb6834", "^")}
    for k, pts in series.items():
        c, mk = style[k]
        ax.plot([p[0] for p in pts], [p[1] for p in pts], color=c, lw=2, marker=mk, ms=6, mec="white", mew=1.5)
        ax.annotate(f"{k}", (pts[-1][0], pts[-1][1]), xytext=(8, 0), textcoords="offset points", va="center", fontsize=10.5, color=INK)
    ax.set_xlim(-0.02, 1.38)
    ax.set_ylim(0, 60)
    ax.set_xticks([0, 0.2, 0.4, 0.6, 0.8, 1.0])
    ax.set_xlabel("Exposure")
    ax.set_ylabel("Reduction in occurrence probability (pp)")
    ax.grid(axis="y", color=GRID, lw=0.8)
    ax.tick_params(length=0)
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)
    save(fig, "fig4_effect_curve")
    # Fig. 6: calibration of the out-of-fold occurrence probability (run_ms_analyses → results_v4/ms)
    ms = os.path.join(SRC, "results_v4", "ms", "ms_analyses.json")
    if os.path.exists(ms):
        import json
        r = json.load(open(ms))["P2_P3"]
        b = r["calib_bins"]
        cal = r["fixed_P_calibration"]
        fig, ax = plt.subplots(figsize=(4.8, 4.6), facecolor="white")
        ax.plot([0, 1], [0, 1], color=GRID, lw=1.5, zorder=1)
        ax.plot([x["pred"] for x in b], [x["obs"] for x in b], color="#2a78d6", lw=2, marker="o", ms=8, mec="white", mew=1.5, zorder=3)
        for x in b:
            ax.annotate(f"n={x['n']}", (x["pred"], x["obs"]), xytext=(6, -12), textcoords="offset points", fontsize=9, color=INK2)
        ax.set_xlim(0, 0.8)
        ax.set_ylim(0, 0.8)
        ax.set_xlabel("Predicted occurrence probability (out-of-fold)")
        ax.set_ylabel("Observed occurrence rate")
        ax.text(0.03, 0.74, f"AUC {r['oof_auc']['fixed_P'][0]:.2f} · Brier {cal['brier']:.3f}\n"
                f"calibration slope {cal['slope']:.2f}", fontsize=10, color=INK, va="top")
        ax.grid(color=GRID, lw=0.8)
        ax.set_axisbelow(True)
        ax.tick_params(length=0)
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
        save(fig, "fig6_calibration")
    # copies of figures made earlier
    for src, dst in [("vuln_flow.svg", "fig1_flow.svg"), ("vuln_flow.png", "fig1_flow.png"),
                     ("scenario_by_last_year.svg", "fig3_scenarios.svg"), ("scenario_by_last_year.png", "fig3_scenarios.png")]:
        shutil.copy(os.path.join(SRC, src), os.path.join(OUT, dst))
    print("figures written to", OUT)


if __name__ == "__main__":
    main()
