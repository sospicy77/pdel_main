"""Vulnerability scenarios by disease last year → line chart image (PNG + SVG).

Two panels (farms with / without anthracnose last year) on one shared y-axis; x = exposure levels E (set by the caller; default 0.2 / 0.6 / 0.9).
Current practice = neutral baseline with its 95% band; three improved-practice scenarios in categorical slots 1–3.
Values below are placeholders from an earlier run; manuscript/make_figures.py overwrites DATA, E and N_FARMS
from vulnerability.json before calling main().

Usage: python scenario_chart.py <output prefix>
"""
import math
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

E = [0.2, 0.6, 0.9]
N_FARMS = 136
TITLE = "Practices cut occurrence risk most where exposure is high"
DATA = {
    "Farms with anthracnose last year": {
        "Current practice": ([24.7, 39.2, 54.7], [(17.4, 36.5), (26.9, 52.1), (34.0, 72.2)]),
        "Spray ≤ 2 days before rain": [7.5, 13.9, 23.4],
        "Use weed mat": [18.1, 30.4, 44.9],
        "Both at best": [5.2, 9.7, 16.9],
    },
    "Farms without anthracnose last year": {
        "Current practice": ([22.1, 24.0, 24.7], [(13.0, 30.5), (14.8, 35.8), (15.4, 40.9)]),
        "Spray ≤ 2 days before rain": [6.5, 7.2, 7.5],
        "Use weed mat": [16.1, 17.6, 18.1],
        "Both at best": [4.5, 5.0, 5.2],
    },
}
# reference palette, light mode: neutral baseline + categorical slots 1–3 (validated)
INK, INK2, MUTED, GRID, SURF = "#0b0b0b", "#52514e", "#8a8984", "#e6e5e1", "#fcfcfb"
STYLE = {
    "Current practice": dict(color=INK2, marker="o"),
    "Spray ≤ 2 days before rain": dict(color="#2a78d6", marker="s"),
    "Use weed mat": dict(color="#eb6834", marker="^"),
    "Both at best": dict(color="#1baf7a", marker="D"),
}


def main(prefix):
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 12, "axes.edgecolor": GRID,
                         "axes.labelcolor": INK2, "xtick.color": INK2, "ytick.color": INK2})
    fig, axes = plt.subplots(1, 2, figsize=(14, 6.6), sharey=True, facecolor=SURF)
    for ax, (panel, series) in zip(axes, DATA.items()):
        ax.set_facecolor(SURF)
        cur = series["Current practice"][0]
        labels = []
        for name, vals in series.items():
            st = STYLE[name]
            if name == "Current practice":
                vals, ci = vals
                ax.fill_between(E, [c[0] for c in ci], [c[1] for c in ci], color=INK2, alpha=0.10, lw=0)
            # spray timing is drawn dashed on top: with its weight at 1 it can coincide with "Both at best"
            ax.plot(E, vals, color=st["color"], lw=2.4 if name == "Current practice" else 2,
                    zorder=4 if name.startswith("Spray") else 3, ls="--" if name.startswith("Spray") else "-",
                    marker=st["marker"], ms=8, mec=SURF, mew=2)
            txt = f"{name}  {vals[-1]:.1f}%" if name == "Current practice" else f"{name}  {vals[-1] - cur[-1]:+.1f} pp".replace("-", "−")
            labels.append([vals[-1], txt, name])
        # direct labels at the right end, spread so none sit closer than GAP
        labels.sort(key=lambda r: r[0])
        GAP = 4.6
        for i in range(1, len(labels)):
            labels[i][0] = max(labels[i][0], labels[i - 1][0] + GAP)
        for ly, txt, name in labels:
            ax.annotate(txt, (E[-1], series[name][0][-1] if name == "Current practice" else series[name][-1]),
                        xytext=(1.0, ly), textcoords=("data", "data"), va="center", fontsize=11.5, color=INK,
                        fontweight="bold" if name in ("Current practice", "Both at best") else "normal",
                        arrowprops=dict(arrowstyle="-", color=MUTED, lw=0.8, shrinkA=2, shrinkB=6))
        ax.set_title(panel, loc="left", fontsize=14, fontweight="bold", color=INK, pad=12)
        ax.set_xticks(E)
        ax.set_xticklabels([f"{E[0]:g}\n(low)"] + [f"{e:g}" for e in E[1:-1]] + [f"{E[-1]:g}\n(high)"])
        ax.set_xlim(E[0] - 0.06, E[-1] + 0.90)
        ax.set_xlabel("Exposure", fontsize=12)
        ax.grid(axis="y", color=GRID, lw=0.8)
        ax.tick_params(length=0)
        for s in ["top", "right", "left"]:
            ax.spines[s].set_visible(False)
    top = 20 * math.ceil(max(max(v[0][-1] if isinstance(v, tuple) else v[-1] for v in s.values()) for s in DATA.values()) / 20 + 0.25)
    top = max(top, max(max(c[1] for c in s["Current practice"][1]) for s in DATA.values()))
    top = 20 * math.ceil(top / 20)
    axes[0].set_ylim(0, top)
    axes[0].set_yticks(range(0, top + 1, 20))
    axes[0].set_yticklabels([f"{v}%" for v in range(0, top + 1, 20)])
    axes[0].set_ylabel("Probability of occurrence (incidence > 3%)", fontsize=12)
    fig.suptitle(TITLE,
                 x=0.02, ha="left", fontsize=15, fontweight="bold", color=INK, y=0.995)
    fig.text(0.02, 0.905, f"Mean predicted probability across {N_FARMS} farms with exposure fixed at each level (g-computation).\n"
             f"Labels give the change from current practice at exposure {E[-1]:g}. Shaded band: 95% interval for current practice.",
             fontsize=11, color=INK2)
    from matplotlib.lines import Line2D
    handles = [Line2D([], [], color=s["color"], marker=s["marker"], lw=2, ms=7, mec=SURF) for s in STYLE.values()]
    fig.legend(handles, list(STYLE), loc="upper left", bbox_to_anchor=(0.015, 0.875), ncol=4, frameon=False,
               fontsize=11, handlelength=2.2, columnspacing=1.6)
    fig.tight_layout(rect=(0, 0, 1, 0.84))
    fig.subplots_adjust(wspace=0.06)
    for ext in ("png", "svg"):
        fig.savefig(f"{prefix}.{ext}", dpi=300, facecolor=SURF)
    print("wrote", prefix)


if __name__ == "__main__":
    main(sys.argv[1])
