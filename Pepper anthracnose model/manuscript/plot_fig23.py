import json, sys, numpy as np
sys.path.insert(0, '/home/user/pdel_main/Pepper anthracnose model/manuscript')
from figstyle import *
apply()
import matplotlib.pyplot as plt
from scipy.stats import spearmanr, fisher_exact

d = json.load(open('/tmp/claude-0/s/178966571559/scratchpad/fin.json'))
NF = d['n']['save']


def leg(ax):
    return (*[list(x) for x in zip(*zip(*ax.get_legend_handles_labels()))],)


# ══════════════════ Figure 2 ══════════════════
fig, axs = plt.subplots(1, 2, figsize=(19.0, 8.4))

# ── (A) 월별 ───────────────────────────────────────────────────────────────
ax = axs[0]; mo = [5, 6, 7, 8]
tot = np.array([d['monthly'][str(m)]['total'] for m in mo])
sav = np.array([d['monthly'][str(m)]['saved'] for m in mo]); kep = tot - sav
x = np.arange(4)
ax.bar(x, kep, width=.62, color=C1, zorder=3, label='retained')
ax.bar(x, sav, width=.62, bottom=kep + 6, color=C2, zorder=3, label='avoidable')
for i in range(4):
    if sav[i] > 20:
        ax.text(i, kep[i] + 6 + sav[i] / 2, '%.0f' % sav[i], ha='center', va='center',
                color='white', fontsize=FS_BASE + 1, fontweight='bold', zorder=4)
    if kep[i] > 20:
        ax.text(i, kep[i] / 2, '%.0f' % kep[i], ha='center', va='center',
                color='white', fontsize=FS_BASE + 1, fontweight='bold', zorder=4)
    ax.text(i, kep[i] + sav[i] + 30, '%.0f%%' % (100 * sav[i] / tot[i]), ha='center',
            fontsize=FS_BASE + 1, color=C2, fontweight='bold')
ax.set_xticks(x); ax.set_xticklabels(['May', 'June', 'July', 'Aug\n1–15'])
ax.set_ylabel('Applications'); ax.set_ylim(0, 700)
panel(ax, 'A', leg(ax), ncol=2)

# ── (B) 농가별 ─────────────────────────────────────────────────────────────
ax = axs[1]
T = np.array(d['perfarm']['total']); K = np.array(d['perfarm']['kept'])
bins = np.arange(-.5, 17.5, 1)
mT, mK = np.median(T), np.median(K)
ax.hist(T, bins=bins, color=C2, alpha=.8, zorder=3, label='as sprayed')
ax.hist(K, bins=bins, color=C1, alpha=.8, zorder=4, label='from $D_{inoc}$')
ax.axvline(mT, color=C2, lw=2.6, ls='--', zorder=5)
ax.axvline(mK, color=C1, lw=2.6, ls='--', zorder=5)
ax.annotate('', xy=(mK, 48), xytext=(mT, 48),
            arrowprops=dict(arrowstyle='->', color=TXT, lw=2.2), zorder=6)
_t = ax.text((mT + mK) / 2, 50, '%.1f \u2190 %.1f' % (mK, mT), ha='center',
             fontsize=24, color=TXT, fontweight='bold')
# 글자가 두 점선 사이에 들어가는지 확인
fig.canvas.draw()
_bb = _t.get_window_extent().transformed(ax.transData.inverted())
print('   2B 라벨 x %.2f~%.2f / 점선 %.1f~%.1f -> %s'
      % (_bb.x0, _bb.x1, mK, mT, 'OK' if _bb.x0 >= mK and _bb.x1 <= mT else 'OVERFLOW'))
ax.set_xlabel('Applications per farm'); ax.set_ylabel('Number of farms')
ax.set_xlim(-.5, 17); ax.set_ylim(0, 58)
ax.set_xticks([0, 4, 8, 12, 16])
panel(ax, 'B', leg(ax), ncol=2)

tidy(axs, grid='y')
fig.tight_layout(); fig.subplots_adjust(wspace=.24, top=.88)
fig.savefig(OUT + 'Fig2.png', dpi=300); print('Fig2')

# ══════════════════ Figure 3 ══════════════════
E = np.array(d['early']['e']); SEV = np.array(d['early']['sev']); YRS = np.array(d['early']['yr'])
Eo = np.array(d['early']['eo']); ON = np.array(d['early']['on']); YRO = np.array(d['early']['yro'])
El = np.array(d['early']['el']); LAB = np.array(d['early']['lab'])
rng = np.random.default_rng(11)
fig, axs = plt.subplots(1, 3, figsize=(23.0, 8.2))

def stat(ax, s, xy=(.97, .96), ha='right', va='top'):
    ax.text(*xy, s, transform=ax.transAxes, ha=ha, va=va,
            fontsize=FS_NOTE, color=SEC, linespacing=1.5)

# ── (A) 피해도 ─────────────────────────────────────────────────────────────
ax = axs[0]
for y, c in ((2025, C1), (2026, C2)):
    m = YRS == y
    ax.scatter(E[m] + rng.uniform(-.17, .17, m.sum()), SEV[m], s=110, color=c, alpha=.62,
               edgecolors='white', linewidths=1.2, zorder=3, label='%d' % y)
r = spearmanr(E, SEV)
ax.set_xlabel('May–June applications'); ax.set_ylabel('Fruit severity, 15 Aug')
ax.set_ylim(-.03, .88); ax.set_xticks([0, 3, 6, 9, 12])
stat(ax, '$\\rho$ = %+.3f\nP = %.2f' % (r.statistic, r.pvalue))
panel(ax, 'A', leg(ax), ncol=2)

# ── (B) 초발일 ─────────────────────────────────────────────────────────────
ax = axs[1]
for y, c in ((2025, C1), (2026, C2)):
    m = YRO == y
    ax.scatter(Eo[m] + rng.uniform(-.17, .17, m.sum()), ON[m], s=110, color=c, alpha=.66,
               edgecolors='white', linewidths=1.2, zorder=3, label='%d' % y)
r2 = spearmanr(Eo, ON)
ax.set_xlabel('May–June applications'); ax.set_ylabel('Observed onset  (DOY)')
ax.set_ylim(183, 238); ax.set_xticks([0, 2, 4, 6, 8])
stat(ax, '$\\rho$ = %+.3f\nP = %.2f' % (r2.statistic, r2.pvalue))
panel(ax, 'B', leg(ax), ncol=2)

# ── (C) 발병 비율 ──────────────────────────────────────────────────────────
ax = axs[2]
q = np.percentile(El, [33.3, 66.7]); g = [El <= q[0], (El > q[0]) & (El <= q[1]), El > q[1]]
rate = [100 * LAB[k].mean() for k in g]; ns = [int(k.sum()) for k in g]
ax.bar(range(3), rate, width=.6, color=C1, zorder=3)
for i in range(3):
    ax.text(i, rate[i] + 2.6, '%.0f%%' % rate[i], ha='center',
            fontsize=FS_BASE + 1, color=TXT, fontweight='bold')
    ax.text(i, 3.2, 'n = %d' % ns[i], ha='center', fontsize=FS_NOTE, color='white')
pf = fisher_exact([[int(LAB[g[0]].sum()), ns[0] - int(LAB[g[0]].sum())],
                   [int(LAB[g[2]].sum()), ns[2] - int(LAB[g[2]].sum())]])[1]
ax.set_xticks(range(3)); ax.set_xticklabels(['lowest', 'middle', 'highest'])
ax.set_xlabel('May–June applications, tertiles')
ax.set_ylabel('Farms with anthracnose  (%)')
ax.set_ylim(0, 66)
stat(ax, 'P = %.2f' % pf)
panel(ax, 'C')

tidy(axs, grid='y')
fig.tight_layout(); fig.subplots_adjust(wspace=.30, top=.88)
fig.savefig(OUT + 'Fig3.png', dpi=300); print('Fig3')
