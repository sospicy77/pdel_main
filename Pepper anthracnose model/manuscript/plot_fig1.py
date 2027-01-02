import json, sys, numpy as np
sys.path.insert(0, '/home/user/pdel_main/Pepper anthracnose model/manuscript')
from figstyle import *
apply()
import matplotlib.pyplot as plt

d = json.load(open('/tmp/claude-0/s/178966571559/scratchpad/fin.json'))
fig, axs = plt.subplots(1, 2, figsize=(19.0, 8.4))

# ── (A) D_inoc 분포 ─────────────────────────────────────────────────────────
ax = axs[0]
a = np.array(d['dinoc_2025']['vals']); b = np.array(d['dinoc_2026']['vals'])
bins = np.arange(170.5, 206.5, 2)
ax.hist(a, bins=bins, color=C1, alpha=.85, zorder=3, label='2025  (n = %d)' % len(a))
ax.hist(b, bins=bins, color=C2, alpha=.78, zorder=3, label='2026  (n = %d)' % len(b))
ma, mb = np.median(a), np.median(b)
for v, c in ((ma, C1), (mb, C2)):
    ax.axvline(v, color=c, lw=2.6, ls='--', zorder=4)

# 연도 간 이동만 표시 — 나머지 설명은 caption
ax.annotate('', xy=(mb, 65), xytext=(ma, 65),
            arrowprops=dict(arrowstyle='->', color=TXT, lw=2.2), zorder=6)
ax.text((ma + mb) / 2, 66.5, '+8 d', ha='center', fontsize=FS_BASE + 2,
        color=TXT, fontweight='bold')

ax.set_xlabel('$D_{inoc}$  (day of year)')
ax.set_ylabel('Number of sites')
ax.set_xlim(170, 206); ax.set_ylim(0, 70)
ax.set_xticks([170, 180, 190, 200])
panel(ax, 'A', (*[list(x) for x in zip(*[(h, l) for h, l in
      zip(*ax.get_legend_handles_labels())])],), ncol=2)

# ── (B) 고정 달력일 대비 ────────────────────────────────────────────────────
ax = axs[1]
cv = d['curve']; m = d['model']
reqs = np.arange(0, 11)
best = []
for r in reqs:
    c = [x for x in cv if x['minlead'] >= r]
    best.append(max(c, key=lambda x: x['save']) if c else None)
xs = [r for r, bb in zip(reqs, best) if bb]
ys = [bb['save'] for bb in best if bb]
ax.plot(xs, ys, color=CG, lw=3.0, zorder=3, marker='o', ms=9,
        label='fixed calendar date')
ax.scatter([4], [44.3], s=300, marker='D', color=CP, zorder=5,
           edgecolors='white', linewidths=1.8, label='thermal only')
ax.scatter([m['minlead']], [m['save']], s=800, marker='*', color=C2, zorder=6,
           edgecolors='white', linewidths=2.0, label='full rule')

same = [x for x in cv if x['minlead'] >= m['minlead']]
sv = max(same, key=lambda x: x['save'])['save']
ax.annotate('', xy=(m['minlead'], m['save'] - .4), xytext=(m['minlead'], sv + .4),
            arrowprops=dict(arrowstyle='<->', color=TXT, lw=2.2), zorder=7)
ax.text(m['minlead'] + .35, (m['save'] + sv) / 2,
        '+%.1f points' % (m['save'] - sv), fontsize=FS_BASE + 1,
        color=TXT, fontweight='bold', va='center')

ax.set_xlabel('Required margin before onset  (days)')
ax.set_ylabel('Applications saved  (%)')
ax.set_xlim(-.6, 10.6); ax.set_ylim(34, 58)
ax.set_xticks([0, 2, 4, 6, 8, 10])
panel(ax, 'B', (*[list(x) for x in zip(*[(h, l) for h, l in
      zip(*ax.get_legend_handles_labels())])],), ncol=3)

tidy(axs[:1], grid='y'); tidy(axs[1:], grid='both')
fig.tight_layout()
fig.subplots_adjust(wspace=.26, top=.86)
fig.savefig(OUT + 'Fig1.png', dpi=300)
print('Fig1')
