"""논문 그림 공통 스타일.

규칙
  1. 패널 문자는 (A), (B) … 만 쓴다. 패널 제목은 figure caption 에 넣는다.
  2. 글꼴은 Arial. 기본 크기는 이전(10.5pt) 대비 1.5 배.
  3. 범례는 축 영역 바깥 윗줄에 둔다 — 자료점과 겹칠 수 없다.
  4. 눈금과 축제목은 이전 대비 2 배.
  5. 패널 안 주석은 최소로. 설명은 caption 이 맡는다.
"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BASE = 10.5                  # 이전 기본 크기
FS_BASE   = round(BASE * 1.5)    # 16  본문·주석
FS_AXIS   = round(BASE * 2.0)    # 21  축제목·눈금
FS_PANEL  = 24                   # (A), (B) …
FS_LEGEND = FS_BASE
FS_NOTE   = FS_BASE - 1

C1, C2 = '#257de0', '#f47230'     # 2025 / 2026
CG     = '#9a9a9a'                # 달력 기준선
CP     = '#8a6bbf'                # 열시간 단독
TXT, SEC = '#191919', '#6b6b6b'
OUT = '/home/user/pdel_main/Pepper anthracnose model/manuscript/'


def apply():
    plt.rcParams.update({
        'font.family'     : 'Arial',
        'font.size'       : FS_BASE,
        'axes.labelsize'  : FS_AXIS,
        'xtick.labelsize' : FS_AXIS,
        'ytick.labelsize' : FS_AXIS,
        'legend.fontsize' : FS_LEGEND,
        'axes.edgecolor'  : '#cfcfcf',
        'axes.linewidth'  : 1.2,
        'xtick.major.width': 1.2,
        'ytick.major.width': 1.2,
        'xtick.major.size': 6,
        'ytick.major.size': 6,
        'figure.facecolor': 'white',
        'axes.facecolor'  : 'white',
        'axes.labelpad'   : 12,
        'mathtext.fontset': 'custom',
        'mathtext.rm'     : 'Arial',
        'mathtext.it'     : 'Arial:italic',
        'mathtext.bf'     : 'Arial:bold',
        'mathtext.sf'     : 'Arial',
        'mathtext.tt'     : 'Liberation Mono',
        'mathtext.cal'    : 'Arial:italic',
        'mathtext.default': 'it',
    })


def panel(ax, letter, legend_handles=None, ncol=1, legend_x=1.0):
    """패널 문자를 축 위 왼쪽에, 범례를 같은 줄 오른쪽에 둔다 (자료와 분리)."""
    ax.set_title('(%s)' % letter, loc='left', fontsize=FS_PANEL,
                 pad=18, color=TXT, fontweight='bold')
    if legend_handles is not None:
        h, l = legend_handles
        ax.legend(h, l, frameon=False, ncol=ncol, loc='lower right',
                  bbox_to_anchor=(legend_x, 1.005), handletextpad=.5,
                  handlelength=1.6, columnspacing=1.2, borderaxespad=0)


def tidy(axs, grid='y'):
    for ax in axs:
        ax.set_axisbelow(True)
        for s in ('top', 'right'):
            ax.spines[s].set_visible(False)
        if grid:
            ax.grid(axis=grid, color='#ededed', lw=1.0) if grid in ('x', 'y') \
                else ax.grid(color='#ededed', lw=1.0)
