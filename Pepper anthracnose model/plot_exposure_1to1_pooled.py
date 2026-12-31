import sys; sys.path.insert(0,'.')
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
import common2 as C
from common2 import *
from scipy.stats import spearmanr
for f in font_manager.findSystemFonts():
    if "NanumGothic" in f: font_manager.fontManager.addfont(f)
plt.rcParams["font.family"]="NanumGothic"; plt.rcParams["axes.unicode_minus"]=False

base=dict(rh_on=90.,use_rain=True,rain_ext=0,model="linear",P=10.,temp_mode="hourly",
          ir_num="binary",dry_reset=6,rain_reset=np.nan,temp_range=(20.,33.))
res=run_all(base)
x2=np.array([C.aggregate(r,"0510-0815","nHoursOverT",0.8) for r in res])   # v2 특징
p2=fitlink(x2,Y,p0=(420.,8.)); y2=weib(x2,*p2)
y3=np.load('yh_v3.npy')

SURF="#ffffff"; INK="#191919"; INK2="#666666"; GRID="#e7e7e7"; AXIS="#c2c2c2"
S1="#257de0"; S2="#f47230"
m25=YEAR==2025; m26=YEAR==2026

fig=plt.figure(figsize=(11.2,6.6),dpi=200); fig.patch.set_facecolor(SURF)
fig.text(0.042,0.965,"2025+2026 통합 보정 — 단일 링크로 두 해를 함께 적합",
         color=INK,fontsize=15,va="top",ha="left",fontweight="semibold")
fig.text(0.042,0.922,"265개 지점-연도 · 회색 대각선 1:1, 띠는 ±0.1",
         color=INK2,fontsize=10.5,va="top",ha="left")

def panel(rect,yv,title,sub):
    ax=fig.add_axes(rect); ax.set_facecolor(SURF)
    t=np.array([-0.05,1.05])
    ax.fill_between(t,t-0.1,t+0.1,color="#f4f4f4",zorder=0,lw=0)
    ax.plot(t,t,color=AXIS,lw=2,zorder=1,solid_capstyle="round")
    ax.scatter(Y[m25],yv[m25],s=42,c=S1,marker="o",edgecolors=SURF,lw=1.5,zorder=3,
               label=f"2025  (n={m25.sum()})")
    ax.scatter(Y[m26],yv[m26],s=52,c=S2,marker="^",edgecolors=SURF,lw=1.5,zorder=4,
               label=f"2026  (n={m26.sum()})")
    ax.set_xlim(-0.05,1.05); ax.set_ylim(-0.05,1.05); ax.set_aspect("equal")
    ax.set_xticks(np.arange(0,1.01,.2)); ax.set_yticks(np.arange(0,1.01,.2))
    ax.grid(True,color=GRID,lw=.8,zorder=0)
    for k in ("top","right"): ax.spines[k].set_visible(False)
    for k in ("left","bottom"): ax.spines[k].set_color(AXIS); ax.spines[k].set_linewidth(1)
    ax.tick_params(colors=INK2,labelsize=9.5,length=0)
    ax.set_xlabel("기존 노출값 (관측)",color=INK2,fontsize=10.5,labelpad=8)
    ax.set_title(title,color=INK,fontsize=12,pad=10,loc="left")
    ax.text(.035,.965,"%s\n통합 R² = %.3f\n2025 %.3f · 2026 %.3f\nRMSE = %.3f"%(
            sub,R2(Y,yv),R2(Y[m25],yv[m25]),R2(Y[m26],yv[m26]),np.sqrt(((yv-Y)**2).mean())),
            transform=ax.transAxes,va="top",ha="left",fontsize=9.5,color=INK,linespacing=1.6,
            bbox=dict(boxstyle="round,pad=0.45",fc=SURF,ec="#e0e0e0",lw=1),zorder=6)
    return ax

a=panel([0.075,0.09,0.39,0.74],y2,"A. v2 특징 + 통합 링크","x = 5/10~8/15 ACCIR>0.8 시간수")
a.set_ylabel("모형 노출값",color=INK2,fontsize=10.5,labelpad=8)
b=panel([0.565,0.09,0.39,0.74],y3,"B. v3 특징 + 통합 링크","x = 7/1~8/15 ACCIR>0.45 구간 IR합")
b.legend(loc="lower right",frameon=False,fontsize=10,labelcolor=INK2,
         handletextpad=0.5,borderpad=0.9,labelspacing=0.5)
OUT='/home/user/pdel_main/Pepper anthracnose model/plot_노출값_1to1_통합.png'
fig.savefig(OUT,facecolor=SURF); print("saved",OUT)
print("A R2 %.4f (2025 %.4f, 2026 %.4f) | B R2 %.4f (2025 %.4f, 2026 %.4f)"%(
  R2(Y,y2),R2(Y[m25],y2[m25]),R2(Y[m26],y2[m26]),R2(Y,y3),R2(Y[m25],y3[m25]),R2(Y[m26],y3[m26])))
