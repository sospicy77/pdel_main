import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from scipy.stats import spearmanr
from scipy.optimize import curve_fit
for f in font_manager.findSystemFonts():
    if "NanumGothic" in f: font_manager.fontManager.addfont(f)
plt.rcParams["font.family"]="NanumGothic"; plt.rcParams["axes.unicode_minus"]=False

h=np.load('h26.npy'); o=np.load('o26.npy'); s=np.load('s26.npy')
ok=~np.isnan(s); h,o,s=h[ok],o[ok],s[ok]
def weib(x,a,k): return 1-np.exp(-(np.maximum(x,1e-9)/a)**k)
p=curve_fit(weib,h,o,p0=[400.,8.],maxfev=400000)[0]; s2=weib(h,*p)
lo=o<=0.0100001; hi=o>=0.99999; mid=~lo&~hi

SURF="#ffffff"; INK="#191919"; INK2="#666666"; GRID="#e7e7e7"; AXIS="#c2c2c2"
S1="#257de0"; S2="#f47230"; S3="#00b894"

fig=plt.figure(figsize=(11.2,6.6),dpi=200); fig.patch.set_facecolor(SURF)
fig.text(0.042,0.965,"2026년 노출값 비교 — 기존 노출값 대비 v2 모형",color=INK,
         fontsize=15,va="top",ha="left",fontweight="semibold")
fig.text(0.042,0.922,"141개 지점 · 5/10~8/15 · 회색 대각선 1:1, 띠는 ±0.1",
         color=INK2,fontsize=10.5,va="top",ha="left")

def panel(rect,y,title,note):
    ax=fig.add_axes(rect); ax.set_facecolor(SURF)
    t=np.array([-0.05,1.05])
    ax.fill_between(t,t-0.1,t+0.1,color="#f4f4f4",zorder=0,lw=0)
    ax.plot(t,t,color=AXIS,lw=2,zorder=1,solid_capstyle="round")
    ax.scatter(o[mid],y[mid],s=42,c=S1,marker="o",edgecolors=SURF,lw=1.5,zorder=3,
               label=f"비포화  (n={mid.sum()})")
    ax.scatter(o[hi],y[hi],s=56,c=S2,marker="^",edgecolors=SURF,lw=1.5,zorder=4,
               label=f"상한 포화 1.0  (n={hi.sum()})")
    ax.scatter(o[lo],y[lo],s=56,c=S3,marker="v",edgecolors=SURF,lw=1.5,zorder=4,
               label=f"하한 포화 0.01  (n={lo.sum()})")
    ax.set_xlim(-0.05,1.05); ax.set_ylim(-0.05,1.05); ax.set_aspect("equal")
    ax.set_xticks(np.arange(0,1.01,.2)); ax.set_yticks(np.arange(0,1.01,.2))
    ax.grid(True,color=GRID,lw=.8,zorder=0)
    for k in ("top","right"): ax.spines[k].set_visible(False)
    for k in ("left","bottom"): ax.spines[k].set_color(AXIS); ax.spines[k].set_linewidth(1)
    ax.tick_params(colors=INK2,labelsize=9.5,length=0)
    ax.set_xlabel("기존 노출값 (관측)",color=INK2,fontsize=10.5,labelpad=8)
    ax.set_title(title,color=INK,fontsize=12,pad=10,loc="left")
    r2=1-((y-o)**2).sum()/((o-o.mean())**2).sum()
    ax.text(.035,.965,"%s\nSpearman ρ = %.3f\nR² = %.3f\nRMSE = %.3f"%(
            note,spearmanr(o,y).statistic,r2,np.sqrt(((y-o)**2).mean())),
            transform=ax.transAxes,va="top",ha="left",fontsize=9.5,color=INK,linespacing=1.6,
            bbox=dict(boxstyle="round,pad=0.45",fc=SURF,ec="#e0e0e0",lw=1),zorder=6)
    return ax

a=panel([0.075,0.09,0.39,0.74],s,"A. 2025 보정 링크 그대로 (s=450.2, k=9.71)","n = 141")
a.set_ylabel("새노출값 (v2 모형)",color=INK2,fontsize=10.5,labelpad=8)
a.text(.40,.70,"전 구간이 1:1 아래\n평균 -0.204 과소평가",color=INK2,fontsize=9.5,ha="left",va="center",
       linespacing=1.6)
b=panel([0.565,0.09,0.39,0.74],s2,"B. 2026 자료로 링크 재적합 (s=374.9, k=7.07)","n = 141")
b.legend(loc="lower right",frameon=False,fontsize=9.5,labelcolor=INK2,
         handletextpad=0.5,borderpad=0.8,labelspacing=0.5)
OUT='/home/user/pdel_main/Pepper anthracnose model/plot_노출값_1to1_2026.png'
fig.savefig(OUT,facecolor=SURF); print("saved",OUT)
print("A: ±0.1이내 %d/141 | B: %d/141"%((np.abs(s-o)<=.1).sum(),(np.abs(s2-o)<=.1).sum()))
