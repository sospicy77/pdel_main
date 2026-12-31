import openpyxl, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from scipy.stats import spearmanr

for f in font_manager.findSystemFonts():
    if "NanumGothic" in f: font_manager.fontManager.addfont(f)
plt.rcParams["font.family"]="NanumGothic"; plt.rcParams["axes.unicode_minus"]=False

XL='/home/user/pdel_main/Pepper anthracnose model/2025_고추탄저병_취약성평가_조사_데이터_v10_ReadyToAnalyze_v5_새노출값.xlsx'
ws=openpyxl.load_workbook(XL,data_only=True)['모델링_데이터셋']
obs=[];sim=[]
for r in range(2,ws.max_row+1):
    obs.append(ws.cell(r,55).value); sim.append(ws.cell(r,56).value)
obs=np.array(obs,float); sim=np.array(sim,float); sat=obs>=0.99999; n=len(obs)
r2=1-((sim-obs)**2).sum()/((obs-obs.mean())**2).sum()
rmse=float(np.sqrt(((sim-obs)**2).mean())); rho=spearmanr(obs,sim).statistic

SURF="#ffffff"; INK="#191919"; INK2="#666666"; GRID="#e7e7e7"; AXIS="#c2c2c2"
S1="#257de0"; S2="#f47230"

fig=plt.figure(figsize=(6.8,7.4),dpi=200); fig.patch.set_facecolor(SURF)
ax=fig.add_axes([0.135,0.085,0.825,0.775]); ax.set_facecolor(SURF)

fig.text(0.052,0.962,"기존 노출값 대비 v2 모형 노출값",color=INK,fontsize=15,
         va="top",ha="left",fontweight="semibold")
fig.text(0.052,0.922,"2025년 124개 지점 · 5/10~8/15 · 회색 대각선 1:1, 띠는 ±0.1",
         color=INK2,fontsize=10.5,va="top",ha="left")

t=np.array([-0.05,1.05])
ax.fill_between(t,t-0.1,t+0.1,color="#f4f4f4",zorder=0,lw=0)
ax.plot(t,t,color=AXIS,lw=2,zorder=1,solid_capstyle="round")

ax.scatter(obs[~sat],sim[~sat],s=46,c=S1,marker="o",edgecolors=SURF,linewidths=1.6,
           zorder=3,label=f"비포화  (n={int((~sat).sum())})")
ax.scatter(obs[sat],sim[sat],s=62,c=S2,marker="^",edgecolors=SURF,linewidths=1.6,
           zorder=4,label=f"관측 포화 y=1  (n={int(sat.sum())}, 중첩)")

ax.set_xlim(-0.05,1.05); ax.set_ylim(-0.05,1.05); ax.set_aspect("equal")
ax.set_xticks(np.arange(0,1.01,0.2)); ax.set_yticks(np.arange(0,1.01,0.2))
ax.grid(True,color=GRID,lw=0.8,zorder=0)
for s in ("top","right"): ax.spines[s].set_visible(False)
for s in ("left","bottom"): ax.spines[s].set_color(AXIS); ax.spines[s].set_linewidth(1)
ax.tick_params(colors=INK2,labelsize=10,length=0)
ax.set_xlabel("기존 노출값 (관측)",color=INK2,fontsize=11,labelpad=10)
ax.set_ylabel("새노출값 (pepperAnthracnoseRisk v2)",color=INK2,fontsize=11,labelpad=10)

ax.text(0.035,0.965,f"n = {n}\nSpearman ρ = {rho:.3f}\nR² = {r2:.3f}\nRMSE = {rmse:.3f}",
        transform=ax.transAxes,va="top",ha="left",fontsize=10.5,color=INK,linespacing=1.65,
        bbox=dict(boxstyle="round,pad=0.5",fc=SURF,ec="#e0e0e0",lw=1),zorder=6)
ax.text(0.06,0.78,"모형 과대평가",color=INK2,fontsize=10,ha="left",va="center")
ax.text(0.93,0.22,"모형 과소평가",color=INK2,fontsize=10,ha="right",va="center")
ax.legend(loc="lower right",frameon=False,fontsize=10.5,labelcolor=INK2,
          handletextpad=0.6,borderpad=1.0)

OUT='/home/user/pdel_main/Pepper anthracnose model/plot_노출값_1to1.png'
fig.savefig(OUT,facecolor=SURF)
print("saved",OUT)
print("±0.1 이내 %d/%d, 과대 %d, 과소 %d"%((np.abs(sim-obs)<=0.1).sum(),n,(sim>obs).sum(),(sim<obs).sum()))
