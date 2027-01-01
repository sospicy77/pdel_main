import sys; sys.path.insert(0,'.')
from fullset import *
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
for p in fm.findSystemFonts():
    if 'NanumGothic' in p and 'Bold' not in p and 'Extra' not in p and 'Coding' not in p:
        fm.fontManager.addfont(p); break
plt.rcParams.update({'font.family':'NanumGothic','axes.unicode_minus':False,'font.size':11,
    'axes.edgecolor':'#cfcfcf','axes.linewidth':.9,'figure.facecolor':'white','axes.facecolor':'white'})
C1,C2='#257de0','#f47230'; TXT='#191919'; SEC='#666666'
D=np.load('D21.npy'); FW=np.load('FW.npy')
fig=plt.figure(figsize=(12.4,8.9))
gs=fig.add_gridspec(2,2,height_ratios=[1.62,1],hspace=.78,wspace=.12)
axs=[fig.add_subplot(gs[0,0]),fig.add_subplot(gs[0,1])]
axd=fig.add_subplot(gs[1,:])
LO,HI=168,238
for ax,(X,ttl,sub) in zip(axs,[
    (D,'① 접종원 가용일 D_inoc','위반 0/101 · 최소 여유 4일 · 중앙 28일'),
    (FW,'② 첫 AIR > 3 경보','예고 성공 87/101 (86%) · 여유≥7일 77%')]):
    ax.fill_between([LO,HI],[LO,HI],[HI,HI],color='#f47230',alpha=.055,zorder=0)
    ax.plot([LO,HI],[LO,HI],color='#8a8a8a',lw=1.4,zorder=2)
    ax.plot([LO,HI],[LO-7,HI-7],color='#8a8a8a',lw=1,ls='--',zorder=2)
    for yv,c,mk,lb in ((2025,C1,'o','2025'),(2026,C2,'^','2026')):
        m=(YR==yv)&np.isfinite(X)
        ax.scatter(ONSET[m],X[m],s=46,c=c,marker=mk,alpha=.78,
                   edgecolors='white',linewidths=.9,zorder=3)
    nm=np.isnan(X)
    if nm.sum():
        ax.scatter(ONSET[nm],np.full(nm.sum(),LO+3.0),s=60,facecolors='none',
                   edgecolors=[C1 if y==2025 else C2 for y in YR[nm]],linewidths=1.6,zorder=3)
        ax.axhline(LO+5.6,color='#bdbdbd',lw=.9,ls=':',zorder=1)
        ax.text(HI-1.5,LO+3.0,'경보 미발동 %d'%nm.sum(),ha='right',va='center',fontsize=10,color=SEC)
    viol=np.isfinite(X)&(X>ONSET)
    ax.set_title('%s\n%s'%(ttl,sub),fontsize=12.5,pad=12,color=TXT)
    ax.set_xlim(LO,HI); ax.set_ylim(LO,HI); ax.set_aspect('equal')
    ax.grid(color='#ededed',lw=.8); ax.set_axisbelow(True)
    for s in ('top','right'): ax.spines[s].set_visible(False)
    ax.set_xlabel('관측 초발일  (DOY)',fontsize=11)
    t=np.arange(170,238,10)
    ax.set_xticks(t); ax.set_yticks(t)
    import datetime
    ax.set_xticklabels(['%d\n%s'%(d,(datetime.date(2025,1,1)+datetime.timedelta(int(d)-1)).strftime('%m/%d')) for d in t],fontsize=9.5)
axs[1].set_yticklabels([])
axs[0].set_ylabel('모형 산출일  (DOY)',fontsize=11)
axs[0].text(180,233,'이 영역 = 모형이 초발보다 늦음 (실패)',fontsize=10,color='#c2551a')
axs[0].text(232,224,'1 : 1',fontsize=10,color=SEC,rotation=40,ha='right')
axs[1].text(233,216,'여유 7일',fontsize=9.5,color=SEC,rotation=40,ha='right')
from matplotlib.lines import Line2D
# --- delta panel ---
lead=ONSET-D; wl=ONSET-FW
dl=np.arange(0,15)
v_sym=[100*np.mean(lead-d<0) for d in dl]
v_i5 =[100*np.mean(lead-d-5<0) for d in dl]
v_i7 =[100*np.mean(lead-d-7<0) for d in dl]
w_ok =[100*np.mean(np.nan_to_num(wl-d,nan=-99)>=0) for d in dl]
axd.plot(dl,v_sym,color=C1,lw=2.2,marker='o',ms=4.5,label='D_inoc 이 증상일보다 늦음')
axd.plot(dl,v_i7,color=C1,lw=1.6,ls='--',marker='s',ms=4,alpha=.8,label='D_inoc 이 감염일보다 늦음 (잠복기 7일)')
axd.plot(dl,[100-x for x in w_ok],color=C2,lw=2.2,marker='^',ms=4.5,label='첫 경보가 증상일보다 늦거나 미발동')
axd.axvspan(3,7,color='#8a8a8a',alpha=.075,zorder=0)
axd.text(5,58,'현실적 δ 범위',ha='center',fontsize=10,color=SEC)
axd.axhline(5,color='#bdbdbd',lw=.9,ls=':')
axd.text(14.3,5,'5%',va='center',fontsize=9.5,color=SEC)
axd.set_xlabel('보고 지연 δ  —  발견일이 실제보다 늦은 일수  (일)',fontsize=11)
axd.set_ylabel('실패 비율  (%)',fontsize=11)
axd.set_xlim(-.3,14.3); axd.set_ylim(-2,65); axd.set_xticks(dl)
axd.grid(color='#ededed',lw=.8); axd.set_axisbelow(True)
for sp in ('top','right'): axd.spines[sp].set_visible(False)
axd.legend(frameon=False,fontsize=10,loc='upper left')
axd.set_title('보고 지연에 대한 민감도 — 농가·조사자가 병반을 본 날은 실제 초발보다 며칠 뒤다',
              fontsize=12,pad=10,color=TXT,loc='left')
fig.legend(handles=[Line2D([],[],marker='o',ls='',color=C1,mec='white',ms=8.5,label='2025 (n=43)'),
                    Line2D([],[],marker='^',ls='',color=C2,mec='white',ms=8.5,label='2026 (n=58)'),
                    Line2D([],[],marker='o',ls='',mfc='none',mec='#8a8a8a',ms=8.5,label='경보 미발동')],
           loc='lower center',ncol=3,frameon=False,fontsize=10.5,bbox_to_anchor=(.5,.322))
fig.suptitle('모형 산출일 vs 관측 초발일 — 2025·2026 초발 기록이 있는 전체 101 지점 (M·O 계열, 저항성 품종 포함)',
             fontsize=13,y=.972,color=TXT)
fig.text(.5,.420,'점이 1:1 선 아래에 있으면 모형이 초발을 앞서 알렸다는 뜻이다. M계열은 방제 포장이라 초발이 늦춰져 여유가 부풀려져 있다.',
         ha='center',fontsize=10,color=SEC)
fig.subplots_adjust(top=.895,bottom=.072,left=.075,right=.975)
OUT='/home/user/pdel_main/Pepper anthracnose model/plot_전체101_예고검증_delta.png'
fig.savefig(OUT,dpi=165); print('saved',OUT)
