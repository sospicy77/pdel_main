import sys; sys.path.insert(0,'.')
from spray26 import *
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
D=np.load('D26b.npy'); SAV=np.load('SAV26b.npy')
m=(SER=='M')&np.isfinite(D)
T=M5+M6+M7+M8; KEEP=T-SAV
fig,axs=plt.subplots(1,2,figsize=(12.6,5.4))

ax=axs[0]
mos=[5,6,7,8]; tot=[];sav=[]
for mo,v in ((5,M5),(6,M6),(7,M7),(8,M8)):
    a,b=MB[mo]; nd=b-a+1
    sv=np.array([0. if (np.isnan(v[i]) or v[i]==0 or np.isnan(D[i])) else (v[i] if D[i]>b else (0. if D[i]<=a else v[i]*(D[i]-a)/nd)) for i in range(N)])
    tot.append(np.sum(v[m])); sav.append(np.sum(sv[m]))
tot=np.array(tot); sav=np.array(sav); kep=tot-sav
x=np.arange(4)
ax.bar(x,kep,width=.62,color=C1,zorder=3,label='D_inoc 이후 — 유지')
ax.bar(x,sav,width=.62,bottom=kep+2,color=C2,zorder=3,label='D_inoc 이전 — 절감 가능')
for i in range(4):
    if sav[i]>8: ax.text(i,kep[i]+2+sav[i]/2,'%.0f'%sav[i],ha='center',va='center',color='white',fontsize=11,fontweight='bold',zorder=4)
    if kep[i]>8: ax.text(i,kep[i]/2,'%.0f'%kep[i],ha='center',va='center',color='white',fontsize=11,fontweight='bold',zorder=4)
    ax.text(i,kep[i]+sav[i]+16,'%.0f%%'%(100*sav[i]/tot[i]) if tot[i] else '',ha='center',fontsize=10.5,color=C2)
ax.set_xticks(x); ax.set_xticklabels(['5월','6월','7월','8월'],fontsize=11.5)
ax.set_ylabel('M계열 109농가 살포 합계  (회)',fontsize=11)
ax.set_ylim(0,420)
ax.set_title('① 절감은 5·6월에 집중된다\n전체 846회 → 403회  (443회, 52% 절감)',fontsize=12.5,pad=12,color=TXT)
ax.grid(axis='y',color='#ededed',lw=.8); ax.set_axisbelow(True)
for s in ('top','right'): ax.spines[s].set_visible(False)
ax.legend(frameon=False,fontsize=10.5,loc='upper left')

ax=axs[1]
bins=np.arange(-.5,16.5,1)
ax.hist(T[m],bins=bins,color=C2,alpha=.85,zorder=3,label='기존  (중앙 8.0회)')
ax.hist(KEEP[m],bins=bins,color=C1,alpha=.85,zorder=4,label='D_inoc 이후만  (중앙 3.4회)')
ax.axvline(np.median(T[m]),color=C2,lw=1.6,ls='--',zorder=5)
ax.axvline(np.median(KEEP[m]),color=C1,lw=1.6,ls='--',zorder=5)
ax.annotate('',xy=(np.median(KEEP[m]),26),xytext=(np.median(T[m]),26),
            arrowprops=dict(arrowstyle='->',color=TXT,lw=1.6),zorder=6)
ax.text((np.median(T[m])+np.median(KEEP[m]))/2,27.4,'-4.6회',ha='center',fontsize=11,color=TXT,fontweight='bold')
ax.set_xlabel('농가당 살포횟수  (회)',fontsize=11)
ax.set_ylabel('농가 수',fontsize=11)
ax.set_xlim(-.5,16); ax.set_ylim(0,31)
ax.set_title('② 농가당 4~5회가 줄어든다\n농가별 절감률 중앙 53%',fontsize=12.5,pad=12,color=TXT)
ax.grid(axis='y',color='#ededed',lw=.8); ax.set_axisbelow(True)
for s in ('top','right'): ax.spines[s].set_visible(False)
ax.legend(frameon=False,fontsize=10.5,loc='upper right')

fig.suptitle('접종원 가용일 이후에만 방제했다면 — 2026년 M계열 109농가 (Y25M032 계열 제외, 14일창)',
             fontsize=13,y=.985,color=TXT)
fig.text(.5,.028,'5~6월 살포는 초발일·피해도·발생여부 어느 것과도 관계가 없었다 (|ρ| ≤ 0.08, p ≥ 0.60). 접종원 가용일은 초발 기록이 있는 42농가 전부를 앞섰다.',
         ha='center',fontsize=10,color=SEC)
fig.tight_layout(rect=[0,.055,1,.945])
OUT='/home/user/pdel_main/Pepper anthracnose model/plot_2026_방제절감.png'
fig.savefig(OUT,dpi=165); print('saved',OUT)
