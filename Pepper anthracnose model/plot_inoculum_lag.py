import sys; sys.path.insert(0,'.')
from inoc2 import *
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
for p in fm.findSystemFonts():
    if 'NanumGothic' in p and 'Bold' not in p and 'Extra' not in p and 'Coding' not in p:
        fm.fontManager.addfont(p); break
plt.rcParams.update({'font.family':'NanumGothic','axes.unicode_minus':False,
    'font.size':11,'axes.edgecolor':'#cfcfcf','axes.linewidth':.9,
    'figure.facecolor':'white','axes.facecolor':'white'})
C1,C2='#257de0','#f47230'; TXT='#191919'; SEC='#666666'
VS=['제초매트','연작','작년_탄저발생']
LB=['제초매트','연작','작년 탄저발생']
fig,axs=plt.subplots(1,3,figsize=(11.2,4.3),sharey=True)
rng=np.random.default_rng(3)
for ax,k,lb in zip(axs,VS,LB):
    v=VARS[k]
    for g in (0,1):
        m=EV&(v==g)
        x=g+rng.uniform(-.12,.12,m.sum())
        for yy,xx,i in zip(LAG[m],x,np.flatnonzero(m)):
            ax.scatter(xx,yy,s=58,c=(C1 if YR[i]==2025 else C2),
                       marker=('o' if YR[i]==2025 else '^'),
                       edgecolors='white',linewidths=1.3,zorder=3)
        if m.sum():
            ax.plot([g-.26,g+.26],[LAG[m].mean()]*2,color=TXT,lw=2,zorder=4)
            ax.text(g+.30,LAG[m].mean(),'%.1f'%LAG[m].mean(),va='center',
                    fontsize=10.5,color=TXT,fontweight='bold')
    m0=EV&(v==0); m1=EV&(v==1)
    d=LAG[m1].mean()-LAG[m0].mean()
    from scipy.stats import mannwhitneyu
    p=mannwhitneyu(LAG[m0],LAG[m1]).pvalue
    ax.set_title('%s\n차이 %+.1f일   p = %.2f'%(lb,d,p),fontsize=12,pad=11,color=TXT)
    ax.set_xticks([0,1]); ax.set_xticklabels(['없음 / 아니오 (n=%d)'%m0.sum(),'있음 / 예 (n=%d)'%m1.sum()],fontsize=10)
    ax.set_xlim(-.55,1.62); ax.grid(axis='y',color='#ececec',lw=.8); ax.set_axisbelow(True)
    for s in ('top','right'): ax.spines[s].set_visible(False)
axs[0].set_ylabel('접종원 가용일부터 초발까지 경과일  (일)',fontsize=11)
axs[0].set_ylim(0,47)
from matplotlib.lines import Line2D
fig.legend(handles=[Line2D([],[],marker='o',ls='',color=C1,mec='white',mew=1.3,ms=9,label='2025'),
                    Line2D([],[],marker='^',ls='',color=C2,mec='white',mew=1.3,ms=9,label='2026'),
                    Line2D([],[],color=TXT,lw=2,label='군 평균')],
           loc='lower center',ncol=3,frameon=False,fontsize=10.5,bbox_to_anchor=(.5,-.005))
fig.suptitle('접종원 관련 설문 변수와 초발 지연 — 고추탄저병 무방제 실험구 (저항성 품종 제외, 사건 18지점)',
             fontsize=13,y=.985,color=TXT)
fig.text(.5,.068,'어느 변수도 두 군을 나누지 못한다. 제초매트는 부호가 가설과 반대다(매트가 있으면 오히려 이르다).',
         ha='center',fontsize=10,color=SEC)
fig.tight_layout(rect=[0,.105,1,.955])
OUT='/home/user/pdel_main/Pepper anthracnose model/plot_접종원변수_초발지연.png'
fig.savefig(OUT,dpi=170); print('saved',OUT)
