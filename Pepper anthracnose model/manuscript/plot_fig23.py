import json, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import spearmanr, mannwhitneyu, fisher_exact
d=json.load(open('/tmp/claude-0/s/178966571559/scratchpad/msdata.json'))
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10.5,'axes.edgecolor':'#cfcfcf',
  'axes.linewidth':.9,'figure.facecolor':'white','axes.facecolor':'white'})
C1,C2='#257de0','#f47230'; TXT='#191919'; SEC='#6b6b6b'
OUT='/home/user/pdel_main/Pepper anthracnose model/manuscript/'

# ---------- Fig 2 ----------
fig,axs=plt.subplots(1,2,figsize=(11.6,4.8))
ax=axs[0]
mo=[5,6,7,8]; tot=np.array([d['monthly'][str(m)]['total'] for m in mo])
sav=np.array([d['monthly'][str(m)]['saved'] for m in mo]); kep=tot-sav
x=np.arange(4)
ax.bar(x,kep,width=.6,color=C1,zorder=3,label='After $D_{inoc}$ — retained')
ax.bar(x,sav,width=.6,bottom=kep+3,color=C2,zorder=3,label='Before $D_{inoc}$ — avoidable')
for i in range(4):
    if sav[i]>10: ax.text(i,kep[i]+3+sav[i]/2,'%.0f'%sav[i],ha='center',va='center',color='white',fontsize=11,fontweight='bold',zorder=4)
    if kep[i]>10: ax.text(i,kep[i]/2,'%.0f'%kep[i],ha='center',va='center',color='white',fontsize=11,fontweight='bold',zorder=4)
    ax.text(i,kep[i]+sav[i]+18,'%.0f%%'%(100*sav[i]/tot[i]),ha='center',fontsize=10.5,color=C2,fontweight='bold')
ax.set_xticks(x); ax.set_xticklabels(['May','June','July','August'])
ax.set_ylabel('Applications across 109 farms')
ax.set_ylim(0,430)
ax.set_title('(A)  Avoidable sprays are almost all in May and June',loc='left',fontsize=11.5,pad=10,color=TXT)
ax.legend(frameon=False,fontsize=10,loc='upper left')
ax.grid(axis='y',color='#ededed',lw=.8); ax.set_axisbelow(True)
for s in ('top','right'): ax.spines[s].set_visible(False)

ax=axs[1]
T=np.array(d['perfarm']['total']); K=np.array(d['perfarm']['kept'])
bins=np.arange(-.5,16.5,1)
ax.hist(T,bins=bins,color=C2,alpha=.8,zorder=3,label='As sprayed   (median 8.0)')
ax.hist(K,bins=bins,color=C1,alpha=.8,zorder=4,label='From $D_{inoc}$   (median %.1f)'%np.median(K))
ax.axvline(np.median(T),color=C2,lw=1.7,ls='--',zorder=5)
ax.axvline(np.median(K),color=C1,lw=1.7,ls='--',zorder=5)
ax.annotate('',xy=(np.median(K),27),xytext=(np.median(T),27),arrowprops=dict(arrowstyle='->',color=TXT,lw=1.5),zorder=6)
ax.text((np.median(T)+np.median(K))/2,28.4,'-%.1f per farm'%(np.median(T)-np.median(K)),ha='center',fontsize=10.5,color=TXT,fontweight='bold')
ax.set_xlabel('Applications per farm'); ax.set_ylabel('Number of farms')
ax.set_xlim(-.5,16); ax.set_ylim(0,33)
ax.set_title('(B)  Every farm but one would spray less',loc='left',fontsize=11.5,pad=10,color=TXT)
ax.legend(frameon=False,fontsize=10,loc='upper right')
ax.grid(axis='y',color='#ededed',lw=.8); ax.set_axisbelow(True)
for s in ('top','right'): ax.spines[s].set_visible(False)
fig.tight_layout(); fig.savefig(OUT+'Fig2.png',dpi=300); print('Fig2 saved')

# ---------- Fig 3 ----------
E=np.array(d['early']['early']); SEV=np.array(d['early']['sev']); LAB=np.array(d['early']['lab'])
Ee=np.array(d['early']['early_ev']); ON=np.array(d['early']['onset_ev'])
fig,axs=plt.subplots(1,3,figsize=(13.4,4.5))
rng=np.random.default_rng(7)
ax=axs[0]
ax.scatter(E+rng.uniform(-.14,.14,len(E)),SEV,s=40,color=C1,alpha=.6,edgecolors='white',linewidths=.7,zorder=3)
r,p=spearmanr(E,SEV)
ax.set_xlabel('May–June applications'); ax.set_ylabel('Fruit severity at 15 August')
ax.set_title('(A)  Severity\n$\\rho$ = %+.3f,  P = %.2f,  n = %d'%(r,p,len(E)),loc='left',fontsize=11,pad=10,color=TXT)
ax.set_ylim(-.03,.72)
ax=axs[1]
ax.scatter(Ee+rng.uniform(-.14,.14,len(Ee)),ON,s=46,color=C1,alpha=.65,edgecolors='white',linewidths=.7,zorder=3)
r2,p2=spearmanr(Ee,ON)
ax.set_xlabel('May–June applications'); ax.set_ylabel('Observed onset  (day of year)')
ax.set_title('(B)  Onset date\n$\\rho$ = %+.3f,  P = %.2f,  n = %d'%(r2,p2,len(Ee)),loc='left',fontsize=11,pad=10,color=TXT)
ax=axs[2]
q=np.percentile(E,[33.3,66.7]); g=[E<=q[0],(E>q[0])&(E<=q[1]),E>q[1]]
rate=[100*LAB[k].mean() for k in g]; ns=[int(k.sum()) for k in g]
bars=ax.bar(range(3),rate,width=.58,color=[C1,C1,C1],zorder=3)
for i,(b,n_) in enumerate(zip(bars,ns)):
    ax.text(i,rate[i]+2.2,'%.0f%%'%rate[i],ha='center',fontsize=11,color=TXT,fontweight='bold')
    ax.text(i,2.5,'n = %d'%n_,ha='center',fontsize=9.5,color='white')
pf=fisher_exact([[int(LAB[g[0]].sum()),int(g[0].sum()-LAB[g[0]].sum())],
                 [int(LAB[g[2]].sum()),int(g[2].sum()-LAB[g[2]].sum())]])[1]
ax.set_xticks(range(3)); ax.set_xticklabels(['lowest\n(≤%.0f)'%q[0],'middle','highest\n(>%.0f)'%q[1]])
ax.set_xlabel('May–June applications, tertiles'); ax.set_ylabel('Farms with anthracnose  (%)')
ax.set_title('(C)  Occurrence\nlowest vs highest,  P = %.2f (Fisher)'%pf,loc='left',fontsize=11,pad=10,color=TXT)
ax.set_ylim(0,62)
for ax in axs:
    ax.grid(color='#ededed',lw=.8); ax.set_axisbelow(True)
    for s in ('top','right'): ax.spines[s].set_visible(False)
fig.suptitle('Early-season applications show no relationship with any disease outcome  (2026, 109 sprayed farms)',
             fontsize=12,y=.995,color=TXT)
fig.tight_layout(rect=[0,0,1,.955]); fig.savefig(OUT+'Fig3.png',dpi=300); print('Fig3 saved')
