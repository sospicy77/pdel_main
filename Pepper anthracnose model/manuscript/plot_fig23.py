import json, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import spearmanr, fisher_exact
d=json.load(open('/tmp/claude-0/s/178966571559/scratchpad/fin.json'))
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10.5,'axes.edgecolor':'#cfcfcf',
  'axes.linewidth':.9,'figure.facecolor':'white','axes.facecolor':'white'})
C1,C2='#257de0','#f47230'; TXT='#191919'; SEC='#6b6b6b'
OUT='/home/user/pdel_main/Pepper anthracnose model/manuscript/'
NF=d['n']['save']; NA=d['n']['apps']

fig,axs=plt.subplots(1,2,figsize=(11.8,4.9))
ax=axs[0]; mo=[5,6,7,8]
tot=np.array([d['monthly'][str(m)]['total'] for m in mo])
sav=np.array([d['monthly'][str(m)]['saved'] for m in mo]); kep=tot-sav
x=np.arange(4)
ax.bar(x,kep,width=.6,color=C1,zorder=3,label='On or after $D_{inoc}$ — retained')
ax.bar(x,sav,width=.6,bottom=kep+5,color=C2,zorder=3,label='Before $D_{inoc}$ — avoidable')
for i in range(4):
    if sav[i]>15: ax.text(i,kep[i]+5+sav[i]/2,'%.0f'%sav[i],ha='center',va='center',color='white',fontsize=11.5,fontweight='bold',zorder=4)
    if kep[i]>15: ax.text(i,kep[i]/2,'%.0f'%kep[i],ha='center',va='center',color='white',fontsize=11.5,fontweight='bold',zorder=4)
    ax.text(i,kep[i]+sav[i]+28,'%.0f%%'%(100*sav[i]/tot[i]),ha='center',fontsize=10.5,color=C2,fontweight='bold')
ax.set_xticks(x); ax.set_xticklabels(['May','June','July','August\n(1-15)'])
ax.set_ylabel('Applications across %d farms'%NF); ax.set_ylim(0,700)
ax.set_title('(A)  Avoidable applications are almost all in May and June',loc='left',fontsize=11.5,pad=10,color=TXT)
ax.legend(frameon=False,fontsize=10,loc='upper left'); ax.grid(axis='y',color='#ededed',lw=.8)

ax=axs[1]
T=np.array(d['perfarm']['total']); K=np.array(d['perfarm']['kept'])
bins=np.arange(-.5,17.5,1)
ax.hist(T,bins=bins,color=C2,alpha=.8,zorder=3,label='As sprayed   (median %.1f)'%np.median(T))
ax.hist(K,bins=bins,color=C1,alpha=.8,zorder=4,label='From $D_{inoc}$   (median %.1f)'%np.median(K))
ax.axvline(np.median(T),color=C2,lw=1.7,ls='--',zorder=5)
ax.axvline(np.median(K),color=C1,lw=1.7,ls='--',zorder=5)
ax.annotate('',xy=(np.median(K),45),xytext=(np.median(T),45),arrowprops=dict(arrowstyle='->',color=TXT,lw=1.5),zorder=6)
ax.text((np.median(T)+np.median(K))/2,47,'-%.1f per farm'%(np.median(T)-np.median(K)),ha='center',
        fontsize=10.5,color=TXT,fontweight='bold')
ax.set_xlabel('Applications per farm'); ax.set_ylabel('Number of farms')
ax.set_xlim(-.5,17); ax.set_ylim(0,55)
ax.set_title('(B)  Fewer applications at almost every farm',loc='left',fontsize=11.5,pad=10,color=TXT)
ax.legend(frameon=False,fontsize=10,loc='upper right'); ax.grid(axis='y',color='#ededed',lw=.8)
for ax in axs:
    ax.set_axisbelow(True)
    for s in ('top','right'): ax.spines[s].set_visible(False)
fig.tight_layout(); fig.savefig(OUT+'Fig2.png',dpi=300); print('Fig2')

# Fig 3
E=np.array(d['early']['e']); SEV=np.array(d['early']['sev']); YRS=np.array(d['early']['yr'])
Eo=np.array(d['early']['eo']); ON=np.array(d['early']['on']); YRO=np.array(d['early']['yro'])
El=np.array(d['early']['el']); LAB=np.array(d['early']['lab'])
rng=np.random.default_rng(11)
fig,axs=plt.subplots(1,3,figsize=(13.6,4.6))
ax=axs[0]
for y,c in ((2025,C1),(2026,C2)):
    m=YRS==y
    ax.scatter(E[m]+rng.uniform(-.16,.16,m.sum()),SEV[m],s=40,color=c,alpha=.62,
               edgecolors='white',linewidths=.7,zorder=3,label='%d  (n=%d)'%(y,m.sum()))
r=spearmanr(E,SEV)
ax.set_xlabel('May–June applications'); ax.set_ylabel('Fruit severity at 15 August')
ax.set_title('(A)  Severity\npooled $\\rho$ = %+.3f,  P = %.2f,  n = %d'%(r.statistic,r.pvalue,len(E)),
             loc='left',fontsize=11,pad=10,color=TXT)
ax.set_ylim(-.03,.75); ax.legend(frameon=False,fontsize=9.5,loc='upper right')
ax=axs[1]
for y,c in ((2025,C1),(2026,C2)):
    m=YRO==y
    ax.scatter(Eo[m]+rng.uniform(-.16,.16,m.sum()),ON[m],s=44,color=c,alpha=.66,
               edgecolors='white',linewidths=.7,zorder=3,label='%d  (n=%d)'%(y,m.sum()))
r2=spearmanr(Eo,ON)
ax.set_xlabel('May–June applications'); ax.set_ylabel('Observed onset  (day of year)')
ax.set_title('(B)  Onset date\npooled $\\rho$ = %+.3f,  P = %.2f,  n = %d'%(r2.statistic,r2.pvalue,len(Eo)),
             loc='left',fontsize=11,pad=10,color=TXT)
ax.legend(frameon=False,fontsize=9.5,loc='lower right')
ax=axs[2]
q=np.percentile(El,[33.3,66.7]); g=[El<=q[0],(El>q[0])&(El<=q[1]),El>q[1]]
rate=[100*LAB[k].mean() for k in g]; ns=[int(k.sum()) for k in g]
ax.bar(range(3),rate,width=.58,color=C1,zorder=3)
for i in range(3):
    ax.text(i,rate[i]+2.4,'%.0f%%'%rate[i],ha='center',fontsize=11.5,color=TXT,fontweight='bold')
    ax.text(i,2.8,'n = %d'%ns[i],ha='center',fontsize=9.5,color='white')
pf=fisher_exact([[int(LAB[g[0]].sum()),ns[0]-int(LAB[g[0]].sum())],
                 [int(LAB[g[2]].sum()),ns[2]-int(LAB[g[2]].sum())]])[1]
ax.set_xticks(range(3)); ax.set_xticklabels(['lowest\n(≤%.0f)'%q[0],'middle','highest\n(>%.0f)'%q[1]])
ax.set_xlabel('May–June applications, tertiles'); ax.set_ylabel('Farms with anthracnose  (%)')
ax.set_title('(C)  Occurrence\nlowest vs highest,  P = %.2f (Fisher)'%pf,loc='left',fontsize=11,pad=10,color=TXT)
ax.set_ylim(0,62)
for ax in axs:
    ax.grid(color='#ededed',lw=.8); ax.set_axisbelow(True)
    for s in ('top','right'): ax.spines[s].set_visible(False)
fig.suptitle('Early-season applications show no relationship with any disease outcome  (%d farms, 2025 and 2026)'%NF,
             fontsize=12,y=.995,color=TXT)
fig.tight_layout(rect=[0,0,1,.952]); fig.savefig(OUT+'Fig3.png',dpi=300); print('Fig3')
