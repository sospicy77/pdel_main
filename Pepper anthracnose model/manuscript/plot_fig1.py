import json, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
d=json.load(open('/tmp/claude-0/s/178966571559/scratchpad/fin.json'))
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10.5,'axes.edgecolor':'#cfcfcf',
  'axes.linewidth':.9,'figure.facecolor':'white','axes.facecolor':'white'})
C1,C2='#257de0','#f47230'; TXT='#191919'; SEC='#6b6b6b'
OUT='/home/user/pdel_main/Pepper anthracnose model/manuscript/'
fig,axs=plt.subplots(1,2,figsize=(11.8,4.9))

ax=axs[0]
a=np.array(d['dinoc_2025']['vals']); b=np.array(d['dinoc_2026']['vals'])
bins=np.arange(170.5,206.5,2)
ax.hist(a,bins=bins,color=C1,alpha=.85,zorder=3,label='2025  (n=%d)'%len(a))
ax.hist(b,bins=bins,color=C2,alpha=.78,zorder=3,label='2026  (n=%d)'%len(b))
ma,mb=np.median(a),np.median(b)
for v,c in ((ma,C1),(mb,C2)): ax.axvline(v,color=c,lw=1.8,ls='--',zorder=4)
ax.annotate('',xy=(mb,60),xytext=(ma,60),arrowprops=dict(arrowstyle='->',color=TXT,lw=1.5),zorder=6)
ax.text((ma+mb)/2,62,'+8 d',ha='center',fontsize=11,color=TXT,fontweight='bold')
ax.text(ma-.7,56,'median\n30 Jun',ha='right',va='top',fontsize=9.5,color=C1,linespacing=1.4)
ax.text(mb+.7,56,'median\n8 Jul',ha='left',va='top',fontsize=9.5,color=C2,linespacing=1.4)
ax.text(.03,.56,'rain-limited sites\n2025   %.0f%%\n2026   %.0f%%'%(d['dinoc_2025']['rain'],d['dinoc_2026']['rain']),
        transform=ax.transAxes,fontsize=9.5,color=SEC,va='top',linespacing=1.6)
ax.set_xlabel('Inoculum-availability date, $D_{inoc}$  (day of year)')
ax.set_ylabel('Number of sites'); ax.set_xlim(170,206); ax.set_ylim(0,70)
ax.set_title('(A)  The model date follows the season',loc='left',fontsize=11.5,pad=10,color=TXT)
ax.legend(frameon=False,fontsize=10,loc='upper right',bbox_to_anchor=(1.0,.86))
ax.grid(axis='y',color='#ededed',lw=.8)

ax=axs[1]
cv=d['curve']; m=d['model']
# 요구 최소여유별로 가능한 가장 늦은 고정일의 절감
reqs=np.arange(0,11)
best=[]
for r in reqs:
    c=[x for x in cv if x['minlead']>=r]
    best.append(max(c,key=lambda x:x['save']) if c else None)
xs=[r for r,bb in zip(reqs,best) if bb]; ys=[bb['save'] for bb in best if bb]
ax.plot(xs,ys,color='#9a9a9a',lw=2,zorder=3,marker='o',ms=5,label='best fixed calendar date')
for r,bb in zip(reqs,best):
    if bb and r in (0,3,7,10):
        ax.annotate({171:'20 Jun',178:'27 Jun',182:'1 Jul',185:'4 Jul'}.get(bb['doy'],'DOY %d'%bb['doy']),
                    (r,bb['save']),textcoords='offset points',xytext=(5,-14),fontsize=9,color=SEC)
ax.scatter([4],[44.3],s=150,marker='D',color='#8a6bbf',zorder=5,
           edgecolors='white',linewidths=1.2,label='thermal term only (no rainfall)')
ax.annotate('thermal only',(4,44.3),textcoords='offset points',xytext=(9,-13),
            fontsize=9.5,color='#6d4f9e')
ax.scatter([m['minlead']],[m['save']],s=360,marker='*',color=C2,zorder=6,
           edgecolors='white',linewidths=1.4,label='model $D_{inoc}$  (full rule)')
same=[x for x in cv if x['minlead']>=m['minlead']]
sv=max(same,key=lambda x:x['save'])['save']
ax.annotate('',xy=(m['minlead'],m['save']-.5),xytext=(m['minlead'],sv+.5),
            arrowprops=dict(arrowstyle='<->',color=TXT,lw=1.5),zorder=7)
ax.text(m['minlead']+.25,(m['save']+sv)/2,'+%.1f points\nat the same\nsafety margin'%(m['save']-sv),
        fontsize=10,color=TXT,fontweight='bold',va='center',linespacing=1.45)
ax.set_xlabel('Required minimum margin before observed onset  (days)')
ax.set_ylabel('Applications saved  (% of 1,420 recorded to 15 Aug)')
ax.set_title('(B)  The rainfall term carries the whole advantage',loc='left',fontsize=11.5,pad=10,color=TXT)
ax.set_xlim(-.6,10.6); ax.set_ylim(34,56)
ax.legend(frameon=False,fontsize=9.5,loc='upper right',handletextpad=.5)
ax.grid(color='#ededed',lw=.8)
for ax in axs:
    ax.set_axisbelow(True)
    for s in ('top','right'): ax.spines[s].set_visible(False)
fig.tight_layout(); fig.savefig(OUT+'Fig1.png',dpi=300); print('Fig1')
