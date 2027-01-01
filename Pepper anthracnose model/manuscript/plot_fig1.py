import json, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
d=json.load(open('/tmp/claude-0/s/178966571559/scratchpad/msdata.json'))
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10.5,'axes.edgecolor':'#cfcfcf',
  'axes.linewidth':.9,'figure.facecolor':'white','axes.facecolor':'white'})
C1,C2='#257de0','#f47230'; TXT='#191919'; SEC='#6b6b6b'
fig,axs=plt.subplots(1,2,figsize=(11.6,4.8))

ax=axs[0]
bins=np.arange(170.5,206.5,2)
a=np.array(d['dinoc_2025']['vals']); b=np.array(d['dinoc_2026']['vals'])
ax.hist(a,bins=bins,color=C1,alpha=.85,label='2025  (n=%d)'%len(a),zorder=3)
ax.hist(b,bins=bins,color=C2,alpha=.78,label='2026  (n=%d)'%len(b),zorder=3)
for v,c in ((np.median(a),C1),(np.median(b),C2)):
    ax.axvline(v,color=c,lw=1.8,ls='--',zorder=4)
ax.annotate('',xy=(np.median(b),63),xytext=(np.median(a),63),
            arrowprops=dict(arrowstyle='->',color=TXT,lw=1.5),zorder=6)
ax.text((np.median(a)+np.median(b))/2,65,'+8 d',ha='center',fontsize=11,color=TXT,fontweight='bold')
ax.text(np.median(a)-.6,59,'median\n30 Jun',ha='right',fontsize=9.5,color=C1,linespacing=1.4,va='top')
ax.text(np.median(b)+.6,59,'median\n8 Jul',ha='left',fontsize=9.5,color=C2,linespacing=1.4,va='top')
ax.set_xlabel('Inoculum-availability date, $D_{inoc}$  (day of year)')
ax.set_ylabel('Number of sites')
ax.set_ylim(0,72); ax.set_xlim(170,206)
ax.set_title('(A)  The model date moves between seasons',loc='left',fontsize=11.5,pad=10,color=TXT)
r25=100*d['dinoc_2025']['rain_limited']/d['dinoc_2025']['n']
r26=100*d['dinoc_2026']['rain_limited']/d['dinoc_2026']['n']
ax.text(.03,.60,'rain-limited sites\n2025  %.0f%%\n2026  %.0f%%'%(r25,r26),transform=ax.transAxes,
        fontsize=9.5,color=SEC,va='top',linespacing=1.6)
ax.legend(frameon=False,fontsize=10,loc='upper right',bbox_to_anchor=(1.0,.88))
ax.grid(axis='y',color='#ededed',lw=.8); ax.set_axisbelow(True)
for s in ('top','right'): ax.spines[s].set_visible(False)

ax=axs[1]
cv=d['curve']; x=[c['save_pct'] for c in cv]; y=[c['viol'] for c in cv]
ax.plot(x,y,color='#9a9a9a',lw=1.6,zorder=2)
ax.scatter(x,y,s=20,color='#9a9a9a',zorder=3)
for c in cv:
    if c['doy'] in (171,182,185,189,196):
        lbl={171:'20 Jun',182:'1 Jul',185:'4 Jul',189:'8 Jul',196:'15 Jul'}[c['doy']]
        ax.annotate(lbl,(c['save_pct'],c['viol']),textcoords='offset points',
                    xytext=(6,8) if c['doy'] not in (182,185) else ((-4,-18) if c['doy']==182 else (4,-18)),
                    fontsize=9.5,color=SEC,ha='right' if c['doy']==182 else 'left')
m=d['model']
ax.scatter([m['save_pct']],[m['viol']],s=330,marker='*',color=C2,zorder=7,
           edgecolors='white',linewidths=1.4)
safe=[c for c in cv if c['viol']==0][-1]
ax.annotate('',xy=(m['save_pct']-.25,1.55),xytext=(safe['save_pct']+.25,1.55),
            arrowprops=dict(arrowstyle='->',color=TXT,lw=1.5),zorder=6)
ax.text((m['save_pct']+safe['save_pct'])/2,1.85,'+%.0f points\nat equal safety'%(m['save_pct']-safe['save_pct']),
        ha='center',fontsize=10,color=TXT,fontweight='bold',linespacing=1.4)
ax.annotate('model $D_{inoc}$\n%.0f%% saved, 0 failures'%m['save_pct'],(m['save_pct'],0),
            textcoords='offset points',xytext=(12,-2),fontsize=10,color=C2,ha='left',va='center',
            fontweight='bold',linespacing=1.5)
ax.axhline(0,color='#bdbdbd',lw=.9,ls=':')
ax.set_xlabel('Sprays saved in 2026  (% of 846 applications)')
ax.set_ylabel('Sites where the start date\nfollowed observed onset')
ax.set_title('(B)  No fixed date is both as safe and as thrifty',loc='left',fontsize=11.5,pad=10,color=TXT)
ax.set_xlim(28,70); ax.set_ylim(-.9,9.6)
ax.grid(color='#ededed',lw=.8); ax.set_axisbelow(True)
for s in ('top','right'): ax.spines[s].set_visible(False)
ax.text(.97,.95,'fixed calendar dates\n20 Jun → 15 Jul',transform=ax.transAxes,ha='right',va='top',
        fontsize=9.5,color=SEC,linespacing=1.5)
fig.tight_layout()
fig.savefig('/home/user/pdel_main/Pepper anthracnose model/manuscript/Fig1.png',dpi=300)
print('Fig1 saved')
