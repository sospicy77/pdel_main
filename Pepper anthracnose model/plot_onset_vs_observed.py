import sys; sys.path.insert(0,'.')
from onset2 import *
import numpy as np, matplotlib, datetime, csv, collections
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
from scipy.stats import spearmanr
for f in fm.findSystemFonts(fontpaths=['/usr/share/fonts/truetype/nanum']): fm.fontManager.addfont(f)
plt.rcParams.update({'font.family':'NanumGothic','axes.unicode_minus':False,
                     'font.size':10,'axes.edgecolor':'#9a9a9a','axes.linewidth':0.8})
RV=np.array([x['rv'] if x['rv'] is not None else np.nan for x in ROWS],float)
K=RV==0
EV=np.isfinite(ONSET)&(ONSET<=227)&K
dmax,dsum=daily({}); Wn=(UD>=171)&(UD<=227); WD=UD[Wn]; X=dmax[:,Wn]
TR=np.where((X>3).any(1),WD[(X>3).argmax(1)],np.nan)
BIAS=np.nanmean((TR-ONSET)[EV&np.isfinite(TR)])
SHORT=lambda s:s[1:]
COL={2025:'#257de0',2026:'#f47230'}; MK={2025:'o',2026:'^'}
LO,HI=163,233; MISSY=166.5; BANDTOP=169.8
fig,axes=plt.subplots(1,2,figsize=(12.6,6.4),sharex=True,sharey=True)
CAND=[(10,-3),(10,5),(-10,-3),(-10,5),(10,-12),(-10,-12),(0,11),(0,-15),(10,13),(-10,13),(18,-3),(-18,-3),(0,18),(0,-22)]
for ax,yr in zip(axes,(2025,2026)):
    m=EV&(YR==yr)&np.isfinite(TR); miss=EV&(YR==yr)&~np.isfinite(TR)
    ax.axhspan(LO,BANDTOP,color='#f4f4f4',zorder=0)
    ax.axhline(BANDTOP,color='#c9c9c9',lw=0.9,ls=(0,(3,3)),zorder=3)
    ax.plot([LO,HI],[LO,HI],color='#6b6b6b',lw=1.4,zorder=2)
    ax.plot([LO,HI],[LO+BIAS,HI+BIAS],color='#6b6b6b',lw=1.4,ls=(0,(5,4)),zorder=2)
    pts=collections.OrderedDict()
    for i in np.flatnonzero(m): pts.setdefault((float(ONSET[i]),float(TR[i])),[]).append(SHORT(ID[i]))
    for i in np.flatnonzero(miss): pts.setdefault((float(ONSET[i]),MISSY),[]).append(SHORT(ID[i])+' 미발동')
    fill=[(x,y) for (x,y),_ in pts.items()]
    for (x,y),names in pts.items():
        hollow=any('미발동' in n for n in names)
        ax.scatter([x],[y],s=105,marker=MK[yr],
                   facecolor=('none' if hollow else COL[yr]),edgecolor=(COL[yr] if hollow else 'white'),
                   linewidth=1.8,zorder=5)
    fig.canvas.draw(); rend=fig.canvas.get_renderer(); boxes=[]
    for (x,y) in fill:
        p=ax.transData.transform((x,y)); boxes.append((p[0]-9,p[1]-9,p[0]+9,p[1]+9))
    for (x,y),names in pts.items():
        txt=', '.join(names); best=None; hollow=any('미발동' in n for n in names)
        for dx,dy in CAND:
            a=ax.annotate(txt,(x,y),textcoords='offset points',xytext=(dx,dy),
                          fontsize=7.6,color='#3f3f3f',zorder=6,
                          ha=('right' if dx<0 else ('center' if dx==0 else 'left')))
            bb=a.get_window_extent(rend); b=(bb.x0-1.5,bb.y0-1.5,bb.x1+1.5,bb.y1+1.5)
            ok=not any(b[0]<q[2] and q[0]<b[2] and b[1]<q[3] and q[1]<b[3] for q in boxes)
            inside=bb.x0>=ax.bbox.x0+2 and bb.x1<=ax.bbox.x1-2 and bb.y0>=ax.bbox.y0+2 and bb.y1<=ax.bbox.y1-2
            ybot=ax.transData.inverted().transform((bb.x0,bb.y0))[1]
            bandok = hollow or ybot>=BANDTOP
            if ok and inside and bandok: best=(a,b,dx,dy); break
            a.remove()
        if best is None:
            a=ax.annotate(txt,(x,y),textcoords='offset points',xytext=(10,-3),fontsize=7.6,
                          color='#3f3f3f',zorder=6)
            best=(a,a.get_window_extent(rend).extents,10,-3)
        boxes.append(best[1])
        bb=best[0].get_window_extent(rend)
        p0=ax.transData.transform((x,y))
        ex=min(max(p0[0],bb.x0),bb.x1); ey=min(max(p0[1],bb.y0),bb.y1)
        gap=((ex-p0[0])**2+(ey-p0[1])**2)**0.5
        if gap>13:
            ux,uy=(ex-p0[0])/gap,(ey-p0[1])/gap
            sx,sy=p0[0]+ux*9,p0[1]+uy*9
            a1=ax.transData.inverted().transform((sx,sy))
            a2=ax.transData.inverted().transform((ex-ux*1.5,ey-uy*1.5))
            ax.plot([a1[0],a2[0]],[a1[1],a2[1]],color='#bdbdbd',lw=0.75,zorder=4,
                    solid_capstyle='round')
    r=spearmanr(ONSET[m],TR[m])
    ax.set_title('%d년    사건 %d지점 (경보 %d, 미발동 %d)'%(yr,m.sum()+miss.sum(),m.sum(),miss.sum()),
                 fontsize=12.5,pad=12)
    ax.text(0.035,0.963,'rho = %+.3f   (p = %.2f)\n편의 %+.1f일    오차 SD %.1f일'%(
        r.statistic,r.pvalue,(TR[m]-ONSET[m]).mean(),(TR[m]-ONSET[m]).std(ddof=1)),
        transform=ax.transAxes,va='top',ha='left',fontsize=9.2,color='#333',
        bbox=dict(boxstyle='round,pad=0.5',facecolor='white',edgecolor='#d8d8d8',linewidth=0.7),zorder=7)
    ax.set_xlim(LO,HI); ax.set_ylim(LO,HI); ax.set_aspect('equal')
    ax.grid(True,color='#e8e8e8',lw=0.7,zorder=1); ax.set_axisbelow(False)
    tk=[170,180,190,200,210,220,230]
    lab=[datetime.date(2025,1,1)+datetime.timedelta(days=int(d)-1) for d in tk]
    ax.set_xticks(tk); ax.set_xticklabels(['%d\n%s'%(d,l.strftime('%m/%d')) for d,l in zip(tk,lab)],fontsize=8.5)
    ax.set_yticks(tk); ax.set_yticklabels(['%d'%d for d in tk],fontsize=8.5)
    ax.set_xlabel('관측 초발일  (DOY)',fontsize=10.5)
axes[0].set_ylabel('모형 발동일 :  첫 AIR > 3  (DOY)',fontsize=10.5)
for ax in axes:
    ax.text(HI-1.6,LO+0.9,'구동기간 내 경보 미발동',fontsize=7.8,color='#8a8a8a',va='bottom',ha='right',zorder=7)
for ax in axes:
    ax.annotate('1 : 1',xy=(226,226),xytext=(-3,5),textcoords='offset points',rotation=45,
                rotation_mode='anchor',fontsize=8.6,color='#5a5a5a',ha='right',va='bottom',zorder=7)
    ax.annotate('1 : 1  %.1f일'%BIAS,xy=(228,228+BIAS),xytext=(-3,5),textcoords='offset points',rotation=45,
                rotation_mode='anchor',fontsize=8.6,color='#5a5a5a',ha='right',va='bottom',zorder=7)
fig.suptitle('모형 발동일 vs 관측 초발일   —   고추탄저병 무방제 실험구 (저항성 품종 제외)',
             fontsize=14,y=0.982)
fig.text(0.5,0.014,'구동기간 6/20~8/15 · 지연(L) 미적용 · 점선 = 1:1 선을 평균 편의(%.1f일)만큼 평행이동'%BIAS,
         ha='center',fontsize=9.2,color='#6b6b6b')
fig.tight_layout(rect=[0,0.042,1,0.952])
OUT='/home/user/pdel_main/Pepper anthracnose model/plot_초발일_예측_관측.png'
fig.savefig(OUT,dpi=190,facecolor='white'); print('saved',OUT)
