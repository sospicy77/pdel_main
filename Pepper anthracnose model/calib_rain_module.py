import sys; sys.path.insert(0,'.')
from rainsearch import *
import numpy as np, pamodel as pm
from scipy.stats import spearmanr
DSTART=fd((GDD[10]>=560)&afterplant(RAIN_COND['빈도 14일내 >=10mm 강우 2회']))
HOURDOY=UD[DAYPOS]
RISK=[pm.pa_risk(TA[i],HM[i],RN[i],**BASE) for i in range(N)]
def rollday(A,W):                      # (N,nd) -> 최근 W일 이동합 (당일 포함)
    C=np.cumsum(np.concatenate([np.zeros((N,1)),A],axis=1),axis=1)
    out=np.zeros_like(A)
    for j in range(len(UD)): out[:,j]=C[:,j+1]-C[:,max(0,j-W+1)]
    return out
def daily_from_hourly(h):
    d=np.zeros(len(UD)); np.add.at(d,DAYPOS,h); return d
def build(mode,k=0,r=0.0,thr=3.0):
    """mode: base | gate | window | weight"""
    tr=np.full(N,np.nan); nw=np.zeros(N,int)
    RS=rollday(DRAIN,k) if k>0 else None
    RE=rollday((DRAIN>=r).astype(float),k) if k>0 else None
    for i in range(N):
        R=RISK[i]
        if mode=='window' and k>0:
            ok=(RE[i]>=1)                       # 최근 k일 내 >=r mm 강우 있었는가 (일단위)
            okh=ok[DAYPOS]
            ir=np.where(okh,R['IR'],0.0)
            acc=np.zeros(len(ir)); dry=0; a=0.0
            wet=R['wet']
            for t in range(len(ir)):
                dry = 0 if wet[t]>0 else dry+1
                a = 0.0 if (dry>=6 or not okh[t]) else a+ir[t]
                acc[t]=a
            dmx=np.zeros(len(UD)); np.maximum.at(dmx,DAYPOS,acc)
        elif mode=='weight' and k>0:
            f=np.clip(RS[i]/float(r),0,1)[DAYPOS] if r>0 else 1.0
            ir=R['IR']*f
            acc=np.zeros(len(ir)); dry=0; a=0.0; wet=R['wet']
            for t in range(len(ir)):
                dry = 0 if wet[t]>0 else dry+1
                a = 0.0 if dry>=6 else a+ir[t]
                acc[t]=a
            dmx=np.zeros(len(UD)); np.maximum.at(dmx,DAYPOS,acc)
        else:
            dmx=np.zeros(len(UD)); np.maximum.at(dmx,DAYPOS,R['ACCIR'])
        hit=(dmx>thr)&(UD>=DSTART[i])&(UD<=227)
        if mode=='gate' and k>0: hit = hit & (RS[i]>=r)
        nw[i]=int(hit.sum())
        if hit.any(): tr[i]=UD[np.argmax(hit)]
    return tr,nw
def ev(tr,nw):
    m=EV&np.isfinite(tr)
    if m.sum()<6: return None
    e=tr[m]-ONSET[m]
    o=dict(cov=int(m.sum()),bias=e.mean(),mae=np.abs(e).mean(),sd=e.std(ddof=1),
           rho=spearmanr(tr[m],ONSET[m]).statistic,fp=int(np.isfinite(tr[NE]).sum()),
           warn=nw[K].mean())
    for y in (2025,2026):
        k2=m&(YR==y); o['b%d'%y]=(tr[k2]-ONSET[k2]).mean() if k2.sum()>2 else np.nan
        o['n%d'%y]=int(k2.sum())
    o['gap']=o['b2026']-o['b2025']
    return o
