import sys; sys.path.insert(0,'.')
from cal_setup import *
import numpy as np, itertools, pickle, time
import pamodel as pm

def rankz(a, axis=-1):
    """평균순위 -> 표준화"""
    a=np.asarray(a,float)
    order=np.argsort(a,axis=axis,kind='stable')
    rk=np.empty_like(order,dtype=float)
    idx=np.arange(a.shape[axis])
    if a.ndim==1:
        rk[order]=idx
        # 동순위 평균
        u,inv,cnt=np.unique(a,return_inverse=True,return_counts=True)
        s=np.zeros(len(u)); np.add.at(s,inv,rk); rk=(s/cnt)[inv]
    else:
        raise ValueError
    z=rk-rk.mean(); sd=np.sqrt((z**2).sum())
    return z/sd if sd>0 else None

PERIOD_DEFS=[("0701","0815"),("0715","0815"),("0701","0731"),("0801","0815"),
             ("0601","0815"),("0510","0815"),("0701","0819")]
HOWS=[("sumIRoverT",t) for t in (0.3,0.45,0.6,1.0,2.0,3.0)] + \
     [("sumIR",0.)] + [("nHoursOverT",t) for t in (0.45,1.0,2.0,3.0)] + \
     [("maxACCIR",0.)] + [("nDaysOverT",t) for t in (1.0,2.0,3.0)] + [("sumDailyMax",0.)]

def build(TA,HM,RN,dayid,masks,grid,extra=None):
    """grid: 엔진 config 리스트 -> (X[nconf,nsite], labels)"""
    ns=TA.shape[0]; X=[]; L=[]
    for cfg in grid:
        c=dict(rh_on=90.,use_rain=True,rain_ext=0,model="linear",P=10.,temp_mode="hourly",
               ir_num="binary",dry_reset=6,rain_reset=np.nan,temp_range=(20.,33.))
        c.update(cfg)
        IR=np.empty((ns,TA.shape[1])); AC=np.empty_like(IR)
        for i in range(ns):
            r=pm.pa_risk(TA[i],HM[i],RN[i],**c); IR[i]=r['IR']; AC[i]=r['ACCIR']
        for (pa,pb),M in masks.items():
            ir=IR[:,M]; ac=AC[:,M]; dd=dayid[M]
            du=np.unique(dd); pos=np.searchsorted(du,dd)
            dm=np.full((ns,len(du)),-np.inf)
            for i in range(ns): np.maximum.at(dm[i],pos,ac[i])
            for how,t in HOWS:
                if   how=="sumIRoverT":  v=np.where(ac>t,ir,0).sum(1)
                elif how=="sumIR":       v=ir.sum(1)
                elif how=="nHoursOverT": v=(ac>t).sum(1).astype(float)
                elif how=="maxACCIR":    v=ac.max(1)
                elif how=="nDaysOverT":  v=(dm>t).sum(1).astype(float)
                elif how=="sumDailyMax": v=dm.sum(1)
                if np.ptp(v)==0: continue
                X.append(v.astype(np.float32)); L.append((dict(cfg),pa+"-"+pb,how,t))
    return np.array(X), L
