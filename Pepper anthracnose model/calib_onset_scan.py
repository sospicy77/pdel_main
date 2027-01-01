import sys; sys.path.insert(0,'.')
from onset import *
import numpy as np
from scipy.stats import rankdata

EV=np.isfinite(ONSET)&(ONSET<=227); NE=~EV
W=(UD>=171)&(UD<=227); WD=UD[W]; O=ONSET[EV]; NEV=int(EV.sum())

def ft(B):
    """행별 첫 True 의 DOY; 없으면 nan (벡터화)"""
    any_=B.any(1); idx=B.argmax(1)
    out=np.where(any_, WD[idx], np.nan)
    return out

def all_triggers(dmax,dsum):
    Xm=dmax[:,W]; Xs=dsum[:,W]; out=[]
    for thr in (0.5,1,1.5,2,3,4,5,6,8):
        out.append(("firstCross_dmax",thr,ft(Xm>thr)))
    for thr in (0.4,0.6,0.8,1.0,1.2,1.5,1.8,2.0,2.4):
        out.append(("firstCross_dsum",thr,ft(Xs>thr)))
    Cs=np.cumsum(Xs,1); Cm=np.cumsum(Xm,1)
    for C in np.arange(2,40,1.0): out.append(("cumSum_dsum",C,ft(Cs>=C)))
    for C in np.arange(2,90,2.0): out.append(("cumSum_dmax",C,ft(Cm>=C)))
    for thr in (0.3,0.5,0.8,1.0,1.5,2,3,4):
        Cnt=np.cumsum(Xm>thr,1)
        for K in range(1,26): out.append(("cumDays_dmax>%.1f"%thr,K,ft(Cnt>=K)))
    for thr in (0.5,0.8,1.0,1.4,1.8):
        Cnt=np.cumsum(Xs>thr,1)
        for K in range(1,26): out.append(("cumDays_dsum>%.1f"%thr,K,ft(Cnt>=K)))
    return out

def rz(a):
    r=rankdata(a).astype(float); r-=r.mean(); s=np.sqrt((r**2).sum())
    return r/s if s>0 else None
RO=rz(O)
