import sys; sys.path.insert(0,'.')
from both import *
import numpy as np, json
D=np.load('Dboth.npy'); G=np.load('Gboth.npy')
T=M5+M6+M7+M8; E=M5+M6
S26=(YR==2026)&(SER=='M')&np.isfinite(D)       # saving analysis
ALL=np.isfinite(D)&np.isfinite(ONSET)          # safety analysis, both years
def sav26(st):
    s=np.array([saved_monthly(st[i] if hasattr(st,'__len__') else float(st),M5[i],M6[i],M7[i],M8[i]) for i in range(N)])
    return 100*np.sum(s[S26])/np.sum(T[S26]), np.sum(s[S26])
def safety(st,msk=None):
    k=ALL if msk is None else (ALL&msk)
    s=(st[k] if hasattr(st,'__len__') else np.full(k.sum(),float(st)))
    l=ONSET[k]-s
    return int((l<0).sum()), k.sum(), float(l.min()), float(np.median(l))
