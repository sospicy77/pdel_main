import sys; sys.path.insert(0,'/tmp/claude-0/s/178966571559/scratchpad')
from final import *
import numpy as np, itertools, json
DER=np.flatnonzero((YR==2025)&(SER=='O')&(RV==0)&np.isfinite(ONSET))   # 유도집합 10지점
def dd(i,gb,gr,rm,rn_,rw):
    ud,tm,ra,_=site(i)
    frm=max(PL[i],ud[0]) if np.isfinite(PL[i]) else ud[0]
    on=ud>=frm
    inc=np.where(on,np.maximum(np.nan_to_num(tm,nan=gb)-gb,0),0.)
    okt=np.cumsum(inc)>=gr
    if rn_==0: ok=okt
    else:
        ev=(on&(ra>=rm)).astype(int)
        cnt=np.array([ev[max(0,j-rw+1):j+1].sum() for j in range(len(ud))])
        ok=okt&(cnt>=rn_)
    return float(ud[ok][0]) if ok.any() else np.nan
