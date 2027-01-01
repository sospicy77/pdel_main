import sys; sys.path.insert(0,'/tmp/claude-0/s/178966571559/scratchpad')
from final import *
import numpy as np
D =np.array([dinoc(i,rw=14)[0] for i in range(N)])
G =np.array([dinoc(i,rw=14)[1] for i in range(N)])
D21=np.array([dinoc(i,rw=21)[0] for i in range(N)])
np.save('D14f.npy',D); np.save('G14f.npy',G); np.save('D21f.npy',D21)
T=M5+M6+M7+M8
HAS=np.isfinite(D)                                  # 규칙이 날짜를 내놓는가
SAVE=(SER=='M')&HAS&np.isfinite(T)&(T>0)
SAFE=HAS&np.isfinite(ONSET)
SPRAYED=(SER=='M')&np.isfinite(T)&(T>0)             # D_inoc 유무와 무관한 전체 살포농가
ONSETALL=np.isfinite(ONSET)
def sav(st,yr=None,msk=None):
    k=(SAVE if msk is None else msk) if yr is None else ((SAVE if msk is None else msk)&(YR==yr))
    s=np.array([saved_monthly(st[i] if hasattr(st,'__len__') else float(st),
                              M5[i],M6[i],M7[i],M8[i]) for i in range(N)])
    return 100*np.nansum(s[k])/np.nansum(T[k]), float(np.nansum(s[k]))
def safe(st,yr=None,msk=None):
    k=(SAFE if msk is None else msk) if yr is None else ((SAFE if msk is None else msk)&(YR==yr))
    s=(st[k] if hasattr(st,'__len__') else np.full(int(k.sum()),float(st)))
    l=ONSET[k]-s
    return int((l<0).sum()), int(k.sum()), float(l.min()), float(np.median(l))
