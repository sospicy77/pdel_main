import sys; sys.path.insert(0,'.')
from onset2 import *
import numpy as np, datetime
RV=np.array([x['rv'] if x['rv'] is not None else np.nan for x in ROWS],float)
K=RV==0
EV=np.isfinite(ONSET)&(ONSET<=227)&K
NE=(~(np.isfinite(ONSET)&(ONSET<=227)))&K
DD=lambda d:(datetime.date(2025,1,1)+datetime.timedelta(days=int(d)-1)).strftime('%m/%d')
N=len(ROWS)
def acc(arr):
    C=np.zeros_like(arr)
    for i in range(N):
        a=arr[i].copy(); a[UD<max(int(PL[i]),121)]=0; C[i]=np.cumsum(a)
    return C
GDD={Tb:acc(np.clip(DTMEAN-Tb,0,None)) for Tb in (8,10,13,15)}
RAINC=acc(DRAIN)
def fd(c): return np.array([UD[np.argmax(c[i])] if c[i].any() else np.nan for i in range(N)])
def score(d,lat=5):
    ok=np.isfinite(d[K]).all()
    if not ok: return None
    md=np.median(d[K]); v=int(((ONSET[EV]-d[EV])<lat).sum())
    return dict(med=md,lo=d[K].min(),hi=d[K].max(),viol=v,sd=d[K].std(ddof=1),
                y25=np.mean(d[K&(YR==2025)]),y26=np.mean(d[K&(YR==2026)]),d=d)
CAND={}
for Tb in (8,10,13,15):
    for G in range(200,1600,10):
        CAND[('A GDD%d>=%d'%(Tb,G))]=fd(GDD[Tb]>=G)
for R in range(20,400,10):
    CAND[('D 누적강우>=%dmm'%R)]=fd(RAINC>=R)
for Tb in (10,13):
    for G in range(200,1200,20):
        for R in (40,60,80,100,120,150):
            CAND[('B GDD%d>=%d & 누적강우>=%d'%(Tb,G,R))]=fd((GDD[Tb]>=G)&(RAINC>=R))
for Tb in (10,13):
    for G in range(200,1200,20):
        for r in (5,10,20,30):
            CAND[('C GDD%d>=%d 후 일강우>=%dmm'%(Tb,G,r))]=fd((GDD[Tb]>=G)&(DRAIN>=r))
for Nd in range(30,90,2):
    CAND[('E 정식후 %d일'%Nd)]=np.array([max(PL[i],121)+Nd for i in range(N)],float)
import sys; sys.path.insert(0,'.')
from inoc import *
import numpy as np
from scipy.stats import spearmanr
DIN=fd(GDD[10]>=580)
dmax,dsum=daily({})
def run(start, thr):
    """start: scalar DOY or per-site array. returns first warning DOY, n warnings"""
    st=np.full(N,start,float) if np.isscalar(start) else start
    tr=np.full(N,np.nan); nw=np.zeros(N,int)
    for i in range(N):
        w=(UD>=st[i])&(UD<=227)
        hit=(dmax[i]>thr)&w
        nw[i]=int(hit.sum())
        if hit.any(): tr[i]=UD[np.argmax(hit)]
    return tr,nw
def report(tag,start,thr):
    tr,nw=run(start,thr); m=EV&np.isfinite(tr)
    if m.sum()<4: return None
    e=tr[m]-ONSET[m]
    a=tr[EV&(YR==2025)&np.isfinite(tr)]; b=tr[EV&(YR==2026)&np.isfinite(tr)]
    sh=(b.mean()-a.mean()) if (len(a)>2 and len(b)>2) else np.nan
    return dict(tag=tag,thr=thr,cov=int(m.sum()),nev=int(EV.sum()),shift=sh,
                bias=e.mean(),mae=np.abs(e).mean(),sd=e.std(ddof=1),
                rho=spearmanr(tr[m],ONSET[m]).statistic,
                fp=int(np.isfinite(tr[NE]).sum()),nne=int(NE.sum()),
                warn=nw[K].mean(),tr=tr)
OBS_SHIFT=ONSET[EV&(YR==2026)].mean()-ONSET[EV&(YR==2025)].mean()
import sys; sys.path.insert(0,'.')
from recal import *
import numpy as np
from scipy.stats import spearmanr
ND=len(UD)
def roll_sum(A,W):
    C=np.cumsum(np.concatenate([np.zeros((N,1)),A],axis=1),axis=1)
    out=np.zeros_like(A)
    for j in range(ND):
        lo=max(0,j-W+1); out[:,j]=C[:,j+1]-C[:,lo]
    return out
def runlen_ge(A,thr,n):   # n일 연속 rain>=thr 달성 여부
    b=(A>=thr).astype(int); out=np.zeros_like(b)
    run=np.zeros(N,int)
    for j in range(ND):
        run=np.where(b[:,j]>0,run+1,0); out[:,j]=(run>=n).astype(int)
    return out.astype(bool)
def afterplant(B):        # 정식(또는 5/1) 이전은 False
    M=np.zeros_like(B)
    for i in range(N):
        M[i]=B[i]&(UD>=max(int(PL[i]),121))
    return M
RAIN_COND={}
for W in (7,10,14,21,30):
    for r in (1,5,10,20):
        for n in (2,3,4,5,6,8):
            RAIN_COND['빈도 %d일내 >=%dmm 강우 %d회'%(W,r,n)]=roll_sum((DRAIN>=r).astype(float),W)>=n
    for R in (30,50,80,120,160,200):
        RAIN_COND['이동누적 %d일 >=%dmm'%(W,R)]=roll_sum(DRAIN,W)>=R
for r in (1,5,10):
    for n in (2,3,4):
        RAIN_COND['연속 %d일 >=%dmm'%(n,r)]=runlen_ge(DRAIN,r,n)
for R in (80,120,160,200,250,300):
    RAIN_COND['정식후 누적 >=%dmm'%R]=acc(DRAIN)>=R
for r in (10,20,30,50):
    RAIN_COND['단일 강우 >=%dmm'%r]=DRAIN>=r
for r in (5,10,20):
    for n in (2,3,5,8):
        RAIN_COND['정식후 >=%dmm 강우 누적 %d회'%(r,n)]=acc((DRAIN>=r).astype(float))>=n
