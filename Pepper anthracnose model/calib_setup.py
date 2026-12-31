import sys; sys.path.insert(0,'.')
import numpy as np, openpyxl, re, csv, os
import pamodel as pm
U='/root/.claude/uploads/59bb29a9-9497-5b11-ac33-342a7c128a16/'
T25=['Y25O%03d'%i for i in range(1,14)]
T26=['Y26O001','Y26O001-1','Y26O002','Y26O002-1','Y26O003','Y26O003-1','Y26O004','Y26O004-1','Y26O006','Y26O007']

def obs(p,col_id_sfx,targ):
    ws=openpyxl.load_workbook(p,data_only=True)['모델링_데이터셋']
    D={str(ws.cell(r,1).value):ws.cell(r,4).value for r in range(2,ws.max_row+1)}
    return np.array([float(D[t+col_id_sfx]) for t in targ])
Y25=obs(U+'5cf10511-2025____________________v10_ReadyToAnalyze_v5.xlsx','_25',T25)
Y26=obs(U+'0b7c0941-2026__________________v7_ReadyToAnalyze_v2.xlsx','',T26)

def load(d,site):
    ta=[];hm=[];rn=[];ds=[]
    with open(os.path.join(d,site+'.csv')) as f:
        for r in csv.DictReader(f):
            ds.append(r['data_dt_str']); ta.append(float(r['ta']) if r['ta'] else np.nan)
            hm.append(float(r['hm']) if r['hm'] else np.nan); rn.append(float(r['rn_60m']) if r['rn_60m'] else 0.)
    ta=np.array(ta);hm=np.array(hm);rn=np.nan_to_num(np.array(rn))
    for A in (ta,hm):
        m=~np.isfinite(A)
        if m.any(): A[m]=np.interp(np.flatnonzero(m),np.flatnonzero(~m),A[~m])
    return ds,ta,hm,rn
def stack(d,sites):
    out=[load(d,re.sub(r'-\d+$','',s) if not os.path.exists(os.path.join(d,s+'.csv')) else s) for s in sites]
    ds=out[0][0]
    return ds,np.array([o[1] for o in out]),np.array([o[2] for o in out]),np.array([o[3] for o in out])
ds25,TA25,HM25,RN25=stack('csv',T25)
ds26,TA26,HM26,RN26=stack('csv26',T26)
dt=ds25
mo=np.array([int(s[4:6]) for s in dt]); dy=np.array([int(s[6:8]) for s in dt])
doy=np.array([(0,31,59,90,120,151,181,212)[m-1]+d for m,d in zip(mo,dy)])
def mask(a,b):
    f=lambda s:(0,31,59,90,120,151,181,212)[int(s[:2])-1]+int(s[2:])
    return (doy>=f(a))&(doy<=f(b))
