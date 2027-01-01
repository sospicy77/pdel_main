import sys; sys.path.insert(0,'.')
import numpy as np, openpyxl, os, re, csv, datetime
import pamodel as pm
U='/root/.claude/uploads/59bb29a9-9497-5b11-ac33-342a7c128a16/'

def load(d, site):
    p=os.path.join(d,site+'.csv')
    if not os.path.exists(p): p=os.path.join(d,re.sub(r'-\d+$','',site)+'.csv')
    ta=[];hm=[];rn=[];ds=[]
    for r in csv.DictReader(open(p)):
        ds.append(r['data_dt_str']); ta.append(float(r['ta']) if r['ta'] else np.nan)
        hm.append(float(r['hm']) if r['hm'] else np.nan); rn.append(float(r['rn_60m']) if r['rn_60m'] else 0.)
    ta=np.array(ta);hm=np.array(hm);rn=np.nan_to_num(np.array(rn))
    for A in (ta,hm):
        m=~np.isfinite(A)
        if m.any(): A[m]=np.interp(np.flatnonzero(m),np.flatnonzero(~m),A[~m])
    return ds,ta,hm,rn

REC=[]   # (year, id, site, onset_doy or None, plant_doy, severity)
for tag,p,sfx,c_on,dirn in (('2025',U+'5cf10511-2025____________________v10_ReadyToAnalyze_v5.xlsx','_25',52,'csv'),
                            ('2026',U+'0b7c0941-2026__________________v7_ReadyToAnalyze_v2.xlsx','',50,'csv26')):
    ws=openpyxl.load_workbook(p,data_only=True)['모델링_데이터셋']
    H={ws.cell(1,i).value:i for i in range(1,ws.max_column+1)}
    for r in range(2,ws.max_row+1):
        i=str(ws.cell(r,1).value)
        base=i[:-len(sfx)] if sfx and i.endswith(sfx) else i
        if 'O' not in base[3:5]: continue
        REC.append(dict(year=int(tag), id=base, dirn=dirn,
                        onset=ws.cell(r,c_on).value, plant=ws.cell(r,H['정식_DOY']).value,
                        sev=ws.cell(r,H['Y2 피해도_전체']).value))

# -1/-2 쌍 통합: 초발일이 있는 쪽(더 이른 쪽) 채택
grp={}
for x in REC:
    k=(x['year'], re.sub(r'-\d+$','',x['id']))
    if k not in grp: grp[k]=x
    else:
        a,b=grp[k],x
        pick = a if (a['onset'] is not None and (b['onset'] is None or a['onset']<=b['onset'])) else b
        keep = max((a,b), key=lambda z: (z['sev'] or 0))
        pick=dict(pick); pick['sev']=keep['sev']; grp[k]=pick
ROWS=[grp[k] for k in sorted(grp)]

# 기상 적재
WTH={}
for x in ROWS:
    k=(x['year'], x['id'])
    if k not in WTH: WTH[k]=load(x['dirn'], x['id'])
ds0=WTH[(ROWS[0]['year'],ROWS[0]['id'])][0]
DOY=np.array([datetime.date(2025,int(s[4:6]),int(s[6:8])).timetuple().tm_yday for s in ds0])
HR =np.array([int(s[8:10]) for s in ds0])
UD =np.unique(DOY)

TA=np.array([WTH[(x['year'],x['id'])][1] for x in ROWS])
HM=np.array([WTH[(x['year'],x['id'])][2] for x in ROWS])
RN=np.array([WTH[(x['year'],x['id'])][3] for x in ROWS])
ONSET=np.array([x['onset'] if x['onset'] is not None else np.nan for x in ROWS],float)
YR=np.array([x['year'] for x in ROWS]); ID=np.array([x['id'] for x in ROWS])
SEV=np.array([x['sev'] if x['sev'] is not None else np.nan for x in ROWS],float)

BASE=dict(rh_on=90.,use_rain=True,rain_ext=0,model='linear',P=10.,temp_mode='hourly',
          ir_num='binary',dry_reset=6,rain_reset=np.nan,temp_range=(20.,33.))

def daily(cfg):
    """각 지점의 일별 (dailyMaxACCIR, dailySumIR) 반환, shape (n, nday)"""
    c=dict(BASE); c.update(cfg)
    n=len(ROWS); nd=len(UD)
    dmax=np.zeros((n,nd)); dsum=np.zeros((n,nd))
    pos=np.searchsorted(UD,DOY)
    for i in range(n):
        r=pm.pa_risk(TA[i],HM[i],RN[i],**c)
        np.maximum.at(dmax[i],pos,r['ACCIR']); np.add.at(dsum[i],pos,r['IR'])
    return dmax,dsum

def predict(R, thr, lag, lo=171, hi=227):
    """첫 초과일 + 잠복기. 창 안에서 넘지 않으면 nan"""
    w=(UD>=lo)&(UD<=hi)
    out=np.full(R.shape[0],np.nan)
    for i in range(R.shape[0]):
        j=np.flatnonzero(w & (R[i]>thr))
        if len(j): out[i]=UD[j[0]]+lag
    return out
