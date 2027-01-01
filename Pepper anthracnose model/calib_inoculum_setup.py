import sys; sys.path.insert(0,'.')
import numpy as np, openpyxl, os, re, csv, datetime
import pamodel as pm
U='/root/.claude/uploads/59bb29a9-9497-5b11-ac33-342a7c128a16/'
N25=U+'dcba5cb8-2025_________________________.xlsx'
N26=U+'db6dc553-2026____________v7_ReadyToAnalyze_v2______1.xlsx'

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

REC=[]
for tag,p,sfx,c_on,dirn in (('2025',N25,'_25',52,'csv'),('2026',N26,'',50,'csv26')):
    ws=openpyxl.load_workbook(p,data_only=True)['모델링_데이터셋']
    H={ws.cell(1,i).value:i for i in range(1,ws.max_column+1)}
    for r in range(2,ws.max_row+1):
        i=str(ws.cell(r,1).value)
        b=i[:-len(sfx)] if sfx and i.endswith(sfx) else i
        if 'O' not in b[3:5]: continue
        REC.append(dict(year=int(tag), id=b, dirn=dirn, onset=ws.cell(r,c_on).value,
                        plant=ws.cell(r,H['정식_DOY']).value, sev=ws.cell(r,4).value,
                        ly=ws.cell(r,H['작년_탄저발생']).value, cc=ws.cell(r,H['연작']).value,
                        rv=ws.cell(r,H['품종저항성_ord']).value))
grp={}
for x in REC:
    k=(x['year'], re.sub(r'-\d+$','',x['id']))
    if k not in grp: grp[k]=x
    else:
        a,b=grp[k],x
        pick = a if (a['onset'] is not None and (b['onset'] is None or a['onset']<=b['onset'])) else b
        keep = max((a,b), key=lambda z:(z['sev'] or 0))
        pick=dict(pick); pick['sev']=keep['sev']; grp[k]=pick
ROWS=[grp[k] for k in sorted(grp)]

WTH={}
for x in ROWS:
    k=(x['year'],x['id'])
    if k not in WTH: WTH[k]=load(x['dirn'], x['id'])
ds0=WTH[(ROWS[0]['year'],ROWS[0]['id'])][0]
DOY=np.array([datetime.date(2025,int(s[4:6]),int(s[6:8])).timetuple().tm_yday for s in ds0])
UD=np.unique(DOY); DAYPOS=np.searchsorted(UD,DOY)

TA=np.array([WTH[(x['year'],x['id'])][1] for x in ROWS])
HM=np.array([WTH[(x['year'],x['id'])][2] for x in ROWS])
RN=np.array([WTH[(x['year'],x['id'])][3] for x in ROWS])
ONSET=np.array([x['onset'] if x['onset'] is not None else np.nan for x in ROWS],float)
YR=np.array([x['year'] for x in ROWS]); ID=np.array([x['id'] for x in ROWS])
SEV=np.array([x['sev'] if x['sev'] is not None else np.nan for x in ROWS],float)
PL=np.array([x['plant'] for x in ROWS],float)
LY=np.array([x['ly'] if x['ly'] is not None else np.nan for x in ROWS],float)
CC=np.array([x['cc'] if x['cc'] is not None else np.nan for x in ROWS],float)

BASE=dict(rh_on=90.,use_rain=True,rain_ext=0,model='linear',P=10.,temp_mode='hourly',
          ir_num='binary',dry_reset=6,rain_reset=np.nan,temp_range=(20.,33.))
def daily(cfg):
    c=dict(BASE); c.update(cfg); n=len(ROWS); nd=len(UD)
    dmax=np.zeros((n,nd)); dsum=np.zeros((n,nd))
    for i in range(n):
        r=pm.pa_risk(TA[i],HM[i],RN[i],**c)
        np.maximum.at(dmax[i],DAYPOS,r['ACCIR']); np.add.at(dsum[i],DAYPOS,r['IR'])
    return dmax,dsum

# 일별 기온 요약 (정식후 접종원 지표용)
DTMEAN=np.zeros((len(ROWS),len(UD))); DTMAX=np.zeros_like(DTMEAN); DTMIN=np.zeros_like(DTMEAN)
DRAIN=np.zeros_like(DTMEAN)
for i in range(len(ROWS)):
    np.add.at(DTMEAN[i],DAYPOS,TA[i]); DTMEAN[i]/=np.bincount(DAYPOS,minlength=len(UD))
    np.maximum.at(DTMAX[i],DAYPOS,TA[i])
    DTMIN[i]=np.full(len(UD),99.); np.minimum.at(DTMIN[i],DAYPOS,TA[i])
    np.add.at(DRAIN[i],DAYPOS,RN[i])
