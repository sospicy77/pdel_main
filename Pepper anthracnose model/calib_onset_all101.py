import sys; sys.path.insert(0,'.')
import numpy as np, openpyxl, os, re, csv
import pamodel as pm
U='/root/.claude/uploads/59bb29a9-9497-5b11-ac33-342a7c128a16/'
SPEC=[('2025',U+'dcba5cb8-2025_________________________.xlsx','csv',
       dict(onset=52,plant=7,rv=6,spray=32,ly=21,cc=20,mat=11,sev=4)),
      ('2026',U+'db6dc553-2026____________v7_ReadyToAnalyze_v2______1.xlsx','csv26',
       dict(onset=50,plant=7,rv=6,spray=32,ly=21,cc=20,mat=11,sev=4))]
ROWS=[]
for yr,p,dirn,C in SPEC:
    ws=openpyxl.load_workbook(p,data_only=True)['모델링_데이터셋']
    have=set(f[:-4] for f in os.listdir(dirn) if f.endswith('.csv'))
    for r in range(2,ws.max_row+1):
        sid=ws.cell(r,1).value
        if sid is None: continue
        sid=str(sid).strip()
        o=ws.cell(r,C['onset']).value
        if not isinstance(o,(int,float)): continue
        b=re.sub(r'_2[56]$','',sid)
        f=b if b in have else re.sub(r'-\d+$','',b)
        if f not in have: continue
        g=lambda k: (ws.cell(r,C[k]).value if isinstance(ws.cell(r,C[k]).value,(int,float)) else np.nan)
        ROWS.append(dict(year=int(yr),ID=b,path=os.path.join(dirn,f+'.csv'),exact=(b in have),
            onset=float(o),plant=g('plant'),rv=g('rv'),spray=g('spray'),
            ly=g('ly'),cc=g('cc'),mat=g('mat'),sev=g('sev'),
            series=('O' if b[3:4]=='O' else 'M')))
N=len(ROWS)
ONSET=np.array([r['onset'] for r in ROWS]); YR=np.array([r['year'] for r in ROWS])
PL=np.array([r['plant'] for r in ROWS]);    RV=np.array([r['rv'] for r in ROWS])
SER=np.array([r['series'] for r in ROWS]);  SPR=np.array([r['spray'] for r in ROWS])
ID=np.array([r['ID'] for r in ROWS])

_cache={}
def load(path):
    if path in _cache: return _cache[path]
    d=list(csv.DictReader(open(path)))
    ta=np.array([float(x['ta']) if x['ta'] not in('','NA') else np.nan for x in d])
    hm=np.array([float(x['hm']) if x['hm'] not in('','NA') else np.nan for x in d])
    rn=np.array([float(x['rn_60m']) if x['rn_60m'] not in('','NA') else 0. for x in d])
    ds=[x['data_dt_str'][:8] for x in d]
    import datetime
    dt=[datetime.datetime.strptime(s,'%Y%m%d').date() for s in ds]
    doy=np.array([t.timetuple().tm_yday for t in dt])
    ud=np.unique(doy); pos=np.searchsorted(ud,doy)
    _cache[path]=(ta,hm,rn,doy,ud,pos)
    return _cache[path]

BASE=dict(rh_on=90.,use_rain=True,rain_ext=0,model='linear',P=10.,temp_mode='hourly',
          ir_num='binary',dry_reset=6,rain_reset=np.nan,temp_range=(20.,33.))
def site(i):
    ta,hm,rn,doy,ud,pos=load(ROWS[i]['path'])
    r=pm.pa_risk(ta,hm,rn,**BASE)
    dmax=np.zeros(len(ud)); np.maximum.at(dmax,pos,r['ACCIR'])
    dsum=np.zeros(len(ud)); np.add.at(dsum,pos,r['IR'])
    tmean=np.zeros(len(ud)); cnt=np.zeros(len(ud))
    np.add.at(tmean,pos,np.nan_to_num(ta)); np.add.at(cnt,pos,1); tmean/=np.maximum(cnt,1)
    rain=np.zeros(len(ud)); np.add.at(rain,pos,rn)
    return ud,tmean,rain,dmax,dsum

def dinoc(i,gb=10.,gr=560.,rm=10.,rn_=2,rw=14):
    ud,tm,ra,_,_=site(i)
    frm=max(PL[i],ud[0]) if np.isfinite(PL[i]) else ud[0]
    on=ud>=frm
    gdd=np.cumsum(np.where(on,np.maximum(tm-gb,0),0))
    ev=(on&(ra>=rm)).astype(int)
    cnt=np.array([ev[max(0,j-rw+1):j+1].sum() for j in range(len(ud))])
    ok=(gdd>=gr)&(cnt>=rn_)
    gonly=ud[np.argmax(gdd>=gr)] if (gdd>=gr).any() else np.nan
    return (ud[np.argmax(ok)] if ok.any() else np.nan), gonly

def firstwarn(i,start,thr=3.0,end=227):
    ud,_,_,dmax,_=site(i)
    if not np.isfinite(start): return np.nan,0
    hit=(dmax>thr)&(ud>=start)&(ud<=end)
    return (ud[np.argmax(hit)] if hit.any() else np.nan), int(hit.sum())
