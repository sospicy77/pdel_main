import sys; sys.path.insert(0,'.')
import numpy as np, openpyxl, os, re, csv, datetime
import pamodel as pm
U='/root/.claude/uploads/59bb29a9-9497-5b11-ac33-342a7c128a16/'
SPEC=[('2025',U+'dcba5cb8-2025_________________________.xlsx','csv',
       dict(grp=2,lab=3,sev=4,rv=6,plant=7,mat=11,cc=20,ly=21,tot=32,
            m5=38,m6=39,m7=40,m8=41,onset=52,expo=55,wri=56,dates=57)),
      ('2026',U+'db6dc553-2026____________v7_ReadyToAnalyze_v2______1.xlsx','csv26',
       dict(grp=2,lab=3,sev=4,rv=6,plant=7,mat=11,cc=20,ly=21,tot=32,
            m5=36,m6=37,m7=38,m8=39,onset=50,expo=53,wri=54))]
ROWS=[];EXCL=[]
for yr,p,dirn,C in SPEC:
    ws=openpyxl.load_workbook(p,data_only=True)['모델링_데이터셋']
    have=set(f[:-4] for f in os.listdir(dirn) if f.endswith('.csv'))
    for r in range(2,ws.max_row+1):
        sid=ws.cell(r,1).value
        if sid is None: continue
        sid=str(sid).strip(); b=re.sub(r'_2[56]$','',sid)
        f=b if b in have else re.sub(r'-\d+$','',b)
        if f not in have: continue
        g=lambda k:(ws.cell(r,C[k]).value if isinstance(ws.cell(r,C[k]).value,(int,float)) else np.nan)
        dd=[]
        if 'dates' in C:
            v=ws.cell(r,C['dates']).value
            if v is not None:
                dd=[int(x) for x in re.findall(r'\d+',str(v))]
        rec=dict(year=int(yr),ID=b,path=os.path.join(dirn,f+'.csv'),
                 series=('O' if b[3:4]=='O' else 'M'),sprayDOY=dd,
                 **{k:g(k) for k in C if k!='dates'})
        (EXCL if b.startswith('Y25M032') else ROWS).append(rec)
N=len(ROWS)
def arr(k): return np.array([r[k] for r in ROWS],dtype=float)
ID=np.array([r['ID'] for r in ROWS]); SER=np.array([r['series'] for r in ROWS])
YR=arr('year').astype(int); TOT=arr('tot')
M5,M6,M7,M8=arr('m5'),arr('m6'),arr('m7'),arr('m8')
PL=arr('plant'); ONSET=arr('onset'); RV=arr('rv'); SEV=arr('sev'); LAB=arr('lab')
CC=arr('cc'); LY=arr('ly'); WRI=arr('wri'); EXPO=arr('expo'); MAT=arr('mat')
SPD=[r['sprayDOY'] for r in ROWS]
_c={}
def load(p):
    if p in _c: return _c[p]
    d=list(csv.DictReader(open(p)))
    f=lambda k,dv: np.array([float(x[k]) if x[k] not in('','NA') else dv for x in d])
    ta,hm,rn=f('ta',np.nan),f('hm',np.nan),f('rn_60m',0.)
    doy=np.array([datetime.datetime.strptime(x['data_dt_str'][:8],'%Y%m%d').date().timetuple().tm_yday for x in d])
    ud=np.unique(doy); pos=np.searchsorted(ud,doy)
    _c[p]=(ta,hm,rn,doy,ud,pos); return _c[p]
BASE=dict(rh_on=90.,use_rain=True,rain_ext=0,model='linear',P=10.,temp_mode='hourly',
          ir_num='binary',dry_reset=6,rain_reset=np.nan,temp_range=(20.,33.))
def site(i):
    ta,hm,rn,doy,ud,pos=load(ROWS[i]['path'])
    r=pm.pa_risk(ta,hm,rn,**BASE)
    dmax=np.zeros(len(ud)); np.maximum.at(dmax,pos,r['ACCIR'])
    tm=np.zeros(len(ud)); c=np.zeros(len(ud))
    np.add.at(tm,pos,np.nan_to_num(ta)); np.add.at(c,pos,1); tm/=np.maximum(c,1)
    ra=np.zeros(len(ud)); np.add.at(ra,pos,rn)
    return ud,tm,ra,dmax
def dinoc(i,gb=10.,gr=560.,rm=10.,rn_=2,rw=14):
    ud,tm,ra,_=site(i)
    frm=max(PL[i],ud[0]) if np.isfinite(PL[i]) else ud[0]
    on=ud>=frm
    gdd=np.cumsum(np.where(on,np.maximum(tm-gb,0),0))
    ev=(on&(ra>=rm)).astype(int)
    cnt=np.array([ev[max(0,j-rw+1):j+1].sum() for j in range(len(ud))])
    ok=(gdd>=gr)&(cnt>=rn_)
    go=ud[np.argmax(gdd>=gr)] if (gdd>=gr).any() else np.nan
    return (ud[np.argmax(ok)] if ok.any() else np.nan), go
MB={5:(121,151),6:(152,181),7:(182,212),8:(213,243)}
def saved_monthly(D,m5,m6,m7,m8):
    if np.isnan(D): return np.nan
    s=0.
    for mo,cnt in ((5,m5),(6,m6),(7,m7),(8,m8)):
        a,b=MB[mo]; nd=b-a+1
        if np.isnan(cnt) or cnt==0: continue
        if D>b: s+=cnt
        elif D<=a: pass
        else: s+=cnt*(D-a)/nd
    return s
def saved_exact(D,dts):
    if np.isnan(D) or not dts: return np.nan
    return float(sum(1 for d in dts if d<D))
