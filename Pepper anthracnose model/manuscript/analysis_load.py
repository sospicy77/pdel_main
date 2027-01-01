import sys, os, re, numpy as np, openpyxl
sys.path.insert(0,'/tmp/claude-0/s/178966571559/scratchpad')
import pamodel as pm, csv as _csv
U='/root/.claude/uploads/59bb29a9-9497-5b11-ac33-342a7c128a16/'
SPEC=[('2025',U+'dcba5cb8-2025_________________________.xlsx','csv',
       dict(grp=2,lab=3,sev=4,rv=6,plant=7,mat=11,cc=20,ly=21,tot=32,
            m5=38,m6=39,m7=40,m8=41,onset=52,expo=55,wri=56)),
      ('2026',U+'db6dc553-2026____________v7_ReadyToAnalyze_v2______1.xlsx','csv26',
       dict(grp=2,lab=3,sev=4,rv=6,plant=7,mat=11,cc=20,ly=21,tot=32,
            m5=36,m6=37,m7=38,m8=39,onset=50,expo=53,wri=54))]
RAW=[]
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
        if b.startswith('Y25M032'): continue          # 전면 제외 (사용자 지시)
        RAW.append(dict(year=int(yr),ID=b,path=os.path.join(dirn,f+'.csv'),
                        series=('O' if b[3:4]=='O' else 'M'),**{k:g(k) for k in C}))
# --- 동일 기상파일 중복 정리: 같은 해·같은 파일이면 피해 큰 쪽만 ---
best={}
for r in RAW:
    k=(r['year'],r['path'],r['series'])
    cur=best.get(k)
    sc=(0 if np.isnan(r['sev']) else r['sev'], 0 if np.isnan(r['lab']) else r['lab'])
    if cur is None or sc>cur[0]: best[k]=(sc,r)
ROWS=[v[1] for v in best.values()]
ROWS.sort(key=lambda r:(r['year'],r['ID']))
N=len(ROWS)
def arr(k): return np.array([r[k] for r in ROWS],dtype=float)
ID=np.array([r['ID'] for r in ROWS]); SER=np.array([r['series'] for r in ROWS])
YR=arr('year').astype(int)
M5,M6,M7,M8=arr('m5'),arr('m6'),arr('m7'),arr('m8')
PL,ONSET,RV,SEV,LAB=arr('plant'),arr('onset'),arr('rv'),arr('sev'),arr('lab')
CC,LY,MAT,WRI=arr('cc'),arr('ly'),arr('mat'),arr('wri')
MB={5:(121,151),6:(152,181),7:(182,212),8:(213,243)}
_c={}
def site(i):
    p=ROWS[i]['path']
    if p in _c: return _c[p]
    d=list(_csv.DictReader(open(p)))
    ds=np.array([int(x['data_dt_str'][4:6]) for x in d]),None
    mo=np.array([int(x['data_dt_str'][4:6]) for x in d]); dy=np.array([int(x['data_dt_str'][6:8]) for x in d])
    cum=[0,31,59,90,120,151,181,212,243]
    doy=np.array([cum[m-1]+dd for m,dd in zip(mo,dy)])
    ta=np.array([float(x['ta']) if x['ta'] not in ('','None') else np.nan for x in d])
    hm=np.array([float(x['hm']) if x['hm'] not in ('','None') else np.nan for x in d])
    rn=np.array([float(x['rn_60m']) if x['rn_60m'] not in ('','None') else 0. for x in d])
    ud=np.unique(doy)
    tm=np.array([np.nanmean(ta[doy==u]) for u in ud])
    ra=np.array([np.nansum(rn[doy==u]) for u in ud])
    _c[p]=(ud,tm,ra,(doy,ta,hm,rn))
    return _c[p]
def dinoc(i,gb=10.,gr=560.,rm=10.,rn_=2,rw=21):
    ud,tm,ra,_=site(i)
    frm=max(PL[i],ud[0]) if np.isfinite(PL[i]) else ud[0]
    on=ud>=frm
    dd=np.where(on,np.maximum(np.nan_to_num(tm,nan=gb)-gb,0),0.)
    gdd=np.cumsum(dd); okt=gdd>=gr
    ev=(on&(ra>=rm)).astype(int)
    cnt=np.array([ev[max(0,j-rw+1):j+1].sum() for j in range(len(ud))])
    ok=okt&(cnt>=rn_)
    if not ok.any(): return np.nan,np.nan
    gd=ud[okt][0] if okt.any() else np.nan
    return float(ud[ok][0]), float(gd)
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
