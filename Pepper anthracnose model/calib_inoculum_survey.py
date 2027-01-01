import sys; sys.path.insert(0,'.')
from rainmod import *          # TA,HM,RN,ONSET,YR,ID,SEV,PL,LY,CC,K,EV,NE,DSTART,build,ev,DD,fd,GDD,RAIN_COND,afterplant,ROWS,N
import numpy as np, openpyxl
from scipy.stats import spearmanr, mannwhitneyu, fisher_exact

U='/root/.claude/uploads/59bb29a9-9497-5b11-ac33-342a7c128a16/'
# 컬럼: (2025열, 2026열)
COLS = {
 '제초매트':(11,11), '잡초_중상':(12,12), '연작':(20,20), '작년_탄저발생':(21,21),
 '인근고추밭_50m':(23,23), '이환과_즉시제거':(54,52), '재식밀도':(10,10),
 '잎젖음_스프링클러':(15,15), '관개_실시':(16,16), '지지대_비1자형':(17,17),
 '성묘_상부너비':(9,9), '추비_7월이후':(14,14), '병해충_피해_상':(19,19),
}
_SH={}
for tag,p in (('2025',U+'dcba5cb8-2025_________________________.xlsx'),
              ('2026',U+'db6dc553-2026____________v7_ReadyToAnalyze_v2______1.xlsx')):
    ws=openpyxl.load_workbook(p,data_only=True)['모델링_데이터셋']
    d={}
    for r in range(2,ws.max_row+1):
        v=ws.cell(r,1).value
        if v is None: continue
        d[str(v).strip()]=r
    _SH[tag]=(ws,d)

def _lookup(year,sid,col):
    ws,d=_SH[str(year)]
    for cand in (sid, sid+'_25', sid+'_26'):
        if cand in d: return ws.cell(d[cand],col).value
    return None

# -1 쌍 통합 시 어느 ID 를 썼는지 rainmod 의 ID 가 기준행
VARS={}
for name,(c25,c26) in COLS.items():
    a=np.full(N,np.nan)
    for i in range(N):
        v=_lookup(int(YR[i]),ID[i], c25 if YR[i]==2025 else c26)
        if isinstance(v,(int,float)): a[i]=float(v)
    VARS[name]=a

LAG = ONSET - DSTART          # 접종원 가용일부터 초발까지 경과일
BIN = [k for k,v in VARS.items() if set(np.unique(v[K][~np.isnan(v[K])]))<= {0.,1.}]
CON = [k for k in VARS if k not in BIN]
