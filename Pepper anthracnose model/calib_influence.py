import sys; sys.path.insert(0,'.')
import common2 as C
from common2 import *
import numpy as np, openpyxl, itertools, pickle, time
import pamodel as pm
from scipy.stats import mannwhitneyu, rankdata

# 관측 피해도 (두 해)
U='/root/.claude/uploads/59bb29a9-9497-5b11-ac33-342a7c128a16/'
INC={}
for tag,p,sfx in (('2025',U+'5cf10511-2025____________________v10_ReadyToAnalyze_v5.xlsx','_25'),
                  ('2026',U+'0b7c0941-2026__________________v7_ReadyToAnalyze_v2.xlsx','')):
    ws=openpyxl.load_workbook(p,data_only=True)['모델링_데이터셋']
    for r in range(2,ws.max_row+1):
        i=str(ws.cell(r,1).value); v=ws.cell(r,4).value
        k=i[:-len(sfx)] if sfx and i.endswith(sfx) else i
        if v is not None: INC[(int(tag),k)]=float(v)
INCV=np.array([INC[(y,l)] for y,l in zip(C.YEAR,C.LABEL)])
BIN=(INCV>0).astype(int)
np.save('incv.npy',INCV)
print('통합 n=%d, 발생 %d / 비발생 %d'%(len(INCV),BIN.sum(),(1-BIN).sum()))

def auc(x,b):
    r=rankdata(x); n1=b.sum(); n0=len(b)-n1
    return (r[b==1].sum()-n1*(n1+1)/2)/(n1*n0)
