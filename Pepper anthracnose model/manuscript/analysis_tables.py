import sys; sys.path.insert(0,'/tmp/claude-0/s/178966571559/scratchpad')
from msdata import *
import numpy as np
from scipy.stats import spearmanr, mannwhitneyu, fisher_exact
d=None
print('=== 표본 ===')
print('saving set (2026 M, D_inoc 산출):',int(S26.sum()))
print('safety set (D_inoc & onset):',int(ALL.sum()),
      '| 2025',int((ALL&(YR==2025)).sum()),'| 2026',int((ALL&(YR==2026)).sum()),
      '| M',int((ALL&(SER=='M')).sum()),'| O',int((ALL&(SER=='O')).sum()))
print('\n=== 연도별 기상 (M계열 중앙값) ===')
for y in (2025,2026):
    k=(YR==y)&(SER=='M')&np.isfinite(D)
    print(' %d  n=%d  D_inoc 중앙 %.0f  rain-limited %.0f%%'%(
        y,k.sum(),np.median(D[k]),100*np.mean(D[k]>G[k]+.5)))
print('\n=== 고정일 vs 모형 ===')
for st,lab in [(171,'20 Jun'),(182,'1 Jul'),(185,'4 Jul'),(189,'8 Jul'),(196,'15 Jul')]:
    p,n_=sav26(st); v,nn,mn,md=safety(st)
    v25=safety(st,YR==2025)[0]; v26=safety(st,YR==2026)[0]
    print(' %-7s saved %5.1f%% (%5.0f)  fail %d (25:%d 26:%d)  min lead %+.0f  med %+.0f'%(lab,p,n_,v,v25,v26,mn,md))
p,n_=sav26(D); v,nn,mn,md=safety(D)
print(' %-7s saved %5.1f%% (%5.0f)  fail %d (25:%d 26:%d)  min lead %+.0f  med %+.0f'%('model',p,n_,v,safety(D,YR==2025)[0],safety(D,YR==2026)[0],mn,md))
print('\n=== 연도 교차검증 (고정일을 한 해에 맞춘 뒤 다른 해 적용) ===')
for tune,test in ((2025,2026),(2026,2025)):
    k=ALL&(YR==tune); best=int(np.floor(ONSET[k].min()))   # 위반 0 인 가장 늦은 날
    v,nn,mn,md=safety(best,YR==test); p,_=sav26(best)
    print(' tune %d -> DOY %d | test %d: fail %d/%d, min lead %+.0f | 2026 saving %.1f%%'%(
        tune,best,test,v,nn,mn,p))
print('\n=== 5-6월 살포의 교란 여부 (2026 M) ===')
E=(M5+M6)[S26]
for nm,v in (('continuous cropping',CC),('anthracnose last year',LY),('weed mat',MAT),
             ('weather risk AIRs',WRI),('planting DOY',PL),('cultivar resistance',RV),('D_inoc',D)):
    x=np.asarray(v,float)[S26]; m=np.isfinite(x)
    r,pp=spearmanr(E[m],x[m]); print('  %-14s rho %+.3f  P %.3f  (n=%d)'%(nm,r,pp,m.sum()))
