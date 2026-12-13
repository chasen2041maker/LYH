# -*- coding: utf-8 -*-
import csv, io, math, os, re, itertools
import numpy as np
from scipy import stats
from collections import defaultdict
HERE=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
# 数据目录解析：兼容原工作区（src/LYH/data）与本仓库版式（仓库根的 data/）。
DATA_ROOT = next((p for p in (os.path.join(HERE,'src/LYH/data'),
                              os.path.join(HERE,os.pardir,'data'),
                              os.path.join(HERE,'data'))
                  if os.path.isdir(p)), os.path.join(HERE,'src/LYH/data'))

d=defaultdict(dict); grp={}
for r in csv.DictReader(io.open(os.path.join(DATA_ROOT,'measurements.csv'),encoding='utf-8-sig')):
    if r['day']=='56': d[r['mouse']][r['endpoint']]=float(r['value'])
    grp[r['mouse']]=r['group']
hist=list(csv.DictReader(io.open(os.path.join(DATA_ROOT,'histology.csv'),encoding='utf-8-sig')))
def vals(G,e): return np.array([d[m][e] for m in d if grp[m]==G and e in d[m]])
def sem(v): return v.std(ddof=1)/math.sqrt(len(v))
def hedges(a,b):
    n1,n2=len(a),len(b); sp=math.sqrt(((n1-1)*a.var(ddof=1)+(n2-1)*b.var(ddof=1))/(n1+n2-2))
    return (a.mean()-b.mean())/sp*(1-3/(4*(n1+n2)-9))
def holm(ps):
    o=np.argsort(ps); out=[0]*len(ps); mx=0
    for i,oi in enumerate(o):
        v=min(1.0,(len(ps)-i)*ps[oi]); mx=max(mx,v); out[oi]=mx
    return out
CON=[('N','D'),('S','SF'),('D','F'),('D','P')]
def contrast(e):
    raw=[]
    for a,b in CON:
        A,B=vals(a,e),vals(b,e); t=stats.ttest_ind(A,B,equal_var=False)
        ci=stats.t.interval(0.95,t.df,loc=B.mean()-A.mean(),scale=math.sqrt(A.var(ddof=1)/len(A)+B.var(ddof=1)/len(B)))
        raw.append(dict(diff=B.mean()-A.mean(),lo=ci[0],hi=ci[1],g=hedges(B,A),p=t.pvalue))
    hp=holm([r['p'] for r in raw])
    for i,r in enumerate(raw): r['holm']=hp[i]
    return dict(zip([a+'_'+b for a,b in CON],raw))

CHECKS=[]
def ck(label, got, want, tol=0.011):
    ok = abs(got-want) <= tol*max(1.0,abs(want))
    CHECKS.append((ok,label,got,want))

# group means ± SEM quoted in the text
for e,G,m,s_ in [('AST','N',59.81,3.13),('AST','S',101.59,6.50),('AST','SF',61.24,6.28),
                 ('AST','D',104.97,8.03),('AST','F',52.15,9.33),('AST','P',69.47,6.87),
                 ('ALT','D',18.20,2.40),('ALT','F',15.05,2.63),
                 ('CXCL10','N',297.51,17.18),('CXCL10','D',537.30,16.88),('CXCL10','F',303.45,18.81),('CXCL10','P',447.44,15.31),
                 ('IL6','N',82.90,5.43),('IL6','D',166.66,7.02),('IL6','F',86.22,6.54),('IL6','P',122.33,4.31),
                 ('IFNg','N',320.64,27.90),('IFNg','D',949.37,35.04),('IFNg','F',570.86,46.41),
                 ('TNFa','N',410.32,41.45),('TNFa','D',790.62,42.71),('TNFa','F',451.82,34.07),
                 ('MDA','N',6.81,0.37),('MDA','D',20.08,1.07),('MDA','F',8.54,0.40),('MDA','P',12.73,0.63),
                 ('SOD','N',143.64,5.14),('SOD','D',95.48,5.62),('SOD','F',130.41,4.02)]:
    v=vals(G,e); ck('%s %s mean'%(e,G), v.mean(), m); ck('%s %s sem'%(e,G), sem(v), s_)

A=contrast('AST')
ck('AST N->D diff',A['N_D']['diff'],45.16); ck('AST N->D lo',A['N_D']['lo'],25.69); ck('AST N->D hi',A['N_D']['hi'],64.63)
ck('AST N->D g',A['N_D']['g'],2.48); ck('AST N->D holm',A['N_D']['holm'],0.0021,0.05)
ck('AST D->F diff',A['D_F']['diff'],-52.81); ck('AST D->F lo',A['D_F']['lo'],-79.28); ck('AST D->F hi',A['D_F']['hi'],-26.35)
ck('AST D->F g',A['D_F']['g'],-2.03); ck('AST D->F holm',A['D_F']['holm'],0.0021,0.05)
ck('AST S->SF diff',A['S_SF']['diff'],-40.34); ck('AST S->SF lo',A['S_SF']['lo'],-59.74); ck('AST S->SF hi',A['S_SF']['hi'],-20.95)
ck('AST S->SF g',A['S_SF']['g'],-2.11)
ck('AST D->P diff',A['D_P']['diff'],-35.50); ck('AST D->P lo',A['D_P']['lo'],-58.21); ck('AST D->P hi',A['D_P']['hi'],-12.79)
ck('AST D->P g',A['D_P']['g'],-1.59); ck('AST D->P holm',A['D_P']['holm'],0.0048,0.05)
L=contrast('ALT')
ck('ALT N->D diff',L['N_D']['diff'],1.56); ck('ALT N->D lo',L['N_D']['lo'],-4.23); ck('ALT N->D hi',L['N_D']['hi'],7.35)
ck('ALT N->D holm',L['N_D']['holm'],0.837,0.02)
ck('ALT D->F diff',L['D_F']['diff'],-3.15); ck('ALT D->F lo',L['D_F']['lo'],-10.79); ck('ALT D->F hi',L['D_F']['hi'],4.49)
ck('ALT D->F holm',L['D_F']['holm'],0.837,0.02)
for e,lo,hi,hp in [('CXCL10',-288.11,-179.58,8.0e-7),('IL6',-101.03,-59.84,2.5e-6),('IFNg',-504.13,-252.90,5.9e-5),
                   ('TNFa',-456.52,-221.08,8.6e-5),('MDA',-14.13,-8.94,1.1e-5),('SOD',19.96,49.90,7.2e-4)]:
    C=contrast(e); ck('%s D->F lo'%e,C['D_F']['lo'],lo); ck('%s D->F hi'%e,C['D_F']['hi'],hi)
    ck('%s D->F holm'%e,C['D_F']['holm'],hp,0.10)
S=contrast('SOD'); ck('SOD S->SF diff',S['S_SF']['diff'],8.58); ck('SOD S->SF lo',S['S_SF']['lo'],-1.51)
ck('SOD S->SF hi',S['S_SF']['hi'],18.66); ck('SOD S->SF holm',S['S_SF']['holm'],0.089,0.02)
C=contrast('CXCL10'); ck('CXCL10 N->D g',C['N_D']['g'],4.71)
M=contrast('MDA'); ck('MDA N->D g',M['N_D']['g'],5.53)
# histology medians
for k,want in [('total',[3,2.5,3,3,2.5,2.5]),('inflammation',[1,0,0,1,0.5,0.5])]:
    for g,w in zip(['N','S','SF','D','F','P'],want):
        v=[float(r[k]) for r in hist if r['group']==g]; ck('hist %s %s median'%(k,g), float(np.median(v)), w, 0.001)
ck('fibrosis all zero', sum(float(r['fibrosis']) for r in hist), 0, 0.001)
# edema N->D exact permutation
def permP(a,b):
    obs=abs(np.mean(a)-np.mean(b)); pool=np.array(list(a)+list(b)); n=len(a); c=t=0
    for idx in itertools.combinations(range(len(pool)),n):
        m=np.zeros(len(pool),bool); m[list(idx)]=True; t+=1
        if abs(pool[m].mean()-pool[~m].mean())>=obs-1e-12: c+=1
    return c/t
eN=[float(r['edema']) for r in hist if r['group']=='N']; eD=[float(r['edema']) for r in hist if r['group']=='D']
ck('edema N->D permP', permP(eN,eD), 0.0256, 0.05)
# min detectable d
for n,want in [(8,1.507),(4,2.381)]:
    from scipy.stats import nct, t as tdist
    df=2*n-2; tc=tdist.ppf(0.975,df)
    lo,hi=0.1,10.0
    for _ in range(80):
        mid=(lo+hi)/2; ncp=mid*math.sqrt(n/2)
        pw=1-nct.cdf(tc,df,ncp)+nct.cdf(-tc,df,ncp)
        if pw<0.8: lo=mid
        else: hi=mid
    ck('min detectable d n=%d'%n,(lo+hi)/2,want,0.01)


# ---- claims added after the week-4 records were confirmed lost ----
def _rank(x):
    from scipy.stats import rankdata; return rankdata(x)
def _rho(x,y):
    import numpy as _np
    a=_rank(x); b=_rank(y)
    a=(a-a.mean())/a.std(); b=(b-b.mean())/b.std()
    return float(a@b)/len(a)
_his={r['mouse']:r for r in hist}
_m=[m for m in sorted(d) if m in _his and 'AST' in d[m]]
ck('animals with serum+histology', len(_m), 48, 0)
_ast=[d[m]['AST'] for m in _m]; _alt=[d[m]['ALT'] for m in _m]
ck('rho AST vs total histology', _rho(_ast,[float(_his[m]['total']) for m in _m]), 0.001, 0.004)
for _c,_w in [('CXCL10',0.631),('IL6',0.690),('IFNg',0.711),('TNFa',0.721),('MDA',0.757),('SOD',-0.612)]:
    ck('rho AST vs %s'%_c, _rho(_ast,[d[m][_c] for m in _m]), _w, 0.004)
# within-group centring must collapse those correlations
import numpy as _np
for _c in ['CXCL10','IL6','IFNg','TNFa','MDA','SOD']:
    _x=[];_y=[]
    for _g in ['N','S','SF','D','F','P']:
        _ms=[m for m in _m if grp[m]==_g]
        _a=_np.array([d[m]['AST'] for m in _ms]); _b=_np.array([d[m][_c] for m in _ms])
        _x.append(_a-_a.mean()); _y.append(_b-_b.mean())
    _r=abs(_rho(_np.concatenate(_x),_np.concatenate(_y)))
    ck('within-group |rho| AST vs %s < 0.25'%_c, 1.0 if _r<0.25 else 0.0, 1.0, 0)
# De Ritis medians
for _g,_w in [('N',3.66),('D',5.28),('F',3.52),('P',3.15)]:
    _ms=[m for m in _m if grp[m]==_g]
    ck('De Ritis median %s'%_g, float(_np.median([d[m]['AST']/d[m]['ALT'] for m in _ms])), _w, 0.01)
# triplet vs prednisolone, Holm across the eight day-56 endpoints
from scipy.stats import ttest_ind as _tt
_E=['AST','ALT','CXCL10','IL6','IFNg','TNFa','MDA','SOD']
def _vals(_g,_e): return [d[m][_e] for m in _m if grp[m]==_g]
_ps=[_tt(_vals('P',_e),_vals('F',_e),equal_var=False).pvalue for _e in _E]
_o=_np.argsort(_ps); _h=[0.0]*8; _mx=0.0
for _i,_oi in enumerate(_o):
    _v=min(1.0,(8-_i)*_ps[_oi]); _mx=max(_mx,_v); _h[_oi]=_mx
for _e,_w in [('CXCL10',0.0003),('IL6',0.0035),('TNFa',0.0495),('MDA',0.0009)]:
    ck('F vs P Holm %s'%_e, _h[_E.index(_e)], _w, 0.0006)
_nsig=[_e for _e,_v in zip(_E,_h) if _v>=0.05]
ck('F vs P: four endpoints ns', len(_nsig), 4, 0)

bad=[c for c in CHECKS if not c[0]]
print('checks: %d   failed: %d'%(len(CHECKS),len(bad)))
for ok,lab,got,want in bad: print('  FAIL %-28s got %.6g want %.6g'%(lab,got,want))
