# -*- coding: utf-8 -*-
"""Refinement: Holm correction, and within-group correlations to rule out a pure group effect."""
import csv, io, os, math
import numpy as np
from scipy import stats
from collections import defaultdict

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
# 数据目录解析：兼容原工作区（src/LYH/data）与本仓库版式（仓库根的 data/）。
DATA_ROOT = next((p for p in (os.path.join(HERE,'src/LYH/data'),
                              os.path.join(HERE,os.pardir,'data'),
                              os.path.join(HERE,'data'))
                  if os.path.isdir(p)), os.path.join(HERE,'src/LYH/data'))

ser = defaultdict(dict); grp = {}
for r in csv.DictReader(io.open(os.path.join(DATA_ROOT,'measurements.csv'), encoding='utf-8-sig')):
    if r['day'] == '56': ser[r['mouse']][r['endpoint']] = float(r['value'])
    grp[r['mouse']] = r['group']
his = {}
for r in csv.DictReader(io.open(os.path.join(DATA_ROOT,'histology.csv'), encoding='utf-8-sig')):
    his[r['mouse']] = {k: float(r[k]) for k in ('steatosis','inflammation','edema','total')}
mice = sorted(m for m in ser if m in his and 'AST' in ser[m])
G6 = ['N','S','SF','D','F','P']

def get(name, ms):
    return np.array([his[m][name] if name in ('steatosis','inflammation','edema','total') else ser[m][name] for m in ms])

def perm_rho(x, y, n=50000, seed=20261213):
    """Spearman rho with an exact-style permutation P, vectorised on ranks."""
    rx = stats.rankdata(x); ry = stats.rankdata(y)
    rx = (rx - rx.mean()) / rx.std(); ry0 = (ry - ry.mean()) / ry.std()
    r = float(rx @ ry0) / len(rx)
    rng = np.random.RandomState(seed)
    P = np.array([rng.permutation(ry0) for _ in range(n)])
    null = P @ rx / len(rx)
    return r, (np.sum(np.abs(null) >= abs(r) - 1e-12) + 1) / (n + 1)

def holm(ps):
    o = np.argsort(ps); out = [0.0]*len(ps); mx = 0.0
    for i, oi in enumerate(o):
        v = min(1.0, (len(ps)-i)*ps[oi]); mx = max(mx, v); out[oi] = mx
    return out

CYT = ['CXCL10','IL6','IFNg','TNFa','MDA','SOD']
HIS = ['total','inflammation','edema','steatosis']

print('=== family A: AST vs liver histology (4 tests, Holm within family) ===')
ps=[];rs=[]
for h in HIS:
    r,p = perm_rho(get('AST',mice), get(h,mice)); rs.append(r); ps.append(p)
for h,r,p,hp in zip(HIS,rs,ps,holm(ps)):
    print('  AST vs %-13s rho=%+.3f  P=%.4f  Holm=%.4f %s'%(h,r,p,hp,'*' if hp<0.05 else ''))

print('\n=== family B: AST vs systemic inflammation / oxidative stress (6 tests, Holm) ===')
ps=[];rs=[]
for c in CYT:
    r,p = perm_rho(get('AST',mice), get(c,mice)); rs.append(r); ps.append(p)
for c,r,p,hp in zip(CYT,rs,ps,holm(ps)):
    print('  AST vs %-8s rho=%+.3f  P=%.4f  Holm=%.4f %s'%(c,r,p,hp,'*' if hp<0.05 else ''))

print('\n=== family C: ALT, same two families ===')
for fam,names in (('histology',HIS),('systemic',CYT)):
    ps=[];rs=[]
    for c in names:
        r,p = perm_rho(get('ALT',mice), get(c,mice)); rs.append(r); ps.append(p)
    for c,r,p,hp in zip(names,rs,ps,holm(ps)):
        print('  [%-9s] ALT vs %-13s rho=%+.3f  P=%.4f  Holm=%.4f %s'%(fam,c,r,p,hp,'*' if hp<0.05 else ''))

print('\n=== is the AST-inflammation link merely a group-level effect? ===')
print('within each group separately (n=8), Spearman AST vs marker:')
for c in ['IL6','TNFa','MDA']:
    row=[]
    for g in G6:
        ms=[m for m in mice if grp[m]==g]
        row.append('%s %+.2f'%(g, stats.spearmanr(get('AST',ms), get(c,ms)).statistic))
    print('  AST vs %-6s '%c + '  '.join(row))
# group-mean-centred (within-group) pooled correlation = removes all between-group variance
print('\npooled WITHIN-group correlation (each variable centred on its own group mean):')
ps=[];rs=[]
for c in CYT+['total']:
    xa=[];ya=[]
    for g in G6:
        ms=[m for m in mice if grp[m]==g]
        a=get('AST',ms); b=get(c,ms)
        xa.append(a-a.mean()); ya.append(b-b.mean())
    x=np.concatenate(xa); y=np.concatenate(ya)
    r,p = perm_rho(x,y); rs.append(r); ps.append(p)
for c,r,p,hp in zip(CYT+['total'],rs,ps,holm(ps)):
    print('  AST vs %-8s rho=%+.3f  P=%.4f  Holm=%.4f %s'%(c,r,p,hp,'*' if hp<0.05 else ''))

print('\n=== De Ritis (AST/ALT), per animal, by group ===')
for g in G6:
    ms=[m for m in mice if grp[m]==g]
    rr=np.array([ser[m]['AST']/ser[m]['ALT'] for m in ms])
    print('  %-3s median %5.2f   IQR %5.2f-%5.2f   range %5.2f-%6.2f'%(
        g, np.median(rr), np.percentile(rr,25), np.percentile(rr,75), rr.min(), rr.max()))
nd=[m for m in mice if grp[m]=='N']; dd=[m for m in mice if grp[m]=='D']
rn=np.array([ser[m]['AST']/ser[m]['ALT'] for m in nd]); rd=np.array([ser[m]['AST']/ser[m]['ALT'] for m in dd])
print('  N vs D De Ritis: Mann-Whitney P = %.4f'%stats.mannwhitneyu(rn,rd,alternative='two-sided').pvalue)
