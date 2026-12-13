# -*- coding: utf-8 -*-
"""Does the week-8 AST signal track liver histology or systemic inflammation?
Per-animal analysis on the only timepoint with source records (day 56, n=48)."""
import csv, io, os, math, itertools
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
    his[r['mouse']] = {k: float(r[k]) for k in ('steatosis','inflammation','edema','total','fibrosis')}

mice = sorted(m for m in ser if m in his and 'AST' in ser[m])
print('animals with both serum and histology at day 56:', len(mice))

def col(name):
    if name in ('steatosis','inflammation','edema','total','fibrosis'):
        return np.array([his[m][name] for m in mice])
    return np.array([ser[m][name] for m in mice])

def perm_spearman(x, y, n=20000, seed=20261213):
    r = stats.spearmanr(x, y).statistic
    rng = np.random.RandomState(seed)
    cnt = sum(abs(stats.spearmanr(x, rng.permutation(y)).statistic) >= abs(r) - 1e-12 for _ in range(n))
    return r, (cnt + 1) / (n + 1)

print('\n--- De Ritis ratio (AST/ALT) by group, day 56 ---')
for g in ['N','S','SF','D','F','P']:
    ms=[m for m in mice if grp[m]==g]
    rr=np.array([ser[m]['AST']/ser[m]['ALT'] for m in ms])
    print('  %-3s n=%d  AST/ALT = %5.2f +- %4.2f   (median %5.2f)'%(g,len(ms),rr.mean(),rr.std(ddof=1)/math.sqrt(len(rr)),np.median(rr)))

print('\n--- Spearman: serum enzymes vs per-animal liver histology (all 48 animals) ---')
for enz in ('AST','ALT'):
    for h in ('total','inflammation','edema','steatosis'):
        r,p = perm_spearman(col(enz), col(h))
        print('  %-4s vs %-13s rho = %+.3f   permutation P = %.4f %s'%(enz,h,r,p,'*' if p<0.05 else ''))

print('\n--- Spearman: serum enzymes vs systemic inflammation / oxidative stress ---')
for enz in ('AST','ALT'):
    for c in ('CXCL10','IL6','IFNg','TNFa','MDA','SOD'):
        r,p = perm_spearman(col(enz), col(c))
        print('  %-4s vs %-8s rho = %+.3f   permutation P = %.4f %s'%(enz,c,r,p,'*' if p<0.05 else ''))

print('\n--- AST vs ALT, per animal ---')
r,p = perm_spearman(col('AST'), col('ALT'))
print('  rho = %+.3f   permutation P = %.4f'%(r,p))

print('\n--- within-group (control removed) : does AST still track inflammation? ---')
sub=[m for m in mice if grp[m]!='N']
def sc(name,ms):
    return np.array([his[m][name] if name in ('total','inflammation','edema','steatosis') else ser[m][name] for m in ms])
for c in ('total','IL6','TNFa','CXCL10'):
    r,p = perm_spearman(sc('AST',sub), sc(c,sub))
    print('  AST vs %-8s (n=%d, no control) rho = %+.3f  P = %.4f %s'%(c,len(sub),r,p,'*' if p<0.05 else ''))
