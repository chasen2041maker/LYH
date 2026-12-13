# -*- coding: utf-8 -*-
"""Redraw the formal-cohort serum figures from the per-animal records (n=8/group)."""
import csv, io, math, os, itertools
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
from scipy import stats
from collections import defaultdict
import matplotlib.font_manager as fm

# a CJK face so panel titles can match the source figure set
for _p in ('/System/Library/Fonts/Supplemental/Arial Unicode.ttf',
           '/Library/Fonts/Arial Unicode.ttf'):
    if os.path.exists(_p):
        fm.fontManager.addfont(_p)
        plt.rcParams['font.family'] = fm.FontProperties(fname=_p).get_name()
        break
plt.rcParams['axes.unicode_minus'] = False

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
# 数据目录解析：兼容原工作区（src/LYH/data）与本仓库版式（仓库根的 data/）。
DATA_ROOT = next((p for p in (os.path.join(HERE,'src/LYH/data'),
                              os.path.join(HERE,os.pardir,'data'),
                              os.path.join(HERE,'data'))
                  if os.path.isdir(p)), os.path.join(HERE,'src/LYH/data'))

OUT  = os.path.join(HERE, 'newfigs'); os.makedirs(OUT, exist_ok=True)

d = defaultdict(dict); grp = {}
for r in csv.DictReader(io.open(os.path.join(DATA_ROOT,'measurements.csv'), encoding='utf-8-sig')):
    if r['day'] == '56': d[r['mouse']][r['endpoint']] = float(r['value'])
    grp[r['mouse']] = r['group']

G6  = ['N','S','SF','D','F','P']
COL = {'N':'#808080','S':'#7E57A4','SF':'#3170B0','D':'#3C855B','F':'#E67E34','P':'#C54A57'}
# drug table rows: sintilimab, D-1553, IN10018, prednisolone
DRUG = {'N':'----','S':'+---','SF':'+-+-','D':'++--','F':'+++-','P':'++-+'}
CON = [('N','D'),('S','SF'),('D','F'),('D','P')]

def vals(G,e): return np.array([d[m][e] for m in d if grp[m]==G and e in d[m]])
def holm(ps):
    o=np.argsort(ps); out=[0]*len(ps); mx=0
    for i,oi in enumerate(o):
        v=min(1.0,(len(ps)-i)*ps[oi]); mx=max(mx,v); out[oi]=mx
    return out
def stars(p):
    return '****' if p<1e-4 else '***' if p<1e-3 else '**' if p<1e-2 else '*' if p<0.05 else 'ns'
def corrected(e):
    ps=[]
    for a,b in CON:
        ps.append(stats.ttest_ind(vals(a,e),vals(b,e),equal_var=False).pvalue)
    return dict(zip(CON, holm(ps)))

IDX = {g:i for i,g in enumerate(G6)}

def panel(ax, e, title, ylab, groups=G6, ymax_hint=None):
    gi = [IDX[g] for g in groups]
    xs = np.arange(len(groups))
    tops = []
    for x,g in zip(xs, groups):
        v = vals(g,e); m = v.mean(); se = v.std(ddof=1)/math.sqrt(len(v))
        ax.bar(x, m, width=.62, facecolor='none', edgecolor=COL[g], linewidth=2.0, zorder=2)
        ax.errorbar(x, m, yerr=se, fmt='none', ecolor=COL[g], elinewidth=1.8, capsize=5, capthick=1.8, zorder=3)
        rng = np.random.RandomState(abs(hash(g+e)) % 2**31)
        jit = (rng.rand(len(v))-.5)*.26
        ax.scatter(x+jit, v, s=34, color=COL[g], zorder=4, linewidths=0)
        tops.append(max(m+se, v.max()))
    hi = max(tops)
    span = hi - min(0, min(vals(g,e).min() for g in groups))
    hp = corrected(e)
    use = [(a,b) for a,b in CON if a in groups and b in groups]
    # bracket tiers: S-SF & D-F low, D-P mid, N-D high
    tier = {('S','SF'):0, ('D','F'):0, ('D','P'):1, ('N','D'):2}
    step = span*0.115
    for a,b in use:
        x1,x2 = groups.index(a), groups.index(b)
        y = hi + step*(1.0+tier[(a,b)]*1.05)
        ax.plot([x1,x1,x2,x2],[y,y+step*.16,y+step*.16,y],lw=1.3,color='black',zorder=5)
        ax.text((x1+x2)/2, y+step*.20, stars(hp[(a,b)]), ha='center', va='bottom', fontsize=12)
    top_tier = max((tier[(a,b)] for a,b in use), default=0)
    ax.set_ylim(0, hi + step*(1 + top_tier*1.05) + step*0.95)
    ax.set_xlim(-0.72, len(groups)-0.28)
    ax.set_title(title, fontsize=14, fontweight='bold', pad=12)
    ax.set_ylabel(ylab, fontsize=12, fontweight='bold')
    ax.set_xticks([]); ax.spines['top'].set_visible(False); ax.spines['right'].set_visible(False)
    ax.spines['left'].set_linewidth(1.4); ax.spines['bottom'].set_linewidth(1.4)
    ax.tick_params(axis='y', labelsize=11, width=1.4)
    ax.yaxis.set_major_locator(MaxNLocator(nbins=5, steps=[1,2,2.5,5,10]))
    # drug table beneath the axis
    all_names = ['Sintilimab','D-1553','IN10018','Prednisolone']
    # keep only the rows that at least one displayed group actually received
    rows = [r for r in range(4) if any(DRUG[g][r] == '+' for g in groups)]
    names = [all_names[r] for r in rows]
    blend = ax.get_xaxis_transform()          # x in data coords, y in axes fraction
    for i_r, r in enumerate(rows):
        nm = names[i_r]
        yy = -0.075 - i_r*0.070
        ax.text(-0.02, yy, nm, transform=ax.transAxes, ha='right', va='center', fontsize=10)
        for x,g in zip(xs, groups):
            ax.text(x, yy, '+' if DRUG[g][r]=='+' else '−',
                    transform=blend, ha='center', va='center',
                    fontsize=12, clip_on=False)
    return ax

def grid(endpoints, fname, ncol=2, figsize=None, letters=True):
    n=len(endpoints); nrow=int(math.ceil(n/ncol))
    fig,axes=plt.subplots(nrow,ncol,figsize=figsize or (12.5, 4.9*nrow))
    axes=np.atleast_1d(axes).ravel()
    for i,(e,title,ylab) in enumerate(endpoints):
        panel(axes[i], e, title, ylab)
        if letters:
            axes[i].text(-0.22, 1.10, chr(65+i), transform=axes[i].transAxes,
                         fontsize=20, fontweight='bold', va='top')
    for j in range(n,len(axes)): axes[j].axis('off')
    plt.subplots_adjust(hspace=0.60, wspace=0.42, left=0.17, right=0.97, top=0.93, bottom=0.12)
    p=os.path.join(OUT,fname); fig.savefig(p,dpi=200,bbox_inches='tight',facecolor='white'); plt.close(fig)
    print('wrote',p)

# --- the six inflammation / oxidative-stress endpoints (paper figure 6)
grid([('CXCL10','CXCL10','CXCL10 (pg/mL)'),('IL6','IL-6','IL-6 (pg/mL)'),
      ('IFNg','IFN-γ','IFN-γ (pg/mL)'),('TNFa','TNF-α','TNF-α (pg/mL)'),
      ('MDA','MDA','MDA (nmol/mL)'),('SOD','SOD','SOD (ng/mL)')], 'Fig6_n8.png')

# --- day-56 transaminases, all six groups (supplementary figure S10)
grid([('ALT','第8周  ALT','ALT (U/L)'),('AST','第8周  AST','AST (U/L)')], 'FigS10_n8.png',
     ncol=2, figsize=(12.5,5.2))

# --- week-8 double vs triple, n=8 (lower half of paper figure 5)
fig, axes = plt.subplots(1, 2, figsize=(12.5, 5.2))
for ax, (e, title, ylab) in zip(axes, [('ALT','第8周  ALT','ALT (U/L)'), ('AST','第8周  AST','AST (U/L)')]):
    panel(ax, e, title, ylab, groups=['D','F'])
for ax, L in zip(axes, 'CD'):
    ax.text(-0.22, 1.10, L, transform=ax.transAxes, fontsize=20, fontweight='bold', va='top')
plt.subplots_adjust(wspace=0.42, left=0.17, right=0.97, top=0.90, bottom=0.14)
p = os.path.join(OUT, 'Fig5_lower_n8.png')
fig.savefig(p, dpi=200, bbox_inches='tight', facecolor='white'); plt.close(fig)
print('wrote', p)
