# -*- coding: utf-8 -*-
"""正式实验（formal cohort）图集：全部由逐只原始记录绘制。

只用正式实验的数据。条件批（时程）、植瘤批（荷瘤）、预实验三个队列一概不纳入。

数据来源（均为逐只/逐样本原始表）：
  measurements.csv  48 只 × 体重 19 时点 + D56 八项血清
  histology.csv     48 份组织学分项与总分
  flow_P1.csv       24 样本 × 肝/脾 × CD45/CD3/CD4/CD8
  P2/P2_animals.csv 23 只 肝 CD8 门内 GZMB/IFN-γ/TNF-α 的 MdFI
  myeloid_0804.csv  N/D/F 三库髓系亚群计数（每组仅 1 库，n=1）
  animals.csv       性别与面板归属
"""
import csv, io, math, os, itertools, json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
from scipy import stats
from collections import defaultdict, OrderedDict
import matplotlib.font_manager as fm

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

DAT  = DATA_ROOT
OUT  = os.path.join(HERE, 'formal_figs'); os.makedirs(OUT, exist_ok=True)

G6   = ['N', 'S', 'SF', 'D', 'F', 'P']
COL  = {'N': '#808080', 'S': '#7E57A4', 'SF': '#3170B0',
        'D': '#3C855B', 'F': '#E67E34', 'P': '#C54A57'}
# 四行用药表：信迪利单抗、D-1553、IN10018、泼尼松龙
DRUG = {'N': '----', 'S': '+---', 'SF': '+-+-', 'D': '++--', 'F': '+++-', 'P': '++-+'}
DRUGNAMES = ['Sintilimab', 'D-1553', 'IN10018', 'Prednisolone']
CON  = [('N', 'D'), ('S', 'SF'), ('D', 'F'), ('D', 'P')]
TIER = {('S', 'SF'): 0, ('D', 'F'): 0, ('D', 'P'): 1, ('N', 'D'): 2}

LOG = []
def rec(**kw):
    LOG.append(kw)

# ---------------------------------------------------------------- 载入数据
ser = defaultdict(dict)        # mouse -> endpoint -> value  (D56)
wt  = defaultdict(dict)        # mouse -> day -> weight
grp = {}
for r in csv.DictReader(io.open(os.path.join(DAT, 'measurements.csv'), encoding='utf-8-sig')):
    grp[r['mouse']] = r['group']
    if r['endpoint'] == 'weight':
        wt[r['mouse']][int(r['day'])] = float(r['value'])
    elif r['day'] == '56':
        ser[r['mouse']][r['endpoint']] = float(r['value'])

sex = {}
for r in csv.DictReader(io.open(os.path.join(DAT, 'animals.csv'), encoding='utf-8-sig')):
    sex[r['mouse']] = r['sex_from_weight_layout']

hist = {}
for r in csv.DictReader(io.open(os.path.join(DAT, 'histology.csv'), encoding='utf-8-sig')):
    hist[r['mouse']] = {k: int(r[k]) for k in
                        ('steatosis', 'inflammation', 'edema', 'total', 'fibrosis')}

# flow_P1.csv 的 CD45/CD3/CD4/CD8 四列是**门内绝对事件计数**，不是百分比。
# 按源图 3-18 / 3-20 的定义换算：CD3 以 CD45⁺ 为分母，CD4 与 CD8 以 CD3⁺ 为分母。
# CD45 在本表中没有父门计数，无法换算为百分比，只能按绝对计数呈现。
flow1 = defaultdict(lambda: defaultdict(dict))   # organ -> metric -> group -> [values]
for r in csv.DictReader(io.open(os.path.join(DAT, 'flow_P1.csv'), encoding='utf-8-sig')):
    cd45, cd3 = float(r['CD45']), float(r['CD3'])
    cd4, cd8 = float(r['CD4']), float(r['CD8'])
    vals = {'CD45_count': cd45,
            'CD3_pct': cd3 / cd45 * 100 if cd45 else float('nan'),
            'CD4_pct': cd4 / cd3 * 100 if cd3 else float('nan'),
            'CD8_pct': cd8 / cd3 * 100 if cd3 else float('nan')}
    for mk, v in vals.items():
        flow1[r['organ']][mk].setdefault(r['group'], []).append(v)

flow2 = defaultdict(lambda: defaultdict(list))   # marker -> group -> [MdFI]
for r in csv.DictReader(io.open(os.path.join(DAT, 'P2/P2_animals.csv'), encoding='utf-8-sig')):
    for mk in ('GZMB', 'IFNg', 'TNFa'):
        flow2[mk][r['group']].append(float(r[mk]))

mye = []
for r in csv.DictReader(io.open(os.path.join(DAT, 'myeloid_0804.csv'), encoding='utf-8-sig')):
    mye.append(r)

# ---------------------------------------------------------------- 统计工具
def holm(ps):
    """Holm 逐步降序校正；返回与输入同序的校正 P。"""
    o = np.argsort(ps); out = [0.0] * len(ps); run = 0.0
    for i, oi in enumerate(o):
        v = min(1.0, (len(ps) - i) * ps[oi]); run = max(run, v); out[oi] = run
    return out

def stars(p):
    return ('****' if p < 1e-4 else '***' if p < 1e-3 else
            '**' if p < 1e-2 else '*' if p < 0.05 else 'ns')

def perm_exact(a, b):
    """双侧精确置换秩和检验，穷举 C(n1+n2, n1) 种分割。"""
    a = np.asarray(a, float); b = np.asarray(b, float)
    pool = np.concatenate([a, b]); n1 = len(a); N = len(pool)
    if math.comb(N, n1) > 200000:         # 本研究各组最大 n=8，不会触发
        raise RuntimeError('组合数过大，需改用抽样置换')
    ranks = stats.rankdata(pool)
    obs = ranks[:n1].sum()
    cnt = tot = 0
    centre = ranks.sum() * n1 / N
    for idx in itertools.combinations(range(N), n1):
        s = ranks[list(idx)].sum()
        if abs(s - centre) >= abs(obs - centre) - 1e-9:
            cnt += 1
        tot += 1
    return cnt / tot

def hedges_g(a, b):
    a = np.asarray(a, float); b = np.asarray(b, float)
    n1, n2 = len(a), len(b)
    sp = math.sqrt(((n1 - 1) * a.var(ddof=1) + (n2 - 1) * b.var(ddof=1)) / (n1 + n2 - 2))
    d = (b.mean() - a.mean()) / sp
    J = 1 - 3 / (4 * (n1 + n2) - 9)       # 小样本校正
    return d * J

def welch_ci(a, b, conf=0.95):
    a = np.asarray(a, float); b = np.asarray(b, float)
    n1, n2 = len(a), len(b)
    v1, v2 = a.var(ddof=1), b.var(ddof=1)
    se = math.sqrt(v1 / n1 + v2 / n2)
    df = (v1 / n1 + v2 / n2) ** 2 / ((v1 / n1) ** 2 / (n1 - 1) + (v2 / n2) ** 2 / (n2 - 1))
    t = stats.t.ppf(1 - (1 - conf) / 2, df)
    diff = b.mean() - a.mean()
    return diff, diff - t * se, diff + t * se, df

def family(getter, endpoint, test='welch', groups=G6, tag=None):
    """在四项固定对比族内施行 Holm 校正。返回 {(a,b): 校正P}，并记入 LOG。
    endpoint 用于取数，tag 用于台账标签（二者可不同，以免同名指标互相覆盖）。"""
    tag = tag or endpoint
    use = [(a, b) for a, b in CON if a in groups and b in groups]
    raw = []
    for a, b in use:
        va, vb = getter(a, endpoint), getter(b, endpoint)
        if test == 'welch':
            raw.append(stats.ttest_ind(va, vb, equal_var=False).pvalue)
        else:
            raw.append(perm_exact(va, vb))
    adj = holm(raw)
    for (a, b), p0, p1 in zip(use, raw, adj):
        va, vb = getter(a, endpoint), getter(b, endpoint)
        if test == 'welch':
            diff, lo, hi, df = welch_ci(va, vb)
            rec(endpoint=tag, contrast='%s->%s' % (a, b), n1=len(va), n2=len(vb),
                mean1=round(float(np.mean(va)), 4), mean2=round(float(np.mean(vb)), 4),
                diff=round(diff, 4), ci=[round(lo, 4), round(hi, 4)], df=round(df, 3),
                g=round(hedges_g(va, vb), 4), raw_p=float('%.6g' % p0),
                holm_p=float('%.6g' % p1), test='Welch t', marker=stars(p1))
        else:
            rec(endpoint=tag, contrast='%s->%s' % (a, b), n1=len(va), n2=len(vb),
                mean1=round(float(np.mean(va)), 4), mean2=round(float(np.mean(vb)), 4),
                median1=float(np.median(va)), median2=float(np.median(vb)),
                n_permutations=math.comb(len(va) + len(vb), len(va)),
                raw_p=float('%.6g' % p0), holm_p=float('%.6g' % p1),
                test='exact permutation rank-sum (exhaustive)', marker=stars(p1))
    return dict(zip(use, adj))

# ---------------------------------------------------------------- 绘图基元
def _drugtable(ax, groups):
    rows = [r for r in range(4) if any(DRUG[g][r] == '+' for g in groups)]
    blend = ax.get_xaxis_transform()
    for i, r in enumerate(rows):
        yy = -0.075 - i * 0.070
        ax.text(-0.02, yy, DRUGNAMES[r], transform=ax.transAxes,
                ha='right', va='center', fontsize=10)
        for x, g in enumerate(groups):
            ax.text(x, yy, '+' if DRUG[g][r] == '+' else '−', transform=blend,
                    ha='center', va='center', fontsize=12, clip_on=False)

def _brackets(ax, groups, hp, hi, span):
    use = [(a, b) for a, b in CON if a in groups and b in groups]
    step = span * 0.115
    for a, b in use:
        x1, x2 = groups.index(a), groups.index(b)
        y = hi + step * (1.0 + TIER[(a, b)] * 1.05)
        ax.plot([x1, x1, x2, x2], [y, y + step * .16, y + step * .16, y],
                lw=1.3, color='black', zorder=5)
        ax.text((x1 + x2) / 2, y + step * .20, stars(hp[(a, b)]),
                ha='center', va='bottom', fontsize=12)
    top = max((TIER[(a, b)] for a, b in use), default=0)
    return hi + step * (1 + top * 1.05) + step * 0.95

def _frame(ax, title, ylab, groups, lo, up):
    ax.set_ylim(lo, up); ax.set_xlim(-0.72, len(groups) - 0.28)
    ax.set_title(title, fontsize=14, fontweight='bold', pad=12)
    ax.set_ylabel(ylab, fontsize=12, fontweight='bold')
    ax.set_xticks([])
    for s in ('top', 'right'): ax.spines[s].set_visible(False)
    ax.spines['left'].set_linewidth(1.4); ax.spines['bottom'].set_linewidth(1.4)
    ax.tick_params(axis='y', labelsize=11, width=1.4)
    ax.yaxis.set_major_locator(MaxNLocator(nbins=5, steps=[1, 2, 2.5, 5, 10]))
    _drugtable(ax, groups)

def bar_panel(ax, getter, e, title, ylab, groups=G6, test='welch', also=None, tag=None):
    """连续变量：空心柱 = 均值，误差线 = SEM，散点 = 逐只实测。"""
    tops, lows = [], [0]
    for x, g in enumerate(groups):
        v = np.asarray(getter(g, e), float)
        m = v.mean(); se = v.std(ddof=1) / math.sqrt(len(v))
        ax.bar(x, m, width=.62, facecolor='none', edgecolor=COL[g], linewidth=2.0, zorder=2)
        ax.errorbar(x, m, yerr=se, fmt='none', ecolor=COL[g], elinewidth=1.8,
                    capsize=5, capthick=1.8, zorder=3)
        rng = np.random.RandomState(abs(hash(g + e)) % 2 ** 31)
        ax.scatter(x + (rng.rand(len(v)) - .5) * .26, v, s=34, color=COL[g],
                   zorder=4, linewidths=0)
        tops.append(max(m + se, v.max())); lows.append(v.min())
    hi = max(tops); span = hi - min(lows)
    hp = family(getter, e, test=test, groups=groups, tag=tag)
    if also:                      # 同一指标再按另一种检验记入台账（不改变图上标记）
        family(getter, e, test=also, groups=groups, tag=tag)
    up = _brackets(ax, groups, hp, hi, span)
    _frame(ax, title, ylab, groups, 0, up)

def ordinal_panel(ax, e, title, ylab, groups=G6):
    """有序评分：中线 = 中位数，竖线 = 四分位距，散点按整数分层展开。"""
    getter = lambda g, ee: [hist[m][ee] for m in hist if grp[m] == g]
    tops = []
    for x, g in enumerate(groups):
        v = np.asarray(getter(g, e), float)
        q1, med, q3 = np.percentile(v, [25, 50, 75])
        ax.hlines(med, x - .30, x + .30, color=COL[g], lw=3.0, zorder=4)
        ax.vlines(x, q1, q3, color=COL[g], lw=1.8, zorder=3)
        ax.hlines([q1, q3], x - .13, x + .13, color=COL[g], lw=1.6, zorder=3)
        # 同值动物沿 x 对称展开，避免重叠成一点
        for val in sorted(set(v)):
            k = int((v == val).sum())
            offs = (np.arange(k) - (k - 1) / 2) * 0.115
            ax.scatter(x + offs, [val] * k, s=30, facecolor='white',
                       edgecolor=COL[g], linewidths=1.3, zorder=5)
        tops.append(v.max())
    hi = max(tops); span = hi - 0
    hp = family(getter, e, test='perm', groups=groups)
    up = _brackets(ax, groups, hp, hi, span)
    _frame(ax, title, ylab, groups, -0.35, up)
    ax.yaxis.set_major_locator(MaxNLocator(integer=True))

def save(fig, name):
    p = os.path.join(OUT, name)
    fig.savefig(p, dpi=200, bbox_inches='tight', facecolor='white')
    plt.close(fig); print('wrote', os.path.basename(p))

def grid(items, name, panel_fn, ncol=2, w=12.5, h=4.9, letters=True, **kw):
    n = len(items); nrow = int(math.ceil(n / ncol))
    fig, axes = plt.subplots(nrow, ncol, figsize=(w, h * nrow))
    axes = np.atleast_1d(axes).ravel()
    for i, it in enumerate(items):
        panel_fn(axes[i], *it, **kw)
        if letters:
            axes[i].text(-0.22, 1.10, chr(65 + i), transform=axes[i].transAxes,
                         fontsize=20, fontweight='bold', va='top')
    for j in range(n, len(axes)): axes[j].axis('off')
    plt.subplots_adjust(hspace=0.60, wspace=0.42, left=0.17, right=0.97,
                        top=0.93, bottom=0.12)
    save(fig, name)

SER = lambda g, e: [ser[m][e] for m in ser if grp[m] == g and e in ser[m]]

# =============================================================== 正图 1 体重
days = sorted({d for m in wt for d in wt[m]})
fig, axes = plt.subplots(1, 2, figsize=(13.4, 5.4))
for ax, sx, lab in zip(axes, ['female', 'male'], ['雌鼠', '雄鼠']):
    for g in G6:
        ms = [m for m in wt if grp[m] == g and sex.get(m) == sx]
        mu, se, dd = [], [], []
        for d0 in days:
            v = [wt[m][d0] for m in ms if d0 in wt[m]]
            if not v: continue
            dd.append(d0); mu.append(np.mean(v))
            se.append(np.std(v, ddof=1) / math.sqrt(len(v)) if len(v) > 1 else 0.0)
        mu = np.array(mu); se = np.array(se)
        ax.plot(dd, mu, '-o', color=COL[g], lw=1.9, ms=4.2, label=g, zorder=3)
        ax.fill_between(dd, mu - se, mu + se, color=COL[g], alpha=.16, lw=0, zorder=2)
        rec(endpoint='weight', sex=sx, group=g, n_baseline=len([m for m in ms if 0 in wt[m]]),
            day0=round(float(mu[0]), 3), last_day=int(dd[-1]),
            last=round(float(mu[-1]), 3))
    ax.set_title('%s　体重随访' % lab, fontsize=14, fontweight='bold', pad=10)
    ax.set_xlabel('给药后天数', fontsize=12, fontweight='bold')
    ax.set_ylabel('体重 (g)', fontsize=12, fontweight='bold')
    for s in ('top', 'right'): ax.spines[s].set_visible(False)
    ax.spines['left'].set_linewidth(1.4); ax.spines['bottom'].set_linewidth(1.4)
    ax.tick_params(labelsize=11, width=1.4)
    ax.legend(frameon=False, fontsize=10, ncol=3, loc='lower right')
for ax, L in zip(axes, 'AB'):
    ax.text(-0.13, 1.08, L, transform=ax.transAxes, fontsize=20, fontweight='bold', va='top')
plt.subplots_adjust(wspace=0.26, top=0.88, bottom=0.14)
save(fig, '正图1_体重随访.png')

# 体重相对基线变化（末次时点），六组，分性别合并
last = days[-1]
def WCH(g, _e):
    out = []
    for m in wt:
        if grp[m] == g and 0 in wt[m] and last in wt[m]:
            out.append((wt[m][last] - wt[m][0]) / wt[m][0] * 100.0)
    return out
fig, ax = plt.subplots(figsize=(7.0, 5.4))
bar_panel(ax, WCH, 'weight_change_pct', '第 56 天体重相对基线变化', '体重变化 (%)')
plt.subplots_adjust(left=0.20, bottom=0.18, top=0.90)
save(fig, '正图2_体重变化百分比.png')

# =============================================================== 正图 3 转氨酶
grid([('ALT', '第 8 周　ALT', 'ALT (U/L)'), ('AST', '第 8 周　AST', 'AST (U/L)')],
     '正图3_D56血清转氨酶.png',
     lambda ax, e, t, y: bar_panel(ax, SER, e, t, y), ncol=2, h=5.2)

# =============================================================== 正图 4 炎症氧化
grid([('CXCL10', 'CXCL10', 'CXCL10 (pg/mL)'), ('IL6', 'IL-6', 'IL-6 (pg/mL)'),
      ('IFNg', 'IFN-γ', 'IFN-γ (pg/mL)'), ('TNFa', 'TNF-α', 'TNF-α (pg/mL)'),
      ('MDA', 'MDA', 'MDA (nmol/mL)'), ('SOD', 'SOD', 'SOD (ng/mL)')],
     '正图4_炎症与氧化应激.png',
     lambda ax, e, t, y: bar_panel(ax, SER, e, t, y))

# =============================================================== 正图 5 组织学
grid([('total', '病理总评分', '总评分（理论 0–7）'),
      ('inflammation', '小叶内炎症', '炎症评分（0–3）'),
      ('steatosis', '脂肪变性', '脂变评分（0–1）'),
      ('edema', '肝细胞水肿', '水肿评分（0–3）')],
     '正图5_肝组织病理评分.png',
     lambda ax, e, t, y: ordinal_panel(ax, e, t, y))

# =============================================================== 正图 6 流式 P1
F1 = lambda organ: (lambda g, mk: flow1[organ][mk][g])
for organ, zh, fn in (('liver', '肝', '正图6_流式P1_肝.png'),
                      ('spleen', '脾', '正图7_流式P1_脾.png')):
    if organ not in flow1:
        print('skip', organ, '— flow_P1.csv 中无此 organ 取值:', sorted(flow1)); continue
    grid([('CD3_pct', '%s　CD3⁺ / CD45⁺' % zh, 'CD3⁺ 占 CD45⁺ (%)'),
          ('CD4_pct', '%s　CD4⁺ / CD3⁺' % zh, 'CD4⁺ 占 CD3⁺ (%)'),
          ('CD8_pct', '%s　CD8⁺ / CD3⁺' % zh, 'CD8⁺ 占 CD3⁺ (%)'),
          ('CD45_count', '%s　CD45⁺ 门内事件数' % zh, 'CD45⁺ 事件数（非百分比）')],
         fn, lambda ax, e, t, y: bar_panel(ax, F1(organ), e, t, y, test='welch',
                                           also='perm', tag='P1_%s_%s' % (organ, e)))

# =============================================================== 正图 8 流式 P2
F2 = lambda g, mk: flow2[mk][g]
grid([('GZMB', '肝 CD8⁺　GZMB', 'MdFI (a.u.)'),
      ('IFNg', '肝 CD8⁺　IFN-γ', 'MdFI (a.u.)'),
      ('TNFa', '肝 CD8⁺　TNF-α', 'MdFI (a.u.)')],
     '正图8_流式P2_肝CD8效应分子.png',
     lambda ax, e, t, y: bar_panel(ax, F2, e, t, y, test='welch', also='perm',
                                   tag='P2_liverCD8_' + e), ncol=3, w=16.5, h=5.2)

# =============================================================== 正图 9 De Ritis
def DER(g, _e):
    return [ser[m]['AST'] / ser[m]['ALT'] for m in ser
            if grp[m] == g and 'AST' in ser[m] and 'ALT' in ser[m] and ser[m]['ALT'] > 0]
# 比值型指标右偏，且 D 组含一个极端值；按对数轴配中位数/四分位距呈现
fig, ax = plt.subplots(figsize=(7.4, 5.6))
for x, g in enumerate(G6):
    v = np.asarray(DER(g, None), float)
    q1, med, q3 = np.percentile(v, [25, 50, 75])
    ax.hlines(med, x - .30, x + .30, color=COL[g], lw=3.0, zorder=4)
    ax.vlines(x, q1, q3, color=COL[g], lw=1.8, zorder=3)
    ax.hlines([q1, q3], x - .13, x + .13, color=COL[g], lw=1.6, zorder=3)
    rng = np.random.RandomState(abs(hash(g + 'deritis')) % 2 ** 31)
    ax.scatter(x + (rng.rand(len(v)) - .5) * .26, v, s=34, facecolor='white',
               edgecolor=COL[g], linewidths=1.4, zorder=5)
ax.set_yscale('log')
ax.set_ylim(1.0, 85)
ax.axhspan(3.0, 4.5, color='#999999', alpha=.16, zorder=0)
ax.text(-0.60, 3.67, '文献肝组织\n活性比 3.0–4.5', fontsize=9, va='center',
        ha='left', color='#555555', zorder=6,
        bbox=dict(boxstyle='round,pad=0.25', fc='white', ec='none', alpha=.75))
hp = family(DER, 'de_ritis_ratio', test='perm')
# 对数轴上手绘显著性括号
ytop = 60
for a, b in CON:
    x1, x2 = G6.index(a), G6.index(b)
    y = {0: 14.0, 1: 38.0, 2: 54.0}[TIER[(a, b)]]
    ax.plot([x1, x1, x2, x2], [y, y * 1.07, y * 1.07, y], lw=1.3, color='black', zorder=5)
    ax.text((x1 + x2) / 2, y * 1.10, stars(hp[(a, b)]), ha='center', va='bottom', fontsize=12)
ax.set_title('De Ritis 比值（AST/ALT）', fontsize=14, fontweight='bold', pad=12)
ax.set_ylabel('AST / ALT（对数轴）', fontsize=12, fontweight='bold')
ax.set_xticks([]); ax.set_xlim(-0.72, len(G6) - 0.28)
for s in ('top', 'right'): ax.spines[s].set_visible(False)
ax.spines['left'].set_linewidth(1.4); ax.spines['bottom'].set_linewidth(1.4)
ax.tick_params(axis='y', labelsize=11, width=1.4)
ax.set_yticks([1, 2, 3, 5, 10, 20, 40])
ax.set_yticklabels(['1', '2', '3', '5', '10', '20', '40'])
_drugtable(ax, G6)
plt.subplots_adjust(left=0.20, bottom=0.20, top=0.90)
save(fig, '正图9_DeRitis比值.png')
for g in G6:
    v = DER(g, None)
    rec(endpoint='de_ritis', group=g, n=len(v), median=round(float(np.median(v)), 4),
        mean=round(float(np.mean(v)), 4))

# =============================================================== 正图 10 髓系（n=1）
ann = list(OrderedDict.fromkeys(r['annotation'] for r in mye))
libs = ['N', 'D', 'F']
frac = {(r['group'], r['annotation']): float(r['fraction']) for r in mye}
fig, ax = plt.subplots(figsize=(12.6, 5.6))
x = np.arange(len(ann)); w = 0.26
for i, g in enumerate(libs):
    vals = [frac.get((g, a), 0.0) * 100 for a in ann]
    ax.bar(x + (i - 1) * w, vals, width=w, facecolor='none',
           edgecolor=COL[g], linewidth=2.0, label='%s 库' % g)
    for a in ann:
        rec(endpoint='myeloid_fraction', group=g, annotation=a,
            fraction_pct=round(frac.get((g, a), 0.0) * 100, 4), n_libraries=1)
ax.set_xticks(x); ax.set_xticklabels(ann, rotation=30, ha='right', fontsize=10)
ax.set_ylabel('占髓系细胞比例 (%)', fontsize=12, fontweight='bold')
ax.set_title('髓系亚群组成（每组仅 1 个文库，n = 1，不作组间检验）',
             fontsize=13, fontweight='bold', pad=10)
for s in ('top', 'right'): ax.spines[s].set_visible(False)
ax.spines['left'].set_linewidth(1.4); ax.spines['bottom'].set_linewidth(1.4)
ax.tick_params(labelsize=11, width=1.4)
ax.legend(frameon=False, fontsize=10)
plt.subplots_adjust(bottom=0.26, left=0.09, right=0.98, top=0.90)
save(fig, '正图10_髓系亚群比例.png')

# ---------------------------------------------------------------- 统计台账
with io.open(os.path.join(OUT, '统计台账.json'), 'w', encoding='utf-8') as f:
    json.dump(LOG, f, ensure_ascii=False, indent=1)
print('\n统计台账条目:', len(LOG))
print('图件目录:', OUT)

# =============================================================== 正图 11 门控一致性核查
# CD4 与 CD8 均以 CD3⁺ 为分母。若门控口径一致，(CD4+CD8)/CD3 应接近 100%。
qc = {'liver': [], 'spleen': []}
for r in csv.DictReader(io.open(os.path.join(DAT, 'flow_P1.csv'), encoding='utf-8-sig')):
    c3, c4, c8 = float(r['CD3']), float(r['CD4']), float(r['CD8'])
    qc[r['organ']].append(((c4 + c8) / c3 * 100, r['group'], r['specimen']))

fig, ax = plt.subplots(figsize=(8.6, 5.4))
for i, (organ, zh) in enumerate([('liver', '肝'), ('spleen', '脾')]):
    v = np.array([x[0] for x in qc[organ]])
    rng = np.random.RandomState(17 + i)
    ax.scatter(i + (rng.rand(len(v)) - .5) * .32, v, s=42, facecolor='white',
               edgecolor='#333333' if i == 0 else '#777777', linewidths=1.5, zorder=4)
    q1, med, q3 = np.percentile(v, [25, 50, 75])
    ax.hlines(med, i - .30, i + .30, color='#C54A57', lw=3.0, zorder=5)
    ax.vlines(i, q1, q3, color='#C54A57', lw=1.8, zorder=5)
    rec(endpoint='gating_qc_CD4+CD8_over_CD3', organ=organ, n=len(v),
        median_pct=round(float(med), 2), min_pct=round(float(v.min()), 2),
        max_pct=round(float(v.max()), 2))
ax.axhline(100, ls='--', lw=1.2, color='#888888')
ax.text(1.46, 100, '门控口径一致时的预期上限', fontsize=9, va='bottom', ha='right', color='#666666')
ax.set_xticks([0, 1]); ax.set_xticklabels(['肝', '脾'], fontsize=13)
ax.set_ylabel('(CD4⁺ + CD8⁺) / CD3⁺ (%)', fontsize=12, fontweight='bold')
ax.set_title('流式 P1 门控一致性核查', fontsize=14, fontweight='bold', pad=12)
ax.set_ylim(0, 115); ax.set_xlim(-0.6, 1.6)
for s in ('top', 'right'): ax.spines[s].set_visible(False)
ax.spines['left'].set_linewidth(1.4); ax.spines['bottom'].set_linewidth(1.4)
ax.tick_params(labelsize=11, width=1.4)
plt.subplots_adjust(left=0.14, bottom=0.12, top=0.90)
save(fig, '正图11_流式门控一致性核查.png')

with io.open(os.path.join(OUT, '统计台账.json'), 'w', encoding='utf-8') as f:
    json.dump(LOG, f, ensure_ascii=False, indent=1)
print('台账条目（含门控核查）:', len(LOG))
