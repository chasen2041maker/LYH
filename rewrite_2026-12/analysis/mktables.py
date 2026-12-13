# -*- coding: utf-8 -*-
import csv, io, math, itertools, os
import numpy as np
from scipy import stats
from collections import defaultdict

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
# 数据目录解析：兼容原工作区（src/LYH/data）与本仓库版式（仓库根的 data/）。
DATA_ROOT = next((p for p in (os.path.join(HERE,'src/LYH/data'),
                              os.path.join(HERE,os.pardir,'data'),
                              os.path.join(HERE,'data'))
                  if os.path.isdir(p)), os.path.join(HERE,'src/LYH/data'))

d = defaultdict(dict); grp = {}
for r in csv.DictReader(io.open(os.path.join(DATA_ROOT,'measurements.csv'), encoding='utf-8-sig')):
    if r['day'] == '56': d[r['mouse']][r['endpoint']] = float(r['value'])
    grp[r['mouse']] = r['group']
hist = list(csv.DictReader(io.open(os.path.join(DATA_ROOT,'histology.csv'), encoding='utf-8-sig')))

G6 = ['N','S','SF','D','F','P']
GN = {'N':'正常对照','S':'PD-1i','SF':'PD-1i + FAKi','D':'双药','F':'三药','P':'双药 + 激素'}
EP = [('ALT','ALT (U/L)'),('AST','AST (U/L)'),('CXCL10','CXCL10 (pg/mL)'),('IL6','IL-6 (pg/mL)'),
      ('IFNg','IFN-γ (pg/mL)'),('TNFa','TNF-α (pg/mL)'),('MDA','MDA (nmol/mL)'),('SOD','SOD (ng/mL)')]
CON = [('N','D'),('S','SF'),('D','F'),('D','P')]
CN  = {('N','D'):'N→D','('+'S'+"','SF')":'','S,SF':'S→SF'}

def vals(G,e): return np.array([d[m][e] for m in d if grp[m]==G and e in d[m]])
def hedges(a,b):
    n1,n2=len(a),len(b); sp=math.sqrt(((n1-1)*a.var(ddof=1)+(n2-1)*b.var(ddof=1))/(n1+n2-2))
    return (a.mean()-b.mean())/sp*(1-3/(4*(n1+n2)-9))
def holm(ps):
    order=np.argsort(ps); out=[0]*len(ps); mx=0
    for i,oi in enumerate(order):
        v=min(1.0,(len(ps)-i)*ps[oi]); mx=max(mx,v); out[oi]=mx
    return out
def fp(p):
    if p<1e-4: return '%.1e'%p
    return '%.4f'%p if p<0.001 else '%.3f'%p

L=[]
L.append('### 表 2　正式队列第 56 天血清指标的分组汇总（均值 ± 标准误，每组 8 只）\n')
L.append('| 指标 | '+' | '.join(GN[g] for g in G6)+' |')
L.append('|---|'+'---|'*6)
for e,lab in EP:
    cells=[]
    for g in G6:
        v=vals(g,e); cells.append('%.2f ± %.2f'%(v.mean(), v.std(ddof=1)/math.sqrt(len(v))))
    L.append('| %s | %s |'%(lab,' | '.join(cells)))
L.append('\n表注：每组 8 只动物，数值由逐只原始记录计算。组别缩写见附录一。\n')

L.append('### 表 3　正式队列四项固定对比的效应量与校正后 P 值\n')
L.append('| 指标 | 对比 | 差值 | 95% CI | Hedges *g* | 未校正 *P* | Holm 校正 *P* |')
L.append('|---|---|---|---|---|---|---|')
for e,lab in EP:
    raw=[]
    for a,b in CON:
        A,B=vals(a,e),vals(b,e); t=stats.ttest_ind(A,B,equal_var=False)
        ci=stats.t.interval(0.95,t.df,loc=B.mean()-A.mean(),scale=math.sqrt(A.var(ddof=1)/len(A)+B.var(ddof=1)/len(B)))
        raw.append((B.mean()-A.mean(),ci,hedges(B,A),t.pvalue))
    hp=holm([r[3] for r in raw])
    for i,(a,b) in enumerate(CON):
        diff,ci,g,p=raw[i]
        sig=' **' if hp[i]<0.05 else ''
        L.append('| %s | %s→%s | %+.2f | %+.2f 至 %+.2f | %+.2f | %s | %s%s |'%(
            lab if i==0 else '', a,b, diff, ci[0], ci[1], g, fp(p), fp(hp[i]), sig))
L.append('\n表注：差值为后组减前组。Holm 校正在每项指标的四项固定对比族内进行。粗体标注 Holm 校正后 *P* < 0.05。N 正常对照，S PD-1i，SF PD-1i + FAKi，D 双药，F 三药，P 双药 + 泼尼松龙。\n')

L.append('### 表 4　正式队列肝组织病理评分（每组 8 只）\n')
L.append('| 分项 | '+' | '.join(GN[g] for g in G6)+' |')
L.append('|---|'+'---|'*6)
sub=[('total','总评分'),('inflammation','小叶内炎症'),('edema','水肿'),('steatosis','脂肪变性')]
for k,lab in sub:
    cells=[]
    for g in G6:
        v=sorted(float(r[k]) for r in hist if r['group']==g)
        q1=np.percentile(v,25); q3=np.percentile(v,75); med=np.median(v)
        cells.append('%g（%g–%g）'%(med,q1,q3))
    L.append('| %s | %s |'%(lab,' | '.join(cells)))
L.append('')
# exact permutation for the four fixed contrasts, per sub-score
def permP(a,b):
    obs=abs(np.mean(a)-np.mean(b)); pool=np.array(list(a)+list(b)); n=len(a); c=t=0
    for idx in itertools.combinations(range(len(pool)),n):
        m=np.zeros(len(pool),bool); m[list(idx)]=True; t+=1
        if abs(pool[m].mean()-pool[~m].mean())>=obs-1e-12: c+=1
    return c/t
L.append('各分项四项固定对比的精确置换检验（未校正 *P* / Holm 校正 *P*）：\n')
L.append('| 分项 | N→D | S→SF | D→F | D→P |')
L.append('|---|---|---|---|---|')
for k,lab in sub:
    ps=[]
    for a,b in CON:
        A=[float(r[k]) for r in hist if r['group']==a]; B=[float(r[k]) for r in hist if r['group']==b]
        ps.append(permP(A,B))
    hp=holm(ps)
    L.append('| %s | %s |'%(lab,' | '.join('%s / %s'%(fp(ps[i]),fp(hp[i])) for i in range(4))))
L.append('\n表注：数值为中位数（四分位距）。总评分为脂肪变性（0–1）、小叶内炎症（0–3）与肝细胞水肿（0–3）三项之和，实测范围 1–4。正式队列仅行 H&E 染色，未行 Masson 三色染色；逐只记录中另载有纤维化分项，48 份标本均为 0，但该分项所依据的染色与评分标准在现存记录中未载明，故不计入总评分，亦不与荷瘤队列的 Masson 评分合并报告。全部 16 项检验经各自面板内 Holm 校正后均未达显著。\n')

L.append('### 表 1　四个实验队列的设计与主要终点\n')
L.append('| 队列 | 分组 | 每组只数 | 取材时点 | 主要终点 | 数据来源 |')
L.append('|---|---|---|---|---|---|')
L.append('| 时程 | 双药（QW／BIW 两种频率） | 3–4 | 第 2、4、6、8、10 周 | 血清转氨酶、肝组织学、肝内 T 细胞 | 图件读取 |')
L.append('| 荷瘤 | 6 组（含 KRASi 单药） | 4 | 第 0、14、21 天采血；第 20 天肿瘤 | 肿瘤体积、转氨酶、细胞因子、H&E 与 Masson | 图件读取／图注 |')
L.append('| 预实验 | 5 组（含激素） | 4 | 第 56 天 | 血清转氨酶 | 图件读取 |')
L.append('| 正式 | 6 组（含 FAKi 单加组与激素） | 8（第 28 天图件为 6） | 第 28、56 天 | 转氨酶、六项细胞因子与氧化应激、组织学、流式、转录组 | 第 56 天为逐只原始记录；**第 28 天为图件读取** |')
L.append('\n表注：组别命名在各队列之间不一致，详见附录一。"图件读取"指该队列无逐只原始记录，数值自图件读取并在正文中以"约"标注。\n')

io.open(os.path.join(HERE,'tables.md'),'w',encoding='utf-8').write('\n'.join(L))
print('tables.md written,', len('\n'.join(L)), 'chars')
