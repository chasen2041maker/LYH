# IN10018 与信迪利单抗、D-1553 联用的小鼠研究

本仓库保存正式实验的中文初稿、图表和可核对的数据。写作基线为第 3 版，包含 6 张主图、8 张补充图、4 张表和 42 条参考文献。仅纳入 48 只表达人 PD-1 的小鼠及相应正式实验资料。

**[在线阅读初稿](manuscript/manuscript.md)**　[下载 Word 原稿](manuscript/FAK_IN10018_zh_v3.docx)　[重写说明](REWRITE.md)　[图号与数据来源](figure_index.csv)　[数据说明](DATA.md)

## 研究问题

在信迪利单抗和 D-1553 联用期间，加用 FAK 抑制剂 IN10018 与哪些肝损伤指标及肝内免疫变化相关？主要比较为双药组 D 与加用 IN10018 的三药组 F。第 56 天血清 AST、IFN-γ、CXCL10 与肝内 CD3⁺/CD45⁺ 比例是稿件的主要线索。ALT 和肝组织病理评分没有提供一致的保护证据。CXCL10–CXCR3 及 T 细胞募集属于候选机制。

## 从论文找到数据

| 稿件位置 | 核查内容 | 数据 |
| --- | --- | --- |
| 图 1–2、表 1 | 血清转氨酶、肝组织评分 | [逐只测量](data/measurements.csv)、[病理](data/histology.csv) |
| 图 3、补充表 S1 | 血清炎症与氧化应激指标 | [逐只测量](data/measurements.csv)、[分组汇总](data/summary.csv) |
| 图 4、补充图 S2、补充表 S2 | 肝、脾 T 细胞构成 | [P1 门内计数](data/flow_P1.csv) |
| 图 5 | 9 种髓系亚群 | [4,774 个细胞的注释](data/myeloid_barcodes_0804.csv)、[按库计数](data/myeloid_0804.csv) |
| 图 6 | 趋化信号与募集假设 | [通讯读数](data/cellchat_display.csv)、[血清与流式汇总](data/summary.csv) |
| 表 2、补充图 S1 | 分组、性别、19 次体重随访 | [动物编号](data/animals.csv)、[逐只测量](data/measurements.csv)、[体重汇总](data/weight_summary.csv) |
| 补充图 S3 | 肝内 CD8⁺ 细胞荧光强度 | [P2 复算记录及局限](data/P2/README.md) |
| 补充图 S4–S6 | 单细胞图谱、肝细胞分区和 T/NK | [可核对的计数](data/single_cell_summary.csv)、[原图注](provenance/chapter_captions.md) |
| 补充图 S7–S8 | MHC-I 预测连接及全局网络 | [通讯读数](data/cellchat_display.csv)、[网络汇总](data/single_cell_summary.csv) |

[统计比较](data/comparisons.csv) 提供 16 项终点的 64 个比较。P2 单列。[图件](figures/) 中的 SVG 可下载后打开，部分包含原始位图。[参考文献表](manuscript/references.csv) 的编号与稿件一致。

## 可复核范围

本仓库可用于重写、复核已整理的统计量和重新排图。未收录大体积原始压缩包、其他实验批次、早期稿件、原始流式事件及完整单细胞矩阵。部分单细胞结果仅有原图与图内读数。各项证据来源及缺口见[数据说明](DATA.md)。

在仓库根目录运行以下命令。第一个检查仅使用 Python 标准库。统计检查另需 NumPy 和 SciPy，建议使用独立环境。

```sh
python analysis/verify.py
python -m pip install -r analysis/requirements.txt
python analysis/check_stats.py
python analysis/check_P2.py
```

重新排图可在装有 Node.js 和 sharp 的环境中运行以下命令。图形写入 build，原图件保持不变。验证环境为 Node.js 24.24.0 和 sharp 0.35.6。字体及渲染环境可能影响生成的 PNG。

```sh
npm install --no-save --no-package-lock sharp@0.35.6
node analysis/plots.cjs
```

文件完整性校验以 [SHA256SUMS.txt](SHA256SUMS.txt) 记录的初稿快照为准。
