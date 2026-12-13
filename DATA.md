# 数据与来源

本稿采用正式实验的 6 组 48 只小鼠。每组 8 只，雌雄各 4 只。研究者确认小鼠表达人 PD-1，血清 ELISA 取样在第 56 天。药物 D-1553 对应 garsorasib，IN10018 为 FAK 抑制剂，泼尼松龙组为糖皮质激素阳性对照。

| 代码 | 图中组名 |
| --- | --- |
| N | control |
| S | Sintilimab |
| SF | Sintilimab+IN10018 |
| D | D-1553+Sintilimab |
| F | Sintilimab+D-1553+IN10018 |
| P | Sintilimab+D-1553+Prednisolone |

## 每只动物的资料

- [animals.csv](data/animals.csv) 汇总 C 编号、分组前缀标本号及纳入各流式面板的情况。1 表示该表中有匹配的标本，0 表示无匹配记录。性别按体重表位置整理，B–E 列为雌，F–I 列为雄。C16、C79 在部分时点有无耳标标记，保留原编号，需核对。不能由该表推断单细胞测序库与动物的对应关系。
- [measurements.csv](data/measurements.csv) 含 912 条体重和 384 条第 56 天血清测量。ALT、AST 单位 U/L，IFNg、CXCL10、IL6、TNFa 单位 pg/mL，MDA 单位 nmol/mL，SOD 单位 ng/mL。SOD 为质量浓度。体重单位 g。[weight_summary.csv](data/weight_summary.csv) 列出 19 个时点、6 组、2 种性别的均值及标准误。
- [原表坐标](provenance/measurement_cells.csv) 以 mouse、group、day、endpoint、cell 对应各条测量。enzyme 对应转氨酶工作簿的 ALT 或 AST 表，serum 对应 ELISA 工作簿的 Sheet1，mass 对应体重工作簿的实验组表。每条记录对应的数值、编号和组别标签均已核对。[来源摘要](provenance/source_hashes.csv) 保存原件的字节数和 SHA-256，原件留存于研究团队。
- [histology.csv](data/histology.csv) 含 48 只小鼠的病理分项。总分为脂肪变性、小叶内炎症和水肿三项之和，fibrosis 未计入。table_no 与 row_no 指示来源位置。图 2 的代表切片保留在 SVG 所嵌原图。
- [flow_P1.csv](data/flow_P1.csv) 保留肝和脾各 24 个标本的 FlowJo 门内计数。按动物计算 CD3/CD45、CD4/CD3、CD8/CD3 百分比。P1 未另设活性染料门。[P2](data/P2/README.md) 有独立门控和动物子集。23 只动物的 69 个 MdFI 源自 FCS 复算，5 个标本末级门与工作区相差 1–4 个事件。F80 仅 24 个末级门事件。保留了核验记录，不能把复算表称为原生导出。

## 第 56 天的比较

[summary.csv](data/summary.csv) 给出 96 条分组结果。[comparisons.csv](data/comparisons.csv) 按指标分别对 N–D、S–SF、D–F、D–P 四个对比做 Holm 校正。连续指标采用双侧 Welch t 检验，均值差方向为 B 减 A，95% 置信区间未作多重校正。组织学总分和炎症评分以中位数和四分位数描述，双侧精确置换秩和检验不报告均值差和区间。流式结果为探索性结果。P2 的 12 个比较另见 [P2_tests.csv](data/P2/P2_tests.csv)。

## 单细胞与通讯预测

每组仅有一个可识别的库 LC_N、LC_D 或 LC_F。不同标注版本分开使用。不能把细胞当作独立小鼠进行组间显著性检验。

| 图 | 依据 | 复核范围 |
| --- | --- | --- |
| 5 | 0804 髓系亚群版 | [逐细胞注释](data/myeloid_barcodes_0804.csv)与[27 条分群记录](data/myeloid_0804.csv)对应。各库分母分别为 1,464、1,924、1,386 个髓系细胞。 |
| 6A、S7A | 原图 3-26 | [通讯表](data/cellchat_display.csv)收录图中报告到 T 细胞的分值。数值为 prob 或其通路内合计乘 1,000 后的显示值，空格表示未报告，不能填零。 |
| 6B | 血清、P1 流式 | 两侧为组间差异，中间为机制假设。缺少 CXCR3⁺ T 细胞迁移的直接测量。 |
| S4–S6 | 1106 大类版、1111 肝细胞及 T/NK 版 | [可核对的汇总](data/single_cell_summary.csv)来自原图和图注。缺少这些版本的完整计数、条码映射及逐细胞 AUCell 分数。边缘气泡在原图已有截断，未按面积估值。 |
| S7B、S8 | 原图 3-26、3-27 | 保留肝细胞到 T 细胞的四对 MHC-I 配受体图、网络图和图示网络总量。没有从气泡颜色或大小反推精确值。 |

较早的通讯输出使用 T_NK 合并群，与稿件中的 T 细胞接收群和网络汇总不一致，未用于补值。仓库不含完整测序读段、表达矩阵、CellChat 推断对象或原始 FCS。可由已提供的数据复核上述统计结果，不能从头重做测序或门控。

## 图件说明

[图表索引](figure_index.csv)提供当前图号、历史图号、原第三章图号、数据来源以及 SVG 和 Word 内嵌 PNG 的 SHA-256。原图 3-26 拆为图 6 与 S7。SVG 含独立标签和数据绘制元素，切片、流式峰图、部分单细胞与网络图使用内嵌位图。排图脚本直接从 SVG 读取原面板，无需旧版 Word。图 6B、S6 和 S8 等图中部分汇总数值作为固定标注保留，若更改数据，需同步核对这些标注。
