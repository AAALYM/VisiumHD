# 第三阶段文件索引

`results_phase3/figures/` 保存 R ggplot2 图和分带绘图表。`libraries/` 保存患者级合并计数、差异表达、逐患者效应、结果覆盖度和候选基因衰减。`mixture_v2/` 保存主要界面混合模型。`match_area/` 和 `match_depth/` 保存按几何或表达深度匹配的分析。`paired_bands*` 保存三个距离带共享同一批细胞时的结果。目录根部有空间置换支持度、外部病理对照和连续接触模型。

`.csv.gz` 和 `.csv.xz` 是压缩 CSV 表。XZ 版保留原表的全部行、列和值。Python 可用 `pandas.read_csv(path)` 直接读取，R 可用 `read.csv(xzfile(path))`。逐患者效应等大表使用 XZ 以减少传输体积。

计算口径、主要结果和未解决的审计项分别见 `PHASE3_METHODS.md`、`PHASE3_RESULTS.md` 和 `PHASE3_AUDIT.md`。
