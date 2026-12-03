# 1108 Part 1 细胞级基础图谱

产物位于 `outputs/part1_cell_atlas`。用工作区 Python 运行 `build_part1_atlas.py`，用 `run_r_seurat6.bat` 依次运行 `plot_part1_cell_atlas.R`、`de_part1_atlas.R`、`enrich_part1_atlas.R`。给 `de_part1_atlas.R` 加 `--audit-only` 可从已有差异结果生成切片方向复核表。

## 状态和绘图数据

细胞名册和髓系八态继承 `00_build_layer0.py` 定稿。髓系用三个核心表达程序和五个监督模块的标准化分竞争，最高分至少为 1 才赋态。非恶性四表按样本和细胞标识连接，以 Layer 0 的最终谱系决定纳入哪个注释。细分血管标签与分析用四态分别保留。恶性星形胶质背景标记单独保留。

髓系连续分按原评分覆盖保存。41,001 个髓系细胞中 31,444 个有八分，4,032 个有三个核心程序分，5,525 个没有原评分并归入未分配。三分与八分的细胞均纳入其已有分数的竞争，详情见 `part1_myeloid_score_coverage.csv`。Part 2／3 使用连续分时逐模块保留缺值。

标志基因来自 `v1201_summary/state_markers.csv` 和 `gpu_pilot/myeloid_module_scores.py`，用户指定的五模块代表基因优先。排除探针盲区和恶性星形胶质质控基因以后，按来源面板顺序保留至多七个可检测基因。表达比例基于原始计数。颜色采用 Seurat LogNormalize 定义的每万计数后取 `log1p`，按细胞求状态均值，再按谱系和基因进行标准化。统一颜色上下限为 ±2。空间图使用染色底图、500 微米比例尺和 Okabe–Ito 配色。

## 差异与富集

Pseudobulk 把同一切片和状态的原始计数相加。少于 30 个细胞的状态–切片组合不入模。多态谱系每次将目标状态与该切片其余合格极化状态合并后的样本比较。星形和神经元用预定配对方向。少突成熟态与该切片其余五个完整谱系的合计表达比较。DESeq2 使用 `~ section + group` 的 Wald 检验及 `poscounts` 文库归一化。方向复核表按同一文库归一化规则逐切片展示 Top 10 基因。该复核用于识别效应方向是否一致，方向一致本身不能排除切片的全部混杂。

GSEA 使用有限且可检验的 Wald 统计量排名。ORA 对 FDR 小于 0.05 且 log2 倍数变化大于 0.5 的上调基因进行检验，以该对比中可检验的基因为背景。GO 生物过程使用 Bioconductor 3.22 人类注释，KEGG Legacy 和 Hallmark 使用工作区已冻结的 MSigDB v2026.2 基因集合。GO 显著词条采用 clusterProfiler Wang 语义相似度阈值 0.7 去冗余。双态 GSEA 图中的互补状态用同一次配对检验的相反 NES 表示，FDR 共用。

状态标签与部分差异基因和通路来自同一表达数据，标志基因与通路复现反映注释的内部一致性。恶性跨谱系质控表记录检出率，单靠检出率无法定位 RNA 的来源。

方法来源

- DESeq2，Love 等，2014，<https://doi.org/10.1186/s13059-014-0550-8>
- clusterProfiler，Wu 等，2021，<https://doi.org/10.1016/j.xinn.2021.100141>
- Seurat LogNormalize，<https://satijalab.org/seurat/reference/normalizedata>
