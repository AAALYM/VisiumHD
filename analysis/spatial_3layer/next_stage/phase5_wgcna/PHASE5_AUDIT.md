# Phase 5 运行与隐私审计

## 版本和兼容性

- R 4.5.3，WGCNA 1.74，ggplot2 4.0.5；使用本机已有的 `analysis/spatial_3layer/run_r_seurat6.bat` 启动器，并通过 `R_LIBS=analysis/R-library/phase5` 加载现有 Phase 5 R 包，不新建环境。
- Python 3.12，使用现有分析虚拟环境及已安装的 anndata、pandas、numpy、scipy、scikit-learn、pyarrow、statsmodels。
- 正式数据计算前检查了脚本语法、依赖和关键输入形状，并运行小规模合成测试：metacell 计数守恒、构造的双表达程序能形成模块、投影方向和模块匹配均通过。合成测试不作为生物学结果。
- 另用两个人工相关基因模块及灰背景，按同一 200 次置换表达矩阵流程验证 WGCNA preservation 返回 `Zsummary.pres` 与 `medianRank.pres` 所需表结构；该测试只验证代码接口，不作为生物学结果。
- GPU 为 RTX 4060 Ti；官方 WGCNA 算法/当前 R 包没有对应 CUDA 执行路径。现有 Python GPU 环境也无可替代的同一算法实现，因此正式网络使用官方 CPU WGCNA，没有改成近似算法。

## 防止留出数据泄漏

每个 leave-one-section-out fold 的训练基因筛选、软阈值选择、模块发现与冻结载荷都仅使用训练切片。留出切片只用于固定载荷投影和相应的预测/验证。表达区室比较使用同一批细胞和冻结载荷，不重新发现网络。匿名 `Fold_01`–`Fold_06` 映射未写入公开目录。

## 公开文件边界

公开 `results_phase5/` 只含队列/匿名 fold 的统计汇总 CSV、PNG 和说明，不含原始 counts、表达矩阵、细胞行、坐标、section_id、患者名称或匿名 fold 对照表。逐细胞与中间模型结果留在本机私有 `outputs/results_phase5/`。没有执行文件哈希或完整性检查。

## 计算状态与限制

- Task29、Task30、Task31 中网络模式、metacell 大小、所有有非灰模块的区室投影比较及 Task32–35 已产出结果。投影覆盖恶性 5/6 folds、髓系 6/6 folds；恶性 Fold_01 没有非灰模块，故不适用固定模块投影。
- 官方文档指出大规模 module preservation 置换通常可需数小时。曾试过模块专属与邻接矩阵输入来解决长耗时，但前者对单一模块不适用，后者在本机 WGCNA 1.74 中触发包内 `weightsRef` 错误，均未作为结果。当前恢复完整表达矩阵接口、保留所有训练基因/灰背景，采用包原生并行并维持 200 次置换；WGCNA 并行模式按其自身规则生成置换随机种子，结果可复现但随机抽样序列不同于串行模式。12/12 折已完成：恶性 1 折 `no_non_grey_modules`、5 折 `ok`，髓系 6 折 `ok`；保留度汇总已重新发布，`PENDING` 占位行已全部由实测值替代。
- 固定 Proliferation 状态完整 LOSO 支持不足，但已在 3 个达标训练切片上运行描述性网络（平衡后 255 个 metacell、3,739 个训练基因）。中心化拟合无非灰模块；不中心化 6 模块只记录为敏感性结果。留出切片只有 3 个 metacell，留出验证/模块保留度按任务门槛为 `BLOCKED`。基因筛选、软阈值选择和模块发现只使用训练切片，没有用留出患者训练。
- Task32 的 Phase4 DE fold 不完整，髓系 cNMF usage 缺失；没有 NicheNet 输出。缺项均保留为缺失状态。
- Task32 输入审计补充：对 Phase4 `cnmf_any4`、`cnmf_final`、`cnmf_seed2` 的 18 个 `fold_usage.local.parquet` 按 `(sample_id, cell_id)` 与恶性/髓系规范细胞表逐一核对；18 个文件均只匹配恶性细胞键，髓系匹配数为 0。不同文件纳入的恶性细胞数为 82,409 或 154,938。因此当前可用于样本内 usage–WGCNA 分数对照的是恶性谱系；不把髓系文献程序评分误称为髓系 cNMF usage。
- 已公开恶性 Task32 的逐切片 Spearman 关联汇总：40 个模块–程序组合来自 5 个有模块的网络 fold；每个区段的相关单独计算后汇总，留出相关与训练切片中位相关分别报告。公开表不含 `section_id` 或 cell key，局部原始相关表保留在私有输出目录。
- Task36 D4/D6 每域匹配 metacell 支持为零，六 fold 全部 `BLOCKED`。
- Task33–35 是有限切片上的预测/关联汇总，不支持因果表述；公开结果不声称单细胞数量等于独立样本量。

## 术语（简明）

- **Metacell**：把相似细胞的计数相加，降低稀疏噪声的小组。
- **WGCNA 模块**：在样本间表达一起升降的一组基因。
- **软阈值**：把基因相关性转成网络边权的指数。
- **LOSO**：每次留出一个切片，其他切片训练的验证方式。
- **模块保留度**：用置换统计检查已发现的基因网络关系在新数据中是否仍出现。
- **区室投影**：把已学得的模块权重用于另一种空间表达区室，不重新挑基因或训练模块。
- **增量 R²**：增加一组变量后，模型对留出数据解释程度的变化；负值表示预测没有改善。
- **Jaccard**：两组基因交集占并集的比例，越高表示模块基因更相似。
- **配体/受体**：细胞间信号发送分子及接收分子；表达或关联本身不能证明信号已发生。

恶性 Fold_03 的 WGCNA 日志提示，个别基因表达的中位绝对偏差为零，软件对相应相关系数自动使用 Pearson。该折正常退出并写出结果。

## 保留度图更新

`38_phase5_figures.R` 从匿名汇总表绘制 `figures/module_preservation.png`，只画已完成的官方 Zsummary 结果，并在副标题报告已解决的 fold 数；没有非灰模块及尚未完成的 fold 不填零。保留度队列 12/12 完成后已重新运行该脚本，图件与汇总 CSV 一致。已在现有 R 环境运行并目视检查 PNG，文字与图形无重叠；同时生成该脚本的其余四张匿名诊断图。

## Task31 稳健性验收项（已完成）

README 要求的重复随机种子与测序深度敏感性均已完成；20/25/30-cell 网络比较及表达区室投影不能替代它们，故单列验收。

`31g_repeat_seed.ps1` 已通过 PowerShell 语法检查及真实目录的 `-PlanOnly` 试运行（12 折）。该调度脚本复用已测试的 metacell、R WGCNA、冻结投影和模块匹配脚本，按原 seed 加一生成计算重复（20261204 → 20261205），不是新的生物学阈值。`-WaitForPreservation` 等待主保留度折全部解决后串行运行，避免资源竞争。12 折于 2026-12-06 13:15–13:49 完成；11 折 `ok`，恶性 Fold_01 因原网络无非灰模块记 `no_matched_modules`。结果保存在私有 `seed_repeats/`。

`31h_depth_metacells.py` 使用现有 Scanpy 1.12.6 的官方 `pp.downsample_counts(replace=False)`；小型整数矩阵测试通过：高深度行降至目标，低深度行保持原计数，所有基因计数不增加。实际目标取训练切片 metacell 总 UMI 中位数的最小值（12 折为 8,484–18,764，中位数 9,669），遵循对齐较浅批次覆盖的原则（[Bioconductor 说明](https://bioconductor.org/packages/release/bioc/vignettes/DropletUtils/inst/doc/DropletUtils.html)；[Scanpy API](https://scanpy.readthedocs.io/en/stable/api/generated/scanpy.pp.downsample_counts.html)）。此目标是显式的数据匹配选择，不称为文献推荐的固定数值。固定原 membership、训练基因集合及种子，留出数据不决定目标；这是 UMI 计数深度敏感性，不能等同读段测序深度模拟。全折导出于 13:50–14:06 完成。

`31i_depth_queue.ps1` 顺序执行 12 折；网络拟合与模块对齐于 13:49–14:06 完成。需注意：原先排队的 PowerShell 进程在 `31j` 代码新增前启动，因此第一轮只产生 `depth_alignment/`，没有分数比较文件；随后用当前可续跑脚本重跑该队列，仅补跑缺失的 `31j`（14:11–14:14），未重做已有网络。

`31j_depth_score_agreement.py` 比较同一 metacell 的固定原模块降深度分数，以及相同降深度矩阵上的原模块/重建模块分数；各切片独立 Spearman 统计，不用留出相关翻转符号。12 折中 11 折写出比较，恶性 Fold_01 因无参照模块记 `no_reference_modules`。

`37_publish_summaries.py` 的 `task31_repeat_seed_summary.csv` 与 `task31_depth_summary.csv` 现在均为实测值，不再有 `PENDING`，也没有把缺失模块填零：重复种子 11 折可比，模块基因 Jaccard 中位 0.771，分数相关训练 0.962–0.996、留出 0.926–0.993；深度敏感性 11 折可比，Jaccard 中位 0.457，固定载荷分数相关训练 0.978–0.995、留出 0.962–1.000，同矩阵重拟合后训练 0.941–0.997、留出 0.908–0.984。公开表仍不含 section_id、sample_id 或 cell_id。

深度导出器另通过完整小规模合成流程测试：构造三个训练切片与一个明显更深的留出切片，从整数细胞计数、冻结 membership 聚合、官方无放回抽样直到 CSV 输出，目标仍只由训练切片决定，输出维持原 metacell 行及基因列。该测试只证明接口及留出隔离逻辑，不作为生物学结果。
