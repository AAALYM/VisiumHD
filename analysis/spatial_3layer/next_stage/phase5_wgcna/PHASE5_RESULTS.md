# Phase 5 实测结果

本文件报告 Phase4 实际输入上已经完成的分析。所有患者/切片均以匿名 `Fold_01`–`Fold_06` 表示；本目录只有队列级汇总表和 PNG，不含细胞级数据、坐标、原始表达矩阵或 fold 对照表。

## Task 29：Metacell

恶性和髓系分别构建了按切片留一的非重叠 metacell，细胞数 20、25、30 三档均运行。6 个 fold 中每个 fold 的可计数细胞一致：恶性 154,938 个，髓系 40,950 个。25-cell 主分析覆盖率分别为 99.943% 和 99.756%；20/30-cell 敏感性覆盖率分别为恶性 99.963%/99.930%、髓系 99.829%/99.780%。剩余细胞为零计数或不能组成完整 metacell 的尾数，具体见 [`metacell_summary.csv`](results_phase5/metacell_summary.csv)。

固定 Proliferation 状态共有 14,832 个细胞，分布于 6 个切片；每片计数范围 95–7,954。按任务规定的每片至少 30 个 metacell，只有 3/6 切片达到支持，因此完整 LOSO 验证仍为 0 个有效 fold。为完成固定状态网络的描述性目标，另在这 3 个合格训练切片上运行了训练集专用网络：各可用 metacell 数为 85–317（中位数 165），按每片 85 个平衡抽样后使用 255 个 metacell、3,739 个训练基因。中心化网络选择 power 12，但未发现非灰模块（3,739 个基因均为灰）；不中心化敏感性网络选择 power 14，得到 6 个模块（778 个非灰基因）。不中心化结果只作计算敏感性记录，不能作为生物学模块结论，因为主口径中心化无模块且独立训练切片仅 3 个。被留出的切片只有 3 个 metacell（低于 30 门槛），所以固定状态的留出预测与模块保留度为 `BLOCKED`；留出数据未参与基因筛选、软阈值选择或模块发现。匿名汇总见 [`fixed_proliferation_network_summary.csv`](results_phase5/fixed_proliferation_network_summary.csv)，所有 20/25/30-cell 口径的 LOSO 支持见 [`fixed_state_support.csv`](results_phase5/fixed_state_support.csv)。

## Task 30–31：WGCNA 与稳健性

25-cell 主网络在恶性中心化数据中 5/6 fold 得到非灰模块（每个 1 个），1 fold 为全灰；不中心化版本为 3–6 个模块。髓系中心化网络每 fold 为 2–4 个模块，不中心化为 5–8 个。训练 fold 单独选软阈值，所选功率范围为 9–12。该差异说明中心化选择会显著改变模块数，故两种表达模式均公开汇报，主分析仍按方案使用中心化网络。

20/30-cell 重建均已结束。与 25-cell 网络的一对一模块基因重叠（Jaccard）中位数：恶性 size20 为 0.685、size30 为 0.718；髓系分别为 0.657 和 0.609。中心化与不中心化网络的匹配模块 Jaccard 中位数约为恶性 0.19–0.28、髓系 0.27–0.42；可匹配模块的患者分层分数 Spearman 相关中位数约为恶性 0.83–0.86、髓系 0.77–0.91。模式选择对模块基因组成及分数尺度有实质影响。

留出表达区室敏感性已覆盖所有有非灰模块的 fold：恶性 5/6 fold、髓系 6/6 fold；恶性 Fold_01 是全灰网络，没有可投影模块，按网络结果跳过。对每个有模块的 fold，retain-any-4/6、random-any-2/4/6、whole、nuclear 七种矩阵均用冻结载荷投影，并与相同细胞的 retain-any-2 分数配对。公开表有 154 个匿名模块–fold–区室汇总行。留出切片 Spearman 相关按模块与 fold 汇总的中位数：恶性 retain-any-4/6 为 0.848/0.661、random-any-2/4/6 为 0.908/0.791/0.612、whole 0.899、nuclear 0.578；髓系对应为 0.867/0.705、0.898/0.788/0.610、0.917、0.640。分数相关只表示相同细胞上固定载荷的排序一致性，不代表区室独立重建网络等价。

模块保留度按官方 WGCNA 表达矩阵接口进行 200 次置换，**12/12 折已全部解决**：恶性 1 折无非灰模块、5 折完成检验；髓系 6 折全部完成。没有用近似结果替代。固定 Proliferation 留出 metacell 数未达门槛，单独记为 `BLOCKED`。详见下方实测值及 [`PHASE5_AUDIT.md`](PHASE5_AUDIT.md)。

## Task 32：交叉证据

已将恶性 WGCNA 模块与同 fold cNMF、可用的留一 DE 以及核验过的文献程序库对照。恶性 cNMF 六 fold 均可用；Phase4 DE 仅覆盖部分训练/留出对照。髓系没有可与模块对应的 cNMF usage 矩阵，故记为缺失。可用资源的模块重叠统计见 [`task32_evidence_summary.csv`](results_phase5/task32_evidence_summary.csv)。此外，5 个有恶性非灰模块的 fold 均有逐切片 cNMF usage–WGCNA 分数相关；按 40 个模块–程序组合汇总的 Spearman rho 中位数为：全部切片 0.015、留出切片 0.063、训练切片 0.024，整体相关较弱。相关先按切片计算再作汇总，没有把细胞合并后计算单一相关；结果见 [`task32_score_correlation_summary.csv`](results_phase5/task32_score_correlation_summary.csv)。这些来源存在基因选择和数据历史重叠，属于描述性互证，不是独立验证。未检测到 NicheNet 输出。

## Task 33：空间预测关联

在有非灰恶性模块的 5 个 fold 中，用同一留出行比较 M0–M4；每 fold 的训练/测试规模保存在 [`task33_spatial_model_summary.csv`](results_phase5/task33_spatial_model_summary.csv)。模型加入项的增量 R² 多数接近零或为负；以组成结局且未调整状态为例，各扩展模型的跨 fold `delta_R²` 中位数：M1 −0.0116、M2 −0.0002、M3 −0.0063、M4 0.0004。当前结果不支持新增变量带来稳定预测提升，也不作因果解释。

## Task 34–36：邻域耦合、候选证据与域拓扑

Task34 对每个训练 fold 分别拟合 6 个切片的空间 block 模型，把严格接触和 50 μm 内非接触邻居分开。跨 fold 描述性中位系数显示，恶性 M1 接收端与髓系 M1 接触项为正，且报告的患者拟合中均为正；髓系 M2 发送项也多为正。切片数有限，系数不是 pooled 显著性或因果证据；所有细项见 [`task34_spatial_effects_summary.csv`](results_phase5/task34_spatial_effects_summary.csv)。

Task35 汇总了 5 个模块–配体/受体候选。SPP1–CD44 与 PSAP–GPR37L1 各在 4 个 fold 重复出现，但配对 DE 受体 FDR 均约 1；因此它们只是待核验线索。缺少 NicheNet 靶基因/配体活性证据，详见 [`task35_interaction_summary.csv`](results_phase5/task35_interaction_summary.csv)。

Task36 六个 fold 均没有达到 D4/D6 匹配、纯度及每域至少 30 metacell 的最低支持，全部为 `BLOCKED`，没有强行拟合或改用混合细胞替代。汇总见 [`task36_domain_support_summary.csv`](results_phase5/task36_domain_support_summary.csv)。

## 图件

- [网络模块数与状态](results_phase5/network_module_counts.png)
- [Metacell 覆盖率](results_phase5/metacell_coverage.png)
- [区室投影分数一致性](results_phase5/compartment_score_concordance.png)
- [Metacell 大小敏感性](results_phase5/module_count_by_metacell_size.png)

图件由现有 R venv 中的 ggplot2 输出；已目视检查图内文字和图例，无重叠。图件为汇总信息，不展示患者身份或细胞坐标。

## Task 31 模块保留度结果（12/12 折已完成）

全部 12 折均以官方 `modulePreservation` 表达矩阵接口、`nPermutations=200` 完成；恶性 Fold_01 为全灰网络，按任务定义记为 `no_non_grey_modules`，不适用保留度检验。数值汇总见 [`module_preservation_summary.csv`](results_phase5/module_preservation_summary.csv)，图见 [保留度图](results_phase5/figures/module_preservation.png)（按实际解决折数绘制，未完成/不存在模块的折不填零）。

恶性 Fold_02–06 各只有一个非灰模块，模块基因数依次为 66、59、110、88、54，Zsummary 依次为 10.50、17.10、11.27、12.26、20.82（中位数 12.26），medianRank 均为 1。由于每折仅一个模块，不能据此比较多个生物学模块的优劣。

髓系 6 折共 17 个模块–折组合，每折 2–4 个非灰模块；Zsummary 范围 3.32–41.13，中位数 22.04，medianRank 为 1–4。逐折为：Fold_01 的 106/151 基因模块 Zsummary 32.78/41.13（留出 374 个 metacell）；Fold_02 的 59/119 基因模块 24.46/37.77（留出 144）；Fold_03 的 109/32/144 基因模块 19.27/11.67/34.22（留出 133）；Fold_04 的 116/43/134 基因模块 19.08/4.58/25.61（留出 482）；Fold_05 的 153/35/176 基因模块 4.86/3.32/16.05（留出 79，为髓系最少）；Fold_06 的 78/45/136/36 基因模块 39.22/39.84/22.04/4.08（留出 422）。参照 metacell 为 395–665，训练基因 1,597–2,113。

这些指标只描述训练网络在留出患者中的保留程度，不是六患者独立假设检验，也不证明模块功能或因果机制。髓系 Fold_05 的留出 metacell 数明显偏少且 Zsummary 较低，解读时应与样本规模一并考虑。

## Task 31 重复随机种子与 UMI 深度敏感性

两项稳健性分析均已完成 12 折，汇总见 [`task31_repeat_seed_summary.csv`](results_phase5/task31_repeat_seed_summary.csv) 与 [`task31_depth_summary.csv`](results_phase5/task31_depth_summary.csv)；缺失模块的折不填零，按 `no_matched_modules` / `no_reference_modules` 单列。

重复随机种子把每折原 seed 20261204 加一为 20261205，重新执行训练集基因选择、软阈值、模块发现和冻结投影，其余参数不变。12 折中 11 折得到可比模块（恶性 Fold_01 原网络即无非灰模块），匹配模块的基因 Jaccard 中位数 0.771（范围 0.571–0.847）；同一批 metacell 上的模块分数 Spearman 相关，训练切片中位数 0.962–0.996，留出切片 0.926–0.993。即随机流变化后模块基因组成有中等程度差异，但分数排序高度一致。

UMI 深度敏感性对每个训练折取各训练切片 metacell 总 UMI 中位数的最小值作为目标（8,484–18,764，中位数 9,669），用 Scanpy 官方 `downsample_counts(replace=False)` 无放回降采样，固定原 membership、训练基因和 seed。12 折中 11 折可比（恶性 Fold_01 无参照模块）。原模块在降深度矩阵上的固定载荷分数与原始分数相比，训练切片 Spearman 中位数 0.978–0.995、留出切片 0.962–1.000；在同样降深度矩阵上重新拟合模块后，匹配模块分数相关略低（训练 0.941–0.997、留出 0.908–0.984），模块基因 Jaccard 中位数 0.457（范围 0.282–0.753）。降采样后个别网络模块数减少（如 3→2），按 unmatched 记录而不强行补配。

两项分析都只说明计算稳健性：重复种子不是新的生物学阈值；UMI 计数降采样不等同读段测序深度模拟；分数相关也不证明模块功能或因果作用。
