# Phase 3 — 第二阶段结果审计、修订与执行任务

审计基线：main @ 371d40360386b99d5446f7673a84feb779df85e0（2026-12-04）。
依据：PHASE2_METHODS.md、PHASE2_RESULTS.md、PHASE2_AUDIT.md、11_interface_contamination_model.py、12_cross_scale_summary.py、results_phase2/ 中对应汇总表。本文件是待执行的修订计划，不是已完成的修订结果。

## 0. 总原则与当前结论边界

- 冻结原第二阶段代码及 results_phase2；新增修订脚本、输出目录 results_phase3/、版本和审计记录，不覆盖原始结果。保留六谱系、状态字典、50 µm 半径 Route A 六命名域和背景。
- 统计单位：六张切片对应六名独立患者；细胞及界面用于患者内估计，不能当作独立生物学重复。主比较 D4/D6 × Proliferation，D1 Hypoxia_Stress、D3 IFN_Response、D6 Injury_Reactive 为扩展。
- 当前证据仅支持区域相关表达、邻接相关表达及模型估计的髓系样 RNA 混合，不能证明真实 RNA 来源、RNA 转运、恶性细胞主动表达或邻接诱导。Layer 1–3 效应不同不能证明机制独立。
- 先完成 P0（Task14–16），再完成 P1（Task17–19）。Task20–21 依审计结果另行决定，不无差别执行全量 CCI。
- 不上传患者映射、逐细胞/逐 bin 原始矩阵、私有坐标或敏感信息到公开 GitHub。只发布代码、匿名汇总及 QC。失败/阻塞明确记录。

## Task 14 [P0] 修正 Layer 3 混合模型并验证

### 14.1 已确认的公式问题

11_interface_contamination_model.py 第228行（基线）：
    corrected = effect - (alphas[MYE]-alphas[MAL])*donor*1e6

设 m、t 分别为全基因和为1的宿主恶性及髓系参考组成，a 为髓系样混合比例，y=(1-a)m+a t。A 为恶性朝向，B 为髓系朝向，effect = 1e6*(y_B-y_A)。
在共同参考、共同潜在宿主表达的零假设下，
    expected_delta = (a_B-a_A)*(t-m)*1e6
    residual = effect-expected_delta
现有代码仅扣除 donor 项，遗漏恶性组分稀释项；不能将旧 adjusted 输出作为最终宿主表达结果。

若两面参考不同，分别计算 expected_B=(1-a_B)*m_B+a_B*t_B 和 expected_A，再以观测差减预期差；若无法识别各面参考，不强行解释为真实宿主表达。另可将 (y-a*t)/(1-a) 作为宿主组成估计的敏感性分析；a 接近1时不稳定，禁止直接截断负数后当作原始 counts。主要报告残余率与不确定性，而非确证 RNA 来源。

### 14.2 同时修正权重不一致

当前 patient_paired 对界面做每界面 CPM，再每个 anchor 等权平均；alpha 则用各面聚合原始 UMI 拟合（UMI 加权），且 donor 权重基于髓系朝向 UMI。不能未经验证将不同 estimand 直接相减。

主方案：在相同患者、域、状态、距离带和同一组双朝向锚点内，构造一致权重的观测差和混合预期差。可用患者聚合 counts 的组成模型（UMI 加权）作为一个完整分析，同时保留等 anchor 权重的配对分析（按相同权重拟合/聚合 alpha 或按细胞/匹配单元估计后聚合，低深度时采用分层收缩并报告假设）。对比两种 estimand，不混用。保留相同宿主/供体参考和已知配对键；恶性朝向的髓系样背景不应被假定为同一实际髓系邻居的 RNA。

### 14.3 校准与验证

- 参考：同患者、同域、同状态的高置信度内部区域；记录每参考的细胞、bin、UMI、检出基因数，参考缺失和 fallback。必要时按实际邻接状态做供体混合；评估跨域邻接。
- 校准 marker 与被检验基因严格分离；独立 marker panel、留出 marker、留一患者/参考、纯内部及已知人工混合（alpha 从0到1、不同深度）验证。检查参考归一化、拟合可辨识性、估计偏差、置信区间与校准基因数。
- 14/119 个估计在0或1边界：保留诊断，报告原因、区间、剔除边界/低信息估计的敏感性；不能强制 clamp 后宣称可信。
- 模拟无真实两面宿主差异：混合校正应恢复近零残余；模拟已知宿主差异：评估保留能力。输出旧公式、修正公式、相同权重分析的并列效果。
- 匹配采用最小代价并不保证平衡；加入事先定义的匹配距离 caliper、SMD（面积、格数、距核、长度、UMI）及保留/排除人数。分别报告面积匹配和深度匹配，避免控制可能有生物学意义的总 RNA 量。
- 去掉外层固定标签不等于重新分割。若原始核/分割输入允许，重建不同扩张半径或边界侵蚀掩膜，重新计算朝向及归属；否则明确 BLOCKED。
- 残余非整数或负数不输入 DESeq2；符号翻转需患者级，另报告效应区间与方向。三位患者双侧确切检验最小 P=0.25，五位=0.0625，六位=0.03125；不得把无 FDR 基因当成无效应。优先预先冻结少数功能程序，进行患者内配对估计及患者级汇总；报告检验分辨率与多重检验家族。fgsea 基因排序富集不能替代独立患者复现。

交付：14_revise_interface_mixture.py（及测试）、mixture_formula_comparison.csv、mixture_calibration_qc.csv、mixture_weight_sensitivity.csv、interface_adjusted_v2.csv.gz、patient_effects_v2.csv.gz、匹配平衡与模拟校准图。报告成功/失败标准、参考覆盖及效应变化。

## Task 15 [P0] 重建全细胞/内部/核内矩阵及原始 UMI 核对

### 15.1 原始数据口径

native_umi_qc.csv:
- 1_merged：2,021,032 个已匹配 bins；历史 64,198,594 UMI，raw 65,060,422 UMI（+861,828），640,650 bins 不一致。
- 2_merged：2,080,047 个已匹配 bins；历史 106,728,084 UMI，raw 108,219,986 UMI（+1,491,902），911,645 bins 不一致。
- 所有差异格 raw 较大，无 raw 较小格。不能只用显示切片缺少基因解释。

核对 Space Ranger 输出/feature_slice/2 µm raw matrix 特征集合、feature type、过滤规则、坐标及 UMI 计数定义，按格及样本汇总差异。与提供者确认历史计数来源。Phase3 统一采用同一个原始整数矩阵，旧总量只用于审计。全细胞重建矩阵需与历史 H5AD counts 按同一细胞键/基因映射比较，不直接把两个不同来源的 count 口径当作区室差异。

### 15.2 在同一批中心恶性细胞构建非重复 bins 计数

A：全细胞原始归属 bins（同一 raw 计数源）。
B：分别排除距任意推定边界及髓系界面 0–2、0–4、0–6 µm 的 bins，保持明确区分；记录保留比例和内部/界面补集。
C：核内原始 bins；排除歧义归属；核内是不同区室，不能与全细胞作未经控制的直接比较。
D：匹配删除相同数量/面积 bins 的随机对照及 Mal–Mal 界面剔除对照，检验仅减少检测深度能否造成同样衰减。
每个细胞保持 sample_id,cell_id 与患者、域、状态、邻接分组。分组固定沿用原 Phase2 定义，不能使用剔除后表达重新划分状态。全细胞=保留区+删除区 counts 守恒；输出每细胞各区室覆盖与匹配 QC。保留共同比较细胞集及未限制全集两种分析。

交付：15_build_compartment_counts.py、umi_reconciliation.csv、cell_matrix_concordance.csv、compartment_coverage.csv、compartment_count_conservation.csv（汇总）；原始矩阵本地保存。

## Task 16 [P0] 重新进行 Layer 2 DE 及界面剔除效应衰减

- D4、D6 的 Proliferation：Mye_high vs Mal_only，固定原邻接分组。30细胞主门槛、50/100敏感性；使用同一批能在 A/B/C 中比较的患者和细胞，原始整数 counts 按患者×组聚合，DESeq2 ~ patient_id + group。各区室独立估计规模因子，补充 CPM、等面积/匹配随机删减；不可将不同区室相对表达效应的差异直接当成 RNA 物理来源比例。
- 主要验证 FCGBP、CD74；同时完整报告原 L2 候选（D4 25 个，D6 4 个）及全部可测基因，L1 D6/D4 的 SERPINE1、SPP1 与 D3 相关 ISG15 作延伸。校准标志基因单独标记，不当作独立发现。
- 逐患者报告全细胞、剔除边界、核内的 log2FC/SE/CI、检出及方向；定义 effect attenuation=全细胞效应减去保留区效应（同向时可报告相对衰减，近零分母或反向标为不可解释）；用患者内配对效应或有足够覆盖的区室×接触交互检验，而非比较一边显著另一边不显著。报告选择偏倚、深度及状态评分敏感性。
- 区分真实内部关联、界面依赖、测量深度损失、结果不确定。去边界后衰减不是串扰的充分证据；核内仍有表达也不直接证明恶性细胞自主转录。结果需后续正交实验验证。
- 现有连续模型条件数约447–4570、残差近邻相关−0.25至0.68；先检查标准化后的条件数、共线性、协变量共同支持、患者内样本数，精简冗余变量、分开总髓系比例和其状态组成；在合理空间块尺寸下验证残差。缺乏 CNA/克隆映射需明确。
- Layer 2 中同一患者内共享边长/邻居数口径的表达秩相关较高，但总周长口径会使 D6 仅剩两位患者，不能将其等同于独立复现。

交付：16_compartment_pseudobulk_de.R、16b_effect_attenuation.py、compartment_de.csv.gz、compartment_patient_effects.csv.gz、effect_attenuation.csv、contact_group_coverage.csv、candidate_gene_audit.csv、FCGBP/CD74 等效应森林图、深度匹配与衰减对照图。

## Task 17 [P1] 逐患者空间界面混合曲线

在共同患者、共同双朝向锚点及可比面积/深度下，比较 0–2、2–4、4–6 µm；明确不同 band 缺失及选择。报告每患者两侧 alpha、差值及区间，距离衰减而非把不同患者的中位数连线当作配对证据。D3 曲线非单调，单独检查参考质量、匹配、边界和患者组成。比较原/修正模型。使用内部伪界面与独立 marker 作为阴性/校准对照，不能仅靠伪界面秩相关接近零排除技术混杂。

## Task 18 [P1] 经典 GBM 文献独立验证

核实正式发表原始文章与对应公开签名、来源版本。优先 Ivy GAP (Puchalski et al., Science 2018)、Ravi et al., Cancer Cell 2022、Greenwald et al., Cell 2024、Haley et al. 缺氧髓系研究、Nature 2025 髓系功能程序及 Nature 2026 developmental/gliosis/hypoxia 研究。以未用于原状态或域定义的基因、独立病理标记与患者级效应进行验证；记录重叠基因，做去重叠敏感性。
特别检查 SERPINE1/SPP1/ISG15 是否属于冻结评分面板及跨谱系混合敏感基因，避免循环验证。现有 Route A 的负向场使用 -0.5*abs(N)，若意图只惩罚高负向特征，另行比较 -0.5*max(N,0)；不得覆盖冻结分域。50/75 µm ARI仅中等，径向结论以2A为主，不能宣称六患者共同五层结构。

## Task 19 [P1] 改进空间零模型

Task08 有效置换为0；现有匹配仅覆盖16,739/41,001髓系细胞（40.8%），不得将描述性 O/E 当作显著性。先定义域内状态标记关联零假设及条件变量，考虑边缘校正、局部密度、状态空间自相关、块交换条件和实际可交换覆盖。通过模拟空效应/已知富集评估 I 型错误与检测能力；至少999次有效随机化、BH、患者内效应及跨患者复现。若仍无法建立可信交换性，保留 BLOCKED，不强行补 P 值。

## Task 20–21 [P2 / HOLD] 状态级 CCI 与正式多尺度模型

先完成 14–16 审计。优先对通过 RNA 来源及技术敏感性筛查的候选开展状态级、患者级空间约束 LR/NicheNet；保留 SPP1–CD44、PTN–PTPRZ1、PDGFC–PDGFRA 作为待检验候选，而非确证。全量 CCI、正式方差分解暂缓。
现有12号脚本只核算交集，再比较各层原有估计；并未在共同1,514细胞重新拟合，且三层对比的 estimand 不同（L1 D6-D4、L2 高接触-纯恶性、L3 朝向差）。双朝向子集与 Mal_only 对照可能不具可比支持，检查实际组别与患者覆盖。不得将秩相关≈0、同向率≈50%、三尺度共享通路0解释为生物机制独立。若后续拟合统一模型，应使用相同结局及可比细胞集、独立几何特征和患者外预测，避免部分-整体 RNA 数据泄漏，报告共同支持及不确定性。

## 发布前报告一致性修订 [P0]

- PHASE2_RESULTS/PHASE2_AUDIT 写16组DE结果；de_execution.csv 实际为17条 DONE 记录（L1 14、L2 3）。核对真实 DE 产物的唯一 contrast×min_cells、是否重复或缺失；以实际输出更正汇总，不直接假设全部有结果。
- 汇总中 46.3%/11.3% 为混合模型估计中位数，非经验证的 RNA 来源百分比；注明分层单位、有效患者数、估计不确定性。
- 322 为两尺度通路筛查记录，不能当作322个独立机制；检查重复 GO、跨域合并及富集 FDR 家族。
- 原始数值和代码保持可追溯，生成 PHASE3_METHODS.md、PHASE3_RESULTS.md、PHASE3_AUDIT.md（含修订前后差异、未通过任务及原因）；若需更正 Phase2 报告，通过附加 errata 保留原始版本。新增运行 manifest（基线 SHA、输入校验、软件版本、参数及种子）。

## 执行与验收

1. 先编写并在合成小数据验证 Task14 的公式、权重一致性与空效应，再运行真实数据。
2. Task15 可并行执行；原始计数映射与守恒通过后进入 Task16。
3. Task14–16 完成后先发布阶段性汇总，Task17–19 独立补充。Task20–21 HOLD。
4. 新脚本与匿名汇总结果 commit/push main，建议 commit message: Fix interface mixture estimand and audit compartment-specific contact DE。
5. 返回 commit SHA、各任务 DONE/BLOCKED/FAILED 状态、关键效应及不确定性、QC、与原 Phase2 结论相比保留/修正/无法判断的项目。不得用模拟结果冒充实测数据。
