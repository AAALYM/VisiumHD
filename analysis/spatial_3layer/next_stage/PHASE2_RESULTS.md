# 第二阶段实测结果

## 空间关联

5 µm 主环和 10 µm 敏感性环的距离、50 µm 内检出率、严格邻接概率、邻接状态组成与观察／期望比已输出。增殖恶性至增殖髓系的曲线在切片与域之间变化明显，小样本环可能出现很高的比值。此处仅作空间描述。匹配 50 µm 区块的 5 µm 子格占据图，只覆盖 41,001 个髓系细胞中的 16,739 个。空间置换显著性标为 BLOCKED。

[距离统计](results_phase2/state_distance_enrichment.csv) · [邻接组成](results_phase2/state_contact_enrichment.csv) · [患者分面图](results_phase2/08_proliferation_distance.png)

## 患者配对整细胞表达

所有下面的 30 细胞门槛结果均为 3 位独立患者的探索性配对，候选阈值为 FDR < 0.05 且绝对 log2FC ≥ 0.5。

| 层级与方向 | 候选基因数 | 实测代表 |
|---|---:|---|
| L1 增殖态 D6 减 D4 | 10 | SERPINE1 +1.71，SPP1 +1.00 |
| L1 增殖态 D4 减 D3 | 9 | ISG15 −1.65 |
| L1 增殖态 D6 减 D3 | 6 | ISG15 −1.75 |
| L1 OPC_like D4 减 D2 | 0 | 无通过门槛基因 |
| L2 D4 增殖态髓系高比例减纯恶性邻接 | 25 | FCGBP +1.66，CD74 +1.39 |
| L2 D6 增殖态髓系高比例减纯恶性邻接 | 4 | FCGBP +1.18，CD74 +1.02 |

包含探索性域比较和可行的 50／100 细胞敏感性，共产生 16 个结果集。逐患者效应和留一重拟合效应均已写出。L2 的 D6 以 20% 总周长重新分组时只剩 2 位配对。D4 用替代接触分母时，30 细胞门槛仍有 3 位，50 细胞门槛降为 2 位。分母变化后的表达排名为同患者的相对计数对照。

患者内连续模型完整样本从 68 到 38,058。设计条件数约 447–4,570，最近邻残差相关约 −0.25 到 0.68，提示部分系数受共线性和空间结构影响。保留含或不含恶性状态两组系数供审查。

[Layer 1 差异](results_phase2/layer1_de_results.csv.gz) · [Layer 2 差异](results_phase2/layer2_de_results.csv.gz) · [分母敏感性](results_phase2/contact_metric_pair_coverage.csv) · [通路比较](results_phase2/09_hallmark_gsea.png)

## 界面表达与 RNA 混合

两个样本共匹配 4,101,079 个选定网格条形码。稀疏矩阵分别有 395,593 和 475,385 个界面或对照行。原始基因矩阵 UMI 分别为 65,060,422 和 108,219,986，旧格子总量分别为 64,198,594 和 106,728,084。所有选定格都匹配原始条形码。旧总量的差距无法由显示切片缺少的基因解释，基因分析统一采用原始矩阵。

五个优先组合共匹配 49,442 个界面行。0–2 µm 带中，髓系朝向混合比例中位数为 0.463，恶性朝向为 0.113。14/119 个估计落在 0 或 1 的边界，须结合参考覆盖和匹配平衡审查。三带形成 15 个达到至少三位患者的校正对比，校正前后均无基因通过 FDR 0.05。跨患者功能排序有探索性通路信号，不能将其解释为单基因得到确认。内部模拟界面与校正后效应的等级相关范围约 −0.010 至 0.074。

[原始 UMI 质控](results_phase2/native_umi_qc.csv) · [匹配覆盖](results_phase2/interface_matching_qc.csv) · [混合衰减图](results_phase2/11_mixture_distance.png) · [校正效应与患者数](results_phase2/interface_de_adjusted.csv.gz)

## 跨尺度整合

D4、D6 增殖态有 1,514 个恶性细胞同时进入三个尺度的实际分析集合，分布于 1A、2A、2C。D4 整细胞接触与同域界面效应共有 10,073 个可比较基因，秩相关 0.002，同向率 50.5%。D6 共有 7,912 个基因，秩相关 0.018，同向率 51.6%。在所比较的方向与门槛下，共有 322 项通路筛查记录同时出现在两个尺度，三尺度共同通过的记录为零。

[共同细胞与患者覆盖](results_phase2/cross_scale_cell_patient_overlap.csv) · [基因秩和方向](results_phase2/cross_scale_gene_concordance.csv) · [通路候选](results_phase2/cross_scale_program_candidates.csv)
