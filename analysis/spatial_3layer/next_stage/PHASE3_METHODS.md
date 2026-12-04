# 第三阶段方法

分析沿用 `fd38ecc` 封存的空间域和接触分组。脚本和结果独立保存，第二阶段留档。当前提交包含阶段性结果，验收范围见审计。

## 界面 RNA 混合

`14_revise_interface_mixture.py` 用宿主和相邻细胞的局部 RNA 参考估计混入比例。两张界面相减时，扣除两面的混入比例差乘以「邻居参考减宿主参考」。UMI 加权按测到的 RNA 分子数分配权重，等细胞权重把每个细胞放在同等位置。保留旧公式、合成数据校准、留出基因校准、几何匹配和原始分子数匹配结果。留出基因指拟合时没用、留作检查的基因。`14b_mask_perturbation.py` 另做一格的分割掩模扩张，审计边界变化。

`14d_expanded_face_refit.py` 把原未分配空间格仅分给唯一接邻的细胞，保留核掩模和参考组成，在扩张前后均具有两种朝向的细胞中，对第一距离带重新提取原始 RNA 计数并拟合。供体参考使用同切片同域中多个髓系状态的参考均值。

## 区室表达与差异分析

`15_build_compartment_counts.py` 从原始 2 µm 表达格重建全细胞、核内、剔除界面及随机剔除同格数的整数计数。`15b_compartment_libraries.py` 以共同基因核对历史 H5AD，并生成患者级合并计数。H5AD 是细胞表达矩阵的保存格式。`16_compartment_pseudobulk_de.R` 使用 DESeq2 做患者配对差异分析，沿用第二阶段的基因筛选及细胞数门槛。患者配对是在同一患者内先比较两组，再估计总体差异。`16b_effect_attenuation.py` 在同一批细胞和患者上比较剔除界面前后的效应。

`16c_continuous_contact.R` 把接触髓系细胞的总比例和其中处于增殖态的比例分别建模。它沿用冻结的 50 µm 空间半径及其直径作为空间分块尺度，用同一空间块内的联合波动估计标准误。

`16d_patient_count_intervals.py` 按原始基因计数和组内总 RNA 分子数计算单患者的条件计数区间，以 [R 的精确 Poisson 检验](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/poisson.test.html) 的双样本条件二项式方法为依据。此处的区间只反映给定计数深度下的测量波动，患者间变异见配对分析。

## 距离和外部对照

`17_plot_phase3.R` 对同时覆盖三个距离带的同一批细胞绘图，按权重方式分面。`18a_extract_published_programs.py`、`18_external_program_review.py` 核对 Greenwald 2024、Ravi 2022 的作者基因程序，以及其他文献的具名标记，并记录与冻结打分基因的重叠。`19_spatial_null_support.py` 计算保持局部空间结构的置换支持度。

`17b_paired_distance_summary.py` 保留两面的独立拟合和条件区间，将每位患者的最远带减最靠近带，再以精确符号检验描述患者间方向一致性。该检验只用增减方向。`18b_ivygap_histology.py` 读取 [Ivy GAP GSE107559](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE107559)，在同一肿瘤内对比微血管增殖区或坏死周缘组织与普通肿瘤细胞区，再比较基因效应排序。Ivy GAP 是公开的胶质母细胞瘤病理图谱。

`18c_author_reference_scores.py` 比较每张切片内目标状态相对同谱系其余极化状态的表达排序。参考来自 Miller 2025 的作者共识髓系权重和 de Jong 2026 的 Fig. 3a 源表。后者保留图中基因，并按基因对各参考状态进行中心化。另报去除原注释标记的敏感性。 [Miller 作者权重](https://github.com/BernsteinLab/Calculate_Myeloid_cNMF_Usage/blob/75d8fef333d10c970718a5dc33cecb943520efd7/Required%20Files/Myeloid_NMF_Average_Gene_Spectra.txt) [de Jong Fig. 3a 源表](https://github.com/BayraktarLab/GBM_space_paper/blob/75049439e7ee24ab4c10e5a807a3cadb5bddade0/data/Fig3/Fig3a1.csv)
