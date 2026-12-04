# 第三阶段方法

分析沿用 `fd38ecc` 封存的空间域和接触分组。脚本和结果独立保存，第二阶段留档。当前提交包含阶段性结果，验收范围见审计。

## 界面 RNA 混合

`14_revise_interface_mixture.py` 用宿主和相邻细胞的局部 RNA 参考估计混入比例。两张界面相减时，扣除两面的混入比例差乘以「邻居参考减宿主参考」。UMI 加权按测到的 RNA 分子数分配权重，等细胞权重把每个细胞放在同等位置。保留旧公式、合成数据校准、留出基因校准、几何匹配和原始分子数匹配结果。留出基因指拟合时没用、留作检查的基因。`14b_mask_perturbation.py` 另做一格的分割掩模扩张，审计边界变化。

## 区室表达与差异分析

`15_build_compartment_counts.py` 从原始 2 µm 表达格重建全细胞、核内、剔除界面及随机剔除同格数的整数计数。`15b_compartment_libraries.py` 以共同基因核对历史 H5AD，并生成患者级合并计数。H5AD 是细胞表达矩阵的保存格式。`16_compartment_pseudobulk_de.R` 使用 DESeq2 做患者配对差异分析，沿用第二阶段的基因筛选及细胞数门槛。患者配对是在同一患者内先比较两组，再估计总体差异。`16b_effect_attenuation.py` 在同一批细胞和患者上比较剔除界面前后的效应。

## 距离和外部对照

`17_plot_phase3.R` 对同时覆盖三个距离带的同一批细胞绘图，按权重方式分面。`18a_extract_published_programs.py`、`18_external_program_review.py` 核对 Greenwald 2024、Ravi 2022 的作者基因程序，以及其他文献的具名标记，并记录与冻结打分基因的重叠。`19_spatial_null_support.py` 计算保持局部空间结构的置换支持度。
