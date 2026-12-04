# VisiumHD Phase 4 / 状态特异性邻接程序发现

本轮基线为 GitHub main @ af2f8af239d8a578d9797ab9acd33a85aa2b67f5。保留 Phase 1–3 全部输入、代码和结果。研究主线：在相同恶性状态及 Layer1 环境下，髓系邻接状态是否提供额外、可跨患者复现的内部转录解释力。FCGBP/CD74 是已知参照，不是默认新靶点。Layer3 只作为敏感性及技术审计；不把模型残余作为原始表达。

## 执行顺序

1. 22：逐 sample、lineage、batch 重建 2 µm 原始 counts，再合并矩阵。默认5000细胞/批；先试一批，记录耗时、内存、磁盘。完整恶性156082、髓系41001（按冻结名册核实）；不要求全部细胞均有内部/核内 RNA。矩阵本地存储。输入 archive 是每个技术网格的原始 Space Ranger tar；如同一 tar 含多个样本，核实唯一匹配。历史 grid UMI 差仍未解释，统一 raw counts。对每个细胞按共享基因核对历史 H5AD；不同区室 counts 不混用。
2. 23：准备真实文献程序长表（program,gene,source,lineage；lineage=Malignant/Myeloid/both），来源及版本记录于 manifest；输入冻结评分基因列表（一行一基因，包含完整 state/domain 面板，不仅 dotplot）。使用原作者维护的 pyUCell 0.8.0，对 full 与剔除冻结 marker/FCGBP/CD74 的 heldout 两套打分；用户确认的全零探针盲区（HLA-DRA/DRB1/DPA1/DPB1/DMA/DMB、FCN1、BNIP3）从两套签名中剔除并逐基因记录。FCGBP/CD74 作为单基因表达参照另存，不伪造多基因签名。平均并列秩使用官方 CPU 实现；pyUCell GPU 后端不支持该 ties_method，因此主结果不改秩口径来换 GPU。Miller 权重 top30 及 de Jong 图示均值 top35 是明确记录的作者源选择，不冒称完整作者签名。缺少作者原始清单的 Gangoso、Hara、Hallmark 等程序标 BLOCKED。
3. 24：严格邻接、非接触50µm、各状态计数及共享边长；固定六个域加背景，患者=section_id（已核实六独立患者）；比较 M0–M4（按相同细胞集合）。保留本机确认口径：至最近恶性 `Hypoxia_Stress` 锚点的欧氏距离，作为区域协变量。含髓系邻接子集内比较组成；独立分析所有有严格邻居的细胞的总髓系接触（不把无髓系的组成设为零）。主分析 interior retain_any_2，retain_mye_2、4/6、核内及随机删除敏感性。空间块 50/100µm，报告患者内效应和留一患者预测增量 R²，不把细胞当生物学重复。预测不使用患者ID作分类特征；训练中拟合编码、标准化；同一结局和相同测试细胞。检查外部患者域/状态覆盖、共线性、局部支持；患者数小，结果探索性。先验证髓系增殖比例与恶性独立增殖程序（排除重叠标记）。
4. 25：同域同恶性状态/患者内的 pseudobulk DE 及 cNMF 两路线。DE 首先固定二组 Mal_only 与 Mye_high，再在有髓系邻居中按预注册状态占比（>=0.5 vs 0且至少1个该状态邻居的高组；中间组不进入此二分对照）做敏感性，不以显著性挑门槛。至少3配对患者、每组>=30细胞；50/100敏感性。cNMF使用真实 cnmf 包，训练患者等量抽样、K=5/8/10/12/15/20/25、100次；先在训练集选择K，留出患者不参与选择/基因筛选；遇到官方筛除的零高变基因细胞时，过滤后重新按患者平衡，并通过官方 genes_file 固定首次选择的高变基因。主 2 µm 与第二随机种子六折已完成，4 µm 共同细胞键敏感性完成；6 µm 拟合已完成，但第一折官方 TPM 共识谱非有限，敏感性阻断，未作替代填补。汇总详见 PHASE4_RESULTS.md。训练固定谱投影留出细胞，独立投影不是原包 usage 的完全复现。以程序稳定性、患者外预测及独立经典程序比较筛选，禁止负残差作为输入。
5. 26：只对24/25通过覆盖且生物学可解释的接收程序进行空间 LR 和 NicheNet。LR 使用 CellChatDB/CellPhoneDB 或 NicheNet 的冻结人类网络（注明版本、完整复合物亚基），候选描述性分数不等于原软件显著性；分泌/ECM允许接触+50µm非接触，膜结合仅严格接触。至少3独立患者支持；受体必须在去界面恶性细胞可检出。NicheNet 使用实际配对 DE 的上调基因、可检测且可检验背景，不以全基因组作背景，不宣称因果。
6. 27：依据数据与文献证据人工审核候选，缺失评分不当0、不虚构新颖性，权重敏感性。28 外部独立队列原始数据验证（另行准备真实数据；本阶段提供固定程序投影/评分接口）；没有空间邻接信息的scRNA仅验证表达/程序存在，不验证空间效应。

## 命令示例（从本目录运行；路径改为本地实际位置）

```bash
python 22_build_compartment_batch.py --baseline /local/next_stage_06d441f_release --grid /local/bin_to_cell_grid_1_merged.parquet --archive /local/sample1.tar --sample 1_merged --lineage Malignant --batch-index 0 --out /local/phase4/shards/Malignant/1_merged/0000
# 按 batch_manifest.csv total/size 计算余下批次；两技术网格、两谱系均完成后：
python 22b_assemble_compartments.py --shards /local/phase4/shards/Malignant --out /local/phase4/mal --historical /local/joint_cell_qc_preprocessed.h5ad
python 22b_assemble_compartments.py --shards /local/phase4/shards/Myeloid --out /local/phase4/mye --historical /local/joint_cell_qc_preprocessed.h5ad
python 23_program_scores.py --matrix /local/phase4/mal/retain_any_2.h5ad --programs /local/programs.csv --exclude /local/frozen_genes.txt --out /local/phase4/mal_scores
python 24_contact_features.py --baseline /local/next_stage_06d441f_release --base /local/spatial_3layer/outputs --matrix /local/phase4/mal/retain_any_2.h5ad --out /local/phase4/features
python 24b_state_models.py --features /local/phase4/features/contact_features.local.parquet --scores /local/phase4/mal_scores/scores.local.parquet --out /local/phase4/models
python 25_pseudobulk.py --matrix /local/phase4/mal/retain_any_2.h5ad --features /local/phase4/features/contact_features.local.parquet --out /local/phase4/bulk
Rscript 25a_paired_de.R /local/phase4/bulk /local/phase4/de 30 /local/frozen_genes.txt
python 25b_cnmf.py fit --matrix /local/phase4/mal/retain_any_2.h5ad --out /local/phase4/cnmf --holdout 1A
# inspect training k selection plot, choose K without holdout; example K=10 only illustrative
python 25b_cnmf.py consensus --matrix /local/phase4/mal/retain_any_2.h5ad --out /local/phase4/cnmf --holdout 1A --k 10
python 24b_state_models.py --features /local/phase4/features/contact_features.local.parquet --scores /local/phase4/cnmf/holdout_1A_seed_20261204_k10_fold_usage.local.parquet --holdout 1A --out /local/phase4/models_mp_1A
python 26_spatial_lr.py --baseline /local/next_stage_06d441f_release --mal /local/phase4/mal/retain_any_2.h5ad --mye /local/phase4/mye/retain_any_2.h5ad --lr /local/human_lr.csv --domain D4_ProliferativeCore --receiver-state Proliferation --out /local/phase4/lr
Rscript 26b_nichenet.R /local/selected_lr.csv /local/selected_de.csv /local/ligand_target_matrix.rds /local/nichenet
python 27_prioritize.py --evidence /local/reviewed_evidence.csv --out /local/phase4/candidates.csv
```

Python dependencies: pandas,numpy,scipy,pyarrow,anndata,h5py,scikit-learn,statsmodels,cnmf,pyucell; R DESeq2,nichenetr. Record actual versions, random seeds, local paths, frozen baseline commit, and a private run manifest; do not publish local paths or sensitive inputs. Scripts intentionally fail on missing/mismatched inputs; inspect local path schema and run a real-count smoke batch before full execution. Task 26 is spatially gated LR scoring, not a reimplementation of CellChat/CellPhoneDB; no permutation P values are claimed. Task 28 requires independent data and is not claimed complete.

## Fold-safe program association
For each outer fold, project both training and held-out cells on that fold’s fixed training spectra. Run 24b with --holdout for that fold only; never concatenate usage from other folds as a common training response. Align spectra across folds for interpretation, not for reselecting K on held-out data. Optional --domain/--state restricts analysis to a frozen stratum. 25a requires the frozen-gene list so NicheNet can exclude prior markers from targets. Repeat 30/50/100 thresholds and run separate compartment outputs. The score preparation helper 23b accepts actual GMT or weight tables with explicit provenance.

## Publication

Local results_phase4/ and .local files/large h5ad remain private. Only reviewed aggregate tables, figures, scripts and PHASE4_METHODS.md / PHASE4_RESULTS.md / PHASE4_AUDIT.md enter GitHub. Preserve prior commit. Status DONE/BLOCKED/FAILED with reasons. No fabricated data or significant P values. Spatial exchangeability not solved in Phase3: no unsupported permutation P values. Do not claim new mechanism from low similarity alone.
