# Phase 5: WGCNA × spatial state-specific programs

基线 af2f8af239d8a578d9797ab9acd33a85aa2b67f5；独立分支 phase5-wgcna。依赖 Phase4 Task22 的真实区室矩阵及 Task24/25 数据接口，不重新定义空间域、恶性/髓系状态或邻接图，不覆盖任何 Phase1–4 文件。

## 研究设计
Layer2 是建网主层：恶性总体、固定恶性状态（首先 Proliferation）及髓系独立网络。Layer1 投射模块并区分接触/非接触邻域。Layer3 通过全细胞、内部2/4/6 µm、核内、随机删除等同细胞对照验证，不在稀疏界面 bins 直接建网。网络构建单位=患者内同谱系 metacell；生物学重复=六独立患者(section_id)。禁止将 metacell、cell、边视为独立患者。当前实现是 **原生 R WGCNA + 自定义非重叠 metacell + 固定PC投影**，采用 hdWGCNA 思路，但并非调用 hdWGCNA 软件包的精确实现；正式 hdWGCNA 可作为独立算法敏感性分析，需记录版本/接口。

## 执行顺序
- Task29: 分患者、同谱系转录相似性构建不重叠 metacell，默认25细胞(20/30敏感性)，不按域、邻接或空间位置聚合。固定状态另行运行。训练患者确定基因集合，独立构建测试患者 metacell（不用于训练基因/参数选择）。训练样本平衡抽样，保留剩余不足25细胞的覆盖报告。
- Task30: 训练集使用 signed/bicor/TOM，患者内中心化及患者等量采样减少个体主效应；同时比较未中心化网络（独立输出目录）。只根据训练集软阈值诊断选择 power；建议1–10、12–20。minModuleSize 30、mergeCutHeight .25；训练集PC载荷及kME、模块内连接度。灰模块不作为生物学模块。
- Task31: LOSO 六折、重复随机种子、20/30细胞及深度敏感性；modulePreservation（建议200次置换，记录Zsummary/medianRank及模块大小）为网络层面描述，非六患者独立假设检验。固定训练载荷投射原始归一化单细胞/各区室及 heldout metacell；单细胞固定投影是 module score，不等于重新计算ME。固定相同 metacell membership 比较区室网络，覆盖不足则报告 BLOCKED；剔除深度不足和缺基因细胞，绝不可用全队列学习载荷再声称 heldout 验证。外部数据需同基因和归一化口径。
- Task32: cNMF–WGCNA–DEG–文献签名；使用同一训练折和可测基因交集、top50及完整模块敏感性，输出重叠、Jaccard、超几何BH与患者内score相关。不同算法在同一数据的吻合不是独立验证；基因集大小和筛选偏差限制P值解释。
- Task33: 用 ME 固定投影替代 Phase4 program score。复用 Phase4 24b_state_models.py，比较同一行集 M0–M4 的 heldout ΔR²；按域/状态固定分层，不能把不同训练折的 ME 拼接成共同响应。所有病例均可投影，但仅训练患者拟合，指定 --holdout。患者内效应需空间block校正；投影深度敏感性、训练/测试共同支持、状态 marker排除、患者等权。ME/usage相关不能认定网络因果。
- Task34: 髓系和恶性独立网络，以中心恶性细胞为单位聚合严格接触与非接触(50µm)髓系模块平均值，分开邻居数与活性；患者内同域同状态比较，空间block聚类误差。严格接触不等于真实膜接触，非接触为质心距离，缺邻居记NA。现阶段零模型仍BLOCKED，不输出未经验证的空间置换P值。其他谱系按同接口后续扩展。
- Task35: 对高置信度受体模块、髓系配体模块、DE及空间LR作证据表，NicheNet 复用Phase4 26b，需筛选实际接收者上调目标及可测背景；Hub gene=kME+连接度，仅统计关联，不是必然调控靶点。FCGBP/CD74作为已知阳性参照，不默认新靶点。湿实验候选需独立文献审查。
- Task36: 固定状态、相同患者内比较D4/D6的网络结构保留，匹配metacell规模、检测深度、基因集合；区室比较需同一细胞/同一metacell；输出模块连接度或kME变化及患者方向。不能将活性变化当作拓扑重塑。为探索模块差异，基于非重叠且域纯度足够的metacell，若支持不足不强行建网。

## 本地运行（示例，路径按真实环境修改）
Python: anndata, pandas, numpy, scipy, scikit-learn, pyarrow, statsmodels; R: WGCNA, dynamicTreeCut, fastcluster, Bioconductor impute/preprocessCore 等。使用 R 与 Python 实际版本记录。所有大矩阵、坐标、细胞级 scores 仅本地保存。

```bash
# 从本目录运行，每个谱系/状态/holdout/seed 独立目录
python 29_metacells.py --matrix /local/phase4/mal/retain_any_2.h5ad --holdout 1A --out /local/wgcna/mal_1A --size 25
Rscript 30_wgcna.R /local/wgcna/mal_1A /local/wgcna/mal_1A/net diagnose
# fit 在训练折内按负斜率候选中最高 scale-free R² 选 power，并要求 mean connectivity >= 1
Rscript 30_wgcna.R /local/wgcna/mal_1A /local/wgcna/mal_1A/net fit
python 31_project_modules.py --matrix /local/phase4/mal/retain_any_2.h5ad --network /local/wgcna/mal_1A/net --out /local/wgcna/mal_1A/score
Rscript 31b_preservation.R /local/wgcna/mal_1A /local/wgcna/mal_1A/net /local/wgcna/mal_1A/preserve
# After all fold networks are available, run the centered size-25 preservation queue once:
powershell -ExecutionPolicy Bypass -File .\31e_run_preservation_loso.ps1 -PrivateRoot /local/phase5/results -RscriptExe /path/to/Rscript -PreservationScript .\31b_preservation.R
# 复用 Phase4 同折预测
python 33_state_models.py --features /local/phase4/features/contact_features.local.parquet --scores /local/wgcna/mal_1A/score/scores.local.parquet --holdout 1A --out /local/wgcna/mal_1A/contact_models
python 32_crossvalidate.py --network /local/wgcna/mal_1A/net --spectra /local/phase4/cnmf/holdout_1A_seed_20261204_k10_spectra.csv --out /local/wgcna/mal_1A/cross
# 可选 --de /local/selected_de.csv --programs /local/programs.csv --module-scores ... --cnmf-scores ...
# 同折、同源髓系网络完成后:
python 34_spatial_modules.py --baseline /local/next_stage_06d441f_release --mal-scores /local/wgcna/mal_1A/score/scores.local.parquet --mye-scores /local/wgcna/mye_1A/score/scores.local.parquet --out /local/wgcna/spatial_1A
python 34b_module_models.py --spatial /local/wgcna/spatial_1A/spatial_modules.local.parquet --features /local/phase4/features/contact_features.local.parquet --out /local/wgcna/spatial_1A/models
# 35 requires manually selected, single sender/receiver contrast CSV exports
python 35_hub_evidence.py --mal-network /local/wgcna/mal_1A/net --mye-network /local/wgcna/mye_1A/net --lr /local/selected_lr.csv --de /local/selected_de.csv --out /local/wgcna/hub_evidence.csv
```

Fixed-state: add --state Proliferation to 29; for 31 pass full matrix (script restricts to trained state); repeat on Injury_Reactive, OPC_like as support permits. For lineage choose separate Phase4 malignant/myeloid matrices. Repeat folds for 1A,1B,1C,2A,2B,2C; if fold <30 training metacells per patient or holdout <30 metacells report coverage/blocked, do not substitute. For Task36 use 36_domain_topology.py on same metacell gene/metadata matrices; only compare same patients with >=30 eligible metacells/domain (domain purity >=.8, state fixed by construction); match by count/median depth with diagnostics; report descriptive effect using signed Pearson adjacency (a sensitivity metric distinct from bicor discovery).
Run 31 projection on all compartments with common keys, compare paired scores via 31c_compartment_sensitivity.py. 31b can also take alternative metacell matrix using 29b_reaggregate.py with identical membership. Rank score scaling fixed by training. Phase 5 scripts were syntax-checked and tested on synthetic matrices before the real-data runs. Actual run coverage, results, and blockers are recorded in `PHASE5_RESULTS.md` and `PHASE5_AUDIT.md`; do not treat pending or BLOCKED items as completed. Native hdWGCNA package execution, a formal cross-patient consensus network, and external dataset analysis remain outside this phase unless explicitly added.

For the same-cell expression-compartment score sensitivity across all six folds, use `31f_project_compartments_loso.ps1` with the existing analysis Python environment and Phase 4 matrices. It projects frozen centered size-25 loadings and compares each compartment against the matching fold's canonical retained-2 µm scores; it does not select genes or refit networks. The script is sequential and resumable, but stops on partial output folders so they can be inspected rather than overwritten. Comparison CSVs stay in the private Phase 5 result tree; only anonymized cohort summaries are published.

## Deliverables
PHASE5_METHODS.md / PHASE5_RESULTS.md / PHASE5_AUDIT.md; methods, real coverage, patient effects, module preservation/DE/LR evidence, limitations, versions, training/heldout seeds, and input provenance. No file hashes are generated. Output results_phase5/ local only by default; public GitHub only anonymous aggregate tables, figures, scripts. No raw or cell-level counts/coords/IDs or private donor mapping. Failed tasks explicitly BLOCKED/FAILED. Submit to phase5-wgcna, never merge main until user review.
