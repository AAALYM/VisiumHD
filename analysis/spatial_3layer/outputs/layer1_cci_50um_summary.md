# Layer 1 域内 50 µm 跨谱系 CCI 摘要

测得 318,560 行，CellChatDB 分泌型或基质型且满足内源门控、p<0.05、置换 z>2.0、域特异 z>1.0 的候选 567 行。每域按通讯分乘置换 z 降序展示前五条。谱系枢纽 155

## 各域 Top3 发送谱系（按显著通讯强度总和）

| domain | top1_sender | top2 | top3 |
|---|---|---|---|
| D1_HypoxicCore | Malignant (54.734) | Myeloid (40.264) | Neuron (24.643) |
| D6_FibroticECM | Vascular_Stromal (184.208) | Malignant (106.050) | Myeloid (64.088) |
| D2_Perivascular_MVP | Astrocyte (86.971) | Vascular_Stromal (17.977) | Neuron (15.963) |
| D3_ReactiveIFN | Myeloid (2.191) | Malignant (1.563) | Vascular_Stromal (1.521) |
| D4_ProliferativeCore | Malignant (6.788) | Myeloid (4.360) | Oligodendrocyte (3.316) |
| D5_InfiltrativeEdge | Vascular_Stromal (34.502) | Oligodendrocyte (19.036) | Malignant (15.564) |

## 各域 Top3 接收谱系

| domain | top1_receiver | top2 | top3 |
|---|---|---|---|
| D1_HypoxicCore | Malignant (39.685) | Myeloid (37.542) | Neuron (31.287) |
| D6_FibroticECM | Malignant (130.287) | Myeloid (102.050) | Vascular_Stromal (75.412) |
| D2_Perivascular_MVP | Astrocyte (60.977) | Neuron (23.012) | Malignant (20.301) |
| D3_ReactiveIFN | Malignant (1.972) | Oligodendrocyte (1.518) | Myeloid (1.490) |
| D4_ProliferativeCore | Oligodendrocyte (6.486) | Malignant (4.576) | Myeloid (3.839) |
| D5_InfiltrativeEdge | Vascular_Stromal (25.703) | Malignant (24.954) | Myeloid (21.226) |

## 全队列最强的 10 条有向谱系通讯边

| domain | sender | receiver | n_sig_lr | sum_score | mean_z |
|---|---|---|---|---|---|
| D6_FibroticECM | Vascular_Stromal | Malignant | 28 | 56.28 | 9.64 |
| D6_FibroticECM | Vascular_Stromal | Myeloid | 26 | 48.72 | 7.33 |
| D6_FibroticECM | Vascular_Stromal | Astrocyte | 19 | 40.61 | 4.62 |
| D6_FibroticECM | Malignant | Malignant | 24 | 34.76 | 19.51 |
| D6_FibroticECM | Vascular_Stromal | Vascular_Stromal | 24 | 34.37 | 8.54 |
| D6_FibroticECM | Malignant | Myeloid | 22 | 28.33 | 11.03 |
| D6_FibroticECM | Myeloid | Malignant | 23 | 26.02 | 11.67 |
| D2_Perivascular_MVP | Astrocyte | Astrocyte | 9 | 24.27 | 9.72 |
| D6_FibroticECM | Myeloid | Myeloid | 21 | 20.52 | 10.31 |
| D6_FibroticECM | Malignant | Vascular_Stromal | 15 | 19.36 | 9.36 |

## 各域 Top5 特异性配受体对

### D1_HypoxicCore

| sender | receiver | ligand | receptor | lr_score_50um | z_perm_in_domain | p_perm | domain_spec_z | rank_score | cellchat_annotation |
|---|---|---|---|---|---|---|---|---|---|
| Malignant | Malignant | SPP1 | CD44 | 6.309 | 61.11 | 0.005 | 1.237 | 385.6 | Secreted Signaling |
| Malignant | Myeloid | SPP1 | CD44 | 6.684 | 30.69 | 0.005 | 1.288 | 205.1 | Secreted Signaling |
| Malignant | Vascular_Stromal | SPP1 | CD44 | 5.163 | 25.83 | 0.005 | 1.058 | 133.4 | Secreted Signaling |
| Malignant | Vascular_Stromal | PTN | PTPRZ1 | 6.919 | 16.58 | 0.005 | 1.125 | 114.7 | Secreted Signaling |
| Myeloid | Malignant | SPP1 | CD44 | 9.214 | 8.383 | 0.005 | 1.433 | 77.24 | Secreted Signaling |

### D6_FibroticECM

| sender | receiver | ligand | receptor | lr_score_50um | z_perm_in_domain | p_perm | domain_spec_z | rank_score | cellchat_annotation |
|---|---|---|---|---|---|---|---|---|---|
| Malignant | Malignant | SPP1 | CD44 | 6.033 | 62.7 | 0.005 | 1.126 | 378.2 | Secreted Signaling |
| Malignant | Malignant | PTN | PTPRZ1 | 7.814 | 28.94 | 0.005 | 1.202 | 226.1 | Secreted Signaling |
| Malignant | Vascular_Stromal | SPP1 | CD44 | 6.252 | 26.42 | 0.005 | 1.494 | 165.2 | Secreted Signaling |
| Malignant | Myeloid | PTN | PTPRZ1 | 7.253 | 16.61 | 0.005 | 1.113 | 120.4 | Secreted Signaling |
| Vascular_Stromal | Vascular_Stromal | SPP1 | CD44 | 4.747 | 24.92 | 0.005 | 1.364 | 118.3 | Secreted Signaling |

### D2_Perivascular_MVP

| sender | receiver | ligand | receptor | lr_score_50um | z_perm_in_domain | p_perm | domain_spec_z | rank_score | cellchat_annotation |
|---|---|---|---|---|---|---|---|---|---|
| Astrocyte | Astrocyte | PTN | PTPRZ1 | 11.22 | 17.94 | 0.005 | 1.714 | 201.2 | Secreted Signaling |
| Astrocyte | Malignant | PTN | PTPRZ1 | 10.38 | 16.32 | 0.005 | 1.585 | 169.4 | Secreted Signaling |
| Astrocyte | Astrocyte | PTN | SDC3 | 7.103 | 23.06 | 0.005 | 1.957 | 163.8 | Secreted Signaling |
| Astrocyte | Malignant | PTN | SDC3 | 6.105 | 22.7 | 0.005 | 1.897 | 138.6 | Secreted Signaling |
| Astrocyte | Vascular_Stromal | PTN | PTPRZ1 | 9.21 | 12.8 | 0.005 | 1.589 | 117.9 | Secreted Signaling |

### D3_ReactiveIFN

| sender | receiver | ligand | receptor | lr_score_50um | z_perm_in_domain | p_perm | domain_spec_z | rank_score | cellchat_annotation |
|---|---|---|---|---|---|---|---|---|---|
| Vascular_Stromal | Vascular_Stromal | THBS1 | SDC4 | 0.313 | 17.49 | 0.005 | 1.079 | 5.483 | ECM-Receptor |
| Myeloid | Oligodendrocyte | GRN | SORT1 | 1.228 | 3.916 | 0.005 | 1.155 | 4.81 | Secreted Signaling |
| Malignant | Malignant | PSAP | GPR37 | 0.659 | 4.174 | 0.005 | 1.376 | 2.749 | Secreted Signaling |
| Myeloid | Malignant | PSAP | GPR37 | 0.963 | 2.789 | 0.005 | 1.412 | 2.685 | Secreted Signaling |
| Malignant | Myeloid | PSAP | GPR37 | 0.508 | 2.719 | 0.015 | 1.166 | 1.382 | Secreted Signaling |

### D4_ProliferativeCore

| sender | receiver | ligand | receptor | lr_score_50um | z_perm_in_domain | p_perm | domain_spec_z | rank_score | cellchat_annotation |
|---|---|---|---|---|---|---|---|---|---|
| Malignant | Malignant | PDGFC | PDGFRA | 0.79 | 14.66 | 0.005 | 1.625 | 11.58 | Secreted Signaling |
| Myeloid | Malignant | PSAP | GPR37 | 0.828 | 8.488 | 0.005 | 1.001 | 7.026 | Secreted Signaling |
| Neuron | Oligodendrocyte | MDK | PTPRZ1 | 2.242 | 2.781 | 0.005 | 1.41 | 6.235 | Secreted Signaling |
| Malignant | Myeloid | PDGFC | PDGFRA | 0.694 | 8.671 | 0.005 | 1.597 | 6.013 | Secreted Signaling |
| Malignant | Vascular_Stromal | PDGFC | PDGFRA | 0.618 | 7.044 | 0.005 | 1.619 | 4.35 | Secreted Signaling |

### D5_InfiltrativeEdge

| sender | receiver | ligand | receptor | lr_score_50um | z_perm_in_domain | p_perm | domain_spec_z | rank_score | cellchat_annotation |
|---|---|---|---|---|---|---|---|---|---|
| Vascular_Stromal | Vascular_Stromal | PTN | PTPRZ1 | 5.712 | 9.936 | 0.005 | 1.321 | 56.75 | Secreted Signaling |
| Myeloid | Oligodendrocyte | PTN | PTPRZ1 | 5.447 | 9.193 | 0.005 | 1.097 | 50.08 | Secreted Signaling |
| Vascular_Stromal | Malignant | PTN | PTPRZ1 | 6.575 | 4.612 | 0.005 | 1.116 | 30.32 | Secreted Signaling |
| Oligodendrocyte | Myeloid | PTN | PTPRZ1 | 5.128 | 5.876 | 0.005 | 1.328 | 30.14 | Secreted Signaling |
| Oligodendrocyte | Vascular_Stromal | PTN | PTPRZ1 | 5.02 | 5.93 | 0.005 | 1.409 | 29.77 | Secreted Signaling |

## 同谱系与跨谱系候选数

| domain | False | True |
|---|---|---|
| D1_HypoxicCore | 47 | 12 |
| D2_Perivascular_MVP | 54 | 13 |
| D3_ReactiveIFN | 16 | 8 |
| D4_ProliferativeCore | 35 | 11 |
| D5_InfiltrativeEdge | 34 | 19 |
| D6_FibroticECM | 235 | 83 |