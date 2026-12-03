# Step 1 @ 50 um - validation against the 75 um build

Geometry: hard radius r <= 50.0 um, uniform weights, row normalised,
self and Layer 2 `strict_edge` contacts removed; graph reused from `layer1_graph_50um.npz`.

## 1. Coverage stays high for the dense lineages

| lineage | density_non_null |
|---|---|
| Malignant | 1 |
| Myeloid | 1 |
| Vascular_Stromal | 1 |
| Astrocyte | 1 |
| Oligodendrocyte | 1 |
| Neuron | 1 |

Inside tumour (malignant density > 0.5) the astrocyte field is empty for 61.7% of cells and the oligodendrocyte field for 68.3% - expected, a 50 um disc simply contains no cells of that lineage in the tumour core; the fields are left as NaN and are dropped per-cell downstream, which does not affect the edge (D5) anchoring.

## 2. Agreement with the 75 um domains

  ARI(Route A 50um, Route A 75um) = **0.513**
  ARI(Route B 50um, Route B 75um) = **0.547**
  Spearman(core-edge axis 50um, 75um) = **0.785**

## 3. Six domains @ 50 um

| domain | n_cells | pct |
|---|---|---|
| Unassigned_A | 149414 | 42.15 |
| D5_InfiltrativeEdge | 62479 | 17.63 |
| D6_FibroticECM | 37516 | 10.58 |
| D3_ReactiveIFN | 35885 | 10.12 |
| D2_Perivascular_MVP | 26573 | 7.5 |
| D4_ProliferativeCore | 26092 | 7.36 |
| D1_HypoxicCore | 16491 | 4.65 |

## 4. D1 / D6 radial separation in 2A

| radius | D1 peak | D6 peak | separation |
|---|---|---|---|
| 75 um | 25 | 125 | 100 um |
| 50 um | 25 | 125 | 100 um |

  peak-order Spearman (all 20 features) = 0.809 (p = 1.6e-05)
  peak-order Spearman (interior peaks only, n = 14) = 0.841 (p = 0.00017)

## 5. Cohort axis medians after absent-lineage handling

  2A 0.2360 < 1A 0.5000 < 1B 0.5010 < 2C 0.6900 < 1C 0.6950 < 2B 0.7270
