"""Step 3 - the Greenwald concentric gradient, two ways.

3.1 physical radial profile on 2A: hypoxia-core anchor -> connected-component cleanup ->
    distance to the core boundary -> per-bin curves of the six domains and the key states ->
    peak-distance ordering test against the five-layer expectation.
3.2 cohort-wide Core -> Edge axis on all six sections, for the sections without a necrotic core.
"""
from __future__ import annotations

import json
import warnings

import numpy as np
import pandas as pd
from scipy import stats
from scipy.ndimage import label
from scipy.spatial import cKDTree

import s3l_common as C

warnings.filterwarnings("ignore")

DOMS = ["D1_HypoxicCore", "D2_Perivascular_MVP", "D3_ReactiveIFN",
        "D4_ProliferativeCore", "D5_InfiltrativeEdge", "D6_FibroticECM"]

# expected outward order of the five layers, with the features that should peak there
LAYERS = [
    ("1_HypoxicCore", ["D1_HypoxicCore", "z_fld_Malignant__Hypoxia", "z_fld_Myeloid__Hypoxia"]),
    ("2_Injury_TAM", ["D6_FibroticECM", "z_fld_Malignant__Injury", "z_fld_Myeloid__LA_TAM"]),
    ("3_Perivascular", ["D2_Perivascular_MVP", "z_fld_Vascular_Stromal__Endothelial",
                        "z_fld_Vascular_Stromal__Pericyte", "z_fld_Vascular_Stromal__Fibroblast",
                        "z_fld_Myeloid__PVM"]),
    ("4_Proliferative", ["D4_ProliferativeCore", "z_fld_Malignant__Proliferation",
                         "z_fld_Myeloid__Proliferation", "z_fld_Malignant__OPC_like"]),
    ("5_Edge_Parenchyma", ["D5_InfiltrativeEdge", "z_fld_Myeloid__Homeostatic_microglia",
                           "z_fld_Astrocyte__Homeostatic", "z_fld_Oligodendrocyte__Mature_OL",
                           "z_dens_Neuron"]),
]

GRID_UM = 50.0
MAX_UM = 1500.0
CORE_QUANTILE = 0.88      # top 12% of the D1 score
MIN_CORE_CELLS = 50


def core_anchor(g: pd.DataFrame) -> np.ndarray:
    thr = g.D1_HypoxicCore.quantile(CORE_QUANTILE)
    cand = g.D1_HypoxicCore.ge(thr).to_numpy()
    # rasterise to 50 um and keep only sizeable connected components
    xs = ((g.x_um - g.x_um.min()) / GRID_UM).round().astype(int).to_numpy()
    ys = ((-g.y_um + g.y_um.max()) / GRID_UM).round().astype(int).to_numpy()
    H = np.zeros((ys.max() + 1, xs.max() + 1), bool)
    H[ys[cand], xs[cand]] = True
    lab, n = label(H, structure=np.array([[0, 1, 0], [1, 1, 1], [0, 1, 0]]))
    sizes = np.bincount(lab.ravel())
    keep = np.isin(lab, np.flatnonzero(sizes >= MIN_CORE_CELLS))
    core = keep[ys, xs] & cand
    return core


def radial(g: pd.DataFrame) -> tuple[pd.DataFrame, dict]:
    core = core_anchor(g)
    d = np.full(len(g), np.nan)
    tree = cKDTree(np.column_stack([g.x_um[core], g.y_um[core]]))
    dd, _ = tree.query(np.column_stack([g.x_um, g.y_um]), k=1)
    d[:] = dd
    d[core] = 0.0

    feats = DOMS + [c for _, cols in LAYERS for c in cols if c.startswith("z_")]
    feats = list(dict.fromkeys(feats))
    bins = np.arange(0, MAX_UM + GRID_UM, GRID_UM)
    idx = np.clip(np.digitize(d, bins) - 1, 0, len(bins) - 2)
    rows = []
    for b in range(len(bins) - 1):
        m = idx == b
        if m.sum() < 20:
            continue
        rec = {"dist_um": float(bins[b] + GRID_UM / 2), "n_cells": int(m.sum()),
               "frac_core": float((d[m] == 0).mean())}
        for f in feats:
            rec[f] = float(np.nanmean(g[f].to_numpy(float)[m]))
        rows.append(rec)
    prof = pd.DataFrame(rows)

    # peak distance per feature (smoothed)
    peaks = {}
    for f in feats:
        if f not in prof.columns:
            continue
        y = prof[f].to_numpy(float)
        if not np.isfinite(y).any():
            continue
        y = pd.Series(y).rolling(3, center=True, min_periods=1).mean().to_numpy()
        peaks[f] = float(prof.dist_um.to_numpy()[np.nanargmax(y)])
    meta = dict(n_core=int(core.sum()), core_threshold=float(g.D1_HypoxicCore.quantile(CORE_QUANTILE)))
    return prof, {"peaks": peaks, **meta}


def ordering_test(peaks: dict) -> tuple[pd.DataFrame, float, float]:
    rows = []
    for layer_i, (name, feats) in enumerate(LAYERS):
        for f in feats:
            if f in peaks:
                rows.append(dict(layer=name, layer_order=layer_i, feature=f,
                                 peak_um=peaks[f]))
    df = pd.DataFrame(rows)
    if df.empty:
        return df, np.nan, np.nan
    rho, p = stats.spearmanr(df.layer_order, df.peak_um)
    return df, float(rho), float(p)


def main() -> None:
    C.ensure_dirs()
    df = pd.read_parquet(C.OUT / "layer1_domains_v2.parquet")
    print(f"cells={len(df):,}", flush=True)

    # ---------------- 3.1 radial profile on 2A ---------------------------------------
    g2 = df[df.section_id.eq("2A")].copy()
    print(f"2A cells={len(g2):,}", flush=True)
    prof, meta = radial(g2)
    prof.to_csv(C.OUT / "layer1_radial_profile_2A.csv", index=False)
    order_df, rho, p = ordering_test(meta["peaks"])
    order_df.to_csv(C.OUT / "layer1_radial_peak_order.csv", index=False)
    print(f"core cells={meta['n_core']:,}  peak-order Spearman={rho:.3f} (p={p:.3g})", flush=True)

    # ---------------- 3.2 cohort Core -> Edge axis -----------------------------------
    z = lambda s: (s - s.mean()) / s.std(ddof=0)
    axis = (z(df.D5_InfiltrativeEdge)
            - 0.5 * (z(df.D1_HypoxicCore) + z(df.D6_FibroticECM)))
    df["core_edge_axis"] = axis
    df["core_edge_axis01"] = (axis - axis.quantile(0.01)) / (
        axis.quantile(0.99) - axis.quantile(0.01))
    df["core_edge_axis01"] = df.core_edge_axis01.clip(0, 1)

    # attach the radial distance for 2A so later steps can reuse it
    core = core_anchor(g2)
    dd, _ = cKDTree(np.column_stack([g2.x_um[core], g2.y_um[core]])).query(
        np.column_stack([g2.x_um, g2.y_um]), k=1)
    d_full = pd.Series(np.nan, index=df.index)
    d_full.loc[g2.index] = dd
    df["d_hypoxia_um"] = d_full

    df.to_parquet(C.OUT / "layer1_domains_v3.parquet", index=False)

    per_sec = (df.groupby("section_id").core_edge_axis01
               .describe(percentiles=[0.1, 0.25, 0.5, 0.75, 0.9]).round(3))
    dom_by_axis = (df.assign(decile=pd.qcut(df.core_edge_axis01, 10, labels=False))
                   .groupby("decile").routeA_domain
                   .value_counts(normalize=True).unstack(fill_value=0).round(3))

    log = ["# Step 3 同心圆梯度", "",
           "## 3.1 2A 物理径向梯度",
           f"  锚点：D1_HypoxicCore 得分 ≥ 2A 的 {CORE_QUANTILE:.0%} 分位（阈值 {meta['core_threshold']:.3f}），"
           f"连通域过滤后核心细胞 {meta['n_core']:,} 个",
           f"  分箱 {GRID_UM:.0f} µm，最大 {MAX_UM:.0f} µm",
           "",
           "### 各特征峰值距离与五层顺序检验", "",
           C.md_table(order_df.sort_values(["layer_order", "peak_um"]).round(1), index=False),
           "",
           f"  **Spearman(预期层序, 峰值距离) = {rho:.3f}，p = {p:.3g}**",
           "",
           "### 径向曲线（前 300 µm，每 50 µm）", "",
           C.md_table(prof.head(7)[["dist_um", "n_cells"] + DOMS].round(3), index=False),
           "",
           "## 3.2 全队列 Core→Edge 连续轴",
           "",
           "  axis = z(D5_Edge) − 0.5·(z(D1_Core) + z(D6_Fibrotic))", "",
           C.md_table(per_sec, index=True), "",
           "### 轴十分位上的域组成（行归一化）", "",
           C.md_table(dom_by_axis, index=True)]
    C.write_report("step3_concentric_gradient.md", log)
    print("\n".join(log))


if __name__ == "__main__":
    main()
