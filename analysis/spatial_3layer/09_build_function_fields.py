"""Step 1 - the six-lineage continuous function-field matrix (Layer 1 substrate).

Left-joins the four non-malignant v1201 tables onto layer0_cell_master and builds, for every
cell, two kinds of Layer 1 descriptors on a 75 um Gaussian neighbourhood (radius 100 um),
with the cell itself and its Tier A contacts excluded:

  * 6 local lineage densities
  * 21 continuous state fields, each averaged over neighbours OF THAT LINEAGE only
      Malignant  6  Proliferation / IFN / Hypoxia / Injury / OPC_like / OPC_AC
      Myeloid    8  3 core MP + Hypoxia / IFN / PVM / Monocyte / Homeostatic_microglia
      Vascular   4  Endothelial / Pericyte / vSMC / Fibroblast_like
      Astrocyte  2  Homeostatic / Reactive
      Oligodendrocyte 1  Mature_OL_like
      Neuron     density only (86.7% Unresolved, no state axis)

All fields are z-scored on the pooled cohort after construction.
"""
from __future__ import annotations

import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse
from scipy.spatial import cKDTree

import s3l_common as C

warnings.filterwarnings("ignore")

P = C.PROJECT
RADIUS_UM = 100.0
SIGMA_UM = 75.0
MIN_WEIGHT = 1e-3

VASC = P / "lv1_Vascular_Stromal_final_v1201/Vascular_Stromal_final_annotation.parquet"
ASTRO = P / "lv1_Astrocyte_final_v1201/Astrocyte_final_annotation.parquet"
NEURON = P / "lv1_Neuron_final_v1201/Neuron_final_annotation.parquet"
OLIGO = P / "lv1_Oligodendrocyte_final_v1201/Oligodendrocyte_final_annotation.parquet"

STATE_AXES = {
    "Malignant": [("Proliferation", "mal_mp_score_UCell_Proliferation"),
                  ("IFN", "mal_mp_score_UCell_IFN_Response"),
                  ("Hypoxia", "mal_mp_score_UCell_Hypoxia_Stress"),
                  ("Injury", "mal_mp_score_UCell_Injury_Reactive"),
                  ("OPC_like", "mal_mp_score_UCell_OPC_like"),
                  ("OPC_AC", "mal_mp_score_UCell_OPC_AC_Progenitor")],
    "Myeloid": [("LA_TAM", "mye_z_LA_TAM"), ("Proinflammatory", "mye_z_Proinflammatory"),
                ("Proliferation", "mye_z_Proliferation"), ("Hypoxia", "mye_z_Hypoxia"),
                ("IFN", "mye_z_IFN"), ("PVM", "mye_z_PVM"),
                ("Monocyte", "mye_z_Monocyte"),
                ("Homeostatic_microglia", "mye_z_Homeostatic_microglia")],
    "Vascular_Stromal": [("Endothelial", "vas_Endothelial"), ("Pericyte", "vas_Pericyte"),
                         ("vSMC", "vas_vSMC"), ("Fibroblast", "vas_Fibroblast_like")],
    "Astrocyte": [("Homeostatic", "ast_Homeostatic"), ("Reactive", "ast_Reactive")],
    "Oligodendrocyte": [("Mature_OL", "oli_Mature_OL")],
    "Neuron": [],
}


def load_l0() -> pd.DataFrame:
    df = pd.read_parquet(C.OUT / "layer0_cell_master.parquet")
    keep = C.KEY + ["section_id", "final_lineage", "x_um", "y_um",
                    "mal_is_ambient_astro_flagged", "mal_mp_state"]
    df = df[keep].copy()
    cols = [c for c in pd.read_parquet(C.OUT / "layer0_cell_master.parquet").columns]
    return df, cols


def attach_states(df: pd.DataFrame) -> pd.DataFrame:
    src = pd.read_parquet(C.OUT / "layer0_cell_master.parquet")
    my = src.final_lineage.eq("Myeloid")
    for x in ("LA_TAM", "Proinflammatory", "Proliferation", "Hypoxia", "IFN", "PVM",
              "Monocyte", "Homeostatic_microglia"):
        col = f"mye_z_{x}"
        if col not in src.columns:
            raw = src[f"mye_mod_{x}"] if x not in ("LA_TAM", "Proinflammatory", "Proliferation") \
                else src[f"mye_mp_score_UCell_{x}"]
            src[col] = (raw - raw[my].mean()) / raw[my].std(ddof=0)
    need = [c for _, c in STATE_AXES["Malignant"]] + [c for _, c in STATE_AXES["Myeloid"]]
    out = df.merge(src[C.KEY + need], on=C.KEY, how="left", validate="one_to_one")

    vas = pd.read_parquet(VASC, columns=["sample_id", "cell_id", "UCell_Endothelial",
                                         "UCell_Pericyte", "UCell_vSMC",
                                         "UCell_Fibroblast_like"])
    vas = vas.rename(columns={"UCell_Endothelial": "vas_Endothelial",
                              "UCell_Pericyte": "vas_Pericyte",
                              "UCell_vSMC": "vas_vSMC",
                              "UCell_Fibroblast_like": "vas_Fibroblast_like"})
    out = out.merge(vas, on=C.KEY, how="left", validate="one_to_one")

    ast = pd.read_parquet(ASTRO, columns=["sample_id", "cell_id",
                                          "UCell_Homeostatic_astrocyte_like",
                                          "UCell_Reactive_astrocyte_like"])
    ast = ast.rename(columns={"UCell_Homeostatic_astrocyte_like": "ast_Homeostatic",
                              "UCell_Reactive_astrocyte_like": "ast_Reactive"})
    out = out.merge(ast, on=C.KEY, how="left", validate="one_to_one")

    oli = pd.read_parquet(OLIGO, columns=["sample_id", "cell_id", "UCell_Mature_OL_like"])
    oli = oli.rename(columns={"UCell_Mature_OL_like": "oli_Mature_OL"})
    out = out.merge(oli, on=C.KEY, how="left", validate="one_to_one")

    # a cell only carries its own lineage's state scores
    for lin, axes in STATE_AXES.items():
        m = out.final_lineage.ne(lin)
        for _, col in axes:
            out.loc[m, col] = np.nan
    return out


def gaussian_graph(df: pd.DataFrame, edges: pd.DataFrame) -> sparse.csr_matrix:
    n = len(df)
    pos = pd.Series(np.arange(n),
                    index=pd.MultiIndex.from_arrays([df.sample_id, df.cell_id]))
    st = edges[edges.contact_tier.eq("strict_edge")]
    ia = pos.reindex(pd.MultiIndex.from_arrays([st.sample_id, st.cell_a])).to_numpy()
    ib = pos.reindex(pd.MultiIndex.from_arrays([st.sample_id, st.cell_b])).to_numpy()
    ok = np.isfinite(ia) & np.isfinite(ib)
    A = sparse.coo_matrix((np.ones(int(ok.sum())), (ia[ok].astype(int), ib[ok].astype(int))),
                          shape=(n, n)).tocsr()
    A = ((A + A.T) > 0)

    rows, cols, vals = [], [], []
    for sec, g in df.groupby("section_id", sort=True):
        if len(g) < 50:
            continue
        idx = g.index.to_numpy()
        xy = g[["x_um", "y_um"]].to_numpy(float)
        tree = cKDTree(xy)
        for i, nb in enumerate(tree.query_ball_point(xy, RADIUS_UM)):
            nb = np.asarray(nb, dtype=np.int64)
            nb = nb[nb != i]
            if nb.size == 0:
                continue
            d2 = ((xy[nb] - xy[i]) ** 2).sum(1)
            w = np.exp(-d2 / (2 * SIGMA_UM ** 2))
            keep = w >= MIN_WEIGHT
            nb, w = nb[keep], w[keep]
            rows.append(np.full(nb.size, idx[i]))
            cols.append(idx[nb])
            vals.append(w)
    W = sparse.coo_matrix((np.concatenate(vals),
                           (np.concatenate(rows), np.concatenate(cols))),
                          shape=(n, n)).tocsr()
    # remove Tier A contacts (anti-leakage), then normalise
    W = (W - W.multiply(A)).tocsr()
    W.setdiag(0)
    W.eliminate_zeros()
    rs = np.asarray(W.sum(1)).ravel()
    return sparse.diags(np.where(rs > 0, 1.0 / np.maximum(rs, 1), 0.0)) @ W, rs


def main() -> None:
    C.ensure_dirs()
    edges = pd.read_parquet(C.OUT / "layer2_contact_edges.parquet")
    df, _ = load_l0()
    df = attach_states(df)
    print(f"cells={len(df):,}  lineages={df.final_lineage.nunique()}", flush=True)
    for lin in STATE_AXES:
        n = int(df.final_lineage.eq(lin).sum())
        nn = sum(int(df[c].notna().sum()) for _, c in STATE_AXES[lin])
        print(f"  {lin:18s} cells={n:>7,}  state values={nn:>7,}", flush=True)

    W, rs = gaussian_graph(df, edges)
    print(f"graph nnz={W.nnz:,}  empty neighbourhoods={int((rs == 0).sum()):,}", flush=True)

    out = df[C.KEY + ["section_id", "final_lineage", "x_um", "y_um",
                      "mal_is_ambient_astro_flagged", "mal_mp_state"]].copy()

    # 6 lineage densities
    for lin in STATE_AXES:
        mask = df.final_lineage.eq(lin).to_numpy(float)
        out[f"dens_{lin}"] = W @ mask

    # 21 state fields: mean over neighbours OF THAT LINEAGE only
    for lin, axes in STATE_AXES.items():
        sub = np.flatnonzero(df.final_lineage.eq(lin).to_numpy())
        WL = W[:, sub]
        den = np.asarray(WL.sum(axis=1)).ravel()
        for name, col in axes:
            x = df[col].to_numpy(float)[sub]
            v = np.isfinite(x)
            num = WL @ np.where(v, x, 0.0)
            d = (WL @ v.astype(float)).ravel()
            fld = np.where(d > 0, np.asarray(num).ravel() / np.maximum(d, 1e-9), np.nan)
            out[f"fld_{lin}__{name}"] = fld
        print(f"  fields {lin}: {len(axes)}", flush=True)

    # global z-score of every field / density
    feat = [c for c in out.columns if c.startswith(("fld_", "dens_"))]
    for c in feat:
        v = out[c]
        out[f"z_{c}"] = (v - v.mean()) / v.std(ddof=0)

    out.to_parquet(C.OUT / "layer1_function_fields.parquet", index=False)
    print(f"written layer1_function_fields.parquet  {out.shape}", flush=True)

    # ---- quick QC ---------------------------------------------------------------
    lines = ["# Step 1 六谱系功能场矩阵", "",
             f"细胞 {len(df):,}；邻域半径 {RADIUS_UM:.0f} µm、Gaussian σ={SIGMA_UM:.0f} µm，"
             f"剔除自身与 Tier A 接触邻居；图 nnz={W.nnz:,}", ""]
    lines.append("## 特征维度")
    lines.append(f"  lineage density : 6")
    lines.append(f"  state fields    : {sum(len(v) for v in STATE_AXES.values())}")
    lines.append(f"  total           : {len(feat)}")
    lines.append("")
    lines.append("## 各谱系场的有效覆盖率（非空细胞占比）")
    cov = []
    for lin, axes in STATE_AXES.items():
        for name, _ in axes:
            col = f"fld_{lin}__{name}"
            cov.append(dict(field=col, non_null=float(out[col].notna().mean()),
                            mean=float(out[col].mean()), sd=float(out[col].std())))
    covdf = pd.DataFrame(cov)
    lines.append(C.md_table(covdf.round(4), index=False))
    lines.append("")
    lines.append("## 谱系密度场（0–1 比例）")
    dens = out[[f"dens_{l}" for l in STATE_AXES]].describe().T.round(4)
    lines.append(C.md_table(dens))
    covdf.to_csv(C.OUT / "layer1_field_coverage.csv", index=False)
    C.write_report("step1_field_matrix.md", lines)
    print("\n".join(lines[:40]))


if __name__ == "__main__":
    main()
