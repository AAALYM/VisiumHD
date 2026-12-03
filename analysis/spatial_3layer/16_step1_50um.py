"""Step 1 @ 50 um - rebuild the six-lineage function fields on the strict 50 um graph.

Geometric rule (shared with the Layer 1 domain CCI step):
  * hard radius  r <= 50.0 um
  * uniform weights, row normalised
  * self and Layer 2 strict_edge contacts removed, so Layer 1 stays orthogonal to Layer 2
Outputs
  layer1_graph_50um.npz                  sparse 50 um adjacency (reused, never rebuilt)
  layer1_function_fields_50um.parquet    27-dim field matrix
  layer1_domains_v3_50um.parquet         Route A/B domains + core->edge axis + d_hypoxia
  + validation report vs the 75 um version
"""
from __future__ import annotations

import importlib
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.spatial import cKDTree

import s3l_common as C

warnings.filterwarnings("ignore")

RADIUS_UM = 50.0
m9 = importlib.import_module("09_build_function_fields")
m10 = importlib.import_module("10_layer1_six_domains")
m13 = importlib.import_module("13_concentric_gradient")

STATE_AXES = m9.STATE_AXES
DOMAINS = m10.DOMAINS


def graph_50(df: pd.DataFrame, edges: pd.DataFrame) -> tuple[sp.csr_matrix, np.ndarray, dict]:
    """Uniform-weight, hard 50 um, strict_edge removed."""
    n = len(df)
    key = pd.MultiIndex.from_frame(df[["sample_id", "cell_id"]])
    pos = pd.Series(np.arange(n), index=key)

    se = edges[edges.contact_tier.eq("strict_edge")]
    ia = pos.reindex(pd.MultiIndex.from_arrays([se.sample_id, se.cell_a])).to_numpy()
    ib = pos.reindex(pd.MultiIndex.from_arrays([se.sample_id, se.cell_b])).to_numpy()
    ok = np.isfinite(ia) & np.isfinite(ib)
    ia, ib = ia[ok].astype(np.int64), ib[ok].astype(np.int64)
    strict = (ia << 32) | ib                       # u hashed with << 32, v is < 2^32

    rows, cols = [], []
    stats = {}
    for sec, g in df.groupby("section_id", sort=True):
        idx = g.index.to_numpy(np.int64)
        xy = g[["x_um", "y_um"]].to_numpy(float)
        pairs = cKDTree(xy).query_pairs(r=RADIUS_UM, output_type="ndarray")
        if not len(pairs):
            continue
        u, v = idx[pairs[:, 0]], idx[pairs[:, 1]]
        code = (u << 32) | v
        keep = ~np.isin(code, strict)               # sorted hash lookup, fast
        u, v = u[keep], v[keep]
        rows.append(np.concatenate([u, v]))
        cols.append(np.concatenate([v, u]))
        nnz = 2 * len(u)
        stats[sec] = dict(n_cells=len(g), nnz=nnz,
                          mean_deg=nnz / max(len(g), 1))
    W = sp.csr_matrix((np.ones(sum(len(r) for r in rows), np.float32),
                       (np.concatenate(rows), np.concatenate(cols))), shape=(n, n))
    W.setdiag(0)
    W.eliminate_zeros()
    deg = np.asarray(W.sum(1)).ravel()
    return W, deg, stats


def normalise(W: sp.csr_matrix) -> sp.csr_matrix:
    deg = np.asarray(W.sum(1)).ravel()
    inv = np.where(deg > 0, 1.0 / np.maximum(deg, 1), 0.0)
    return sp.diags(inv) @ W


def main() -> None:
    C.ensure_dirs()
    edges = pd.read_parquet(C.OUT / "layer2_contact_edges.parquet")
    df, _ = m9.load_l0()
    src = pd.read_parquet(C.OUT / "layer0_cell_master.parquet")
    df = m9.attach_states(df) if hasattr(m9, "attach_states") else None
    del src
    print(f"cells={len(df):,}", flush=True)

    W, deg, gstats = graph_50(df, edges)
    sp.save_npz(C.OUT / "layer1_graph_50um.npz", W)
    print(f"graph nnz={W.nnz:,}  mean degree={deg.mean():.1f}  "
          f"isolated={int((deg == 0).sum()):,}", flush=True)

    Wn = normalise(W)
    out = df[C.KEY + ["section_id", "final_lineage", "x_um", "y_um",
                      "mal_is_ambient_astro_flagged", "mal_mp_state"]].copy()

    for lin in STATE_AXES:
        out[f"dens_{lin}"] = Wn @ df.final_lineage.eq(lin).to_numpy(float)
    for lin, axes in STATE_AXES.items():
        sub = np.flatnonzero(df.final_lineage.eq(lin).to_numpy())
        WL = Wn[:, sub]
        for name, col in axes:
            x = df[col].to_numpy(float)[sub]
            v = np.isfinite(x)
            num = np.asarray(WL @ np.where(v, x, 0.0)).ravel()
            den = np.asarray(WL @ v.astype(float)).ravel()
            out[f"fld_{lin}__{name}"] = np.where(den > 0, num / np.maximum(den, 1e-9), np.nan)
    feat_raw = [c for c in out.columns if c.startswith(("fld_", "dens_"))]
    for c in feat_raw:
        v = out[c]
        out[f"z_{c}"] = (v - v.mean()) / v.std(ddof=0)
    out.to_parquet(C.OUT / "layer1_function_fields_50um.parquet", index=False)
    print(f"fields written: {out.shape}", flush=True)

    # ---- Route A / Route B -----------------------------------------------------
    feat = [c for c in out.columns if c.startswith(("z_fld_", "z_dens_"))]
    for name, (pos, neg) in DOMAINS.items():
        P = np.nanmean(np.column_stack([out[c].to_numpy(float) for c in pos]), axis=1)
        N = (np.nanmean(np.column_stack([out[c].to_numpy(float) for c in neg]), axis=1)
             if neg else np.zeros(len(out)))
        out[name] = P - 0.5 * np.abs(N)
    S = out[list(DOMAINS)].to_numpy()
    best = np.nanmax(S, 1)
    arg = np.array(list(DOMAINS))[np.nanargmax(S, 1)]
    out["routeA_domain"] = np.where(best >= 0.5, arg, "Unassigned_A")
    out["routeA_score"] = best

    from sklearn.cluster import MiniBatchKMeans
    from sklearn.metrics import adjusted_rand_score
    Z = np.nan_to_num(out[feat].to_numpy(dtype=float, copy=True), nan=0.0)
    km = MiniBatchKMeans(n_clusters=6, random_state=0, n_init=10, batch_size=8192).fit(Z)
    out["routeB_domain"] = ["B" + str(x) for x in km.labels_]

    # Rebuild the continuous-axis components with raw zero for absent lineages.
    # Keep measured fields and the original discrete domains as written above.
    axis_scores = {}
    for name in ("D5_InfiltrativeEdge", "D1_HypoxicCore", "D6_FibroticECM"):
        pos, neg = DOMAINS[name]
        fields = out[pos].copy()
        for col in pos:
            if col.startswith("z_fld_"):
                raw = out[col.removeprefix("z_")]
                lineage = col.split("__", 1)[0].removeprefix("z_fld_")
                absent = out[f"dens_{lineage}"].eq(0)
                fields.loc[absent & raw.isna(), col] = -raw.mean() / raw.std(ddof=0)
        penalty = out[neg].mean(axis=1).abs() if neg else 0.0
        score = fields.mean(axis=1) - 0.5 * penalty
        standardized = (score - score.mean()) / score.std(ddof=0)
        # Zero in standardized units is neutral when no component is observed.
        axis_scores[name] = standardized.fillna(0)
    ax = axis_scores["D5_InfiltrativeEdge"] - 0.5 * (
        axis_scores["D1_HypoxicCore"] + axis_scores["D6_FibroticECM"])
    out["core_edge_axis"] = ax
    out["core_edge_axis01"] = ((ax - ax.quantile(0.01)) /
                               (ax.quantile(0.99) - ax.quantile(0.01))).clip(0, 1)

    g2 = out[out.section_id.eq("2A")]
    core = m13.core_anchor(g2)
    dd, _ = cKDTree(np.column_stack([g2.x_um[core], g2.y_um[core]])).query(
        np.column_stack([g2.x_um, g2.y_um]), k=1)
    dh = pd.Series(np.nan, index=out.index)
    dh.loc[g2.index] = dd
    out["d_hypoxia_um"] = dh
    out.to_parquet(C.OUT / "layer1_domains_v3_50um.parquet", index=False)

    # ---- validation vs 75 um ---------------------------------------------------
    old = pd.read_parquet(C.OUT / "layer1_domains_v3.parquet",
                          columns=C.KEY + ["routeA_domain", "routeB_domain",
                                           "core_edge_axis01", "d_hypoxia_um"])
    old = old.rename(columns={"routeA_domain": "a75", "routeB_domain": "b75",
                              "core_edge_axis01": "ax75", "d_hypoxia_um": "d75"})
    cmp = out.merge(old, on=C.KEY, how="inner")
    ari_dom = adjusted_rand_score(cmp.routeA_domain, cmp.a75)
    ari_b = adjusted_rand_score(cmp.routeB_domain, cmp.b75)

    # D1/D6 radial separation in 2A
    prof, meta = m13.radial(out[out.section_id.eq("2A")].copy())
    prof.to_csv(C.OUT / "layer1_radial_profile_2A_50um.csv", index=False)
    # The validation runner computes the peak-order test and writes its full table.
    peaks = meta["peaks"]
    d1 = peaks.get("D1_HypoxicCore", np.nan)
    d6 = peaks.get("D6_FibroticECM", np.nan)

    cov = {f: float(out[f].notna().mean()) for f in feat_raw}
    doms = out.routeA_domain.value_counts().to_dict()

    lines = ["# Step 1 @ 50 um (uniform, strict_edge removed)", "",
             f"cells {len(df):,}; graph nnz {W.nnz:,}; mean degree {deg.mean():.1f}; "
             f"isolated {int((deg == 0).sum()):,}", "",
             "## Coverage (non-null fraction)", "",
             C.md_table(pd.DataFrame({"field": list(cov), "non_null": list(cov.values())})
                        .round(4), index=False), "",
             "## Six domains @ 50 um", "",
             C.md_table(pd.Series(doms, name="n_cells").to_frame().assign(
                 pct=lambda d: (d.n_cells / len(out) * 100).round(2))), "",
             "## Agreement with the 75 um version", "",
             f"  ARI(Route A 50um, Route A 75um) = {ari_dom:.3f}",
             f"  ARI(Route B 50um, Route B 75um) = {ari_b:.3f}", "",
             "## 2A radial peaks", "",
             f"  D1_HypoxicCore peak = {d1:.0f} um",
             f"  D6_FibroticECM peak = {d6:.0f} um",
             f"  separation = {abs(d6 - d1):.0f} um", "",
             "## Axis medians by section", "",
             C.md_table(out.groupby("section_id").core_edge_axis01
                        .median().round(3).to_frame("median").sort_values("median"))]
    C.write_report("step1_50um_validation.md", lines)
    print("\n".join(lines))


if __name__ == "__main__":
    main()
