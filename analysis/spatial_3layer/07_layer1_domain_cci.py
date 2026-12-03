"""07_layer1_domain_cci.py
Layer 1 域内 50 µm 六谱系空间配受体通讯（CCI）。

与原始草稿的差别（全部为了能在 354,450 细胞上跑完）
  * 复用 layer1_graph_50um.npz，不重建图
  * 只把 LR 基因切出来（1,300 个），不碰 15,647 全基因
  * 每个 (domain, receiver 谱系) 只做一次稀疏 × 稠密乘法，得到邻居受体均值矩阵；
    200 次置换改为「在 sender 内部打乱配体表达」（等价零假设，把每次置换降为一次逐元素点积）
  * 置换只对通过内源门控的 LR 对执行，未过门控的对保留得分但 z/p 记 NaN
"""
from __future__ import annotations

import argparse
import warnings
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

warnings.filterwarnings("ignore")

LINEAGES = ["Malignant", "Myeloid", "Vascular_Stromal",
            "Astrocyte", "Oligodendrocyte", "Neuron"]
DOMAINS_TARGET = ["D1_HypoxicCore", "D2_Perivascular_MVP", "D3_ReactiveIFN",
                  "D4_ProliferativeCore", "D5_InfiltrativeEdge", "D6_FibroticECM"]
PROBE_BLIND_GENES = {"HLA-DRA", "HLA-DRB1", "HLA-DPA1", "HLA-DPB1", "HLA-DMA",
                     "HLA-DMB", "FCN1", "BNIP3"}
CHUNK = 400


def load_lr_resource(lr_csv: str | None = None) -> pd.DataFrame:
    if lr_csv and Path(lr_csv).exists():
        lr = pd.read_csv(lr_csv)
    else:
        import liana as li
        lr = li.resource.select_resource("consensus").copy()
    lr.columns = [str(c).lower() for c in lr.columns]
    if "ligand" not in lr.columns:
        lr = lr.rename(columns={"source_genesymbol": "ligand"})
    if "receptor" not in lr.columns:
        lr = lr.rename(columns={"target_genesymbol": "receptor"})
    lr["ligand"] = lr["ligand"].astype(str)
    lr["receptor"] = lr["receptor"].astype(str)
    lr = lr[~lr.ligand.str.contains("_") & ~lr.receptor.str.contains("_")]
    lr = lr[~lr.ligand.isin(PROBE_BLIND_GENES) & ~lr.receptor.isin(PROBE_BLIND_GENES)]
    lr = lr.drop_duplicates(subset=["ligand", "receptor"]).reset_index(drop=True)
    if "annotation" not in lr.columns:
        lr["annotation"] = "consensus"
    return lr[["ligand", "receptor", "annotation"]]


def endogenous_stats(X: sp.csr_matrix, genes: np.ndarray, lin: np.ndarray) -> pd.DataFrame:
    recs = []
    for l in LINEAGES:
        m = lin == l
        if m.sum() == 0:
            continue
        sub = X[m]
        n = sub.shape[0]
        recs.append(pd.DataFrame({"lineage": l, "gene": genes,
                                  "pct": np.asarray((sub > 0).sum(0)).ravel() / n,
                                  "mean": np.asarray(sub.mean(0)).ravel()}))
    return pd.concat(recs, ignore_index=True)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--l1", default="outputs/layer1_domains_v3_50um.parquet")
    ap.add_argument("--graph", default="outputs/layer1_graph_50um.npz")
    ap.add_argument("--h5ad", required=True)
    ap.add_argument("--lr_csv", default=None)
    ap.add_argument("--dom_col", default="routeA_domain")
    ap.add_argument("--n_perm", type=int, default=200)
    ap.add_argument("--min_cells", type=int, default=30)
    ap.add_argument("--out_dir", default="outputs")
    args = ap.parse_args()

    out = Path(args.out_dir)
    out.mkdir(parents=True, exist_ok=True)

    meta = pd.read_parquet(args.l1, columns=["sample_id", "cell_id", "final_lineage",
                                             args.dom_col])
    meta = meta.rename(columns={args.dom_col: "dom_clean"}).reset_index(drop=True)
    print(f"cells {len(meta):,}", flush=True)

    W = sp.load_npz(args.graph).tocsr()
    assert W.shape[0] == len(meta), "graph / meta row mismatch"

    lr_df = load_lr_resource(args.lr_csv)
    a = ad.read_h5ad(args.h5ad, backed="r")
    var = np.asarray(a.var_names)
    lr_df = lr_df[lr_df.ligand.isin(set(var)) & lr_df.receptor.isin(set(var))].reset_index(drop=True)
    genes_used = np.unique(np.concatenate([lr_df.ligand.values, lr_df.receptor.values]))
    gi = pd.Index(var).get_indexer(genes_used)
    print(f"LR pairs {len(lr_df):,}; genes {len(genes_used):,}", flush=True)

    key = pd.MultiIndex.from_frame(meta[["sample_id", "cell_id"]])
    obs_key = pd.MultiIndex.from_frame(a.obs[["sample_id", "cell_id"]])
    row = obs_key.get_indexer(key)
    assert (row >= 0).all(), "h5ad is missing (sample_id, cell_id) rows"

    # pull only the LR genes, store as a dense float32 block via sparse
    a_sub = a[:, genes_used].to_memory()
    Xlr = sp.csr_matrix(a_sub.X[row]).astype(np.float32)
    del a_sub
    sp.save_npz(out / "layer1_cci_50um_lr_counts.npz", Xlr)

    gidx = pd.Index(genes_used)
    l_col = gidx.get_indexer(lr_df.ligand.values).astype(np.int32)
    r_col = gidx.get_indexer(lr_df.receptor.values).astype(np.int32)

    endog = endogenous_stats(Xlr, genes_used, meta.final_lineage.to_numpy())
    pct = endog.pivot(index="gene", columns="lineage", values="pct")
    mean = endog.pivot(index="gene", columns="lineage", values="mean")

    rng = np.random.default_rng(42)
    dom = meta.dom_clean.to_numpy()
    lin = meta.final_lineage.to_numpy()
    results = []
    n_pairs_done = 0

    for d in DOMAINS_TARGET:
        di = np.flatnonzero(dom == d)
        if len(di) < 100:
            continue
        Wd = W[di][:, di]
        Xd = Xlr[di]
        lin_d = lin[di]
        print(f"\n[{d}] cells {len(di):,}", flush=True)

        for T in LINEAGES:
            t_loc = np.flatnonzero(lin_d == T)
            if len(t_loc) < args.min_cells:
                continue
            X_T = np.asarray(Xd[t_loc].todense(), dtype=np.float32)

            for S in LINEAGES:
                s_loc = np.flatnonzero(lin_d == S)
                if len(s_loc) < args.min_cells:
                    continue
                A = Wd[s_loc][:, t_loc]
                rs = np.asarray(A.sum(1)).ravel()
                act = rs > 0
                n_act = int(act.sum())
                if n_act < args.min_cells:
                    continue
                A = A[act]
                rs = rs[act]
                Rbar = (A @ X_T).astype(np.float32) / rs[:, None]
                s_act = s_loc[act]
                X_s = np.asarray(Xd[s_act].todense(), dtype=np.float32)

                # endogenous gate (lineage-level baseline)
                lp = pct.loc[genes_used[l_col], S].to_numpy()
                rp = pct.loc[genes_used[r_col], T].to_numpy()
                ls = mean.loc[genes_used[l_col], S].to_numpy()
                lpart = mean.loc[genes_used[l_col], T].to_numpy()
                rself = mean.loc[genes_used[r_col], T].to_numpy()
                rpart = mean.loc[genes_used[r_col], S].to_numpy()
                gate = ((lp >= 0.05) & (rp >= 0.05) &
                        (lpart <= 2.0 * np.maximum(ls, 1e-6)) &
                        (rpart <= 2.0 * np.maximum(rself, 1e-6)))

                obs = np.zeros(len(lr_df), np.float32)
                zperm = np.full(len(lr_df), np.nan, np.float32)
                pperm = np.full(len(lr_df), np.nan, np.float32)

                for c0 in range(0, len(lr_df), CHUNK):
                    c1 = min(c0 + CHUNK, len(lr_df))
                    L = X_s[:, l_col[c0:c1]]
                    R = Rbar[:, r_col[c0:c1]]
                    o = (L * R).mean(0)
                    obs[c0:c1] = o if len(o) else 0

                gsel = np.flatnonzero(gate)
                for c0 in range(0, len(gsel), CHUNK):
                    gc = gsel[c0:c0 + CHUNK]
                    L = X_s[:, l_col[gc]]
                    R = Rbar[:, r_col[gc]]
                    o = (L * R).mean(0)
                    ge = np.zeros(len(gc), np.int32)
                    sm = np.zeros(len(gc), np.float64)
                    sq = np.zeros(len(gc), np.float64)
                    for _ in range(args.n_perm):
                        idx = rng.permutation(n_act)
                        sc = (L * R[idx]).mean(0)
                        ge += (sc >= o)
                        sm += sc
                        sq += sc * sc
                    mu = sm / args.n_perm
                    sd = np.sqrt(np.maximum(sq / args.n_perm - mu ** 2, 1e-12))
                    pperm[gc] = (ge + 1.0) / (args.n_perm + 1.0)
                    zperm[gc] = (o - mu) / sd
                    del L, R

                keep = obs > 0
                if not keep.any():
                    continue
                res = lr_df.loc[keep].copy()
                res["domain"] = d
                res["sender"] = S
                res["receiver"] = T
                res["n_sender_active"] = n_act
                res["n_receiver"] = len(t_loc)
                res["lr_score_50um"] = obs[keep]
                res["z_perm_in_domain"] = zperm[keep]
                res["p_perm"] = pperm[keep]
                res["pass_endog_gate"] = gate[keep]
                res["l_pct"] = lp[keep]
                res["r_pct"] = rp[keep]
                results.append(res)
                n_pairs_done += 1
            del X_T
        print(f"  pairs done so far: {n_pairs_done}", flush=True)

    full = pd.concat(results, ignore_index=True)
    grp = full.groupby(["sender", "receiver", "ligand", "receptor"])["lr_score_50um"]
    full["domain_spec_z"] = ((full.lr_score_50um - grp.transform("mean"))
                             / grp.transform("std").replace(0, np.nan))
    full.to_parquet(out / "layer1_cci_50um_lr_scores.parquet", index=False)
    print(f"\n[Done] rows {len(full):,}", flush=True)

    # Apply the same CellChatDB and ranking rules as post-processing saved scores.
    from layer1_cci_rank import rank_layer1

    rank_layer1(full, out)


if __name__ == "__main__":
    main()
