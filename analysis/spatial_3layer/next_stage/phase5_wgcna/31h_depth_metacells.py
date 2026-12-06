"""UMI-depth sensitivity using official Scanpy sampling and frozen metacell membership.

Source: https://scanpy.readthedocs.io/en/1.10.x/generated/scanpy.pp.downsample_counts.html
No read-level sequencing-depth claim is made. The training-only minimum section
median is a data-derived matching target, not an optimized biological cutoff.
"""
import argparse
import inspect
from importlib.metadata import version
from pathlib import Path
import shutil

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse


def thin(counts, target, seed):
    """Call the installed official API, accommodating its renamed RNG argument."""
    obj = ad.AnnData(sparse.csr_matrix(counts))
    keyword = "rng" if "rng" in inspect.signature(sc.pp.downsample_counts).parameters else "random_state"
    sc.pp.downsample_counts(obj, counts_per_cell=target, replace=False, **{keyword: seed})
    return sparse.csr_matrix(obj.X)


def run(args):
    # --- Aggregate the exact reference cells, independently of spatial exposures ---
    obj = ad.read_h5ad(args.matrix)
    md = pd.read_csv(args.reference / "metacell_metadata.local.csv")
    members = pd.read_parquet(args.reference / "membership.local.parquet")
    keys = ["sample_id", "cell_id"]
    rows = pd.MultiIndex.from_frame(obj.obs[keys]).get_indexer(pd.MultiIndex.from_frame(members[keys]))
    codes = pd.Index(md.metacell).get_indexer(members.metacell)
    if (rows < 0).any() or (codes < 0).any():
        raise ValueError("Missing reference cell/metacell")
    counts = sparse.csr_matrix(obj.X)
    if not np.issubdtype(counts.dtype, np.integer) or (counts.data < 0).any():
        raise ValueError("Raw nonnegative integer counts required")
    group = sparse.csr_matrix((np.ones(len(rows), dtype=np.int64), (codes, rows)), shape=(len(md), obj.n_obs))
    counts = group @ counts

    # --- Set the cap using training sections only; preserve all reference rows ---
    depth = np.asarray(counts.sum(axis=1)).ravel()
    train = md.role.eq("train")
    medians = pd.Series(depth[train], index=md.loc[train, "section_id"]).groupby(level=0).median()
    target = int(np.floor(medians.min()))
    if target <= 0:
        raise ValueError("No positive training depth target")
    design = pd.read_csv(args.reference / "design.csv")
    sampled = thin(counts, target, int(design.seed.iloc[0]))
    after = np.asarray(sampled.sum(axis=1)).ravel()

    # --- Freeze the original training-only gene universe, then normalize as before ---
    genes = pd.read_csv(args.reference / "training_genes.csv").gene
    columns = obj.var_names.get_indexer(genes)
    if (columns < 0).any() or (after <= 0).any():
        raise ValueError("Missing training genes or empty metacells")
    normalized = sampled[:, columns].astype(float).multiply((1e4 / after)[:, None]).tocsr()
    normalized.data = np.log1p(normalized.data)
    args.out.mkdir(parents=True, exist_ok=False)
    pd.DataFrame(normalized.toarray(), index=md.metacell, columns=genes).to_csv(args.out / "metacell_logexpr.local.csv.gz")
    md["umi"] = after
    md.to_csv(args.out / "metacell_metadata.local.csv", index=False)
    for name in ("design.csv", "training_genes.csv"):
        shutil.copyfile(args.reference / name, args.out / name)
    pd.DataFrame({"metacell": md.metacell, "role": md.role, "before": depth, "after": after}).to_csv(args.out / "depth.local.csv", index=False)
    pd.DataFrame([dict(target_umi=target, scanpy_version=version("scanpy"), method="downsample_counts_without_replacement", target_source="minimum_training_section_median", fixed_membership=True, fixed_training_genes=True)]).to_csv(args.out / "depth_design.csv", index=False)


if __name__ == "__main__":
    # --- Command-line interface ---
    parser = argparse.ArgumentParser()
    parser.add_argument("--matrix", type=Path, required=True)
    parser.add_argument("--reference", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    run(parser.parse_args())
