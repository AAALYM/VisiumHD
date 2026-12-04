"""Phase 4: bounded batches of all frozen malignant or myeloid cells; raw 2 um counts."""
import argparse
import importlib
import sys
sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parents[1]))
from pathlib import Path
import tarfile

import h5py
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.ndimage import shift

native = importlib.import_module("10_build_interface_gene_matrix")
KEY = ["sample_id", "cell_id"]


def propagate(mask, owner, allowed):
    """Advance one cardinal native grid step without crossing cell owners."""
    result = mask.copy()
    for delta in native.CARDINAL:
        result |= shift(mask, delta, order=0, prefilter=False) & (
            shift(owner, delta, order=0, prefilter=False) == owner)
    return result & allowed


def run(a):
    # ---- Select one immutable sample-lineage batch from the frozen cell roster ----
    cells = pd.read_parquet(a.baseline / "cell_metadata.parquet")
    cells = cells[cells.sample_id.eq(a.sample)].copy()
    anchors = cells.loc[cells.final_lineage.eq(a.lineage)].sort_values("cell_id").reset_index(drop=True)
    if anchors.duplicated(KEY).any() or (anchors.cell_id <= 0).any():
        raise ValueError("Invalid anchor keys")
    n_total = len(anchors)
    start = a.batch_index * a.batch_size
    anchors = anchors.iloc[start:start+a.batch_size].reset_index(drop=True)
    if anchors.empty: raise ValueError(f"Empty batch; total {n_total} cells")
    grid = pd.read_parquet(a.grid, columns=["array_row","array_col","cell_id","in_nucleus","total_umi"])
    a.out.mkdir(parents=True, exist_ok=False)
    pd.DataFrame([dict(sample_id=a.sample,lineage=a.lineage,batch_index=a.batch_index,batch_size=a.batch_size,total=n_total,start=start,stop=start+len(anchors))]).to_csv(a.out/"batch_manifest.csv",index=False)
    # ---- Read native-grid dimensions and the matching raw Space Ranger matrix ----
    with tarfile.open(a.archive) as tar:
        f = next(e for e in tar if e.name.startswith(a.sample+"/2.Basic_analysis/") and e.name.endswith("/feature_slice.h5"))
        with tar.extractfile(f) as source, h5py.File(source) as h:
            import json
            info = json.loads(h.attrs["metadata_json"])
            shape = info["nrows"], info["ncols"]
        owner = np.zeros(shape, np.int32)
        r, c = grid.array_row.to_numpy(), grid.array_col.to_numpy()
        owner[r,c] = grid.cell_id
        if len(np.unique(r.astype(np.int64)*shape[1]+c)) != len(grid):
            raise ValueError("Duplicate grid coordinate")
        # Restrict the matrix to frozen eligible anchors with no expression-based reassignment.
        focal = grid.cell_id.isin(anchors.cell_id)
        b = grid[focal].rename(columns={"array_row":"row","array_col":"col"}).reset_index(drop=True)
        index = pd.Index(anchors.cell_id).get_indexer(b.cell_id)
        nr = len(b)
        entry = next(e for e in tar if e.name.startswith(a.sample+"/") and e.name.endswith("/square_002um_raw_feature_bc_matrix.h5"))
        with tar.extractfile(entry) as source, h5py.File(source) as h:
            x, genes, per_bin, seen = native.raw_square_counts(h,b,np.arange(nr),shape,nr)
    if ((~seen)&b.total_umi.gt(0).to_numpy()).any():
        raise ValueError("Positive historical bins have no raw barcode")
    genes.to_csv(a.out/"genes.csv",index=False)
    anchors.to_parquet(a.out/"anchors.local.parquet",index=False)
    # ---- Label strict edges, compartment masks, and equal-bin controls ----
    r,c = b.row.to_numpy(),b.col.to_numpy()
    allowed = np.zeros(shape,bool)
    allowed[r,c] = True
    types = np.zeros(max(int(owner.max()),int(cells.cell_id.max()))+1,np.int8)
    types[cells.cell_id] = np.where(cells.final_lineage.eq("Myeloid"),2,
                                  np.where(cells.final_lineage.eq("Malignant"),1,3))
    sections = np.full(len(types),-1,np.int8)
    sections[cells.cell_id] = pd.factorize(cells.section_id)[0]
    u = owner[r,c]
    if (cells.cell_id<=0).any() or cells.cell_id.max()>=len(types): raise ValueError("Invalid roster owner IDs")
    flags = np.zeros(nr,np.uint8)
    all_edge = np.zeros(nr,bool)
    for dr,dc in native.CARDINAL:
        v = shift(owner,(dr,dc),order=0,prefilter=False)[r,c]
        distinct = (v != u)
        all_edge |= distinct
        assigned = distinct & (v > 0)
        valid_v = (v > 0) & (v < len(types))
        safe_v = np.where(valid_v,v,0)
        k = types[safe_v]
        good = assigned & valid_v & (sections[safe_v] == sections[u]) & (k > 0)
        flags[good] |= np.where(k[good]==1,1,np.where(k[good]==2,2,4)).astype(np.uint8)
        flags[assigned & ~good] |= 8
    masks = {"any": all_edge, "mye": flags==2, "mal":flags==1}
    # Rotate through the predeclared native-bin widths, and draw equal-area random negatives.
    rng=np.random.default_rng(20261204+a.batch_index)
    order=np.lexsort((rng.random(nr),index))
    rank=np.empty(nr,int)
    rank[order]=pd.Series(index[order]).groupby(index[order]).cumcount()
    # ---- Aggregate raw counts and enforce whole-versus-removed conservation ----
    coverage=[]
    def aggregate(keep):
        k=np.flatnonzero(keep)
        membership=sparse.csr_matrix((np.ones(len(k),np.int64),(index[k],k)),shape=(len(anchors),nr))
        return (membership@x).tocsr()
    full=aggregate(np.ones(nr,bool))
    def save(name, keep, complement=True):
        counts=aggregate(keep)
        if complement and ((counts+aggregate(~keep))-full).nnz:
            raise ValueError(f"Count conservation failed for {name}")
        sparse.save_npz(a.out/f"{name}.local.npz",counts)
        coverage.append(pd.DataFrame({"local_row":np.arange(len(anchors)),"compartment":name,
            "bins":np.bincount(index[keep],minlength=len(anchors)), "umi":np.asarray(counts.sum(axis=1)).ravel(),
            "detected_genes":counts.getnnz(axis=1),"conservation_pass":True}))
    save("whole",np.ones(nr,bool),False)
    save("nuclear",b.in_nucleus.to_numpy(bool) & ((flags & 8)==0))
    for name, seeds in masks.items():
        expanded=np.zeros(shape,bool)
        expanded[r,c]=seeds
        for width in (2,4,6):
            if width>2:
                expanded=propagate(expanded,owner,allowed)
            drop=expanded[r,c]
            save(f"retain_{name}_{width}",~drop)
            if name in ("any","mye"):
                n=np.bincount(index[drop],minlength=len(anchors))
                save(f"random_{name}_{width}",rank>=n[index])
    # ---- Save batch-level coverage and raw-versus-historical UMI reconciliation ----
    pd.concat(coverage).to_parquet(a.out/"coverage.local.parquet",index=False)
    gap=per_bin-b.total_umi.to_numpy(np.int64)
    pd.DataFrame([dict(sample_id=a.sample,anchors=len(anchors),bins=nr,raw_umi=int(per_bin.sum()),
        historical_umi=int(b.total_umi.sum()),raw_larger=int((gap>0).sum()),raw_smaller=int((gap<0).sum()),
        discordant=int((gap!=0).sum()),matched_barcodes=int(seen.sum()))]).to_csv(a.out/"umi_reconciliation.csv",index=False)
    print(a.sample,len(anchors),nr,"native bins",flush=True)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for k in ("baseline","grid","archive","out"):
        parser.add_argument("--"+k,type=Path,required=True)
    parser.add_argument("--sample",required=True)
    parser.add_argument("--lineage",choices=["Malignant","Myeloid"],default="Malignant")
    parser.add_argument("--batch-size",type=int,default=5000)
    parser.add_argument("--batch-index",type=int,required=True)
    a=parser.parse_args()
    if a.batch_size<1 or a.batch_index<0: parser.error("invalid batch")
    run(a)
