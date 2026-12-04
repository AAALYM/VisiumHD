"""Join all batches by manifest, retain sparse integer counts; audit shared historical genes."""
import argparse
from pathlib import Path
import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse
import h5py
KEY=["sample_id","cell_id"]
def collapse(x, names):
    code, symbols=pd.factorize(pd.Index(names).astype(str),sort=False)
    return (x@sparse.csr_matrix((np.ones(len(code),np.int64),(np.arange(len(code)),code)),shape=(len(code),len(symbols)))).tocsr(),pd.Index(symbols)
def run(a):
    # ---- Verify complete, disjoint batch manifests and the common gene axis ----
    dirs=sorted(p.parent for p in a.shards.rglob("batch_manifest.csv"))
    if not dirs: raise ValueError("no shards")
    manifests=pd.concat([pd.read_csv(p/"batch_manifest.csv").assign(path=str(p)) for p in dirs],ignore_index=True)
    if manifests.lineage.nunique()!=1 or set(manifests.sample_id)!={"1_merged","2_merged"}: raise ValueError("need both grids, single lineage")
    for sample,g in manifests.groupby("sample_id"):
        g=g.sort_values("start")
        if g.total.nunique()!=1 or g.batch_size.nunique()!=1 or g.start.iloc[0]!=0 or g.stop.iloc[-1]!=g.total.iloc[0] or not np.array_equal(g.start.to_numpy()[1:],g.stop.to_numpy()[:-1]): raise ValueError(f"incomplete/overlapping batch manifest {sample}")
    meta=pd.concat([pd.read_parquet(p/"anchors.local.parquet") for p in dirs],ignore_index=True)
    if meta.duplicated(KEY).any() or len(meta)!=sum(manifests.stop-manifests.start): raise ValueError("duplicate/missing cells")
    axes=[pd.read_csv(p/"genes.csv") for p in dirs]
    if any(not axes[0].equals(q) for q in axes[1:]): raise ValueError("different raw axes")
    axis=axes[0]; use=axis.feature_type.eq("Gene Expression").to_numpy()
    comps=sorted(p.name.replace(".local.npz","") for p in dirs[0].glob("*.local.npz"))
    a.out.mkdir(parents=True,exist_ok=False)
    # ---- Join anchor metadata and batch coverage in the frozen row order ----
    cover=[]
    for p in dirs:
        c=pd.read_parquet(p/"coverage.local.parquet")
        m=pd.read_parquet(p/"anchors.local.parquet")
        if not c.conservation_pass.all(): raise ValueError("conservation failed")
        for k in KEY+["section_id","domain","state_fine"]: c[k]=m[k].iloc[c.local_row].to_numpy()
        cover.append(c)
    obs=meta[KEY+["section_id","domain","state_fine","final_lineage","x_um","y_um"]].copy()
    obs.index=obs.sample_id.astype(str)+":"+obs.cell_id.astype(str)
    c=pd.concat(cover,ignore_index=True)
    c.groupby(["section_id","domain","state_fine","compartment"],observed=True).agg(n_cells=("umi","size"),n_positive=("umi",lambda s:int((s>0).sum())),median_umi=("umi","median"),median_genes=("detected_genes","median"),median_bins=("bins","median")).reset_index().to_csv(a.out/"coverage.csv",index=False)
    c.to_parquet(a.out/"coverage.local.parquet",index=False)
    pd.concat([pd.read_csv(p/"umi_reconciliation.csv") for p in dirs]).to_csv(a.out/"umi_reconciliation.csv",index=False)
    # ---- Assemble each raw-count compartment and compare the whole matrix to history ----
    for comp in comps:
        mats=[sparse.load_npz(p/f"{comp}.local.npz")[:,use] for p in dirs]
        x,names=collapse(sparse.vstack(mats,format="csr"),axis.loc[use,"gene"])
        del mats
        x.eliminate_zeros()
        if x.shape[0]!=len(obs) or (x.data<0).any() or not np.issubdtype(x.dtype,np.integer): raise ValueError("bad count matrix")
        o=obs.copy();o["umi"]=np.asarray(x.sum(1)).ravel()
        cv=c[c.compartment.eq(comp)].set_index(KEY).reindex(pd.MultiIndex.from_frame(meta[KEY]))
        if cv.bins.isna().any(): raise ValueError("missing coverage")
        o["n_bins"]=cv.bins.to_numpy()
        if comp=="whole" and a.historical:
            hist=ad.read_h5ad(a.historical,backed="r")
            idx=pd.MultiIndex.from_frame(hist.obs[KEY])
            if not idx.is_unique: raise ValueError("duplicate historical keys")
            row=idx.get_indexer(pd.MultiIndex.from_frame(meta[KEY]))
            if (row<0).any(): raise ValueError("missing historical keys")
            order=np.argsort(row); rr=row[order]; pieces=[]
            with h5py.File(a.historical,"r") as f:
                raw=ad.io.sparse_dataset(f["layers/counts"])
                for st in range(0,hist.n_obs,2048):
                    lo,hi=np.searchsorted(rr,[st,st+2048])
                    if lo<hi: pieces.append(raw[st:min(st+2048,hist.n_obs)][rr[lo:hi]-st])
            old,gn=collapse(sparse.vstack(pieces,format="csr")[np.argsort(order)],hist.var.gene_name)
            hist.file.close()
            shared=names.intersection(gn)
            if not len(shared): raise ValueError("no common genes")
            delta=(x[:,names.get_indexer(shared)]-old[:,gn.get_indexer(shared)]).tocsr();delta.eliminate_zeros()
            q=o.assign(identical=np.diff(delta.indptr)==0)
            q.groupby("section_id",observed=True).identical.agg(["size","sum"]).reset_index().assign(shared_genes=len(shared)).to_csv(a.out/"historical_concordance.csv",index=False)
            # Historical mismatches are reported for audit; reconstructed matrices remain raw Space Ranger counts.
        ad.AnnData(X=x,obs=o,var=pd.DataFrame(index=names.astype(str))).write_h5ad(a.out/f"{comp}.h5ad",compression="gzip")
if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in ["shards","out","historical"]: p.add_argument("--"+k,type=Path,required=k!="historical")
    run(p.parse_args())
