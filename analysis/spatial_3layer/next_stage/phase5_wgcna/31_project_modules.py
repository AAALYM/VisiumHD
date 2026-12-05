"""Fixed training PC projection of log1p CP10k; cell scores are not refitted eigengenes."""
import argparse
from pathlib import Path
import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse
def run(a):
    obj=ad.read_h5ad(a.matrix);ds=pd.read_csv(a.network/"network_design.csv").iloc[0]
    if obj.obs.final_lineage.nunique()!=1 or str(obj.obs.final_lineage.iloc[0])!=ds.lineage:raise ValueError("lineage mismatch")
    if ds.state!="ALL":obj=obj[obj.obs.state_fine.eq(ds.state)].copy()
    x=sparse.csr_matrix(obj.X);x.eliminate_zeros()
    if not np.issubdtype(x.dtype,np.integer) or (x.data<0).any():raise ValueError("raw integer counts required")
    if not obj.var_names.is_unique or obj.obs.duplicated(["sample_id","cell_id"]).any():raise ValueError("duplicate keys")
    dep=np.asarray(x.sum(1)).ravel()
    z=x.astype(float).multiply((1e4/np.maximum(dep,1))[:,None]).tocsr();z.data=np.log1p(z.data)
    load=pd.read_csv(a.network/"loadings.csv")
    m=obj.obs[["sample_id","cell_id","section_id","domain","state_fine"]].copy()
    m["umi"]=dep
    centered=bool(ds.patient_centered)
    for mod,g in load.groupby("module",sort=True):
        idx=obj.var_names.get_indexer(g.gene)
        if (idx<0).any():raise ValueError("fixed module genes missing; do not silently change score")
        w=g.loading.to_numpy()/g.sd.to_numpy()
        value=np.asarray(z[:,idx]@w).ravel()
        # Reproduce training patient-centering without densifying the cell-by-gene matrix.
        if centered:
            section_ids=obj.obs.section_id.astype(str).to_numpy()
            for sec in np.unique(section_ids):
                rows=np.flatnonzero(section_ids==sec)
                section_mean=np.asarray(z[rows][:,idx].mean(axis=0)).ravel()
                value[rows]-=float(section_mean@w)
        value-=np.dot(g["mean"],w)
        value[dep<=0]=np.nan
        m["MP_WGCNA_"+mod]=value
    a.out.mkdir(parents=True,exist_ok=False)
    m.to_parquet(a.out/"scores.local.parquet",index=False)
    cols=[k for k in m if k.startswith("MP_")]
    m.groupby(["section_id","domain","state_fine"],observed=True)[cols].mean().reset_index().to_csv(a.out/"mean_scores.csv",index=False)
    pd.DataFrame([dict(holdout=ds.holdout,state=ds.state,lineage=ds.lineage,network=str(a.network),positive_cells=int((dep>0).sum()),total_cells=len(dep))]).to_csv(a.out/"projection_design.csv",index=False)
if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in ["matrix","network","out"]:p.add_argument("--"+k,type=Path,required=True)
    run(p.parse_args())
