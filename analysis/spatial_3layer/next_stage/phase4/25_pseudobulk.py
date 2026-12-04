"""Raw counts; same state/domain, patient pairs; optional state-composition contrasts."""
import argparse
from pathlib import Path
import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse
KEY=["sample_id","cell_id"]
def run(a):
    # ---- Load raw integer counts and align every cell by the frozen composite key ----
    obj=ad.read_h5ad(a.matrix); x=sparse.csr_matrix(obj.X)
    if not np.issubdtype(x.dtype,np.integer) or (x.data<0).any():raise ValueError("raw integers required")
    f=pd.read_parquet(a.features).set_index(KEY)
    idx=pd.MultiIndex.from_frame(obj.obs[KEY])
    if not f.index.is_unique or not idx.is_unique or not idx.isin(f.index).all():raise ValueError("key mismatch")
    f=f.reindex(idx).reset_index(); f["row"]=np.arange(len(f))
    f=f.loc[np.asarray(x.sum(1)).ravel()>0].copy()
    f=f[~f.state_fine.isin(["Unassigned","Unresolved"])&f.domain.ne("Unassigned_A")]
    # ---- Define the predeclared lineage and myeloid-composition contrasts ----
    comparisons={"lineage":f.contact_group.where(f.contact_group.isin(["Mal_only","Mye_high"]))}
    for s in [k.removeprefix("share_") for k in f if k.startswith("share_") and k!="share_Other"]:
        comparisons[s]=pd.Series(np.where(f.n_mye.gt(0)&f["share_"+s].ge(.5),"high",np.where(f.n_mye.gt(0)&f["share_"+s].eq(0),"zero",None)),index=f.index)
    # ---- Aggregate counts by patient, domain, malignant state, and contrast ----
    libs=[]; vals=[]
    for contrast,labels in comparisons.items():
        g=f.assign(group=labels).dropna(subset=["group"])
        for key,h in g.groupby(["section_id","domain","state_fine","group"],observed=True):
            v=np.asarray(x[h.row].sum(0)).ravel()
            libs.append((f"B{len(libs)}",contrast,*key,len(h),int(v.sum())))
            vals.append(v)
    if not vals:raise ValueError("no libraries")
    # ---- Save local pseudobulk counts and aggregate support summaries ----
    a.out.mkdir(parents=True,exist_ok=False)
    m=pd.DataFrame(libs,columns=["library","contrast","section_id","domain","state_fine","group","n_cells","umi"])
    m.to_csv(a.out/"libraries.local.csv",index=False)
    pd.DataFrame(np.stack(vals).T,index=obj.var_names,columns=m.library).to_csv(a.out/"counts.local.csv.gz",compression="gzip")
    m.groupby(["contrast","domain","state_fine","group"],observed=True).agg(n_patients=("section_id","nunique"),n_cells=("n_cells","sum")).reset_index().to_csv(a.out/"coverage.csv",index=False)
if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in ["matrix","features","out"]:p.add_argument("--"+k,type=Path,required=True)
    run(p.parse_args())
