"""Aggregate raw H5AD counts by patient, domain, state and L2 group.
Patient mapping is mandatory. Pseudobulk is not a cell-level replicate.
"""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
import anndata as ad
from scipy import sparse
DEFAULT=Path(__file__).resolve().parents[1]/"outputs"/"next_stage"
KEY=["sample_id","cell_id"]

def run(a):
    # Keep raw patient-level aggregate counts local and refuse to replace an earlier run.
    for layer in ("L1", "L2"):
        for suffix in ("_bulk_meta.csv", "_bulk_counts.csv.gz"):
            path = a.out / (layer + suffix)
            if path.exists():
                raise FileExistsError(path)
    m=pd.read_parquet(a.out/"malignant_anchors.parquet")
    p=pd.read_csv(a.patient_map,dtype=str)
    if p.section_id.duplicated().any() or p[["section_id","patient_id"]].isna().any().any(): raise ValueError("bad patient map")
    m=m.drop(columns="patient_id",errors="ignore").merge(p[["section_id","patient_id"]],on="section_id",how="left",validate="many_to_one")
    if m.patient_id.isna().any(): raise ValueError("missing patient mapping")
    obj=ad.read_h5ad(a.h5ad,backed="r")
    try:
        obs=pd.MultiIndex.from_frame(obj.obs[KEY])
        keys=pd.MultiIndex.from_frame(m[KEY])
        if not obs.is_unique or not keys.is_unique: raise ValueError("duplicate keys")
        order=obs.get_indexer(keys)
        if (order<0).any(): raise ValueError("counts missing anchors")
        m["row"]=order; m=m.sort_values("row").reset_index(drop=True)
        genes=pd.Index(obj.var["gene_name"].astype(str))
        gc,symbols=pd.factorize(genes,sort=False)
        collapse=sparse.csr_matrix((np.ones(len(genes),dtype=np.int64),(np.arange(len(genes)),gc)),shape=(len(genes),len(symbols)))
        import h5py
        with h5py.File(a.h5ad,"r") as f:
            raw=ad.io.sparse_dataset(f["layers/counts"])
            for layer,cols in [("L1",["patient_id","domain","state_fine"]),("L2",["patient_id","domain","state_fine","contact_group"])]:
                code,groups=pd.factorize(pd.MultiIndex.from_frame(m[cols]),sort=False)
                labels=groups.to_frame(index=False); labels.columns=cols
                labels["library"]=[f"{layer}_{i:05d}" for i in range(len(labels))]
                labels["n_cells"]=np.bincount(code)
                bulk=np.zeros((len(groups),len(symbols)),dtype=np.int64)
                # contiguous IO blocks, subset only matched rows; do not densify cell matrix
                rr=m.row.to_numpy()
                for start in range(0,obj.n_obs,2048):
                    stop=min(start+2048,obj.n_obs)
                    lo,hi=np.searchsorted(rr,[start,stop])
                    if lo==hi: continue
                    x=raw[start:stop][rr[lo:hi]-start].tocsr()
                    if np.any(~np.isfinite(x.data)) or np.any(x.data<0) or np.any(x.data!=np.floor(x.data)): raise ValueError("not raw integer counts")
                    x=x.astype(np.int64)@collapse
                    membership=sparse.csr_matrix((np.ones(hi-lo,dtype=np.int64),(code[lo:hi],np.arange(hi-lo))),shape=(len(groups),hi-lo))
                    part=membership@x
                    coo=part.tocoo()
                    np.add.at(bulk,(coo.row,coo.col),coo.data)
                labels["total_umi"]=bulk.sum(axis=1)
                labels.to_csv(a.out/f"{layer}_bulk_meta.csv",index=False)
                pd.DataFrame(bulk.T,index=symbols,columns=labels.library).to_csv(a.out/f"{layer}_bulk_counts.csv.gz",compression="gzip")
                print(layer,len(labels),"libraries")
    finally: obj.file.close()

if __name__=="__main__":
    p=argparse.ArgumentParser(); p.add_argument("--h5ad",type=Path,required=True); p.add_argument("--patient-map",type=Path,required=True); p.add_argument("--out",type=Path,default=DEFAULT)
    run(p.parse_args())
