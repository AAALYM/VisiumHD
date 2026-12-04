"""Reuse frozen metacell membership across compartments; never regroup based on response."""
import argparse
from pathlib import Path
import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse
p=argparse.ArgumentParser();p.add_argument("--matrix",type=Path,required=True);p.add_argument("--reference",type=Path,required=True);p.add_argument("--out",type=Path,required=True);a=p.parse_args()
obj=ad.read_h5ad(a.matrix);x=sparse.csr_matrix(obj.X)
if not np.issubdtype(x.dtype,np.integer) or (x.data<0).any():raise ValueError("raw integer counts required")
keys=["sample_id","cell_id"]
m=pd.read_parquet(a.reference/"membership.local.parquet");md=pd.read_csv(a.reference/"metacell_metadata.local.csv")
genes=pd.read_csv(a.reference/"training_genes.csv").gene
idx=pd.MultiIndex.from_frame(obj.obs[keys]);midx=pd.MultiIndex.from_frame(m[keys])
if not idx.is_unique or not midx.is_unique:raise ValueError("duplicate cell key")
r=idx.get_indexer(midx);c=pd.Index(md.metacell).get_indexer(m.metacell);g=obj.var_names.get_indexer(genes)
if (r<0).any() or (g<0).any() or (c<0).any():raise ValueError("missing membership or gene")
membership=sparse.csr_matrix((np.ones(len(r),np.int64),(c,r)),shape=(len(md),obj.n_obs))
y=membership@x;dep=np.asarray(y.sum(1)).ravel()
pos=np.asarray(x.sum(1)).ravel()>0
n=np.bincount(c,weights=pos[r],minlength=len(md))
keep=(dep>0)&(n==md.n_cells.to_numpy())
z=y[keep][:,g].astype(float).multiply((1e4/dep[keep])[:,None]).tocsr();z.data=np.log1p(z.data)
a.out.mkdir(parents=True,exist_ok=False)
md["positive_cells"]=n;md["compartment_umi"]=dep;md["retained"]=keep
md.to_csv(a.out/"coverage.local.csv",index=False)
md.loc[keep].to_csv(a.out/"metacell_metadata.local.csv",index=False)
pd.DataFrame(z.toarray(),index=md.loc[keep,"metacell"],columns=genes).to_csv(a.out/"metacell_logexpr.local.csv.gz")
