"""Actual cNMF training; fixed-spectrum projection into a held-out patient."""
import argparse
from pathlib import Path
import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.optimize import nnls
from cnmf import cNMF
def run(a):
    obj=ad.read_h5ad(a.matrix); x=sparse.csr_matrix(obj.X)
    if (x.data<0).any() or not np.issubdtype(x.dtype,np.integer):raise ValueError("raw integer counts required")
    valid=np.asarray(x.sum(1)).ravel()>0
    train=np.flatnonzero(valid & obj.obs.section_id.ne(a.holdout).to_numpy())
    test=np.flatnonzero(valid & obj.obs.section_id.eq(a.holdout).to_numpy())
    if len(test)==0 or len(set(obj.obs.section_id.iloc[train]))<3:raise ValueError("invalid holdout")
    name=f"holdout_{a.holdout}_seed_{a.seed}"
    a.out.mkdir(parents=True,exist_ok=True)
    model=cNMF(output_dir=str(a.out),name=name)
    if a.action=="fit":
        rng=np.random.default_rng(a.seed)
        groups=obj.obs.iloc[train].groupby("section_id",observed=True).indices
        n=min(a.cap,*[len(ids) for ids in groups.values()])
        chosen=np.concatenate([rng.choice(train[ids],n,replace=False) for ids in groups.values()])
        path=a.out/f"{name}_training.local.h5ad"
        if path.exists(): raise ValueError("training run exists; use new seed/output")
        obj[chosen].copy().write_h5ad(path)
        model.prepare(counts_fn=str(path),components=[5,8,10,12,15,20,25],n_iter=a.iterations,seed=a.seed,num_highvar_genes=a.hvg)
        model.factorize(worker_i=0,total_workers=1);model.combine();model.k_selection_plot()
        return
    if not a.k:raise ValueError("choose K using training-only stability/reconstruction")
    model.consensus(k=a.k,density_threshold=a.density)
    usage,score,spectra,top=model.load_results(K=a.k,density_threshold=a.density)
    # Fit heldout relative expression to fixed training TPM spectra with NNLS.
    # This is a separate projection (not native cNMF usage refit).
    hvg_path=a.out/name/f"{name}.overdispersed_genes.txt"
    hvgs=pd.Index(hvg_path.read_text().split())
    common=obj.var_names.intersection(spectra.columns).intersection(hvgs)
    if len(common)<100: raise ValueError("insufficient shared training genes")
    W=spectra.loc[:,common].to_numpy(float)
    # Scale by training TPM variation to limit domination by abundant genes.
    trfile=a.out/f"{name}_training.local.h5ad";tr=ad.read_h5ad(trfile)
    trX=sparse.csr_matrix(tr[:,common].X).astype(float)
    dep=np.asarray(tr.X.sum(1)).ravel()
    trX=trX.multiply((1e6/dep)[:,None]).tocsr()
    mu=np.asarray(trX.mean(0)).ravel();sd=np.sqrt(np.maximum(np.asarray(trX.power(2).mean(0)).ravel()-mu**2,0))
    sd=np.where(sd>0,sd,1.)
    A=(W/sd).T
    project=np.concatenate([train,test])
    testX=x[project][:,obj.var_names.get_indexer(common)]
    dep=np.asarray(x[project].sum(1)).ravel()
    rows=[]
    for i in range(len(project)):
        y=testX[i].toarray().ravel()*1e6/dep[i]/sd
        u,err=nnls(A,y,maxiter=1000);rows.append(u/u.sum() if u.sum()>0 else np.full(len(u),np.nan))
    m=obj.obs.iloc[project][["sample_id","cell_id","section_id"]].copy()
    for j,p in enumerate(spectra.index):m[f"MP_{p}"]=np.asarray(rows)[:,j]
    m.to_parquet(a.out/f"{name}_k{a.k}_fold_usage.local.parquet",index=False)
    pd.DataFrame({"gene":common,"training_sd":sd}).to_csv(a.out/f"{name}_k{a.k}_projection_scale.csv",index=False)
    spectra.to_csv(a.out/f"{name}_k{a.k}_spectra.csv")
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("action",choices=["fit","consensus"])
    p.add_argument("--matrix",type=Path,required=True);p.add_argument("--out",type=Path,required=True)
    p.add_argument("--holdout",required=True);p.add_argument("--seed",type=int,default=20261204)
    p.add_argument("--cap",type=int,default=10000);p.add_argument("--hvg",type=int,default=2000)
    p.add_argument("--iterations",type=int,default=100);p.add_argument("--k",type=int);p.add_argument("--density",type=float,default=.01)
    run(p.parse_args())
