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
    # ---- Hold out one patient and draw equal training-cell counts per patient ----
    obj=ad.read_h5ad(a.matrix); x=sparse.csr_matrix(obj.X)
    if (x.data<0).any() or not np.issubdtype(x.dtype,np.integer):raise ValueError("raw integer counts required")
    valid=np.asarray(x.sum(1)).ravel()>0
    # ---- Optionally restrict depth sensitivities to shared positive-count cells ----
    if a.eligible_keys is not None:
        eligible=pd.read_csv(a.eligible_keys,dtype=str)
        required={"sample_id","cell_id"}
        if not required.issubset(eligible.columns) or eligible.duplicated(["sample_id","cell_id"]).any():
            raise ValueError("eligible-key roster must have unique sample_id/cell_id pairs")
        roster=pd.MultiIndex.from_frame(eligible[["sample_id","cell_id"]])
        observed=pd.MultiIndex.from_frame(obj.obs[["sample_id","cell_id"]].astype(str))
        if not roster.isin(observed).all():
            raise ValueError("eligible-key roster contains cells absent from this matrix")
        valid &= observed.isin(roster)
    train=np.flatnonzero(valid & obj.obs.section_id.ne(a.holdout).to_numpy())
    test=np.flatnonzero(valid & obj.obs.section_id.eq(a.holdout).to_numpy())
    if len(test)==0 or len(set(obj.obs.section_id.iloc[train]))<3:raise ValueError("invalid holdout")
    name=f"holdout_{a.holdout}_seed_{a.seed}"
    a.out.mkdir(parents=True,exist_ok=True)
    model=cNMF(output_dir=str(a.out),name=name)
    # ---- Fit the official cNMF model on training patients only ----
    if a.action=="fit":
        rng=np.random.default_rng(a.seed)
        groups=obj.obs.iloc[train].groupby("section_id",observed=True).indices
        # Balance patients at the largest common size; an optional cap is
        # allowed only when explicitly supplied as a sourced run parameter.
        n=min([len(ids) for ids in groups.values()])
        if a.cap is not None:
            n=min(n,a.cap)
        chosen=np.concatenate([rng.choice(train[ids],n,replace=False) for ids in groups.values()])
        path=a.out/f"{name}_training.local.h5ad"
        if path.exists(): raise ValueError("training run exists; use new seed/output")
        obj[chosen].copy().write_h5ad(path)
        # ---- Filter cells with zero counts over official cNMF-selected genes ----
        # The official package rejects these cells; re-balance the positive subset
        # across training patients rather than inventing replacement expression.
        attempts = 0
        while True:
            try:
                # Keep the selected overdispersed-gene list fixed after the
                # first zero-cell filter, as supported by official cNMF prepare().
                fixed_genes = str(a.out/name/f"{name}.overdispersed_genes.txt") if attempts else None
                model.prepare(counts_fn=str(path),components=a.components,
                              n_iter=a.iterations,seed=a.seed,num_highvar_genes=a.hvg,
                              genes_file=fixed_genes)
                break
            except Exception as exc:
                if "cells have zero counts of overdispersed genes" not in str(exc):
                    raise
                gene_path = a.out/name/f"{name}.overdispersed_genes.txt"
                if not gene_path.exists():
                    raise
                hvg = pd.Index(gene_path.read_text().split())
                col = obj.var_names.get_indexer(hvg)
                if (col < 0).any():
                    raise ValueError("cNMF-selected genes are absent from the raw count matrix")
                sections = obj.obs.section_id.astype(str).to_numpy()
                positive = np.asarray(x[train][:,col].getnnz(axis=1)).ravel()>0
                positive_train = train[positive]
                groups = {
                    section: positive_train[sections[positive_train] == section]
                    for section in sorted(set(sections[train]))
                }
                n_positive = min(len(ids) for ids in groups.values())
                if n_positive == 0:
                    raise ValueError("a training patient has no cells expressing selected cNMF genes")
                rng = np.random.default_rng(a.seed+attempts+1)
                chosen = np.concatenate([
                    rng.choice(ids, n_positive, replace=False)
                    for ids in groups.values()
                ])
                obj[chosen].copy().write_h5ad(path)
                attempts += 1
        model.factorize(worker_i=0,total_workers=1)
        model.combine()
        if len(a.components)>1:
            model.k_selection_plot()
        return
    if not a.k:raise ValueError("choose K using training-only stability/reconstruction")
    # ---- Run official cNMF consensus, with an optional documented refit switch ----
    model.consensus(k=a.k,density_threshold=a.density,
                    refit_usage=not a.no_refit_usage)
    # cNMF's documented load_results default returns its top 100 marker genes per program.
    usage,score,spectra,top=model.load_results(
        K=a.k,density_threshold=a.density,n_top_genes=100
    )
    # ---- Project both train and held-out cells onto the fixed training spectra ----
    # Fit heldout relative expression to fixed training TPM spectra with NNLS.
    # This is a separate projection (not native cNMF usage refit).
    hvg_path=a.out/name/f"{name}.overdispersed_genes.txt"
    hvgs=pd.Index(hvg_path.read_text().split())
    # cNMF load_results returns spectra with genes on rows and programs on columns.
    common=obj.var_names.intersection(spectra.index).intersection(hvgs)
    if not len(common): raise ValueError("no shared genes for fixed-spectrum projection")
    W=spectra.loc[common].to_numpy(float).T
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
    for j,program in enumerate(spectra.columns):m[f"MP_{program}"]=np.asarray(rows)[:,j]
    m.to_parquet(a.out/f"{name}_k{a.k}_fold_usage.local.parquet",index=False)
    pd.DataFrame({"gene":common,"training_sd":sd}).to_csv(a.out/f"{name}_k{a.k}_projection_scale.csv",index=False)
    spectra.to_csv(a.out/f"{name}_k{a.k}_spectra.csv")
    top.to_csv(a.out/f"{name}_k{a.k}_top_genes.local.csv",index=False)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("action",choices=["fit","consensus"])
    p.add_argument("--matrix",type=Path,required=True);p.add_argument("--out",type=Path,required=True)
    p.add_argument("--eligible-keys",type=Path)
    p.add_argument("--holdout",required=True);p.add_argument("--seed",type=int,default=20261204)
    p.add_argument("--cap",type=int,default=None);p.add_argument("--hvg",type=int,default=2000)
    p.add_argument("--iterations",type=int,default=100);p.add_argument("--k",type=int)
    p.add_argument("--components",type=int,nargs="+",default=[5,8,10,12,15,20,25])
    # Follow the official cNMF consensus() density_threshold default.
    p.add_argument("--density",type=float,default=.5)
    p.add_argument("--no-refit-usage",action="store_true",
                   help="Use the official consensus usage before its final scaled-gene refit")
    run(p.parse_args())
