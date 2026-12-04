"""Sparse capped-rank enrichment score; not a claim to implement UCell/AUCell exactly."""
import argparse
from pathlib import Path
import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.stats import rankdata
def run(a):
    obj=ad.read_h5ad(a.matrix);x=sparse.csr_matrix(obj.X);x.eliminate_zeros()
    genes=pd.Index(obj.var_names)
    if not genes.is_unique or (x.data<0).any(): raise ValueError("invalid gene axis/counts")
    panel=pd.read_csv(a.programs).dropna(subset=["program","gene","source","lineage"])
    banned=set(a.exclude.read_text(encoding="utf8").split())|{"FCGBP","CD74"}
    lineage=set(obj.obs.final_lineage.astype(str))
    if len(lineage)!=1: raise ValueError("single lineage per matrix")
    panel=panel[panel.lineage.isin(lineage|{"both"})]
    a.out.mkdir(parents=True,exist_ok=False)
    scores=obj.obs[["sample_id","cell_id","section_id","domain","state_fine","umi"]].copy()
    sets=[];qc=[]
    for (name,src),g in panel.groupby(["program","source"],sort=True):
        for mode in ["full","heldout"]:
            raw=set(g.gene.astype(str));keep=raw if mode=="full" else raw-banned
            idx=genes.get_indexer(sorted(keep));idx=idx[idx>=0]
            col=f"{name}__{src}__{mode}"
            qc.append((col,len(raw),len(raw-keep),len(idx),len(idx)/max(1,len(keep))))
            if len(idx)>=a.min_genes and len(idx)<=a.max_rank: sets.append((col,idx))
    if not sets: raise ValueError("no eligible gene programs")
    vals=np.full((obj.n_obs,len(sets)),np.nan,np.float32); cap=min(a.max_rank,obj.n_vars)
    for i in range(obj.n_obs):
        lo,hi=x.indptr[i:i+2]
        if lo==hi: continue
        ranks=np.full(obj.n_vars,cap+1.,dtype=np.float32)
        ranks[x.indices[lo:hi]]=np.minimum(rankdata(-x.data[lo:hi].astype(float),method="average"),cap+1)
        for j,(_,idx) in enumerate(sets):
            m=len(idx); denom=m*(cap+1)-m*(m+1)/2
            if denom>0: vals[i,j]=max(0.,(m*(cap+1)-ranks[idx].sum())/denom)
    for j,(col,_) in enumerate(sets): scores[col]=vals[:,j]
    scores.to_parquet(a.out/"scores.local.parquet",index=False)
    pd.DataFrame(qc,columns=["score","n_source","n_excluded","n_measured","coverage"]).to_csv(a.out/"program_qc.csv",index=False)
    scores.groupby(["section_id","domain","state_fine"],observed=True)[[s[0] for s in sets]].mean().reset_index().to_csv(a.out/"program_summary.csv",index=False)
if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in ["matrix","programs","exclude","out"]: p.add_argument("--"+k,type=Path,required=True)
    p.add_argument("--min-genes",type=int,default=10);p.add_argument("--max-rank",type=int,default=1500)
    run(p.parse_args())
