"""Nonoverlapping, within-patient transcriptomic metacells; training-only gene universe."""
import argparse
from pathlib import Path
import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.spatial import cKDTree
from sklearn.decomposition import TruncatedSVD

KEY=["sample_id","cell_id"]
def norm(x,depth=None):
    if depth is None:depth=np.asarray(x.sum(1)).ravel()
    z=x.astype(np.float64).multiply((1e4/np.maximum(depth,1))[:,None]).tocsr()
    z.data=np.log1p(z.data);return z

def run(a):
    obj=ad.read_h5ad(a.matrix)
    if not obj.var_names.is_unique or obj.obs.duplicated(KEY).any():raise ValueError("duplicate keys")
    if a.state:obj=obj[obj.obs.state_fine.eq(a.state)].copy()
    if obj.obs.final_lineage.nunique()!=1:raise ValueError("single lineage only")
    x=sparse.csr_matrix(obj.X);x.eliminate_zeros()
    if not np.issubdtype(x.dtype,np.integer) or (x.data<0).any():raise ValueError("raw integer counts required")
    dep=np.asarray(x.sum(1)).ravel()
    meta=obj.obs.reset_index(drop=True).copy()
    groups={s:np.asarray(ids)[dep[np.asarray(ids)]>0] for s,ids in meta.groupby("section_id",observed=True).indices.items()}
    train=[s for s in groups if s!=a.holdout and len(groups[s])>=a.size*30]
    if len(train)<3 or a.holdout not in groups:raise ValueError("insufficient training patients or holdout missing")
    z=norm(x)
    detectable=[];disp=[]
    for s in train:
        g=z[groups[s]]
        detectable.append(np.asarray((g>0).mean(0)).ravel()>=a.detect)
        mu=np.asarray(g.mean(0)).ravel()
        var=np.maximum(np.asarray(g.power(2).mean(0)).ravel()-mu**2,0)
        disp.append(var/np.maximum(mu,1e-6))
    valid=np.sum(detectable,axis=0)>=int(np.ceil(len(train)/2))
    if a.exclude:
        drop=set(a.exclude.read_text().split());valid &= ~obj.var_names.isin(drop)
    score=np.median(disp,axis=0)
    cand=np.flatnonzero(valid);genes=cand[np.argsort(-score[cand],kind="stable")[:a.genes]]
    if len(genes)<100:raise ValueError("insufficient eligible genes")
    rng=np.random.default_rng(a.seed);members=[];info=[];qc=[]
    # Independently form metacells without domain or contact labels; no sharing across patients.
    for sec,ids in sorted(groups.items()):
        if len(ids)<a.size:
            qc.append((sec,len(ids),0,len(ids)));continue
        pca=TruncatedSVD(n_components=min(30,len(genes)-1,len(ids)-1),random_state=a.seed)
        coords=pca.fit_transform(z[ids][:,genes])
        tree=cKDTree(coords);unused=np.ones(len(ids),bool);n_mc=0
        for seed in rng.permutation(len(ids)):
            if not unused[seed]:continue
            if unused.sum()<a.size:break
            k=min(len(ids),max(a.size*4,64))
            while True:
                near=np.atleast_1d(tree.query(coords[seed],k=k)[1]);near=near[unused[near]]
                if len(near)>=a.size or k==len(ids):break
                k=min(len(ids),k*2)
            take=near[:a.size]
            if len(take)!=a.size:raise ValueError("metacell partition failed")
            unused[take]=False
            rows=ids[take];name=f"{sec}_mc{n_mc:06d}"
            for r in rows:members.append((name,int(r)))
            domains=meta.domain.iloc[rows].value_counts()
            state=meta.state_fine.iloc[rows].value_counts()
            info.append((name,sec,a.size,domains.index[0],domains.iloc[0]/a.size,state.index[0],state.iloc[0]/a.size,int(dep[rows].sum()),float(np.median(dep[rows]))))
            n_mc+=1
        qc.append((sec,len(ids),n_mc,int(unused.sum())))
    if not members:raise ValueError("no metacells")
    mm=pd.DataFrame(members,columns=["metacell","row"])
    if mm.row.duplicated().any():raise ValueError("overlapping metacells")
    md=pd.DataFrame(info,columns=["metacell","section_id","n_cells","domain_major","domain_purity","state_major","state_purity","umi","median_cell_umi"])
    codes=pd.Index(md.metacell).get_indexer(mm.metacell)
    mat=sparse.csr_matrix((np.ones(len(mm),np.int64),(codes,mm.row)),shape=(len(md),obj.n_obs))@x
    if (np.asarray(mat.sum(0)).ravel()!=np.asarray(x[mm.row].sum(0)).ravel()).any():raise ValueError("count conservation")
    depth=np.asarray(mat.sum(1)).ravel()
    val=norm(mat[:,genes],depth).toarray()
    md["role"]=np.where(md.section_id.eq(a.holdout),"heldout",np.where(md.section_id.isin(train),"train","low_support"))
    a.out.mkdir(parents=True,exist_ok=False)
    pd.DataFrame(val,index=md.metacell,columns=obj.var_names[genes]).to_csv(a.out/"metacell_logexpr.local.csv.gz")
    md.to_csv(a.out/"metacell_metadata.local.csv",index=False)
    mm=mm.join(meta[KEY+["section_id"]],on="row")
    mm.drop(columns="row").to_parquet(a.out/"membership.local.parquet",index=False)
    pd.DataFrame(qc,columns=["section_id","positive_cells","metacells","unused_positive_cells"]).to_csv(a.out/"metacell_coverage.csv",index=False)
    pd.DataFrame([dict(holdout=a.holdout,state=a.state or "ALL",lineage=str(meta.final_lineage.iloc[0]),size=a.size,seed=a.seed,n_genes=len(genes),normalization="log1p_CP10k")]).to_csv(a.out/"design.csv",index=False)
    pd.DataFrame({"gene":obj.var_names[genes],"training_median_dispersion":score[genes]}).to_csv(a.out/"training_genes.csv",index=False)

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--matrix",type=Path,required=True);p.add_argument("--out",type=Path,required=True)
    p.add_argument("--holdout",required=True);p.add_argument("--state");p.add_argument("--exclude",type=Path)
    p.add_argument("--size",type=int,default=25);p.add_argument("--genes",type=int,default=5000);p.add_argument("--detect",type=float,default=.1);p.add_argument("--seed",type=int,default=20261204)
    a=p.parse_args()
    if a.size<2 or a.genes<100 or not 0<a.detect<=1:p.error("invalid parameters")
    run(a)
