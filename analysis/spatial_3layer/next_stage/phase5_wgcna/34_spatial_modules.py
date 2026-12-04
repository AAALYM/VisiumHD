"""Independent lineage module scores aggregated over strict and noncontact edges."""
import argparse
from pathlib import Path
import pandas as pd
import numpy as np
from scipy.spatial import cKDTree
KEY=["sample_id","cell_id"]
def run(a):
    m=pd.read_parquet(a.baseline/"cell_metadata.parquet")
    mal=pd.read_parquet(a.mal_scores);mye=pd.read_parquet(a.mye_scores)
    for df in [m,mal,mye]:
        if df.duplicated(KEY).any():raise ValueError("duplicate keys")
    cols=[k for k in mye if k.startswith("MP_WGCNA_")]
    rc=[k for k in mal if k.startswith("MP_WGCNA_")]
    geo=KEY+["section_id","domain","state_fine","x_um","y_um"]
    mal=m[geo].merge(mal[KEY+rc],on=KEY,validate="one_to_one")
    mye=m[geo].merge(mye[KEY+cols],on=KEY,validate="one_to_one")
    if a.sender_state:mye=mye[mye.state_fine.eq(a.sender_state)]
    mye=mye.reset_index(drop=True);mal=mal.reset_index(drop=True)
    e=pd.read_parquet(a.baseline/"malignant_directed_contacts.parquet")
    e=e[e.final_lineage_b.eq("Myeloid")]
    if e.section_id_a.ne(e.section_id_b).any():raise ValueError("cross section edge")
    strict={}
    for s,u,v in e[["sample_id","cell_a","cell_b"]].itertuples(index=False,name=None):strict.setdefault((s,u),set()).add((s,v))
    lookup=dict(zip(mye[KEY].itertuples(index=False,name=None),mye.index))
    vals=mye[cols].to_numpy(float);rows=[]
    def summarize(ids):
        ids=list(ids)
        if not ids:return [0]+[np.nan]*len(cols)+[0]*len(cols)
        x=vals[ids];n=np.isfinite(x).sum(0)
        means=np.divide(np.nansum(x,axis=0),n,out=np.full(len(cols),np.nan),where=n>0)
        return [len(ids)]+list(means)+list(n)
    for sec,g in mal.groupby("section_id",observed=True):
        h=mye[mye.section_id.eq(sec)]
        if h.empty:tree=None
        else:tree=cKDTree(h[["x_um","y_um"]].to_numpy())
        hkeys=list(h[KEY].itertuples(index=False,name=None))
        for start in range(0,len(g),512):
            q=g.iloc[start:start+512]
            nearby=tree.query_ball_point(q[["x_um","y_um"]].to_numpy(),50) if tree is not None else [[] for _ in range(len(q))]
            for k,ids in zip(q[KEY].itertuples(index=False,name=None),nearby):
                s=strict.get(k,set())
                direct=[lookup[v] for v in s if v in lookup]
                non=[h.index[j] for j in ids if hkeys[j] not in s]
                rows.append((*k,*summarize(direct),*summarize(non)))
    names=KEY[:]
    for prefix in ["contact","noncontact"]:
        names += [prefix+"_n"]+[prefix+"_"+c for c in cols]+[prefix+"_valid_"+c for c in cols]
    out=mal.merge(pd.DataFrame(rows,columns=names),on=KEY,validate="one_to_one")
    a.out.mkdir(parents=True,exist_ok=False)
    out.to_parquet(a.out/"spatial_modules.local.parquet",index=False)
    out.groupby(["section_id","domain","state_fine"],observed=True).agg(n=("cell_id","size"),n_both=("contact_n",lambda s:int((s.gt(0)&out.loc[s.index,"noncontact_n"].gt(0)).sum()))).reset_index().to_csv(a.out/"spatial_support.csv",index=False)
if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in ["baseline","mal-scores","mye-scores","out"]:p.add_argument("--"+k,type=Path,required=True)
    p.add_argument("--sender-state");run(p.parse_args())
