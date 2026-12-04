"""Descriptive state-level LR screen with actual spatial edges; no permutation P values."""
import argparse
from pathlib import Path
import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.spatial import cKDTree
KEY=["sample_id","cell_id"]
def run(a):
    mal=ad.read_h5ad(a.mal);mye=ad.read_h5ad(a.mye)
    common=mal.var_names.intersection(mye.var_names)
    def get(obj):
        x=sparse.csr_matrix(obj[:,common].X).astype(float);dep=np.asarray(obj.X.sum(1)).ravel()
        return x.multiply((1e4/np.maximum(dep,1))[:,None]).tocsr(),dep>0
    R,rv=get(mal);L,lv=get(mye)
    mm=mal.obs.reset_index(drop=True);yy=mye.obs.reset_index(drop=True)
    mk=pd.MultiIndex.from_frame(mm[KEY]);yk=pd.MultiIndex.from_frame(yy[KEY])
    if not mk.is_unique or not yk.is_unique:raise ValueError("duplicate cells")
    e=pd.read_parquet(a.baseline/"malignant_directed_contacts.parquet")
    e=e[e.final_lineage_b.eq("Myeloid")]
    i=mk.get_indexer(pd.MultiIndex.from_arrays([e.sample_id,e.cell_a]));j=yk.get_indexer(pd.MultiIndex.from_arrays([e.sample_id,e.cell_b]))
    if (i<0).any() or (j<0).any():raise ValueError("incomplete malignant/myeloid coverage")
    strict=set(zip(i,j))
    pairs=[(int(u),int(v),"contact") for u,v in strict if rv[u] and lv[v]]
    for sec,g in mm.groupby("section_id",observed=True):
        h=yy[yy.section_id.eq(sec)]
        if h.empty:continue
        tree=cKDTree(h[["x_um","y_um"]].to_numpy())
        for start in range(0,len(g),512):
            z=g.iloc[start:start+512]
            for u,ids in zip(z.index,tree.query_ball_point(z[["x_um","y_um"]].to_numpy(),50)):
                for t in ids:
                    v=h.index[t]
                    if (u,v) not in strict and rv[u] and lv[v]:pairs.append((u,v,"noncontact"))
    d=pd.DataFrame(pairs,columns=["r","s","geometry"])
    d["section_id"]=mm.section_id.iloc[d.r].to_numpy();d["domain"]=mm.domain.iloc[d.r].to_numpy()
    d["receiver_state"]=mm.state_fine.iloc[d.r].to_numpy();d["sender_state"]=yy.state_fine.iloc[d.s].to_numpy()
    lr=pd.read_csv(a.lr).drop_duplicates()
    if not set(lr["mode"]).issubset({"secreted","ECM","contact"}):raise ValueError("unknown LR mode")
    prepared=[]
    for l,r,mode in lr[["ligand","receptor","mode"]].itertuples(index=False,name=None):
        li=common.get_indexer(str(l).split("+"));ri=common.get_indexer(str(r).split("+"))
        if (li<0).any() or (ri<0).any():continue
        prepared.append((l,r,mode,li,ri))
    rows=[]
    for key,g in d.groupby(["section_id","domain","receiver_state","sender_state","geometry"],observed=True):
        u=g.r.to_numpy();v=g.s.to_numpy()
        ur=np.unique(u);us=np.unique(v)
        if len(ur)<a.min_cells or len(us)<a.min_cells:continue
        for l,r,mode,li,ri in prepared:
            if mode=="contact" and key[-1]!="contact":continue
            # minimum required subunit expression; all must be detected in the same cell.
            le=L[us][:,li].toarray().min(1);re=R[ur][:,ri].toarray().min(1)
            lp=(le>0).mean();rp=(re>0).mean()
            if lp<a.min_detect or rp<a.min_detect:continue
            # Unique-cell means avoid edge duplication; geometric opportunity recorded separately.
            rows.append((*key,l,r,mode,len(g),len(us),len(ur),lp,rp,float(le.mean()*re.mean())))
    a.out.mkdir(parents=True,exist_ok=False)
    cols=["section_id","domain","receiver_state","sender_state","geometry","ligand","receptor","mode","n_edges","n_sender","n_receiver","sender_detect","receiver_detect","score"]
    q=pd.DataFrame(rows,columns=cols);q.to_csv(a.out/"lr_patient_screen.csv",index=False)
    q.groupby(cols[1:8],observed=True).agg(n_patients=("section_id","nunique"),median_score=("score","median")).reset_index().to_csv(a.out/"lr_patient_support.csv",index=False)
if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in ["baseline","mal","mye","lr","out"]:p.add_argument("--"+k,type=Path,required=True)
    p.add_argument("--min-cells",type=int,default=10);p.add_argument("--min-detect",type=float,default=.1)
    run(p.parse_args())
