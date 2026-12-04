"""Audited evidence-based ranking; incomplete evidence remains unranked."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
p=argparse.ArgumentParser();p.add_argument("--evidence",type=Path,required=True);p.add_argument("--out",type=Path,required=True);a=p.parse_args()
d=pd.read_csv(a.evidence)
cols=["interior_robustness","patient_consistency","state_specificity","L1_adjusted","LR_support","novelty","feasibility"]
w=np.array([.2,.2,.15,.15,.15,.1,.05])
if not set(["candidate","evidence_source","known_control"]+cols).issubset(d):raise ValueError("missing audited evidence columns")
x=d[cols].apply(pd.to_numeric,errors="raise")
if ((x<0)|(x>1)).any().any():raise ValueError("scores must be 0..1")
ok=x.notna().all(1)&d.evidence_source.notna()&~d.known_control.astype(str).str.lower().isin(["true","1","yes"])
d["score"]=np.nan;d.loc[ok,"score"]=x.loc[ok].to_numpy()@w
rng=np.random.default_rng(20261204);weights=rng.dirichlet(w*50,size=1000)
if ok.any():
    scores=x.loc[ok].to_numpy()@weights.T
    rank=np.argsort(np.argsort(-scores,axis=0),axis=0)+1
    d.loc[ok,"median_rank"]=np.median(rank,axis=1);d.loc[ok,"top5_fraction"]=(rank<=5).mean(1)
d.sort_values("score",ascending=False,na_position="last").to_csv(a.out,index=False)
