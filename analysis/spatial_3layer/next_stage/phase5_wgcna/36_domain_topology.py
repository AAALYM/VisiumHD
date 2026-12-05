"""Exploratory matched per-patient domain module connectivity comparison using signed Pearson adjacency; not a pooled test."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import linear_sum_assignment
p=argparse.ArgumentParser()
for k in ["metacells","network","out"]:p.add_argument("--"+k,type=Path,required=True)
p.add_argument("--domain-a",default="D4_ProliferativeCore");p.add_argument("--domain-b",default="D6_FibroticECM");p.add_argument("--purity",type=float,default=.8);p.add_argument("--min-mc",type=int,default=30);a=p.parse_args()
x=pd.read_csv(a.metacells/"metacell_logexpr.local.csv.gz",index_col=0)
md=pd.read_csv(a.metacells/"metacell_metadata.local.csv")
mem=pd.read_csv(a.network/"membership.csv");ds=pd.read_csv(a.network/"network_design.csv").iloc[0]
# The frozen network may be lineage-wide; domain purity is enforced on the compared metacells below.
rows=[];qc=[]
for sec,g in md[md.domain_purity.ge(a.purity)].groupby("section_id"):
    u=g[g.domain_major.eq(a.domain_a)];v=g[g.domain_major.eq(a.domain_b)]
    if min(len(u),len(v))<a.min_mc:
        qc.append((sec,len(u),len(v),0,np.nan,"BLOCKED"));continue
    # Match the smaller domain cohort to the larger cohort on log UMI without an arbitrary caliper.
    cost=np.abs(np.log1p(u.umi.to_numpy())[:,None]-np.log1p(v.umi.to_numpy())[None,:])
    i,j=linear_sum_assignment(cost)
    qc.append((sec,len(u),len(v),len(i),float(np.median(cost[i,j])) if len(i) else np.nan,"ok" if len(i)>=a.min_mc else "BLOCKED"))
    if len(i)<a.min_mc:continue
    for mod,h in mem[mem.module.ne(0)].groupby("module"):
        genes=x.columns.intersection(h.gene)
        z=x.loc[u.metacell.iloc[i],genes];w=x.loc[v.metacell.iloc[j],genes]
        keep=(z.std()>0)&(w.std()>0);z=z.loc[:,keep];w=w.loc[:,keep]
        if z.shape[1]<10:continue
        def strength(t):
            c=np.corrcoef(t.to_numpy(),rowvar=False)
            c=((1+np.clip(c,-1,1))/2)**float(ds.power)
            return (c.sum(1)-np.diag(c))/(len(c)-1)
        b1,b2=strength(z),strength(w)
        rows.append((sec,mod,len(i),z.shape[1],float(b1.mean()),float(b2.mean()),float((b2-b1).mean()),pd.Series(b1).corr(pd.Series(b2),method="spearman")))
a.out.mkdir(parents=True,exist_ok=False)
pd.DataFrame(rows,columns=["section_id","module","matched_mc_per_domain","genes","mean_strength_A","mean_strength_B","delta_B_minus_A","connectivity_rho"]).to_csv(a.out/"domain_topology.csv",index=False)
pd.DataFrame(qc,columns=["section_id","n_A","n_B","matched","median_log_umi_gap","status"]).to_csv(a.out/"domain_support.csv",index=False)
