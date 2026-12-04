"""Fold-matched cNMF, DE and literature overlap; within-patient score correlations."""
import argparse
from pathlib import Path
import pandas as pd
import numpy as np
from scipy.stats import hypergeom
from statsmodels.stats.multitest import multipletests
p=argparse.ArgumentParser()
for k in ["network","spectra","out","de","programs","module-scores","cnmf-scores"]:p.add_argument("--"+k,type=Path,required=k in ["network","spectra","out"])
a=p.parse_args()
a.out.mkdir(parents=True,exist_ok=False)
m=pd.read_csv(a.network/"membership.csv");h=pd.read_csv(a.network/"hubs.csv");spec=pd.read_csv(a.spectra,index_col=0)
sets=[]
universe=set(m.gene)&set(spec.columns)
for name,r in spec.iterrows():sets.append(("cNMF",str(name),set(r.reindex(list(universe)).nlargest(50).index),universe))
if a.de:
    de=pd.read_csv(a.de)
    if "contrast" in de and de.contrast.nunique()!=1:raise ValueError("one contrast at a time")
    u=set(m.gene)&set(de.loc[de.pvalue.notna(),"gene"])
    for direction in [-1,1]:
        g=de[(de.padj<.05)&(de.log2FoldChange*direction>=.5)]
        sets.append(("DE",str(direction),set(g.gene),u))
if a.programs:
    pr=pd.read_csv(a.programs)
    for (name,source),g in pr.groupby(["program","source"]):sets.append(("literature",name+"|"+source,set(g.gene),set(m.gene)))
rows=[]
for mod,g in h.groupby("module"):
    for kind,name,q,u in sets:
        for mode,mg in [("full",set(g.gene)),("top50",set(g.nlargest(50,"kME").gene))]:
            x=mg&u;y=q&u;k=len(x&y)
            if not len(x) or not len(y):continue
            rows.append((mod,kind,name,mode,len(u),len(x),len(y),k,k/len(x|y),hypergeom.sf(k-1,len(u),len(x),len(y))))
df=pd.DataFrame(rows,columns=["module","type","program","mode","universe","n_module","n_program","overlap","jaccard","p"])
if len(df):df["fdr"]=multipletests(df.p,method="fdr_bh")[1]
df.to_csv(a.out/"gene_overlap.csv",index=False)
if a.module_scores and a.cnmf_scores:
    x=pd.read_parquet(a.module_scores);y=pd.read_parquet(a.cnmf_scores)
    key=["sample_id","cell_id","section_id"];u=[c for c in x if c.startswith("MP_WGCNA_")];v=[c for c in y if c.startswith("MP_")]
    z=x[key+u].merge(y[key+v],on=key,validate="one_to_one")
    r=[]
    for sec,g in z.groupby("section_id",observed=True):
        for i in u:
            for j in v:
                h=g[[i,j]].dropna()
                if len(h)>=30:r.append((sec,i,j,len(h),h[i].corr(h[j],method="spearman")))
    pd.DataFrame(r,columns=["section_id","module","program","n_cells","rho"]).to_csv(a.out/"score_correlation.csv",index=False)
