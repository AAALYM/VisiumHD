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
# Phase4 cNMF spectra are genes x programs; transpose for program-wise gene ranking.
if set(m.gene).intersection(spec.index) and not set(m.gene).intersection(spec.columns):
    spec=spec.T
sets=[]
universe=set(m.gene)&set(spec.columns)
for name,r in spec.iterrows():sets.append(("cNMF",str(name),set(r.reindex(list(universe)).nlargest(50).index),universe))
qc=[("cNMF",len(spec),len(universe),"available" if universe else "no_common_genes")]
if a.de:
    de=pd.read_csv(a.de)
    # Prefer the matching leave-one-patient-out effect table; it has no inferential p-values.
    if "heldout" in de:
        holdout=str(pd.read_csv(a.network/"network_design.csv").iloc[0].holdout)
        de=de[de.heldout.astype(str).eq(holdout)]
    de_rows=len(de);de_genes=de.gene.nunique() if "gene" in de else 0
    if de_rows==0:
        qc.append(("DE_LOO",0,0,"no_fold_matched_DE"))
    if de_rows and {"contrast","gene","lfc"}.issubset(de.columns):
        universe=set(m.gene)&set(de.gene)
        for contrast,g in de.groupby("contrast",sort=True):
            # Directional top-50 lists are descriptive and avoid inventing significance for LOO effects.
            up=set(g.nlargest(50,"lfc").gene)&universe
            down=set(g.nsmallest(50,"lfc").gene)&universe
            sets.extend([("DE_LOO",str(contrast)+"|up",up,universe),("DE_LOO",str(contrast)+"|down",down,universe)])
        qc.append(("DE_LOO",de.contrast.nunique(),len(universe),"available" if de_rows else "no_fold_matched_DE"))
    elif de_rows and {"contrast","gene","pvalue","padj","log2FoldChange"}.issubset(de.columns):
        universe=set(m.gene)&set(de.loc[de.pvalue.notna(),"gene"])
        for contrast,g in de.groupby("contrast",sort=True):
            for direction,label in [(-1,"down"),(1,"up")]:
                sig=g[(g.padj<.05)&(g.log2FoldChange*direction>=.5)]
                sets.append(("DE",str(contrast)+"|"+label,set(sig.gene),universe))
        qc.append(("DE",de.contrast.nunique(),len(universe),"available"))
    elif de_rows:
        raise ValueError("DE input needs heldout LOO effects or a contrast-specific DE table")
if a.programs:
    pr=pd.read_csv(a.programs)
    for (name,source),g in pr.groupby(["program","source"]):sets.append(("literature",name+"|"+source,set(g.gene),set(m.gene)))
    qc.append(("literature",pr.program.nunique(),len(set(m.gene)&set(pr.gene)),"available"))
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
pd.DataFrame(qc,columns=["evidence_type","n_inputs","common_genes","status"]).to_csv(a.out/"crossvalidation_qc.csv",index=False)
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
