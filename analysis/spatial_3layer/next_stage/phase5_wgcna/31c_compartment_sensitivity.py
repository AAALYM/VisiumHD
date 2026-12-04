"""Paired scores on common cell keys; patient-level descriptive correlation and mean shift."""
import argparse
from pathlib import Path
import pandas as pd
import numpy as np
p=argparse.ArgumentParser();p.add_argument("--reference",type=Path,required=True);p.add_argument("--other",type=Path,nargs="+",required=True);p.add_argument("--out",type=Path,required=True);a=p.parse_args()
key=["sample_id","cell_id","section_id"]
r=pd.read_parquet(a.reference);cols=[c for c in r if c.startswith("MP_WGCNA_")]
rows=[]
for path in a.other:
    s=pd.read_parquet(path);v=r[key+cols+["umi"]].merge(s[key+cols+["umi"]],on=key,validate="one_to_one",suffixes=("_ref","_alt"))
    for sec,z in v.groupby("section_id",observed=True):
        for c in cols:
            u=z[[c+"_ref",c+"_alt","umi_ref","umi_alt"]].dropna()
            if len(u)<30:continue
            rows.append((str(path.parent.name),sec,c,len(u),u.iloc[:,0].corr(u.iloc[:,1],method="spearman"),float((u.iloc[:,1]-u.iloc[:,0]).mean()),float(u.umi_ref.median()),float(u.umi_alt.median())))
pd.DataFrame(rows,columns=["compartment","section_id","module","n_common","rho","mean_score_shift","median_umi_reference","median_umi_alternative"]).to_csv(a.out,index=False)
