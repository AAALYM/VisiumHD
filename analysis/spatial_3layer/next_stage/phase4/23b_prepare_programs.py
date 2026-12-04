"""Build program long table from verified local GMT / author weights; provenance required."""
import argparse
from pathlib import Path
import pandas as pd
p=argparse.ArgumentParser()
p.add_argument("--gmt",type=Path)
p.add_argument("--weights",type=Path)
p.add_argument("--source",required=True,help="DOI, version or author repository commit")
p.add_argument("--lineage",choices=["Malignant","Myeloid","both"],required=True)
p.add_argument("--top",type=int,default=30)
p.add_argument("--out",type=Path,required=True)
a=p.parse_args()
if not (a.gmt or a.weights) or a.top<1: p.error("provide genuine GMT and/or gene x program weight table")
rows=[]
if a.gmt:
    for line in a.gmt.read_text(encoding="utf8").splitlines():
        v=line.split("\t")
        if len(v)<3:raise ValueError("invalid GMT record")
        rows.extend((v[0],g,a.source,a.lineage) for g in v[2:] if g)
if a.weights:
    w=pd.read_csv(a.weights,sep=None,engine="python",index_col=0)
    if not w.index.is_unique:raise ValueError("duplicate genes in weight table")
    for c in w:
        s=pd.to_numeric(w[c],errors="raise")
        rows.extend((str(c),str(g),a.source+";positive_top_"+str(a.top),a.lineage) for g in s[s>0].nlargest(a.top).index)
pd.DataFrame(rows,columns=["program","gene","source","lineage"]).drop_duplicates().to_csv(a.out,index=False)
