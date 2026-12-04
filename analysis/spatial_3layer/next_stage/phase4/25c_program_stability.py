"""Align independent training-fold spectra; report cosine and top-gene Jaccard."""
import argparse,itertools
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import linear_sum_assignment
from sklearn.metrics.pairwise import cosine_similarity
p=argparse.ArgumentParser();p.add_argument("--spectra",type=Path,nargs="+",required=True);p.add_argument("--out",type=Path,required=True);a=p.parse_args()
rows=[]
for p1,p2 in itertools.combinations(a.spectra,2):
    x=pd.read_csv(p1,index_col=0);y=pd.read_csv(p2,index_col=0);g=x.columns.intersection(y.columns)
    if len(g)<100:continue
    sim=cosine_similarity(x[g],y[g]);i,j=linear_sum_assignment(-sim)
    for u,v in zip(i,j):
        a1=set(x.loc[x.index[u],g].nlargest(50).index);a2=set(y.loc[y.index[v],g].nlargest(50).index)
        rows.append((p1.stem,p2.stem,x.index[u],y.index[v],len(g),sim[u,v],len(a1&a2)/len(a1|a2)))
pd.DataFrame(rows,columns=["run_a","run_b","program_a","program_b","shared_genes","cosine","top50_jaccard"]).to_csv(a.out,index=False)
