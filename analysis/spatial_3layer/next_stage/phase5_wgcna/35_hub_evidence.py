"""Integrate module membership and selected spatial LR + receiver DE; no causal ranking."""
import argparse
from pathlib import Path
import pandas as pd
p=argparse.ArgumentParser()
for k in ["mal-network","mye-network","lr","de","out"]:p.add_argument("--"+k,type=Path,required=True)
a=p.parse_args()
mal=pd.read_csv(a.mal_network/"hubs.csv").set_index("gene")
mye=pd.read_csv(a.mye_network/"hubs.csv").set_index("gene")
lr=pd.read_csv(a.lr);de=pd.read_csv(a.de)
if "contrast" in de and de.contrast.nunique()!=1:raise ValueError("one receiver contrast")
if de.gene.duplicated().any() or not mal.index.is_unique or not mye.index.is_unique:raise ValueError("duplicate gene")
if "n_patients" not in lr:raise ValueError("patient LR support required")
de=de.set_index("gene")
rows=[]
for _,v in lr[lr.n_patients.ge(3)].iterrows():
    for l in str(v.ligand).split("+"):
        for r in str(v.receptor).split("+"):
            if l not in mye.index or r not in mal.index:continue
            z=v.to_dict();z.update(ligand_subunit=l,receptor_subunit=r,sender_module=mye.loc[l,"module"],receiver_module=mal.loc[r,"module"],ligand_kME=mye.loc[l,"kME"],receptor_kME=mal.loc[r,"kME"],ligand_kWithin=mye.loc[l,"kWithin"],receptor_kWithin=mal.loc[r,"kWithin"],receptor_lfc=de.loc[r,"log2FoldChange"] if r in de.index else None,receptor_fdr=de.loc[r,"padj"] if r in de.index else None)
            rows.append(z)
pd.DataFrame(rows).to_csv(a.out,index=False)
