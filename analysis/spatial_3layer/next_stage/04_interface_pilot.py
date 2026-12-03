"""2 µm grid pilot: exclusive owner bins facing malignant or myeloid.
No gene-specific RNA inference. A bin facing both classes is ambiguous.
Only 4-connected neighbouring bins within the same section are used.
"""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
DEFAULT=Path(__file__).resolve().parents[1]/"outputs"/"next_stage"

def run(a):
    m=pd.read_parquet(a.out/"cell_metadata.parquet",columns=["sample_id","cell_id","section_id","domain","final_lineage","state_fine"])
    grid=pd.read_parquet(a.grid,columns=["sample_id","cell_id","array_row","array_col","in_nucleus","total_umi"])
    if grid.sample_id.nunique()!=1: raise ValueError("one sample grid at a time")
    sample=str(grid.sample_id.iloc[0])
    if grid.duplicated(["array_row","array_col"]).any(): raise ValueError("duplicate grid coordinates")
    owned=grid.loc[grid.cell_id.gt(0)].merge(m,on=["sample_id","cell_id"],how="inner",validate="many_to_one")
    if owned.empty: raise ValueError("grid/atlas keys do not match")
    mal=owned.loc[owned.final_lineage.eq("Malignant")].copy()
    key=["array_row","array_col"]
    mal=mal.reset_index(drop=True)
    mal["bin_index"]=np.arange(len(mal))
    flags=np.zeros(len(mal),dtype=np.uint8)
    # Directions from a malignant-owned bin to each neighbouring owned bin.
    targets=owned[key+["cell_id","section_id","final_lineage"]].rename(columns={"cell_id":"other_cell","section_id":"other_section","final_lineage":"other_lineage"})
    for dr,dc in [(1,0),(-1,0),(0,1),(0,-1)]:
        x=mal[key+["bin_index","cell_id","section_id"]].copy()
        x["array_row"]=x.array_row.astype(np.int32)+dr
        x["array_col"]=x.array_col.astype(np.int32)+dc
        x=x.merge(targets,on=key,how="inner",validate="one_to_one")
        x=x.loc[x.cell_id.ne(x.other_cell)&x.section_id.eq(x.other_section)]
        code=np.select([x.other_lineage.eq("Malignant"),x.other_lineage.eq("Myeloid")],[1,2],default=4).astype(np.uint8)
        np.bitwise_or.at(flags,x.bin_index.to_numpy(),code)
    mal["face"]=np.select([flags==1,flags==2,flags==0],["Mal_only","Mye_only","No_known_boundary"],default="Mixed_or_other")
    mal["nuclear_bin"]=mal.in_nucleus.astype(bool)
    cols=["sample_id","section_id","domain","state_fine","cell_id","face","nuclear_bin"]
    summary=mal.groupby(cols,observed=True).agg(n_bins=("total_umi","size"),total_umi=("total_umi","sum"),n_detected_bins=("total_umi",lambda x:int((x>0).sum()))).reset_index()
    summary.to_parquet(a.out/f"interface_pilot_{sample}.parquet",index=False)
    non=summary.loc[~summary.nuclear_bin & summary.face.isin(["Mal_only","Mye_only"])]
    wide=non.pivot_table(index=["section_id","domain","state_fine","cell_id"],columns="face",values=["n_bins","total_umi"],aggfunc="sum",fill_value=0)
    for col in [("n_bins","Mal_only"),("n_bins","Mye_only"),("total_umi","Mal_only"),("total_umi","Mye_only")]:
        if col not in wide: wide[col]=0
    wide=wide.loc[(wide[("n_bins","Mal_only")]>0)&(wide[("n_bins","Mye_only")]>0)]
    wide.columns=["_".join(c) for c in wide.columns]
    wide.reset_index().to_csv(a.out/f"interface_paired_coverage_{sample}.csv",index=False)
    print(sample,"owned bins",len(owned),"paired nonnuclear anchors",len(wide))

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--grid",type=Path,required=True);p.add_argument("--out",type=Path,default=DEFAULT)
    run(p.parse_args())
