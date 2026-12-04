"""Recompute ownership and face geometry after one native-grid expansion."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.ndimage import shift

CARDINAL=((1,0),(-1,0),(0,1),(0,-1))


def faces(owners, cell_codes, section_codes, focal):
    """Classify only pure malignant and pure myeloid faces within one section."""
    r,c=np.nonzero(focal[owners])
    u=owners[r,c]
    marks=np.zeros(len(r),np.uint8)
    for direction in CARDINAL:
        v=shift(owners,direction,order=0,prefilter=False)[r,c]
        diff=(v>0)&(v!=u)
        good=diff&(section_codes[u]==section_codes[v])&(cell_codes[v]>0)
        marks[good] |= cell_codes[v[good]].astype(np.uint8)
        marks[diff&~good] |= 8
    return pd.DataFrame({"cell_id":u,"face":np.select([marks==1,marks==2,marks==0],
        ["malignant","myeloid","no_facing"],default="ambiguous")})


def run(a):
    atlas=pd.read_parquet(a.baseline/"cell_metadata.parquet")
    rows=[]
    for sample,m in atlas.groupby("sample_id",observed=True):
        grid=pd.read_parquet(a.source/f"bin_to_cell_grid_{sample}.parquet",
            columns=["array_row","array_col","cell_id"])
        r,c=grid.array_row.to_numpy(),grid.array_col.to_numpy()
        image=np.zeros((r.max()+2,c.max()+2),np.int32)
        # The grid encodes unowned native bins as -1, while the mask uses zero.
        image[r,c]=grid.cell_id.clip(lower=0)
        allowed=np.zeros(image.shape,bool)
        allowed[r,c]=True
        size=int(max(image.max(),m.cell_id.max()))+1
        kind=np.zeros(size,np.int8); sec=np.full(size,-1,np.int8)
        kind[m.cell_id]=np.where(m.final_lineage.eq("Malignant"),1,np.where(m.final_lineage.eq("Myeloid"),2,4))
        sec[m.cell_id]=pd.factorize(m.section_id)[0]
        sites=m[m.final_lineage.eq("Malignant")&m.state_fine.eq("Proliferation")&
                 m.domain.isin(["D4_ProliferativeCore","D6_FibroticECM"])]
        focal=np.zeros(size,bool); focal[sites.cell_id]=True
        candidate=np.zeros(image.shape,np.int32)
        conflict=np.zeros(image.shape,bool)
        for step in CARDINAL:
            donor=shift(image,step,order=0,prefilter=False)
            hit=(image==0)&(donor>0)&allowed
            conflict |= hit&(candidate>0)&(candidate!=donor)
            candidate[hit & (candidate==0)]=donor[hit & (candidate==0)]
        expanded=image.copy()
        take=(candidate>0)&~conflict
        expanded[take]=candidate[take]
        # Ambiguous expansion pixels keep an explicit unresolved sentinel at the new edge.
        expanded[conflict]=size
        focal=np.r_[focal,False]; kind=np.r_[kind,0]; sec=np.r_[sec,-1]
        for rule,mask in [("frozen",image),("exclusive_2um_expansion",expanded)]:
            d=faces(mask,kind,sec,focal).merge(sites[["cell_id","section_id","domain"]],
                                               on="cell_id",validate="many_to_one")
            for key,x in d.groupby(["section_id","domain"],observed=True):
                s=x[x.face.isin(["malignant","myeloid"])].groupby("cell_id").face.nunique()
                for face,y in x.groupby("face",observed=True):
                    rows.append((sample,*key,rule,face,len(y),y.cell_id.nunique(),int(s.eq(2).sum()),int(take.sum()),int(conflict.sum())))
    pd.DataFrame(rows,columns=["sample_id","section_id","domain","mask","face","n_bins","anchors",
        "dual_face_anchors","new_owned_grid_total","conflicts_grid_total"]).to_csv(a.out,index=False)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("baseline","source","out"):
        p.add_argument("--"+k,type=Path,required=True)
    run(p.parse_args())
