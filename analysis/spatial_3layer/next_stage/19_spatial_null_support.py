"""Audit stricter block exchangeability without emitting unsupported spatial P-values."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.spatial import ConvexHull, cKDTree


def run(a):
    """Check interior geometry and lineage occupancy at the frozen spatial scales."""
    columns=["section_id","domain","final_lineage","state_fine","x_um","y_um"]
    meta=pd.read_parquet(a.baseline/"cell_metadata.parquet",columns=columns)
    records=[]
    for section,d in meta.groupby("section_id",observed=True):
        xy=d[["x_um","y_um"]].to_numpy()
        hull=ConvexHull(xy)
        # The convex hull only supplies a necessary outer-edge condition; holes remain unknown.
        hull_dist=-(xy@hull.equations[:,:2].T+hull.equations[:,2]).max(axis=1)
        for domain in ("D4_ProliferativeCore","D6_FibroticECM"):
            inside=d.domain.eq(domain).to_numpy()
            if not inside.any(): continue
            focal=d.loc[inside].copy()
            domain_dist=cKDTree(xy[~inside]).query(xy[inside])[0]
            focal["interior"]=(hull_dist[inside]>50)&(domain_dist>50)
            x=focal[["x_um","y_um"]].to_numpy()
            tiles=np.floor(x/50).astype(int)
            slots=np.floor((x-tiles*50)/5).astype(int)
            focal["tile_x"],focal["tile_y"]=tiles.T
            focal["slot"]=slots[:,0]*10+slots[:,1]
            sig={}
            for key,z in focal.groupby(["tile_x","tile_y"],observed=True):
                if not z.interior.all(): continue
                signature=tuple(z.groupby(["slot","final_lineage"],observed=True).size().items())
                sig.setdefault(signature,[]).append(z)
            my=focal.final_lineage.eq("Myeloid")
            external=sum(len(v) for v in sig.values() if len(v)>1)
            covered=sum(int(z.final_lineage.eq("Myeloid").sum()) for v in sig.values() if len(v)>1 for z in v)
            mobile=sum(int(z.final_lineage.eq("Myeloid").sum()) for v in sig.values() if len(v)>1
                       and pd.concat(v).query("final_lineage=='Myeloid'").state_fine.nunique()>1 for z in v)
            records.append((section,domain,int(my.sum()),int((my&focal.interior).sum()),external,covered,mobile,0,"BLOCKED"))
    pd.DataFrame(records,columns=["section_id","domain","myeloid_total","myeloid_interior","matched_tiles",
        "matched_myeloid","potentially_mobile_myeloid","valid_randomizations","status"]).to_csv(a.out,index=False)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--baseline",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    run(p.parse_args())
