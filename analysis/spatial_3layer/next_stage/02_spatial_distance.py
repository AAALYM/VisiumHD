"""Descriptive same-domain 0-50 µm state distances; strict contacts excluded.
Distances are centroid distances; ring counts are not edge-corrected inference.
"""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
DEFAULT=Path(__file__).resolve().parents[1]/"outputs"/"next_stage"

def run(out):
    # Keep previous runs intact and record strict-contact distances separately.
    for name in ("state_distance_rings.csv", "anchors_with_noncontact.parquet",
                 "strict_myeloid_contact_distances.csv"):
        if (out / name).exists():
            raise FileExistsError(out / name)
    m=pd.read_parquet(out/"cell_metadata.parquet")
    a=pd.read_parquet(out/"malignant_anchors.parquet")
    e=pd.read_parquet(out/"malignant_directed_contacts.parquet")
    # A unique key includes sample_id, even if cell_id is reused.
    contact={}
    for s,u,v in e[["sample_id","cell_a","cell_b"]].itertuples(index=False,name=None):
        contact.setdefault((s,u),set()).add((s,v))
    rows=[]; anchor_rows=[]
    all_states=sorted(m.loc[m.final_lineage.eq("Myeloid"),"state_fine"].unique())
    bins=np.arange(0,51,5)
    for (sec,dom),g in m.groupby(["section_id","domain"],observed=True):
        mal=g.loc[g.final_lineage.eq("Malignant")].reset_index(drop=True)
        if mal.empty: continue
        neigh=g.reset_index(drop=True)
        xy=neigh[["x_um","y_um"]].to_numpy()
        tree=cKDTree(xy)
        xy0=mal[["x_um","y_um"]].to_numpy()
        n=len(mal); h=np.zeros((n,len(all_states),10),dtype=np.int32)
        nearest=np.full((n,len(all_states)),np.nan)
        states={s:i for i,s in enumerate(all_states)}
        keys=list(neigh[["sample_id","cell_id"]].itertuples(index=False,name=None))
        lin=neigh.final_lineage.to_numpy(); st=neigh.state_fine.to_numpy()
        for start in range(0,n,1000):
            lists=tree.query_ball_point(xy0[start:start+1000],r=50)
            for off,idx in enumerate(lists):
                i=start+off; k=(mal.at[i,"sample_id"],mal.at[i,"cell_id"])
                excluded=contact.get(k,set())|{k}
                idx=np.array([j for j in idx if keys[j] not in excluded],dtype=int)
                my=idx[lin[idx]=="Myeloid"]
                anchor_rows.append((k[0],k[1],len(idx),len(my)))
                if not len(my): continue
                d=np.linalg.norm(xy[my]-xy0[i],axis=1)
                for j,dist in zip(my,d):
                    si=states[st[j]]; bi=min(int(dist//5),9)
                    h[i,si,bi]+=1
                    if np.isnan(nearest[i,si]) or dist<nearest[i,si]: nearest[i,si]=dist
        for ms,idx in mal.groupby("state_fine",observed=True).indices.items():
            for si,ys in enumerate(all_states):
                ds=nearest[idx,si]; found=np.isfinite(ds)
                for bi in range(10):
                    rows.append((sec,dom,ms,ys,bins[bi],bins[bi+1],len(idx),
                                 int(h[idx,si,bi].sum()),int((h[idx,si,bi]>0).sum()),
                                 int(found.sum()),float(np.median(ds[found])) if found.any() else np.nan))
    cols=["section_id","domain","mal_state","mye_state","r_lo_um","r_hi_um","n_anchors","n_pairs","n_anchors_in_ring","n_nearest_detected","median_nearest_detected_um"]
    df=pd.DataFrame(rows,columns=cols)
    df["mean_ring_count"]=df.n_pairs/df.n_anchors
    df["nearest_detected_fraction"]=df.n_nearest_detected/df.n_anchors
    df["n_nearest_censored_at_50_um"] = df.n_anchors - df.n_nearest_detected
    df.to_csv(out/"state_distance_rings.csv",index=False)
    x=pd.DataFrame(anchor_rows,columns=["sample_id","cell_id","same_domain_noncontact_n","same_domain_noncontact_mye_n"])
    x["same_domain_noncontact_mye_fraction"]=x.same_domain_noncontact_mye_n/x.same_domain_noncontact_n.replace(0,np.nan)
    a.merge(x,on=["sample_id","cell_id"],validate="one_to_one",how="left").to_parquet(out/"anchors_with_noncontact.parquet",index=False)
    coords = m[["sample_id", "cell_id", "x_um", "y_um"]]
    strict = e.loc[e.final_lineage_b.eq("Myeloid")].copy()
    for side in ("a", "b"):
        strict = strict.merge(coords.rename(columns={"cell_id": f"cell_{side}",
            "x_um": f"x_{side}", "y_um": f"y_{side}"}), on=["sample_id", f"cell_{side}"],
            validate="many_to_one")
    strict["centroid_distance_um"] = np.hypot(strict.x_a - strict.x_b, strict.y_a - strict.y_b)
    strict["same_domain"] = strict.domain_a.eq(strict.domain_b)
    strict.groupby(["section_id_a", "domain_a", "state_fine_a", "state_fine_b", "same_domain"],
                   observed=True).agg(n_edges=("centroid_distance_um", "size"),
                   median_distance_um=("centroid_distance_um", "median")).reset_index().to_csv(
                       out / "strict_myeloid_contact_distances.csv", index=False)
    print("descriptive rings:",len(df),"; no significance tests")

if __name__=="__main__":
    p=argparse.ArgumentParser(); p.add_argument("--out",type=Path,default=DEFAULT)
    run(p.parse_args().out)
