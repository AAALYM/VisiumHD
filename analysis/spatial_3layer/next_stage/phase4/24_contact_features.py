"""Exact keyed geometry; count state-specific opportunities and shared lengths."""
import argparse
from pathlib import Path
import anndata as ad
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
KEY=["sample_id","cell_id"]
STATES=["LA_TAM","Proinflammatory","Proliferation","Hypoxia","IFN","PVM","Monocyte","Homeostatic_microglia","Other"]
def run(a):
    # ---- Load frozen metadata, anchors, and exact directed contact geometry ----
    m=pd.read_parquet(a.baseline/"cell_metadata.parquet")
    anchors=pd.read_parquet(a.baseline/"malignant_anchors.parquet")
    if m.duplicated(KEY).any() or anchors.duplicated(KEY).any(): raise ValueError("duplicate keys")
    e=pd.read_parquet(a.baseline/"malignant_directed_contacts.parquet")
    e=e.rename(columns={"cell_a":"cell_id","cell_b":"neighbor"})
    g=pd.read_parquet(a.base/"layer2_contact_edges.parquet")
    g=g[g.contact_tier.eq("strict_edge")]
    parts=[]
    for u,v in [("a","b"),("b","a")]:
        parts.append(g[["sample_id",f"cell_{u}",f"cell_{v}","shared_border_um",f"perimeter_um_{u}"]].rename(columns={f"cell_{u}":"cell_id",f"cell_{v}":"neighbor",f"perimeter_um_{u}":"perimeter_um"}))
    geom=pd.concat(parts).drop_duplicates()
    e=e.merge(geom,on=KEY+["neighbor"],how="left",validate="one_to_one")
    if e.shared_border_um.isna().any() or (e.shared_border_um<=0).any(): raise ValueError("invalid contact geometry")
    e["mye_state"]=e.state_fine_b.where(e.state_fine_b.isin(STATES[:-1]),"Other")
    e["myeloid"]=e.final_lineage_b.eq("Myeloid")
    groups=e.groupby(KEY,observed=True)
    t=groups.agg(n_strict=("neighbor","size"),n_mye=("myeloid","sum"),shared_um=("shared_border_um","sum"),perimeter_um=("perimeter_um","first"))
    for st in STATES:
        q=e[e.myeloid&e.mye_state.eq(st)].groupby(KEY,observed=True)
        t["count_"+st]=q.size()
        t["length_"+st]=q.shared_border_um.sum()
    t=t.fillna(0).reset_index()
    f=anchors.merge(t,on=KEY,how="left",validate="one_to_one")
    # ---- Add the selected nearest-Hypoxia spatial distance covariate ----
    # Use the selected on-disk definition: Euclidean distance to the nearest
    # malignant Hypoxia_Stress anchor within the same section; retain NA if none exist.
    hypoxia_distance=[]
    for sec,z in f.groupby("section_id",observed=True,sort=False):
        hyp=z[z.state_fine.eq("Hypoxia_Stress")][["x_um","y_um"]].to_numpy(float)
        query=z[["x_um","y_um"]].to_numpy(float)
        if len(hyp):
            distance=cKDTree(hyp).query(query,k=1)[0]
        else:
            distance=np.full(len(z),np.nan)
        hypoxia_distance.append(z[KEY].assign(nearest_hypoxia_um=distance))
    f=f.merge(pd.concat(hypoxia_distance,ignore_index=True),on=KEY,validate="one_to_one")
    ncols=["n_strict","n_mye","shared_um"]+["count_"+s for s in STATES]+["length_"+s for s in STATES]
    f[ncols]=f[ncols].fillna(0)
    if not np.array_equal(f.n_strict.to_numpy(),f.n_neighbors.to_numpy()) or not np.array_equal(f.n_mye.to_numpy(),f.n_Myeloid.to_numpy()): raise ValueError("frozen contact counts mismatch")
    f["total_contact"]=f.n_mye/f.n_strict.replace(0,np.nan)
    f["total_shared_fraction"]=f[["length_"+s for s in STATES]].sum(1)/f.shared_um.replace(0,np.nan)
    for st in STATES:
        f["share_"+st]=f["count_"+st]/f.n_mye.replace(0,np.nan)
        f["all_neighbor_"+st]=f["count_"+st]/f.n_strict.replace(0,np.nan)
        f["shared_fraction_"+st]=f["length_"+st]/f.shared_um.replace(0,np.nan)
        f["perimeter_fraction_"+st]=f["length_"+st]/f.perimeter_um.replace(0,np.nan)
    # ---- Count same-section noncontact neighbors within the selected radius ----
    strict={}
    for s,u,v in e[KEY+["neighbor"]].itertuples(index=False,name=None): strict.setdefault((s,u),set()).add((s,v))
    rows=[]
    for sec,z in m.groupby("section_id",observed=True):
        z=z.reset_index(drop=True);xy=z[["x_um","y_um"]].to_numpy();tree=cKDTree(xy)
        kk=list(z[KEY].itertuples(index=False,name=None))
        lin=z.final_lineage.to_numpy(); st=z.state_fine.where(z.state_fine.isin(STATES[:-1]),"Other").to_numpy()
        mal=z[z.final_lineage.eq("Malignant")]
        for start in range(0,len(mal),512):
            q=mal.iloc[start:start+512]
            for key,ids in zip(q[KEY].itertuples(index=False,name=None),tree.query_ball_point(q[["x_um","y_um"]].to_numpy(),50)):
                excl=strict.get(key,set())|{key}; idx=np.asarray([j for j in ids if kk[j] not in excl],dtype=int)
                mi=idx[lin[idx]=="Myeloid"]
                rows.append((*key,len(idx),len(mi),*[int(np.sum(st[mi]==s)) for s in STATES]))
    n=pd.DataFrame(rows,columns=KEY+["noncontact_n","noncontact_mye_n"]+["noncontact_count_"+s for s in STATES])
    f=f.merge(n,on=KEY,validate="one_to_one")
    for st in STATES: f["noncontact_"+st]=f["noncontact_count_"+st]/f.noncontact_n.replace(0,np.nan)
    f["noncontact_total"]=f.noncontact_mye_n/f.noncontact_n.replace(0,np.nan)
    # ---- Join depth, tissue area, and write coverage summaries ----
    obj=ad.read_h5ad(a.matrix,backed="r")
    obs=obj.obs[KEY+["umi","n_bins"]].reset_index(drop=True);obj.file.close()
    f=f.merge(obs,on=KEY,validate="one_to_one")
    # Area from whole owned grid, not retained interior.
    areas=[]
    for sample in f.sample_id.unique():
        p=a.base/f"bin_to_cell_grid_{sample}.parquet"
        grid=pd.read_parquet(p,columns=["cell_id"])
        areas.append(grid[grid.cell_id.gt(0)].groupby("cell_id").size().mul(4).rename("cell_area").reset_index().assign(sample_id=sample))
    f=f.merge(pd.concat(areas),on=KEY,how="left",validate="one_to_one")
    if f.cell_area.isna().any(): raise ValueError("missing area")
    a.out.mkdir(parents=True,exist_ok=False)
    f.to_parquet(a.out/"contact_features.local.parquet",index=False)
    f.groupby(["section_id","domain","state_fine"],observed=True).agg(n=("cell_id","size"),n_mye_contact=("n_mye",lambda v:int((v>0).sum())),mean_total_contact=("total_contact","mean")).reset_index().to_csv(a.out/"contact_coverage.csv",index=False)
if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in ["baseline","base","matrix","out"]: p.add_argument("--"+k,type=Path,required=True)
    run(p.parse_args())
