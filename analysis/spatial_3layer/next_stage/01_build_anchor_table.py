"""Build keyed cell/anchor metadata, domain composition and directed strict-edge counts."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd

DEFAULT = Path(__file__).resolve().parents[1] / "outputs"
KEY = ["sample_id", "cell_id"]

def checked(df, name):
    if df[KEY].isna().any().any() or df.duplicated(KEY).any():
        raise ValueError(f"{name}: missing or duplicated cell keys")
    return df

def run(a):
    out = a.out
    out.mkdir(parents=True, exist_ok=False)
    # Preserve the Part 1 state definitions and all continuous myeloid evidence.
    import pyarrow.parquet as pq
    atlas_cols = pq.ParquetFile(a.atlas).schema_arrow.names
    scores = [name for name in atlas_cols if name.startswith("part1_mye_z_")]
    meta = checked(pd.read_parquet(a.atlas, columns=KEY+[
        "section_id", "final_lineage", "state_fine", "state_de"
    ]+scores), "atlas")
    dom = checked(pd.read_parquet(a.domains, columns=KEY+["section_id","x_um","y_um",a.domain_col]), "domains")
    dom = dom.rename(columns={"section_id":"domain_section",a.domain_col:"domain"})
    m = meta.merge(dom,on=KEY,how="outer",validate="one_to_one",indicator=True)
    if not m["_merge"].eq("both").all() or not m.section_id.eq(m.domain_section).all():
        raise ValueError("atlas/domain key or section mismatch")
    m = m.drop(columns=["_merge","domain_section"])
    if m[["section_id","domain","final_lineage","x_um","y_um"]].isna().any().any():
        raise ValueError("missing domain/lineage/coordinates")
    if not np.isfinite(m[["x_um","y_um"]].to_numpy()).all():
        raise ValueError("nonfinite coordinates")
    m["state_fine"] = m.state_fine.astype("string").fillna("Unresolved")
    m["section_id"] = m.section_id.astype(str)
    if a.patient_map:
        p = pd.read_csv(a.patient_map,dtype=str)
        if p.section_id.duplicated().any() or p[["section_id","patient_id"]].isna().any().any():
            raise ValueError("invalid patient map")
        m = m.merge(p[["section_id","patient_id"]],on="section_id",how="left",validate="many_to_one")
        if m.patient_id.isna().any(): raise ValueError("incomplete patient map")
    # Complete section/domain/state grid, including observed zero counts.
    states = m[["final_lineage","state_fine"]].drop_duplicates()
    domains = m[["section_id","domain"]].drop_duplicates()
    k = ["section_id","domain","final_lineage","state_fine"]
    n = m.groupby(k,observed=True).size().rename("n").reset_index()
    c = domains.merge(states,how="cross").merge(n,on=k,how="left")
    c["n"] = c.n.fillna(0).astype(int)
    c["domain_n"] = c.groupby(k[:2]).n.transform("sum")
    c["lineage_n"] = c.groupby(k[:3]).n.transform("sum")
    c["fraction_domain"] = c.n / c.domain_n
    c["fraction_lineage"] = c.n / c.lineage_n.replace(0,np.nan)
    bg = m.groupby(["section_id","final_lineage","state_fine"],observed=True).size().rename("bg_n").reset_index()
    c = c.merge(bg,how="left",on=["section_id","final_lineage","state_fine"])
    c["bg_n"] = c.bg_n.fillna(0)
    c["bg_fraction"] = c.bg_n / c.section_id.map(m.section_id.value_counts())
    c["oe"] = c.fraction_domain / c.bg_fraction.replace(0,np.nan)
    c.to_csv(out/"domain_state_composition.csv",index=False)
    e = pd.read_parquet(a.edges,columns=["sample_id","cell_a","cell_b","contact_tier"])
    e = e.loc[e.contact_tier.eq("strict_edge"),["sample_id","cell_a","cell_b"]].copy()
    u,v = e.cell_a.copy(),e.cell_b.copy()
    e["cell_a"],e["cell_b"] = np.minimum(u,v),np.maximum(u,v)
    e = e.loc[e.cell_a.ne(e.cell_b)].drop_duplicates()
    rev = e.rename(columns={"cell_a":"cell_b","cell_b":"cell_a"})
    e = pd.concat([e,rev],ignore_index=True)
    fields=["section_id","domain","final_lineage","state_fine"]
    for endpoint in ("a","b"):
        cols = {f:f"{f}_{endpoint}" for f in fields}
        e = e.merge(m[KEY+fields].rename(columns={"cell_id":f"cell_{endpoint}",**cols}),
                    on=["sample_id",f"cell_{endpoint}"],how="left",validate="many_to_one")
    missing = e.section_id_a.isna() | e.section_id_b.isna()
    cross = (~missing) & e.section_id_a.ne(e.section_id_b)
    pd.DataFrame({"strict_directed_edges":[len(e)],"unmatched":[int(missing.sum())],
                  "cross_section":[int(cross.sum())]}).to_csv(out/"edge_qc.csv",index=False)
    if cross.any(): raise ValueError("cross-section strict edges")
    e = e.loc[~missing & e.final_lineage_a.eq("Malignant")].copy()
    e.to_parquet(out/"malignant_directed_contacts.parquet",index=False)
    g = e.groupby(["sample_id","cell_a"],observed=True)
    counts = g.size().rename("n_neighbors").to_frame()
    for label in ["Malignant","Myeloid"]:
        counts[f"n_{label}"] = e.final_lineage_b.eq(label).groupby([e.sample_id,e.cell_a]).sum()
    counts = counts.reset_index().rename(columns={"cell_a":"cell_id"})
    anchors = m.loc[m.final_lineage.eq("Malignant")].merge(counts,on=KEY,how="left",validate="one_to_one")
    ncols=["n_neighbors","n_Malignant","n_Myeloid"]
    anchors[ncols] = anchors[ncols].fillna(0).astype(int)
    anchors["mye_neighbor_fraction"] = anchors.n_Myeloid / anchors.n_neighbors.replace(0,np.nan)
    anchors["contact_group"] = np.select([
        anchors.n_neighbors.eq(0),
        anchors.n_neighbors.eq(anchors.n_Malignant),
        anchors.mye_neighbor_fraction.ge(a.high),
        anchors.n_Myeloid.gt(0)],
        ["No_contact","Mal_only","Mye_high","Mye_low"],default="Other")
    anchors.to_parquet(out/"malignant_anchors.parquet",index=False)
    e.groupby(["section_id_a","domain_a","state_fine_a","final_lineage_b","state_fine_b"],observed=True).size().rename("n_directed_edges").reset_index().to_csv(out/"contact_state_counts.csv",index=False)
    anchors.groupby(["section_id","domain","state_fine","contact_group"],observed=True).size().rename("n_cells").reset_index().to_csv(out/"anchor_group_counts.csv",index=False)
    m.to_parquet(out/"cell_metadata.parquet",index=False)
    print("domains:",m.domain.value_counts().to_dict(),"anchors:",len(anchors),"output:",out)

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--atlas",type=Path,default=DEFAULT/"part1_cell_atlas/part1_cell_states.parquet")
    p.add_argument("--domains",type=Path,default=DEFAULT/"layer1_domains_v3_50um.parquet")
    p.add_argument("--domain-col",default="routeA_domain")
    p.add_argument("--edges",type=Path,default=DEFAULT/"layer2_contact_edges.parquet")
    p.add_argument("--patient-map",type=Path)
    p.add_argument("--high",type=float,default=.2)
    p.add_argument("--out",type=Path,default=DEFAULT/"next_stage")
    a=p.parse_args()
    if not 0<a.high<=1: p.error("--high must be in (0,1]")
    run(a)
