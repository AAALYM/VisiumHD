"""Build distinct strict-contact metrics and local covariates from frozen inputs."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse

KEY=["sample_id","cell_id"]
PROGRAMS=["LA_TAM","Proinflammatory","Proliferation","Hypoxia","IFN","PVM","Monocyte","Homeostatic_microglia"]


def run(base, first, out):
    """Join by cell key, not by incidental row order."""
    a = pd.read_parquet(first/"anchors_with_noncontact.parquet")
    edges = pd.read_parquet(base/"layer2_contact_edges.parquet")
    edges = edges[edges.contact_tier.eq("strict_edge")]
    directed = []
    for focal, other in (("a","b"),("b","a")):
        d = edges[["sample_id",f"cell_{focal}",f"cell_{other}",f"perimeter_um_{focal}","shared_border_um"]]
        directed.append(d.rename(columns={f"cell_{focal}":"cell_id",f"cell_{other}":"neighbor",
                                          f"perimeter_um_{focal}":"perimeter_um"}))
    edges = pd.concat(directed,ignore_index=True).drop_duplicates()
    if edges.duplicated(KEY+["neighbor"]).any() or edges.groupby(KEY).perimeter_um.nunique().gt(1).any():
        raise ValueError("Inconsistent directed shared-edge geometry")
    e = pd.read_parquet(first/"malignant_directed_contacts.parquet")
    e = e.rename(columns={"cell_a":"cell_id","cell_b":"neighbor"}).merge(
        edges,on=KEY+["neighbor"],validate="one_to_one",how="left")
    if e[["shared_border_um","perimeter_um"]].isna().any().any():
        raise ValueError("Unmatched strict edge")
    e["myeloid_border_um"]=e.shared_border_um.where(e.final_lineage_b.eq("Myeloid"),0)
    geom = e.groupby(KEY).agg(shared_um=("shared_border_um","sum"),myeloid_um=("myeloid_border_um","sum"),
                              perimeter_um=("perimeter_um","first")).reset_index()
    a = a.merge(geom,on=KEY,how="left",validate="one_to_one")
    a["frac_shared_length"]=a.myeloid_um/a.shared_um.where(a.shared_um.gt(0))
    a["frac_total_perimeter"]=a.myeloid_um/a.perimeter_um.where(a.perimeter_um.gt(0))
    for state in PROGRAMS:
        selected = e[e.final_lineage_b.eq("Myeloid")&e.state_fine_b.eq(state)].groupby(KEY).size()
        a[f"neighbor_{state}"]=selected.reindex(pd.MultiIndex.from_frame(a[KEY])).fillna(0).to_numpy()/a.n_neighbors.where(a.n_neighbors.gt(0))
    f = pd.read_parquet(base/"layer1_function_fields_50um.parquet",columns=KEY+[
        "dens_Myeloid","z_fld_Myeloid__Proliferation","z_fld_Myeloid__IFN","z_fld_Myeloid__Hypoxia"])
    a = a.merge(f,on=KEY,how="left",validate="one_to_one")
    master = pd.read_parquet(base/"layer0_cell_master.parquet",columns=KEY+["mal_nUMI","mal_mp_z_UCell_Proliferation"])
    graph = sparse.load_npz(base/"layer1_graph_50um.npz").tocsr()
    if graph.shape!=(len(master),len(master)):
        raise ValueError("50 µm graph and ordered master mismatch")
    # The frozen graph is written in Layer 0 row order by 16_step1_50um.py.
    master["local_density"]=np.diff(graph.indptr)
    a=a.merge(master,on=KEY,how="left",validate="one_to_one")
    areas=[]
    for sample in a.sample_id.unique():
        g=pd.read_parquet(base/f"bin_to_cell_grid_{sample}.parquet",columns=["cell_id"])
        # Observed native segmentation area proxy, 4 square micrometers per owned grid bin.
        areas.append(g[g.cell_id.gt(0)].groupby("cell_id").size().mul(4).rename("area_um2").reset_index().assign(sample_id=sample))
    a=a.merge(pd.concat(areas),on=KEY,how="left",validate="one_to_one")
    rows=[]
    choices=["mye_neighbor_fraction","frac_shared_length","frac_total_perimeter"]
    for key,d in a.groupby(["section_id","domain","state_fine"],observed=True):
        for i,first in enumerate(choices):
            for second in choices[i+1:]:
                z=d[[first,second]].dropna()
                rows.append((*key,first,second,len(z),z[first].corr(z[second],method="spearman"),
                    int((z[first].ge(.2)&z[second].ge(.2)).sum()),
                    int((z[first].ge(.2)^z[second].ge(.2)).sum()),
                    int(z[first].ge(.2).sum()),int(z[second].ge(.2).sum())))
    pd.DataFrame(rows, columns=["section_id","domain","state_fine","metric_1","metric_2","n",
        "spearman","n_high_both","n_high_disagree","n_high_metric_1","n_high_metric_2"]).to_csv(
            out/"contact_metric_sensitivity.csv",index=False)
    a.to_parquet(out/"contact_covariates.local.parquet",index=False)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("base","baseline","out"):
        p.add_argument("--"+name,type=Path,required=True)
    a=p.parse_args()
    run(a.base,a.baseline,a.out)
