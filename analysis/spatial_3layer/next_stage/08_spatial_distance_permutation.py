"""Exact observed graph counts and fixed-opportunity contrasts. No inferential null."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree


def enrich(table, category, strata, count):
    # Conditional expectation uses actual edge opportunities and frozen local prevalence.
    joint = table.drop(columns=["n", "prevalence"], errors="ignore").merge(
        prevalence, on=["section_id", "domain", category], how="left", validate="many_to_one"
    )
    joint["expected"] = joint.groupby(strata, observed=True)[count].transform("sum") * joint.prevalence.fillna(0)
    joint["observed_expected"] = joint[count] / joint.expected.where(joint.expected.gt(0))
    return joint


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--baseline", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    keys = ["section_id", "domain", "mal_state", "mye_state"]
    meta = pd.read_parquet(a.baseline / "cell_metadata.parquet",
                           columns=["section_id", "domain", "final_lineage", "state_fine","x_um","y_um"])
    my = meta[meta.final_lineage.eq("Myeloid")]
    prevalence = my.groupby(["section_id", "domain", "state_fine"], observed=True).size().rename("n").reset_index()
    prevalence["prevalence"] = prevalence.n / prevalence.groupby(keys[:2]).n.transform("sum")
    prevalence = prevalence.rename(columns={"state_fine": "mye_state"})

    # The preceding exact radius query already excluded strict edges and self pairs.
    rings = pd.read_csv(a.baseline / "state_distance_rings.csv")
    strata = keys[:3] + ["r_lo_um", "r_hi_um"]
    fine = enrich(rings, "mye_state", strata, "n_pairs").assign(ring_um=5)
    coarse = rings.assign(r_lo_um=(rings.r_lo_um // 10)*10)
    coarse = coarse.groupby(keys + ["r_lo_um"], observed=True).agg(
        n_pairs=("n_pairs", "sum"), n_anchors=("n_anchors", "first"),
        n_nearest_detected=("n_nearest_detected", "first"),
        median_nearest_detected_um=("median_nearest_detected_um", "first"),
        nearest_detected_fraction=("nearest_detected_fraction", "first")
    ).reset_index()
    coarse["r_hi_um"] = coarse.r_lo_um + 10
    coarse["mean_ring_count"] = coarse.n_pairs/coarse.n_anchors
    broad = enrich(coarse, "mye_state", strata, "n_pairs").assign(ring_um=10)
    distance = pd.concat([fine, broad], ignore_index=True)
    distance.to_csv(a.out / "state_distance_enrichment.csv", index=False)

    # Use the same-domain contact opportunities, with probability per distinct anchor.
    e = pd.read_parquet(a.baseline / "malignant_directed_contacts.parquet")
    strict = e.loc[e.final_lineage_b.eq("Myeloid") & e.domain_a.eq(e.domain_b)].rename(
        columns=dict(section_id_a="section_id", domain_a="domain", state_fine_a="mal_state",
                     state_fine_b="mye_state"))
    strict = strict.groupby(keys, observed=True).agg(
        n_edges=("cell_b", "size"), n_adjacent_anchors=("cell_a", "nunique")).reset_index()
    design = rings[keys+["n_anchors"]].drop_duplicates().merge(strict,on=keys,how="left")
    design[["n_edges","n_adjacent_anchors"]] = design[["n_edges","n_adjacent_anchors"]].fillna(0).astype(int)
    contact = enrich(design, "mye_state", keys[:3], "n_edges")
    contact["p_adjacency"] = contact.n_adjacent_anchors / contact.n_anchors
    contact["adjacency_state_fraction"] = contact.n_edges / contact.groupby(keys[:3]).n_edges.transform("sum").where(lambda x: x.gt(0))
    contact.to_csv(a.out / "state_contact_enrichment.csv", index=False)
    distance["noncontact_state_fraction"] = distance.n_pairs / distance.groupby(strata+["ring_um"]).n_pairs.transform("sum").where(lambda x: x.gt(0))
    distance.to_csv(a.out / "state_noncontact_state_composition.csv", index=False)

    # Each section represents one patient. Summarize directions among nonzero expectations.
    distance = distance.assign(above=distance.observed_expected.gt(1),
        below=distance.observed_expected.lt(1), valid=distance.expected.gt(0))
    distance.groupby(keys[1:]+["ring_um","r_lo_um","r_hi_um"], observed=True).agg(
        patients=("valid","sum"), above_one=("above","sum"), below_one=("below","sum"),
        median_oe=("observed_expected","median")).reset_index().to_csv(
            a.out/"state_distance_patient_consistency.csv",index=False)
    # Trial feasibility: match 50-µm blocks only when their 5-µm local occupancy patterns agree.
    # Existing analysis supplies both spatial scales. This measures support and does not treat
    # unmatched blocks, irregular tissue edges, or shifts of different-density cells as exchangeable.
    qc=[]
    for key, local in my.groupby(keys[:2],observed=True):
        xy=local[["x_um","y_um"]].to_numpy()
        tile=np.floor(xy/50).astype(np.int64)
        sub=np.floor((xy-50*tile)/5).astype(np.int64)
        d=pd.DataFrame(dict(tile_x=tile[:,0],tile_y=tile[:,1],slot=10*sub[:,0]+sub[:,1]))
        occupancy=pd.crosstab([d.tile_x,d.tile_y],d.slot)
        mult=occupancy.groupby(list(occupancy.columns),sort=False).transform("size")
        exchangeable=mult.to_numpy().ravel()>1
        eligible=int(occupancy.loc[exchangeable].to_numpy().sum())
        flag=local.state_fine.eq("Proliferation").to_numpy(dtype=float)
        lag=np.nan
        if len(local)>1 and flag.std()>0:
            idx=cKDTree(xy).query(xy,k=2)[1][:,1]
            if flag[idx].std()>0:
                lag=np.corrcoef(flag,flag[idx])[0,1]
        qc.append(dict(section_id=key[0],domain=key[1],n_myeloid=len(local),
            n_blocks=len(occupancy),blocks_with_pattern_match=int(exchangeable.sum()),
            exchangeable_cells=eligible,observed_prolif_nearest_lag=lag,
            effective_permutations=0,status="BLOCKED",
            reason="No validated joint edge geometry and autocorrelation-preserving exchangeability"))
    pd.DataFrame(qc).to_csv(a.out/"spatial_permutation_qc.csv",index=False)
