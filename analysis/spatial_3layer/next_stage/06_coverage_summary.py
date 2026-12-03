"""Publish aggregate diagnostics while retaining cell, bin and count tables locally."""
import argparse
import shutil
from itertools import combinations
from pathlib import Path

import pandas as pd


def pseudobulk_coverage(out, public):
    """Enumerate all observed polarised contrasts at the README's three count gates."""
    rows = []
    for layer in ("L1", "L2"):
        meta = pd.read_csv(out / f"{layer}_bulk_meta.csv")
        meta = meta.loc[~meta.state_fine.str.contains("Unassigned|Unresolved|Mixed")]
        strata = ["state_fine"] if layer == "L1" else ["state_fine", "domain"]
        group_col = "domain" if layer == "L1" else "contact_group"
        for key, block in meta.groupby(strata, observed=True):
            state, *domain = key if isinstance(key, tuple) else (key,)
            if layer == "L1":
                pairs = combinations(sorted(d for d in meta.domain.unique() if d != "Unassigned_A"), 2)
            elif domain[0] != "Unassigned_A":
                pairs = [("Mal_only", "Mye_high")]
            else:
                continue
            for ref, target in pairs:
                for threshold in (30, 50, 100):
                    eligible = block.loc[block.n_cells.ge(threshold) & block.total_umi.gt(0)]
                    a = set(eligible.loc[eligible[group_col].eq(ref), "patient_id"])
                    b = set(eligible.loc[eligible[group_col].eq(target), "patient_id"])
                    rows.append((layer, state, domain[0] if domain else "Across_domains",
                                 ref, target, threshold, len(a), len(b), len(a & b)))
    columns = ["layer", "state_fine", "domain", "reference", "target",
               "min_cells", "n_reference_patients", "n_target_patients", "n_paired_patients"]
    result = pd.DataFrame(rows, columns=columns)
    result["exploratory_gate"] = result.n_paired_patients.ge(3)
    result.to_csv(public / "pseudobulk_pair_coverage.csv", index=False)


def interface_coverage(out, public):
    """Summarize bin yield and positive RNA support on both faces of each anchor."""
    tables = []
    totals = []
    group = ["section_id", "domain", "state_fine", "face", "nuclear_bin"]
    for path in sorted(out.glob("interface_pilot_*.parquet")):
        d = pd.read_parquet(path)
        totals.append(d.groupby(group, observed=True).agg(
            n_anchors=("cell_id", "nunique"), n_bins=("n_bins", "sum"),
            n_detected_bins=("n_detected_bins", "sum"), total_umi=("total_umi", "sum")
        ).reset_index())
    for path in sorted(out.glob("interface_paired_coverage_*.csv")):
        d = pd.read_csv(path)
        d["both_faces_detected"] = d.total_umi_Mal_only.gt(0) & d.total_umi_Mye_only.gt(0)
        for cols, scope in [(group[:3], "section_domain_state"), (group[:1], "section")]:
            a = d.groupby(cols, observed=True).agg(
                paired_anchors=("both_faces_detected", "size"),
                paired_anchors_with_umi_both_faces=("both_faces_detected", "sum"),
                median_bins_mal=("n_bins_Mal_only", "median"),
                median_bins_mye=("n_bins_Mye_only", "median"),
                median_umi_mal=("total_umi_Mal_only", "median"),
                median_umi_mye=("total_umi_Mye_only", "median")
            ).reset_index()
            a["scope"] = scope
            tables.append(a)
    if len(totals) != 2 or len(tables) != 4:
        raise ValueError("Both merged-grid pilots are required")
    pd.concat(totals).to_csv(public / "interface_bin_umi_totals.csv", index=False)
    pd.concat(tables).to_csv(public / "interface_paired_support.csv", index=False)


def composition_and_qc(out, pilot, public):
    """Release only aggregate exports and one-state-per-section coverage."""
    for name in ("domain_state_composition.csv", "edge_qc.csv", "contact_state_counts.csv",
                 "anchor_group_counts.csv", "state_distance_rings.csv",
                 "strict_myeloid_contact_distances.csv"):
        shutil.copyfile(out / name, public / name)
    for name in ("interface_grid_qc_1_merged.csv", "interface_grid_qc_2_merged.csv"):
        shutil.copyfile(pilot / name, public / name)
    m = pd.read_parquet(out / "cell_metadata.parquet",
                        columns=["section_id", "patient_id", "domain", "final_lineage", "state_fine"])
    by_state = ["final_lineage", "state_fine"]
    m.groupby(["section_id", *by_state], observed=True).size().rename("n_cells").reset_index().to_csv(
        public / "state_dictionary_observed.csv", index=False)
    m.groupby(["section_id", "domain"], observed=True).size().rename("n_cells").reset_index().to_csv(
        public / "domain_counts.csv", index=False)
    states = m[by_state].drop_duplicates()
    patient_domains = m[["patient_id", "domain"]].drop_duplicates()
    grid = patient_domains.merge(states, how="cross")
    keys = ["patient_id", "domain", *by_state]
    n = m.groupby(keys, observed=True).size().rename("n").reset_index()
    grid = grid.merge(n, on=keys, how="left").fillna({"n": 0})
    denom = grid.groupby(keys[:2]).n.transform("sum")
    grid["domain_fraction"] = grid.n / denom
    grid.groupby(keys[1:], observed=True).agg(
        n_patients=("patient_id", "nunique"), mean_patient_fraction=("domain_fraction", "mean")
    ).reset_index().to_csv(public / "equal_patient_domain_composition.csv", index=False)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--pilot", type=Path, help="Separate directory for the two bin pilots")
    parser.add_argument("--public", type=Path, required=True)
    args = parser.parse_args()
    args.public.mkdir(parents=True, exist_ok=False)
    pseudobulk_coverage(args.out, args.public)
    pilot = args.pilot or args.out
    interface_coverage(pilot, args.public)
    composition_and_qc(args.out, pilot, args.public)
