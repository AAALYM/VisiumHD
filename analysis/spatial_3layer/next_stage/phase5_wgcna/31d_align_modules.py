"""Align independently discovered WGCNA modules by gene overlap and paired score agreement."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import linear_sum_assignment


def read_modules(network):
    """Return non-grey gene sets keyed by the frozen WGCNA module label."""
    membership = pd.read_csv(network / "membership.csv")
    return {f"M{int(module)}": set(group.gene.astype(str))
            for module, group in membership[membership.module.ne(0)].groupby("module")}


def run(args):
    """Match modules one-to-one and compare their fixed scores on common cell keys."""
    ref = read_modules(args.reference_network)
    alt = read_modules(args.alternative_network)
    ref_ids = sorted(ref)
    alt_ids = sorted(alt)
    jaccard = np.zeros((len(ref_ids), len(alt_ids)), dtype=float)
    intersections = np.zeros_like(jaccard, dtype=int)
    for i, left in enumerate(ref_ids):
        for j, right in enumerate(alt_ids):
            intersections[i, j] = len(ref[left] & alt[right])
            union = len(ref[left] | alt[right])
            jaccard[i, j] = intersections[i, j] / union if union else 0.0
    matches = []
    if len(ref_ids) and len(alt_ids):
        rows, cols = linear_sum_assignment(-jaccard)
        matches = [(ref_ids[i], alt_ids[j], len(ref[ref_ids[i]]), len(alt[alt_ids[j]]),
                    int(intersections[i, j]), float(jaccard[i, j])) for i, j in zip(rows, cols)]
    args.out.mkdir(parents=True, exist_ok=False)
    pd.DataFrame(matches, columns=["reference_module", "alternative_module", "reference_genes",
                                  "alternative_genes", "overlap_genes", "jaccard"]).to_csv(
                                      args.out / "module_alignment.csv", index=False)
    pd.DataFrame([{"reference_modules": len(ref), "alternative_modules": len(alt),
                   "matched_modules": len(matches), "unmatched_reference": max(0, len(ref)-len(matches)),
                   "unmatched_alternative": max(0, len(alt)-len(matches))}]).to_csv(
                       args.out / "alignment_qc.csv", index=False)
    if args.reference_scores and args.alternative_scores and matches:
        # Keep all cell identifiers in this local-only paired diagnostic.
        key = ["sample_id", "cell_id", "section_id"]
        left = pd.read_parquet(args.reference_scores)
        right = pd.read_parquet(args.alternative_scores)
        rows = []
        for ref_id, alt_id, *_ in matches:
            xcol, ycol = f"MP_WGCNA_{ref_id}", f"MP_WGCNA_{alt_id}"
            if xcol not in left or ycol not in right:
                continue
            joined = left[key + [xcol]].rename(columns={xcol: "reference_score"}).merge(
                right[key + [ycol]].rename(columns={ycol: "alternative_score"}),
                on=key, validate="one_to_one")
            for patient, group in joined.groupby("section_id", observed=True):
                common = group[["reference_score", "alternative_score"]].dropna()
                if len(common) >= 30:
                    rows.append((patient, ref_id, alt_id, len(common),
                                 common["reference_score"].corr(common["alternative_score"], method="spearman"),
                                 float((common["alternative_score"]-common["reference_score"]).mean())))
        pd.DataFrame(rows, columns=["section_id", "reference_module", "alternative_module",
                                    "n_common", "spearman_rho", "mean_score_shift"]).to_csv(
                                        args.out / "patient_score_agreement.local.csv", index=False)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--reference-network", type=Path, required=True)
    parser.add_argument("--alternative-network", type=Path, required=True)
    parser.add_argument("--reference-scores", type=Path)
    parser.add_argument("--alternative-scores", type=Path)
    parser.add_argument("--out", type=Path, required=True)
    run(parser.parse_args())
