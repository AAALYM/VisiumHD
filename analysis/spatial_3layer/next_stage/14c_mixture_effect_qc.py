"""Summarize fitted endpoints and compare real faces with disjoint internal controls."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr


def run(root, phase2):
    primary = root / "mixture_v2"
    q = pd.read_csv(primary / "mixture_calibration_qc.csv")
    q = q[q.weighting.ne("unavailable")].copy()
    q["endpoint"] = q.alpha.isin([0, 1])
    q["endpoint_interval_width"] = (q.alpha_hi - q.alpha_lo).where(q.endpoint & q.weighting.eq("UMI"))
    q.groupby(["domain", "state", "band", "weighting"], observed=True).agg(
        fitted_faces=("alpha", "count"),
        endpoints=("endpoint", "sum"),
        endpoint_interval_width=("endpoint_interval_width", "median"),
        holdout_rmse=("holdout_rmse", "median"),
    ).reset_index().to_csv(root / "mixture_endpoint_diagnostics.csv", index=False)

    # Compare absolute effect sizes on genes present in both sets of observations.
    pseudo = pd.concat([
        pd.read_csv(phase2 / f"pseudo_{sample}_merged.csv.gz") for sample in (1, 2)
    ], ignore_index=True)
    effects = pd.read_csv(primary / "patient_effects_v2.csv.gz")
    effects = effects[effects.weighting.eq("equal_anchor") & effects.state.eq("Proliferation")]
    keys = ["section_id", "domain", "band"]
    d = effects.merge(pseudo, on=["section_id", "domain", "gene_id"], validate="many_to_one")
    endpoints = q[q.weighting.eq("equal_anchor")].groupby(keys + ["state"]).endpoint.any()
    d = d.merge(endpoints.rename("either_face_endpoint").reset_index(),
                on=keys + ["state"], validate="many_to_one")
    records = []
    for key, rows in d.groupby(keys):
        values = rows[["observed_CPM", "old_formula_CPM", "residual_CPM", "pseudo_CPM_delta"]]
        median_abs = values.abs().median()
        observed_rms, corrected_rms, pseudo_rms = (
            np.sqrt(np.mean(values[column] ** 2))
            for column in ("observed_CPM", "residual_CPM", "pseudo_CPM_delta")
        )
        rho = spearmanr(values.residual_CPM, values.pseudo_CPM_delta).statistic
        records.append((*key, len(rows), rows.n_anchors.iloc[0], rows.either_face_endpoint.iloc[0],
            *median_abs, observed_rms, corrected_rms, pseudo_rms, rho))
    pd.DataFrame(records, columns=[
        *keys, "genes", "pseudo_anchor_count", "either_face_endpoint",
        "observed_median_abs_CPM", "old_median_abs_CPM", "corrected_median_abs_CPM",
        "pseudo_median_abs_CPM", "observed_rms_CPM", "corrected_rms_CPM", "pseudo_rms_CPM",
        "corrected_pseudo_spearman",
    ]).to_csv(root / "mixture_pseudo_face_effect_qc.csv", index=False)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("phase2", type=Path)
    args = parser.parse_args()
    run(args.root, args.phase2)
