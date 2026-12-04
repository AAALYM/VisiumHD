"""Summarize matched interface contrasts at each distance within the same section."""
import argparse
from pathlib import Path

import pandas as pd
from scipy.stats import binomtest


def run(root):
    # Retain the number of estimable strata even when a strict match yields none.
    qc = []
    for scheme in ("paired_bands", "paired_bands_area", "paired_bands_depth"):
        d = pd.read_csv(root / scheme / "mixture_calibration_qc.csv")
        keys = ["section_id", "domain", "state", "band", "weighting"]
        a = d[d.face.eq("Malignant_facing")].set_index(keys)
        b = d[d.face.eq("Myeloid_facing")].set_index(keys)
        joined = a[["alpha", "alpha_lo", "alpha_hi", "n_anchors", "holdout_rmse"]].join(
            b[["alpha", "alpha_lo", "alpha_hi", "n_anchors", "holdout_rmse"]],
            lsuffix="_malignant_face", rsuffix="_myeloid_face", how="inner",
        ).reset_index()
        qc.append((scheme, len(joined), joined.section_id.nunique()))
        if joined.empty:
            continue
        # Bounds propagate marginal intervals and do not assume independent faces.
        joined["delta_alpha"] = joined.alpha_myeloid_face - joined.alpha_malignant_face
        joined["delta_marginal_low"] = joined.alpha_lo_myeloid_face - joined.alpha_hi_malignant_face
        joined["delta_marginal_high"] = joined.alpha_hi_myeloid_face - joined.alpha_lo_malignant_face
        joined.to_csv(root / scheme / "paired_face_differences.csv", index=False)
        wide = joined.pivot(index=["section_id", "domain", "state", "weighting"],
                            columns="band", values="delta_alpha").dropna()
        contrasts = wide.assign(far_minus_near=wide[2] - wide[0]).reset_index()
        contrasts.to_csv(root / scheme / "paired_distance_changes.csv", index=False)
        summary = []
        for group, x in contrasts.groupby(["domain", "state", "weighting"]):
            v = x.far_minus_near
            nonzero = int(v.ne(0).sum())
            positive = int(v.gt(0).sum())
            p = binomtest(positive, nonzero).pvalue if nonzero else float("nan")
            summary.append((*group, len(v), positive, nonzero, v.median(), p))
        pd.DataFrame(summary, columns=[
            "domain", "state", "weighting", "paired_sections", "positive_sections",
            "nonzero_sections", "median_far_minus_near", "descriptive_sign_p",
        ]).to_csv(root / scheme / "paired_distance_summary.csv", index=False)
    pd.DataFrame(qc, columns=["scheme", "face_pairs_by_weight_band", "sections"]).to_csv(
        root / "paired_distance_support.csv", index=False
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    run(parser.parse_args().root)
