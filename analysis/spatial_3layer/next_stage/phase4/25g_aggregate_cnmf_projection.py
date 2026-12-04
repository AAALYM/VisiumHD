"""Summarize cNMF fixed-basis projection validity without cell identifiers."""
# ---- Parse local projection files and requested anonymous condition label ----
import argparse
from pathlib import Path

import numpy as np
import pandas as pd


def main():
    # ---- Read cell-level projection matrices only from the private run tree ----
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, required=True)
    parser.add_argument("--condition", required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    files = sorted(args.root.rglob("*_fold_usage.local.parquet"))
    if len(files) != 6:
        raise ValueError(f"expected six held-out projections, found {len(files)}")
    n_rows = n_valid = 0
    sum_errors = []
    for path in files:
        frame = pd.read_parquet(path)
        usage = frame.filter(regex=r"^MP_").to_numpy(float)
        finite = np.isfinite(usage).all(axis=1)
        n_rows += len(frame)
        n_valid += int(finite.sum())
        if finite.any():
            sum_errors.extend(np.abs(usage[finite].sum(axis=1) - 1.0).tolist())

    # ---- Export only counts and aggregate numeric diagnostics ----
    summary = pd.DataFrame([{
        "condition": args.condition,
        "n_fold_projection_rows": n_rows,
        "n_finite_projection_rows": n_valid,
        "fraction_finite": n_valid / n_rows,
        "median_abs_usage_sum_error": float(np.median(sum_errors)) if sum_errors else np.nan,
    }])
    args.out.parent.mkdir(parents=True, exist_ok=True)
    summary.to_csv(args.out, index=False)


if __name__ == "__main__":
    main()
