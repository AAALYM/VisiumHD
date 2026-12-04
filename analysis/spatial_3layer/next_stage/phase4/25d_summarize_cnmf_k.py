"""Apply the official cNMF K-selection silhouette to training-only folds."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd


def read_stats(path):
    # ---- Read the official cNMF dataframe archive without changing its values ----
    archive = np.load(path, allow_pickle=True)
    required = {"data", "index", "columns"}
    if not required.issubset(archive.files):
        raise ValueError(f"unrecognized cNMF K-selection archive: {path}")
    frame = pd.DataFrame(
        archive["data"], index=archive["index"], columns=archive["columns"]
    )
    needed_columns = {"k", "silhouette", "prediction_error"}
    if not needed_columns.issubset(frame.columns):
        raise ValueError(f"missing official cNMF metrics in {path}")
    return frame


def main():
    # ---- Discover completed, training-only outer-fold K-selection outputs ----
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--runs-root", type=Path, required=True)
    parser.add_argument("--private-out", type=Path, required=True)
    parser.add_argument("--public-out", type=Path, required=True)
    args = parser.parse_args()

    rows = []
    for run_dir in sorted(args.runs_root.glob("holdout_*_seed_*")):
        stats_path = run_dir / f"{run_dir.name}.k_selection_stats.df.npz"
        if not stats_path.exists():
            continue
        stats = read_stats(stats_path)
        stats = stats.replace([np.inf, -np.inf], np.nan).dropna(
            subset=["k", "silhouette", "prediction_error"]
        )
        if stats.empty:
            raise ValueError(f"no finite cNMF K-selection rows in {stats_path}")
        best = stats.loc[stats.silhouette.eq(stats.silhouette.max())]
        if len(best) != 1:
            raise ValueError(f"cNMF K-selection silhouette tie in {stats_path}")
        selected = best.iloc[0]
        rows.append({
            "fold": run_dir.name,
            "selected_k": int(selected.k),
            "silhouette": float(selected.silhouette),
            "prediction_error": float(selected.prediction_error),
        })

    # ---- Preserve detailed fold choices locally and publish only a fold aggregate ----
    private = pd.DataFrame(rows)
    if private.empty:
        raise ValueError("no completed cNMF folds have K-selection statistics")
    args.private_out.parent.mkdir(parents=True, exist_ok=True)
    args.public_out.parent.mkdir(parents=True, exist_ok=True)
    private.to_csv(args.private_out, index=False)
    public = (
        private.groupby("selected_k", as_index=False)
        .agg(
            n_folds=("selected_k", "size"),
            median_silhouette=("silhouette", "median"),
            median_prediction_error=("prediction_error", "median"),
        )
    )
    public.to_csv(args.public_out, index=False)


if __name__ == "__main__":
    main()
