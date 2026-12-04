"""Anonymize cNMF's official top-marker tables across held-out folds."""
import argparse
from pathlib import Path

import pandas as pd


def main():
    # ---- Read fold-specific marker lists only from the private result tree ----
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--top-tables", type=Path, nargs="+", required=True)
    parser.add_argument("--condition", required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()

    rows = []
    for path in args.top_tables:
        markers = pd.read_csv(path, dtype=str)
        if markers.empty or markers.shape[1] == 0:
            raise ValueError(f"empty cNMF top-marker table: {path}")
        # Each column is one cNMF program; rows are the package-ranked markers.
        for program in markers.columns:
            genes = markers[program].dropna().astype(str).unique()
            rows.extend((gene, path.stem, program) for gene in genes)

    # ---- Collapse all program/fold labels before writing the public gene summary ----
    table = pd.DataFrame(rows, columns=["gene", "fold_table", "program"])
    if table.empty:
        raise ValueError("no cNMF marker genes found")
    public = (
        table.groupby("gene", as_index=False)
        .agg(
            n_programs=("program", "size"),
            n_fold_tables=("fold_table", "nunique"),
        )
        .sort_values(["n_programs", "gene"], ascending=[False, True])
    )
    public.insert(0, "condition", args.condition)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    public.to_csv(args.out, index=False)


if __name__ == "__main__":
    main()
