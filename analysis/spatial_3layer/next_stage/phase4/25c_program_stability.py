"""Align independent training-fold spectra using one-to-one cosine similarity."""
# ---- Load command-line inputs and official numerical comparison tools ----
import argparse
import itertools
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import linear_sum_assignment
from sklearn.metrics.pairwise import cosine_similarity


def main():
    # ---- Parse training-fold spectra without using held-out outcomes ----
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--spectra", type=Path, nargs="+", required=True)
    parser.add_argument("--private-out", type=Path, required=True)
    parser.add_argument("--public-out", type=Path, required=True)
    args = parser.parse_args()

    # ---- Match programs by the highest one-to-one cosine similarity ----
    rows = []
    for path_a, path_b in itertools.combinations(args.spectra, 2):
        spectra_a = pd.read_csv(path_a, index_col=0)
        spectra_b = pd.read_csv(path_b, index_col=0)
        top_a = pd.read_csv(path_a.with_name(path_a.name.replace("_spectra.csv", "_top_genes.local.csv")))
        top_b = pd.read_csv(path_b.with_name(path_b.name.replace("_spectra.csv", "_top_genes.local.csv")))
        shared_genes = spectra_a.index.intersection(spectra_b.index)
        if not len(shared_genes):
            raise ValueError(f"no shared genes between {path_a} and {path_b}")
        similarity = cosine_similarity(
            spectra_a.loc[shared_genes].T, spectra_b.loc[shared_genes].T
        )
        idx_a, idx_b = linear_sum_assignment(-similarity)
        for program_a, program_b in zip(idx_a, idx_b):
            # Top 100 is the documented default of the official cNMF load_results API.
            markers_a = set(top_a.iloc[:, program_a].dropna().astype(str))
            markers_b = set(top_b.iloc[:, program_b].dropna().astype(str))
            top100_jaccard = len(markers_a & markers_b) / len(markers_a | markers_b)
            rows.append((
                path_a.stem, path_b.stem,
                spectra_a.columns[program_a], spectra_b.columns[program_b],
                len(shared_genes), similarity[program_a, program_b], top100_jaccard,
            ))

    # ---- Save the detailed fold-pair table locally for private audit ----
    columns = [
        "run_a", "run_b", "program_a", "program_b", "shared_genes",
        "cosine", "top100_jaccard",
    ]
    private_out = pd.DataFrame(rows, columns=columns)
    args.private_out.parent.mkdir(parents=True, exist_ok=True)
    args.public_out.parent.mkdir(parents=True, exist_ok=True)
    private_out.to_csv(args.private_out, index=False)

    # ---- Export only anonymous cross-fold stability summaries to the public tree ----
    if private_out.empty:
        raise ValueError("no matched programs were available for cNMF stability checks")
    public_out = pd.DataFrame([{
        "n_program_pairs": len(private_out),
        "median_cosine": private_out.cosine.median(),
        "cosine_q25": private_out.cosine.quantile(0.25),
        "cosine_q75": private_out.cosine.quantile(0.75),
        "median_top100_jaccard": private_out.top100_jaccard.median(),
        "median_shared_genes": private_out.shared_genes.median(),
    }])
    public_out.to_csv(args.public_out, index=False)


if __name__ == "__main__":
    main()
