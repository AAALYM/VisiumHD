"""Compare same-section cNMF programs across two independent run seeds."""
# ---- Load command-line tools and official-package output tables ----
import argparse
from pathlib import Path

import pandas as pd
from scipy.optimize import linear_sum_assignment
from sklearn.metrics.pairwise import cosine_similarity


def compare_pair(path_a: Path, path_b: Path):
    # ---- Match programs on shared genes using one-to-one cosine similarity ----
    spectra_a = pd.read_csv(path_a, index_col=0)
    spectra_b = pd.read_csv(path_b, index_col=0)
    shared = spectra_a.index.intersection(spectra_b.index)
    similarity = cosine_similarity(spectra_a.loc[shared].T, spectra_b.loc[shared].T)
    idx_a, idx_b = linear_sum_assignment(-similarity)
    top_a = pd.read_csv(path_a.with_name(path_a.name.replace("_spectra.csv", "_top_genes.local.csv")))
    top_b = pd.read_csv(path_b.with_name(path_b.name.replace("_spectra.csv", "_top_genes.local.csv")))
    rows = []
    for i, j in zip(idx_a, idx_b):
        # ---- Compare the official load_results top-100 marker lists ----
        markers_a = set(top_a.iloc[:, i].dropna().astype(str))
        markers_b = set(top_b.iloc[:, j].dropna().astype(str))
        jaccard = len(markers_a & markers_b) / len(markers_a | markers_b)
        rows.append((spectra_a.columns[i], spectra_b.columns[j], len(shared), similarity[i, j], jaccard))
    return rows


def main():
    # ---- Match exactly the same held-out section across the two requested runs ----
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--spectra-a", type=Path, nargs=6, required=True)
    parser.add_argument("--spectra-b", type=Path, nargs=6, required=True)
    parser.add_argument("--private-out", type=Path, required=True)
    parser.add_argument("--public-out", type=Path, required=True)
    args = parser.parse_args()
    rows = []
    for path_a, path_b in zip(args.spectra_a, args.spectra_b):
        if path_a.stem.split("_seed_")[0] != path_b.stem.split("_seed_")[0]:
            raise ValueError("each spectra pair must come from the same held-out section")
        rows.extend((path_a.stem.split("_seed_")[0], *row) for row in compare_pair(path_a, path_b))

    # ---- Keep fold details local and publish only anonymized program-pair metrics ----
    detailed = pd.DataFrame(rows, columns=["fold", "program_a", "program_b", "shared_genes", "cosine", "top100_jaccard"])
    args.private_out.parent.mkdir(parents=True, exist_ok=True)
    args.public_out.parent.mkdir(parents=True, exist_ok=True)
    detailed.to_csv(args.private_out, index=False)
    summary = pd.DataFrame([{
        "n_program_pairs": len(detailed),
        "median_cosine": detailed.cosine.median(),
        "cosine_q25": detailed.cosine.quantile(0.25),
        "cosine_q75": detailed.cosine.quantile(0.75),
        "median_top100_jaccard": detailed.top100_jaccard.median(),
        "median_shared_genes": detailed.shared_genes.median(),
    }])
    summary.to_csv(args.public_out, index=False)


if __name__ == "__main__":
    main()
