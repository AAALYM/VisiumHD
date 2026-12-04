"""Compare public author score weights with eligible, within-section cell-state contrasts."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr


def run(root, atlas):
    # Author-provided program weights and Fig. 3a expression values, respectively.
    miller = pd.read_csv(root / "miller_gene_spectra.txt", sep="\t", index_col=0)
    trajectory = pd.read_csv(root / "bayraktar_fig3a1.csv").pivot(
        index="feature", columns="annotation_granular", values="mean")
    # Center the same plotted gene across reference classes to recover direction.
    trajectory = trajectory.sub(trajectory.mean(axis=1), axis=0)
    marker_panel = pd.read_csv(atlas / "part1_marker_panel.csv")
    marker_genes = set(marker_panel.gene)
    labels = pd.read_csv(atlas / "pseudobulk_samples.csv")
    counts = pd.read_csv(atlas / "pseudobulk_counts.csv", index_col=0)
    records = []
    overlaps = []
    for lineage, source, reference in [
        ("Myeloid", "Miller_2025_author_consensus_weights", miller),
        ("Malignant", "de_Jong_2026_Fig3a_author_source", trajectory),
    ]:
        reference = reference[~reference.index.duplicated(keep=False)]
        # Apply the frozen Part 1 state-by-section minimum and exclude unresolved cells.
        defined = labels.state_de.notna() & ~labels.state_de.isin(["Unassigned", "Unresolved"])
        eligible = labels[defined & labels.final_lineage.eq(lineage) & labels.n_cells.ge(30)]
        genes = reference.index.intersection(counts.index)
        dropped = [gene for gene in genes if gene in marker_genes]
        overlap = reference.loc[dropped].reset_index(names="gene").melt(
            id_vars="gene", var_name="author_program", value_name="author_weight")
        overlaps.append(overlap.assign(source=source))
        for section, grouped in eligible.groupby("section_id"):
            for state in grouped.state_de.unique():
                target = grouped.loc[grouped.state_de.eq(state), "library"]
                rest = grouped.loc[grouped.state_de.ne(state), "library"]
                if target.empty or rest.empty:
                    continue
                a, b = counts[target].sum(axis=1), counts[rest].sum(axis=1)
                expression = np.log1p(a * 1e6 / a.sum()) - np.log1p(b * 1e6 / b.sum())
                measured = genes[(a.loc[genes] + b.loc[genes]).gt(0)]
                for program in reference:
                    effects = pd.concat([reference.loc[measured, program], expression.loc[measured]], axis=1)
                    effects.columns = ["author", "atlas"]
                    effects = effects.dropna()
                    for exclude_markers in (False, True):
                        x = effects[~effects.index.isin(marker_genes)] if exclude_markers else effects
                        r = (spearmanr(x.author, x.atlas).statistic
                             if x.author.nunique() > 1 and x.atlas.nunique() > 1 else np.nan)
                        records.append((source, lineage, section, state, program, exclude_markers, len(x), r))
    pd.concat(overlaps, ignore_index=True).to_csv(root / "author_reference_marker_overlap.csv", index=False)
    out = pd.DataFrame(records, columns=[
        "source", "lineage", "section_id", "state", "author_program", "exclude_frozen_markers",
        "n_genes", "spearman_rho",
    ])
    out.to_csv(root / "author_reference_section_effects.csv", index=False)
    out.groupby(["source", "lineage", "state", "author_program", "exclude_frozen_markers"]).agg(
        n_sections=("spearman_rho", "count"), median_reference_rho=("spearman_rho", "median"),
        median_measured_genes=("n_genes", "median"),
    ).reset_index().to_csv(root / "author_reference_state_summary.csv", index=False)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("atlas", type=Path)
    args = parser.parse_args()
    run(args.root, args.atlas)
