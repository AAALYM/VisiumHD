"""Compare paired Ivy GAP histology profiles with the frozen D6 versus D4 contrast."""
import argparse
import csv
import gzip
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr


def run(root, de_file, marker_file):
    # GEO GSE107559 links library columns to histology and donor tumor identifiers.
    with gzip.open(root / "ivy_series_matrix.txt.gz", "rt", encoding="utf-8") as source:
        fields = [
            next(csv.reader([line], delimiter="\t"))[1:]
            for line in source
            if line.startswith("!Sample_characteristics_ch1\t")
        ]
    prefixes = ("study", "structure acronym", "tumor_name", "rna_well_id")
    metadata = pd.DataFrame({
        prefix: [item.partition(": ")[2] for item in next(
            row for row in fields if all(item.startswith(prefix + ": ") for item in row)
        )]
        for prefix in prefixes
    })
    metadata = metadata[metadata.study.eq("anatomic structures")]
    raw = pd.read_csv(root / "ivy_fpkm.csv.gz", index_col=0)
    annotation = pd.read_csv(root / "ivy_rows_genes.csv.gz").set_index("gene_id")
    raw.index = annotation.gene_symbol.reindex(raw.index)
    raw = raw[raw.index.notna() & ~raw.index.duplicated(keep=False)]
    if missing := set(metadata.rna_well_id) - set(raw.columns):
        raise ValueError(f"Missing Ivy histology columns: {sorted(missing)}")

    # Use the published Phase 2 threshold and discard frozen marker overlap.
    de = pd.read_csv(de_file)
    contrast = "L1|Across_domains|Proliferation|D4_ProliferativeCore|D6_FibroticECM"
    de = de[de.contrast.eq(contrast) & de.min_cells.eq(30)].set_index("gene")
    markers = set(pd.read_csv(marker_file).gene)
    de["overlap"] = (
        de.anchor_state_marker | de.atlas_program_marker |
        de.known_route_A_input_panel_gene | de.index.isin(markers)
    )
    output = []
    summary = []

    # Aggregate replicate biopsies within each tumor and matched histology class.
    reference = "CT-reference-histology"
    for structure in ("CTmvp-reference-histology", "CTpan-reference-histology"):
        matched = metadata[metadata["structure acronym"].isin([structure, reference])]
        pairs = []
        for _, block in matched.groupby("tumor_name"):
            a = block.loc[block["structure acronym"].eq(structure), "rna_well_id"]
            b = block.loc[block["structure acronym"].eq(reference), "rna_well_id"]
            if len(a) and len(b):
                pairs.append(np.log1p(raw[a]).mean(axis=1) - np.log1p(raw[b]).mean(axis=1))
        joined = de[["log2FoldChange", "overlap"]].join(
            pd.concat(pairs, axis=1).median(axis=1).rename("median_ivy_log1p_difference"),
            how="inner",
        ).dropna(subset=["log2FoldChange"])
        joined["ivy_histology"] = structure
        output.append(joined.reset_index())
        for remove_overlap in (False, True):
            data = joined.loc[~joined.overlap] if remove_overlap else joined
            rho = spearmanr(data.log2FoldChange, data.median_ivy_log1p_difference).statistic
            summary.append((structure, reference, len(pairs), remove_overlap, len(data), rho))
    pd.concat(output).to_csv(root / "ivy_histology_gene_effects.csv", index=False)
    pd.DataFrame(summary, columns=[
        "histology", "reference", "paired_tumors", "exclude_frozen_markers", "genes", "spearman_rho",
    ]).to_csv(root / "ivy_histology_summary.csv", index=False)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, required=True)
    parser.add_argument("--de", type=Path, required=True)
    parser.add_argument("--markers", type=Path, required=True)
    args = parser.parse_args()
    run(args.root, args.de, args.markers)
