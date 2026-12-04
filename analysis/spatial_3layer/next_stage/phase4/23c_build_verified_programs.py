"""Combine only author-published programs and frozen local state-marker lists."""
import argparse
from pathlib import Path

import pandas as pd


def run(args):
    rows = []
    manifest = []

    # Published malignant states from Greenwald et al. Cell 2024 Table S2.
    greenwald = pd.read_csv(args.greenwald)
    mal = greenwald[greenwald.program.str.contains(r"\(malig\.\)", regex=True)]
    immune_names = {"InflammatoryMac", "Mac"}
    immune = greenwald[greenwald.program.isin(immune_names)]
    for lineage, table in [("Malignant", mal), ("Myeloid", immune)]:
        for program, genes in table.groupby("program").gene:
            name = f"Greenwald2024::{program}"
            rows.extend((name, gene, args.greenwald_source, lineage) for gene in genes)
            manifest.append((name, args.greenwald_source, lineage, len(genes), "author Table S2"))

    # Ravi et al. Cancer Cell 2022 Table S2 programs are malignant spatial programs.
    ravi = pd.read_csv(args.ravi)
    for program, genes in ravi.groupby("program").gene:
        name = f"Ravi2022::{program}"
        rows.extend((name, gene, args.ravi_source, "Malignant") for gene in genes)
        manifest.append((name, args.ravi_source, "Malignant", len(genes), "author Table S2"))

    # Miller et al. Nature 2025 supplies nonnegative consensus program weights.
    spectra = pd.read_csv(args.miller, sep="\t", index_col=0)
    for program in spectra.columns:
        values = pd.to_numeric(spectra[program], errors="raise")
        genes = values[values > 0].nlargest(args.miller_top).index
        name = f"Miller2025::{program}"
        rows.extend((name, gene, f"{args.miller_source};positive_top_{args.miller_top}", "Myeloid")
                    for gene in genes)
        manifest.append((name, args.miller_source, "Myeloid", len(genes),
                         f"top {args.miller_top} positive author weights"))

    # The external malignant marker CSV is an author figure source, not a complete signature.
    trajectory = pd.read_csv(args.dejong)
    trajectory = trajectory.pivot(index="feature", columns="annotation_granular", values="mean")
    trajectory = trajectory.sub(trajectory.mean(axis=1), axis=0)
    for program in trajectory.columns:
        genes = trajectory[program].sort_values(ascending=False).head(args.dejong_top).index
        name = f"deJong2026_Fig3a::{program}"
        rows.extend((name, gene, f"{args.dejong_source};top_{args.dejong_top}_centered_mean", "Malignant")
                    for gene in genes)
        manifest.append((name, args.dejong_source, "Malignant", len(genes),
                         f"top {args.dejong_top} centered plotted means, not full author signature"))

    programs = pd.DataFrame(rows, columns=["program", "gene", "source", "lineage"]).drop_duplicates()
    if programs.empty or programs.gene.isna().any():
        raise ValueError("no verified published program rows")
    args.out.mkdir(parents=True, exist_ok=False)
    programs.to_csv(args.out / "programs.csv", index=False)
    pd.DataFrame(manifest, columns=[
        "program", "source", "lineage", "genes", "selection",
    ]).to_csv(args.out / "program_manifest.csv", index=False)

    # Freeze all state-marker genes from the established scoring table and Part 1 marker panel.
    state_markers = pd.read_csv(args.state_markers)
    state_markers["markers"] = state_markers["markers"].fillna("")
    frozen = set()
    for text in state_markers.markers:
        frozen.update(g.strip() for g in str(text).split(",") if g.strip())
    dotplot = pd.read_csv(args.marker_panel)
    frozen.update(dotplot.gene.dropna().astype(str))
    pd.Series(sorted(frozen), name="gene").to_csv(args.frozen, index=False)
    pd.DataFrame([
        ("Gangoso myeloid-affiliated programs", "BLOCKED", "Author gene list not supplied"),
        ("Hara OSM-response program", "BLOCKED", "Author gene list not supplied"),
        ("Hallmark controls", "BLOCKED", "Frozen MSigDB release was not supplied"),
        ("CD74/AP-like signature", "BLOCKED", "Context-specific author signature not supplied"),
    ], columns=["requested_program", "status", "reason"]).to_csv(
        args.out / "unavailable_programs.csv", index=False
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--greenwald", type=Path, required=True)
    parser.add_argument("--greenwald-source", required=True)
    parser.add_argument("--ravi", type=Path, required=True)
    parser.add_argument("--ravi-source", required=True)
    parser.add_argument("--miller", type=Path, required=True)
    parser.add_argument("--miller-source", required=True)
    parser.add_argument("--miller-top", type=int, default=30)
    parser.add_argument("--dejong", type=Path, required=True)
    parser.add_argument("--dejong-source", required=True)
    parser.add_argument("--dejong-top", type=int, default=35)
    parser.add_argument("--state-markers", type=Path, required=True)
    parser.add_argument("--marker-panel", type=Path, required=True)
    parser.add_argument("--frozen", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    run(parser.parse_args())
