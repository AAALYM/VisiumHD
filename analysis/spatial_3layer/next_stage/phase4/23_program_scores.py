"""Score author-sourced programs with the official pyUCell implementation."""
import argparse
from importlib.metadata import version
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse
import pyucell


def run(args):
    # ---- Load one-lineage raw counts and validate keys, gene names, and integer values ----
    obj = ad.read_h5ad(args.matrix)
    counts = sparse.csr_matrix(obj.X)
    counts.eliminate_zeros()
    genes = pd.Index(obj.var_names.astype(str))
    if not genes.is_unique or (counts.data < 0).any():
        raise ValueError("gene names must be unique and raw counts nonnegative")
    if not np.issubdtype(counts.dtype, np.integer):
        raise ValueError("pyUCell input must contain raw integer counts")
    if not {"sample_id", "cell_id", "section_id", "domain", "state_fine", "final_lineage"}.issubset(obj.obs):
        raise ValueError("matrix lacks frozen anchor metadata")
    lineages = set(obj.obs.final_lineage.astype(str))
    if len(lineages) != 1:
        raise ValueError("score one lineage matrix at a time")

    # ---- Build full and frozen-marker-held-out signatures from the sourced table ----
    panel = pd.read_csv(args.programs).dropna(subset=["program", "gene", "source", "lineage"])
    panel = panel[panel.lineage.isin(lineages | {"both"})]
    # Probe blind spots are fixed by the chip audit supplied with the task.
    probe_blind = {
        "HLA-DRA", "HLA-DRB1", "HLA-DPA1", "HLA-DPB1", "HLA-DMA", "HLA-DMB", "FCN1", "BNIP3",
    }
    # Accept either the full one-column frozen CSV or a one-gene-per-line text list.
    if args.exclude.suffix.lower() == ".csv":
        frozen = set(pd.read_csv(args.exclude).gene.dropna().astype(str))
    else:
        frozen = set(args.exclude.read_text(encoding="utf8").split())
    frozen |= {"FCGBP", "CD74"}
    signatures = {}
    score_manifest = []
    qc = []
    unmeasured = []
    excluded = []
    for (program, source), rows in panel.groupby(["program", "source"], sort=True):
        source_genes = set(rows.gene.astype(str))
        for mode in ["full", "heldout"]:
            kept = source_genes - probe_blind
            if mode == "heldout":
                kept -= frozen
            for gene in sorted(source_genes - kept):
                reason = "known_probe_blind_spot" if gene in probe_blind else "frozen_marker_or_reference"
                excluded.append((program, mode, gene, reason))

            requested = sorted(kept)
            positions = genes.get_indexer(requested)
            in_axis = positions >= 0
            detected = np.zeros(len(requested), dtype=bool)
            if in_axis.any():
                detected[in_axis] = np.asarray(counts[:, positions[in_axis]].getnnz(axis=0)).ravel() > 0
            used = [gene for gene, present, positive in zip(requested, in_axis, detected) if present and positive]
            for gene, present, positive in zip(requested, in_axis, detected):
                if not present or not positive:
                    unmeasured.append((program, mode, gene, "absent_from_gene_axis" if not present else "all_zero_in_matrix"))
            key = f"{program}__{mode}"
            qc.append((key, source, len(source_genes), len(source_genes - kept), int(in_axis.sum()),
                       int((in_axis & ~detected).sum()), len(used), len(used) / max(1, len(kept))))
            if used:
                signatures[key] = used
                score_manifest.append((key, program, source, mode, len(used)))
    if not signatures:
        raise ValueError("no source-verified program has enough detected genes")

    # ---- Score with author-maintained pyUCell; retain its average-tie CPU definition ----
    pyucell.compute_ucell_scores(
        obj,
        signatures=signatures,
        max_rank=args.max_rank,
        ties_method="average",
        missing_genes="skip",
        chunk_size=args.chunk_size,
        n_jobs=args.n_jobs,
        device="cpu",
    )

    # ---- Keep FCGBP and CD74 as separate single-gene expression references ----
    obs = obj.obs[["sample_id", "cell_id", "section_id", "domain", "state_fine"]].copy()
    umi = np.asarray(counts.sum(axis=1)).ravel()
    obs["umi"] = umi
    reference_qc = []
    for gene in ["FCGBP", "CD74"]:
        position = genes.get_indexer([gene])[0]
        if position < 0:
            reference_qc.append((gene, False, 0))
            continue
        values = counts[:, position].toarray().ravel()
        obs[f"REFERENCE_{gene}_logCP10K"] = np.log1p(values * 1e4 / np.maximum(umi, 1))
        reference_qc.append((gene, True, int(np.count_nonzero(values))))
    score_columns = [f"{key}_UCell" for key in signatures]
    scored = pd.concat([obs.reset_index(drop=True), obj.obs[score_columns].reset_index(drop=True)], axis=1)

    # ---- Save local cell scores and non-sensitive program/source quality summaries ----
    args.out.mkdir(parents=True, exist_ok=False)
    scored.to_parquet(args.out / "scores.local.parquet", index=False)
    scored.groupby(["section_id", "domain", "state_fine"], observed=True)[score_columns].mean().reset_index().to_csv(
        args.out / "program_summary.csv", index=False
    )
    pd.DataFrame(qc, columns=["score", "source", "n_source", "n_excluded", "n_in_axis",
                              "n_all_zero", "n_used", "coverage"]).to_csv(args.out / "program_qc.csv", index=False)
    pd.DataFrame(score_manifest, columns=["score", "program", "source", "mode", "n_used"]).to_csv(
        args.out / "score_manifest.csv", index=False
    )
    pd.DataFrame(unmeasured, columns=["program", "mode", "gene", "reason"]).drop_duplicates().to_csv(
        args.out / "unmeasured_program_genes.csv", index=False
    )
    pd.DataFrame(excluded, columns=["program", "mode", "gene", "reason"]).drop_duplicates().to_csv(
        args.out / "excluded_program_genes.csv", index=False
    )
    pd.DataFrame(reference_qc, columns=["gene", "measured", "n_positive_cells"]).to_csv(
        args.out / "reference_gene_qc.csv", index=False
    )
    pd.DataFrame([{
        "pyucell_version": version("pyucell"),
        "max_rank": args.max_rank,
        "ties_method": "average",
        "missing_genes": "skip",
        "chunk_size": args.chunk_size,
        "n_jobs": args.n_jobs,
        "device": "cpu",
    }]).to_csv(args.out / "ucell_parameters.csv", index=False)


if __name__ == "__main__":
    # ---- Declare sourced UCell parameters and local input/output paths ----
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ["matrix", "programs", "exclude", "out"]:
        parser.add_argument("--" + key, type=Path, required=True)
    parser.add_argument("--max-rank", type=int, default=1500)
    parser.add_argument("--chunk-size", type=int, default=500)
    parser.add_argument("--n-jobs", type=int, default=-1)
    run(parser.parse_args())
