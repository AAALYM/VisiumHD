"""Create anonymous, reviewable Phase 4 result tables for repository release."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd


def save_anonymous(path, frame, section_map):
    """Replace section identifiers before writing any patient-level aggregate."""
    out = frame.copy()
    for column in ["section_id", "heldout"]:
        if column in out:
            out[column] = out[column].astype(str).map(section_map)
            out = out.rename(columns={column: "section_tag" if column == "section_id" else "heldout_tag"})
    path.parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(path, index=False)


def run(args):
    # ---- Read the frozen roster only to establish the anonymous section tags ----
    roster = pd.read_parquet(args.baseline / "cell_metadata.parquet",
                             columns=["sample_id", "cell_id", "section_id"])
    if roster.duplicated(["sample_id", "cell_id"]).any():
        raise ValueError("frozen roster has duplicate composite cell keys")
    section_ids = sorted(roster.section_id.astype(str).unique())
    section_map = {value: f"S{index:02d}" for index, value in enumerate(section_ids, 1)}
    args.out.mkdir(parents=True, exist_ok=True)

    # ---- Export Task 22 coverage and shared-gene historical comparisons ----
    for lineage, dirname in [("Malignant", "malignant"), ("Myeloid", "myeloid")]:
        source = args.local / dirname
        coverage = pd.read_csv(source / "coverage.csv")
        save_anonymous(args.out / f"task22_{dirname}_compartment_coverage.csv", coverage, section_map)
        concordance = pd.read_csv(source / "historical_concordance.csv")
        save_anonymous(args.out / f"task22_{dirname}_historical_concordance.csv", concordance, section_map)
        reconciliation = pd.read_csv(source / "umi_reconciliation.csv")
        reconciliation = reconciliation.drop(columns=["sample_id"], errors="ignore")
        reconciliation = reconciliation.groupby("lineage", dropna=False).sum(numeric_only=True).reset_index() if "lineage" in reconciliation else reconciliation.sum(numeric_only=True).to_frame().T
        reconciliation.insert(0, "lineage", lineage)
        reconciliation.to_csv(args.out / f"task22_{dirname}_umi_reconciliation_aggregate.csv", index=False)

    # ---- Export literature-score summaries and source-signature QC, without cells ----
    score_tables = []
    for lineage, dirname in [("Malignant", "malignant_scores"), ("Myeloid", "myeloid_scores")]:
        source = args.local / dirname
        qc = pd.read_csv(source / "program_qc.csv").assign(lineage=lineage)
        score_tables.append(qc)
        summary = pd.read_csv(source / "program_summary.csv")
        id_column = "section_id"
        identifiers = [id_column, "domain", "state_fine"]
        value_columns = [column for column in summary if column not in identifiers]
        long = summary.melt(id_vars=identifiers, value_vars=value_columns,
                            var_name="program_score", value_name="mean_ucell")
        long["lineage"] = lineage
        score_aggregate = long.groupby(["lineage", "domain", "state_fine", "program_score"],
                                       observed=True).agg(
            n_sections=(id_column, "nunique"), mean_ucell=("mean_ucell", "mean"),
            median_ucell=("mean_ucell", "median")).reset_index()
        score_aggregate.rename(columns={"state_fine": "state"}).to_csv(
            args.out / f"task23_{dirname}_program_scores_aggregate.csv", index=False)
        for filename in ["score_manifest.csv", "program_qc.csv", "reference_gene_qc.csv",
                         "unmeasured_program_genes.csv", "excluded_program_genes.csv", "ucell_parameters.csv"]:
            table = pd.read_csv(source / filename)
            if "section_id" in table or "cell_id" in table or "sample_id" in table:
                raise ValueError(f"cell-level identifiers found in {filename}")
            table.insert(0, "lineage", lineage)
            table.to_csv(args.out / f"task23_{dirname}_{filename}", index=False)
    pd.concat(score_tables, ignore_index=True).to_csv(args.out / "task23_program_qc_all_lineages.csv", index=False)

    # ---- Export patient-held-out predictions and spatial-model diagnostics ----
    model_root = args.local / "models"
    prediction = pd.read_csv(model_root / "heldout_prediction.csv")
    prediction.groupby(["outcome", "cohort", "state_adjust", "model"], observed=True).agg(
        n_patient_folds=("heldout", "nunique"), mean_r2=("r2", "mean"), median_r2=("r2", "median"),
        mean_delta_r2=("delta_r2", "mean"), median_delta_r2=("delta_r2", "median"),
        positive_delta_folds=("delta_r2", lambda value: int((value > 0).sum()))
    ).reset_index().to_csv(args.out / "task24_holdout_prediction_aggregate.csv", index=False)
    effects = pd.read_csv(model_root / "patient_effects.csv")
    effects.groupby(["outcome", "cohort", "state_adjust", "width", "exposure"], observed=True).agg(
        n_sections=("section_id", "nunique"), mean_beta=("beta", "mean"), median_beta=("beta", "median"),
        beta_q25=("beta", lambda value: value.quantile(.25)),
        beta_q75=("beta", lambda value: value.quantile(.75))
    ).reset_index().to_csv(args.out / "task24_patient_effect_aggregate.csv", index=False)
    model_qc = pd.read_csv(model_root / "model_qc.csv")
    model_qc.groupby(["outcome", "cohort", "state_adjust", "width", "status"], observed=True).agg(
        n_sections=("section_id", "nunique"), median_n=("n", "median"), median_blocks=("blocks", "median"),
        median_condition=("condition", "median"), median_residual_rho=("residual_rho", "median")
    ).reset_index().to_csv(args.out / "task24_model_qc_aggregate.csv", index=False)

    # ---- Export DESeq2 gene-level aggregate results and support tables ----
    de_root = args.local / "de"
    for threshold in [30, 50, 100]:
        coverage_path = de_root / f"coverage_{threshold}.csv.gz"
        if coverage_path.exists():
            save_anonymous(args.out / f"task25_de_coverage_{threshold}.csv", pd.read_csv(coverage_path), section_map)
        for prefix in ["de", "patient_effects", "loo"]:
            source_path = de_root / f"{prefix}_{threshold}.csv.gz"
            if source_path.exists():
                frame = pd.read_csv(source_path)
                if prefix == "de":
                    frame.to_csv(args.out / f"task25_de_{threshold}.csv", index=False)
                else:
                    value = "effect" if prefix == "patient_effects" else "lfc"
                    frame.groupby(["contrast", "gene"], observed=True).agg(
                        n_patient_folds=("heldout" if prefix == "loo" else "section_id", "nunique"),
                        median_effect=(value, "median"), mean_effect=(value, "mean"),
                        direction_agreement=(value, lambda x: float((np.sign(x) == np.sign(x.median())).mean()))
                    ).reset_index().to_csv(args.out / f"task25_{prefix}_aggregate_{threshold}.csv", index=False)

    # ---- Copy source-verified public programs and their provenance verbatim ----
    reference = args.local / "reference_programs_verified"
    for filename in ["programs.csv", "program_manifest.csv", "unavailable_programs.csv", "frozen_state_markers.csv"]:
        source = reference / filename
        if source.exists():
            pd.read_csv(source).to_csv(args.out / f"task23_{filename}", index=False)


if __name__ == "__main__":
    # ---- Declare the frozen local inputs and repository-safe output directory ----
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--baseline", type=Path, required=True)
    parser.add_argument("--local", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    run(parser.parse_args())
