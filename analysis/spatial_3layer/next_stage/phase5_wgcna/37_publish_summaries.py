"""Create public, patient-anonymized aggregate tables from private Phase 5 results."""

# Keep all private cell-level tables outside Git. This script writes only cohort-level summaries.
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
import anndata as ad


def read_csv(path: Path) -> pd.DataFrame:
    """Read an optional CSV result, returning an empty frame when unavailable."""
    return pd.read_csv(path) if path.exists() else pd.DataFrame()


def list_folds(base: Path, lineage: str):
    """Find completed primary size-25 leave-one-patient-out folders in stable order."""
    return sorted((base / f"{lineage}_all").glob("holdout_*_size25"), key=lambda p: p.name)


def build_network_summary(base: Path) -> pd.DataFrame:
    """Summarize network size and training-only soft-threshold choices by anonymous fold."""
    rows = []
    for lineage in ("malignant", "myeloid"):
        for fold_no, folder in enumerate(list_folds(base, lineage), start=1):
            for mode in ("centered", "uncentered"):
                net = folder / f"network_{mode}"
                status = read_csv(net / "module_status.csv")
                power = read_csv(net / "selected_power.csv")
                genes = read_csv(folder / "training_genes.csv")
                rows.append({
                    "lineage": lineage,
                    "fold": f"Fold_{fold_no:02d}",
                    "expression_mode": mode,
                    "network_status": status.status.iloc[0] if len(status) else "missing",
                    "modules_excluding_grey": int(status.n_modules.iloc[0]) if len(status) else np.nan,
                    "grey_genes": int(status.n_grey.iloc[0]) if len(status) else np.nan,
                    "selected_power": int(power.power.iloc[0]) if len(power) else np.nan,
                    "power_rule": power.selection.iloc[0] if len(power) else "missing",
                    "training_genes_selected": len(genes),
                })
    return pd.DataFrame(rows)


def build_network_size_sensitivity(base: Path) -> pd.DataFrame:
    """Summarize centered network refits at the task-defined 20- and 30-cell sizes."""
    rows = []
    for lineage in ("malignant", "myeloid"):
        for fold_no, primary in enumerate(list_folds(base, lineage), start=1):
            local_fold = primary.name.split("_")[1]
            for size in (20, 30):
                net = base / f"{lineage}_all" / f"holdout_{local_fold}_size{size}" / "network_centered"
                status = read_csv(net / "module_status.csv")
                power = read_csv(net / "selected_power.csv")
                rows.append({
                    "lineage": lineage,
                    "fold": f"Fold_{fold_no:02d}",
                    "metacell_size": size,
                    "network_status": status.status.iloc[0] if len(status) else "not_run",
                    "modules_excluding_grey": int(status.n_modules.iloc[0]) if len(status) else np.nan,
                    "selected_power": int(power.power.iloc[0]) if len(power) else np.nan,
                })
    return pd.DataFrame(rows)


def build_network_size_alignment(base: Path) -> pd.DataFrame:
    """Summarize gene-set correspondence between size-25 and alternate-size networks."""
    rows = []
    for lineage in ("malignant", "myeloid"):
        for fold_no, primary in enumerate(list_folds(base, lineage), start=1):
            for size in (20, 30):
                d = primary / f"size_alignment_{size}"
                qc = read_csv(d / "alignment_qc.csv")
                ali = read_csv(d / "module_alignment.csv")
                rows.append({
                    "lineage": lineage,
                    "fold": f"Fold_{fold_no:02d}",
                    "metacell_size": size,
                    "size25_modules": int(qc.reference_modules.iloc[0]) if len(qc) else np.nan,
                    "alternate_size_modules": int(qc.alternative_modules.iloc[0]) if len(qc) else np.nan,
                    "matched_modules": int(qc.matched_modules.iloc[0]) if len(qc) else np.nan,
                    "mean_gene_jaccard": float(ali.jaccard.mean()) if len(ali) else np.nan,
                })
    return pd.DataFrame(rows)


def build_metacell_summary(base: Path) -> pd.DataFrame:
    """Collapse section-level cell coverage to lineage, fold, and requested size."""
    rows = []
    for lineage in ("malignant_all", "myeloid_all"):
        root = base / lineage
        # Map local section IDs to anonymous fold labels without writing the key to disk.
        primary = sorted(root.glob("holdout_*_size25"), key=lambda p: p.name)
        fold_map = {p.name.split("_")[1]: f"Fold_{i:02d}" for i, p in enumerate(primary, start=1)}
        for folder in sorted(root.glob("holdout_*_size*"), key=lambda p: p.name):
            cov = read_csv(folder / "metacell_coverage.csv")
            if cov.empty:
                continue
            fold = folder.name.split("_")[1]
            size = int(folder.name.rsplit("size", 1)[1])
            cell_col = next((c for c in ("positive_cells", "n_positive_cells", "n_cells") if c in cov), None)
            mc_col = next((c for c in ("metacells", "n_metacells", "n_mc") if c in cov), None)
            left_col = next((c for c in ("unused_cells", "n_unused", "leftover_cells", "unused_positive_cells") if c in cov), None)
            cells = int(cov[cell_col].sum()) if cell_col else np.nan
            mcs = int(cov[mc_col].sum()) if mc_col else np.nan
            leftover = int(cov[left_col].sum()) if left_col else np.nan
            rows.append({
                "lineage": lineage.removesuffix("_all"),
                "fold": fold_map.get(fold, "unmapped"),
                "metacell_size": size,
                "sections_with_coverage": len(cov),
                "cells_covered": cells,
                "metacells": mcs,
                "unused_cells": leftover,
                "coverage_fraction": (mcs * size / cells) if cells and mcs and size else np.nan,
            })
    return pd.DataFrame(rows)


def build_alignment_summary(base: Path) -> pd.DataFrame:
    """Summarize centered versus uncentered module concordance without sample labels."""
    rows = []
    for lineage in ("malignant", "myeloid"):
        for fold_no, folder in enumerate(list_folds(base, lineage), start=1):
            d = folder / "mode_alignment"
            qc = read_csv(d / "alignment_qc.csv")
            ali = read_csv(d / "module_alignment.csv")
            agreement = read_csv(d / "patient_score_agreement.local.csv")
            rows.append({
                "lineage": lineage,
                "fold": f"Fold_{fold_no:02d}",
                "centered_modules": int(qc.reference_modules.iloc[0]) if len(qc) else np.nan,
                "uncentered_modules": int(qc.alternative_modules.iloc[0]) if len(qc) else np.nan,
                "matched_modules": int(qc.matched_modules.iloc[0]) if len(qc) else np.nan,
                "mean_gene_jaccard": float(ali.jaccard.mean()) if len(ali) else np.nan,
                "median_patient_score_rho": float(agreement.spearman_rho.median()) if "spearman_rho" in agreement and len(agreement) else np.nan,
                "median_score_shift": float(agreement.mean_score_shift.median()) if "mean_score_shift" in agreement and len(agreement) else np.nan,
            })
    return pd.DataFrame(rows)


def build_task32_summary(base: Path) -> pd.DataFrame:
    """Summarize cNMF, DEG, and literature evidence availability and overlap statistics."""
    rows = []
    for lineage in ("malignant", "myeloid"):
        for fold_no, folder in enumerate(list_folds(base, lineage), start=1):
            d = folder / "task32_cross"
            qc = read_csv(d / "crossvalidation_qc.csv")
            overlap = read_csv(d / "gene_overlap.csv")
            for _, item in qc.iterrows():
                rows.append({
                    "lineage": lineage,
                    "fold": f"Fold_{fold_no:02d}",
                    "evidence_type": item.evidence_type,
                    "n_inputs": int(item.n_inputs),
                    "common_genes": int(item.common_genes),
                    "availability": item.status,
                    "overlap_tests": len(overlap),
                    "max_overlap_genes": int(overlap.overlap.max()) if len(overlap) else 0,
                    "max_jaccard": float(overlap.jaccard.max()) if len(overlap) else np.nan,
                    "min_overlap_p": float(overlap.p.min()) if len(overlap) else np.nan,
                    "min_overlap_fdr": float(overlap.fdr.min()) if "fdr" in overlap and len(overlap) else np.nan,
                    "n_overlap_fdr_below_005": int((overlap.fdr < 0.05).sum()) if "fdr" in overlap and len(overlap) else 0,
                })
    return pd.DataFrame(rows)


def build_task32_score_correlation_summary(base: Path) -> pd.DataFrame:
    """Summarize per-section cNMF-to-WGCNA correlations without section identifiers."""
    rows = []
    folders = list_folds(base, "malignant")
    section_to_fold = {
        folder.name.split("_")[1]: f"Fold_{fold_no:02d}"
        for fold_no, folder in enumerate(folders, start=1)
    }
    for fold_no, folder in enumerate(folders, start=1):
        corr = read_csv(folder / "task32_cross" / "score_correlation.csv")
        if corr.empty:
            continue

        # The private table contains one cell-level Spearman result per section and program pair.
        corr["section_fold"] = corr.section_id.astype(str).map(section_to_fold)
        corr = corr.dropna(subset=["section_fold", "rho"])
        holdout_fold = f"Fold_{fold_no:02d}"
        for (module, program), group in corr.groupby(["module", "program"], dropna=False):
            heldout = group.loc[group.section_fold.eq(holdout_fold), "rho"]
            training = group.loc[~group.section_fold.eq(holdout_fold), "rho"]
            rows.append({
                "lineage": "malignant",
                "wgcna_fold": holdout_fold,
                "module": module,
                "cnmf_program": program,
                "sections_compared": int(group.section_fold.nunique()),
                "median_rho_all_sections": float(group.rho.median()),
                "heldout_rho": float(heldout.median()) if len(heldout) else np.nan,
                "training_median_rho": float(training.median()) if len(training) else np.nan,
                "positive_section_fraction": float((group.rho > 0).mean()),
                "median_cells_per_section": float(group.n_cells.median()),
            })
    return pd.DataFrame(rows)


def build_task33_summary(base: Path) -> pd.DataFrame:
    """Aggregate held-out prediction metrics by anonymous fold and model."""
    rows = []
    for fold_no, folder in enumerate(list_folds(base, "malignant"), start=1):
        pred = read_csv(folder / "task33_models" / "heldout_prediction.csv")
        if pred.empty:
            continue
        group = pred.groupby(["outcome", "cohort", "state_adjust", "model"], dropna=False)
        for keys, d in group:
            rows.append({
                "fold": f"Fold_{fold_no:02d}",
                "outcome": keys[0],
                "cohort": keys[1],
                "state_adjusted": bool(keys[2]),
                "model": keys[3],
                "n_train": int(d.n_train.min()),
                "n_test": int(d.n_test.max()),
                "heldout_r2": float(d.r2.mean()),
                "delta_r2": float(d.delta_r2.mean()) if d.delta_r2.notna().any() else np.nan,
            })
    return pd.DataFrame(rows)


def build_task34_summary(base: Path) -> pd.DataFrame:
    """Summarize malignant-receiver/myeloid-sender models per anonymous held-out fold."""
    rows = []
    primary = list_folds(base, "malignant")
    fold_map = {p.name.split("_")[1]: f"Fold_{i:02d}" for i, p in enumerate(primary, start=1)}
    folders = sorted(base.glob("spatial_*_size25"), key=lambda p: p.name)
    for folder in folders:
        effects = read_csv(folder / "models" / "module_patient_effects.csv")
        if effects.empty or "term" not in effects:
            continue
        cols = [c for c in ("receiver_module", "sender_module", "width", "term") if c in effects]
        for keys, d in effects.groupby(cols, dropna=False):
            keys = keys if isinstance(keys, tuple) else (keys,)
            rec = {c: v for c, v in zip(cols, keys)}
            rec.update({
                "receiver_lineage": "malignant",
                "sender_lineage": "myeloid",
                "fold": fold_map.get(folder.name.split("_")[1], "unmapped"),
                "patient_fits": int(d.beta.notna().sum()),
                "median_beta": float(d.beta.median()),
                "positive_patient_fits": int((d.beta > 0).sum()),
                "median_ci_low": float(d.lo.median()) if "lo" in d else np.nan,
                "median_ci_high": float(d.hi.median()) if "hi" in d else np.nan,
            })
            rows.append(rec)
    return pd.DataFrame(rows)


def build_task35_summary(base: Path) -> pd.DataFrame:
    """Publish interaction-level evidence summaries without patient identifiers."""
    frames = []
    for lineage in ("malignant", "myeloid"):
        for fold_no, folder in enumerate(list_folds(base, lineage), start=1):
            d = read_csv(folder / "task35_hub_evidence.csv")
            if len(d):
                d["receiver_lineage"] = "malignant" if lineage == "malignant" else "myeloid"
                d["sender_lineage"] = "myeloid" if lineage == "malignant" else "malignant"
                d["fold"] = f"Fold_{fold_no:02d}"
                frames.append(d)
    if not frames:
        return pd.DataFrame()
    all_rows = pd.concat(frames, ignore_index=True)
    group_cols = [c for c in ("receiver_lineage", "sender_lineage", "ligand", "receptor", "mode", "sender_module", "receiver_module") if c in all_rows]
    return all_rows.groupby(group_cols, dropna=False).agg(
        supporting_folds=("fold", "nunique"),
        max_supporting_patients=("n_patients", "max"),
        median_score=("median_score", "median"),
        median_ligand_kME=("ligand_kME", "median"),
        median_receptor_kME=("receptor_kME", "median"),
        median_receptor_lfc=("receptor_lfc", "median"),
        best_receptor_fdr=("receptor_fdr", "min"),
    ).reset_index()


def build_task36_summary(base: Path) -> pd.DataFrame:
    """Aggregate domain-purity support and keep the number of blocked folds explicit."""
    rows = []
    for fold_no, folder in enumerate(list_folds(base, "malignant"), start=1):
        d = read_csv(folder / "task36_topology" / "domain_support.csv")
        if d.empty:
            continue
        rows.append({
            "fold": f"Fold_{fold_no:02d}",
            "patients_evaluated": len(d),
            "patients_with_30plus_matched_metacells": int((d.matched >= 30).sum()),
            "total_matched_metacells": int(d.matched.sum()),
            "status": "ok" if (d.matched >= 30).any() else "BLOCKED",
        })
    return pd.DataFrame(rows)


def build_compartment_summary(base: Path) -> pd.DataFrame:
    """Combine all-fold same-cell score comparisons while dropping local section IDs."""
    frames = []
    for lineage in ("malignant", "myeloid"):
        for fold_no, folder in enumerate(list_folds(base, lineage), start=1):
            for p in folder.glob("compartment_*.csv"):
                d = read_csv(p)
                if len(d):
                    d["lineage"] = lineage
                    d["fold"] = f"Fold_{fold_no:02d}"
                    d["compartment"] = p.stem.removeprefix("compartment_")
                    d["heldout_flag"] = d.section_id.astype(str).eq(folder.name.split("_")[1])
                    frames.append(d)
    if not frames:
        return pd.DataFrame()
    all_rows = pd.concat(frames, ignore_index=True)
    grouped = []
    for keys, d in all_rows.groupby(["lineage", "fold", "compartment", "module"], dropna=False):
        heldout = d[d.heldout_flag]
        train = d[~d.heldout_flag]
        grouped.append({
            "lineage": keys[0], "fold": keys[1], "compartment": keys[2], "module": keys[3],
            "sections_supported": int(d.rho.notna().sum()),
            "median_common_cells": float(d.n_common.median()),
            "median_score_rho_all_sections": float(d.rho.median()),
            "heldout_score_rho": float(heldout.rho.median()) if len(heldout) else np.nan,
            "training_score_rho_median": float(train.rho.median()) if len(train) else np.nan,
            "median_score_shift_all_sections": float(d.mean_score_shift.median()),
            "median_umi_reference": float(d.median_umi_reference.median()),
            "median_umi_alternative": float(d.median_umi_alternative.median()),
        })
    return pd.DataFrame(grouped)


def build_fixed_proliferation_network_summary(base: Path) -> pd.DataFrame:
    """Publish a cohort-level summary of the limited-support descriptive state network."""
    # Keep the private holdout name and section identifiers out of the public summary.
    root = base / "malignant_proliferation_three_patient_descriptive"
    runs = sorted(root.glob("holdout_*_size25"))
    if not runs:
        return pd.DataFrame()
    folder = runs[0]
    design = read_csv(folder / "design.csv")
    metadata = read_csv(folder / "metacell_metadata.local.csv")
    if design.empty or metadata.empty:
        return pd.DataFrame()

    # Count training support without exporting any local section labels.
    training = metadata[metadata.role.eq("train")]
    heldout = metadata[metadata.role.eq("heldout")]
    per_section = training.groupby("section_id", observed=True).size()
    training_genes = read_csv(folder / "training_genes.csv")

    # Read the centered and uncentered fits using the same public fields.
    modes = {}
    for mode in ("centered", "uncentered"):
        network = folder / f"network_{mode}"
        status = read_csv(network / "module_status.csv")
        power = read_csv(network / "selected_power.csv")
        network_design = read_csv(network / "network_design.csv")
        modes[mode] = {
            "status": status.status.iloc[0] if len(status) else "missing",
            "modules": int(status.n_modules.iloc[0]) if len(status) else np.nan,
            "grey_genes": int(status.n_grey.iloc[0]) if len(status) else np.nan,
            "power": int(power.power.iloc[0]) if len(power) else np.nan,
            "training_metacells": int(network_design.n_train.iloc[0]) if len(network_design) else np.nan,
            "metacells_per_patient": int(network_design.n_per_patient.iloc[0]) if len(network_design) else np.nan,
        }

    # The 30-metacell heldout gate is specified in PHASE5_TASKS.md.
    heldout_metacells = int(len(heldout))
    validation_status = "BLOCKED_heldout_support" if heldout_metacells < 30 else "NOT_RUN"
    return pd.DataFrame([{
        "state": "Proliferation",
        "analysis_scope": "descriptive_training_only",
        "training_patients": int(training.section_id.nunique()),
        "available_training_metacells": int(len(training)),
        "available_metacells_per_training_patient_min": int(per_section.min()) if len(per_section) else np.nan,
        "available_metacells_per_training_patient_median": float(per_section.median()) if len(per_section) else np.nan,
        "available_metacells_per_training_patient_max": int(per_section.max()) if len(per_section) else np.nan,
        "centered_training_metacells_used": modes["centered"]["training_metacells"],
        "centered_metacells_used_per_patient": modes["centered"]["metacells_per_patient"],
        "training_genes": int(len(training_genes)),
        "centered_status": modes["centered"]["status"],
        "centered_modules": modes["centered"]["modules"],
        "centered_grey_genes": modes["centered"]["grey_genes"],
        "centered_power": modes["centered"]["power"],
        "uncentered_status": modes["uncentered"]["status"],
        "uncentered_modules": modes["uncentered"]["modules"],
        "uncentered_grey_genes": modes["uncentered"]["grey_genes"],
        "uncentered_power": modes["uncentered"]["power"],
        "uncentered_training_metacells_used": modes["uncentered"]["training_metacells"],
        "uncentered_metacells_used_per_patient": modes["uncentered"]["metacells_per_patient"],
        "heldout_metacells": heldout_metacells,
        "heldout_validation_status": validation_status,
    }])


def build_fixed_state_support(matrix: Path) -> pd.DataFrame:
    """Report aggregate support for fixed Proliferation without publishing section labels."""
    obj = ad.read_h5ad(matrix, backed="r")
    obs = obj.obs
    cells = obs.loc[(obs.final_lineage == "Malignant") & (obs.state_fine == "Proliferation")]
    counts = cells.groupby("section_id", observed=True).size()
    rows = []
    for size in (20, 25, 30):
        # The >=30 metacells per patient threshold comes directly from the Phase 5 task specification.
        supported = set(counts.index[counts >= size * 30])
        valid_folds = sum(
            1 for heldout in counts.index
            if heldout in supported and sum(s in supported for s in counts.index if s != heldout) >= 3
        )
        rows.append({
            "state": "Proliferation",
            "metacell_size": size,
            "total_cells": int(counts.sum()),
            "sections": int(len(counts)),
            "min_cells_per_section": int(counts.min()),
            "max_cells_per_section": int(counts.max()),
            "sections_meeting_30_metacells": int(len(supported)),
            "valid_loso_folds": int(valid_folds),
            "status": "supported" if valid_folds else "BLOCKED",
        })
    obj.file.close()
    return pd.DataFrame(rows)


def build_preservation_summary(base: Path) -> pd.DataFrame:
    """Publish WGCNA module-preservation metrics without local section identifiers."""
    rows = []
    for lineage in ("malignant", "myeloid"):
        for fold_no, primary in enumerate(list_folds(base, lineage), start=1):
            folder = primary / "preservation"
            qc = read_csv(folder / "preservation_qc.csv")
            fold = f"Fold_{fold_no:02d}"
            if qc.empty:
                rows.append({"lineage": lineage, "fold": fold, "module": "not_ready", "status": "PENDING"})
                continue
            status = str(qc.status.iloc[0])
            if status != "ok":
                rows.append({"lineage": lineage, "fold": fold, "module": "none", "status": status,
                             "permutations": int(qc.permutations.iloc[0]) if "permutations" in qc else np.nan})
                continue
            z = read_csv(folder / "preservation_Z.csv")
            observed = read_csv(folder / "preservation_observed.csv")
            if z.empty or observed.empty:
                rows.append({"lineage": lineage, "fold": fold, "module": "not_ready", "status": "PENDING"})
                continue
            # write.csv stores the WGCNA module color as the first unnamed column.
            module_col = z.columns[0]
            z = z.set_index(module_col)
            observed = observed.set_index(observed.columns[0])
            common = [m for m in z.index if m in observed.index and str(m).lower() not in ("grey", "gray", "gold")]
            for module in common:
                rows.append({
                    "lineage": lineage,
                    "fold": fold,
                    "module": str(module),
                    "module_size": float(z.loc[module, "moduleSize"]) if "moduleSize" in z else np.nan,
                    "reference_metacells": int(qc.n_reference.iloc[0]),
                    "heldout_metacells": int(qc.n_test.iloc[0]),
                    "genes": int(qc.genes.iloc[0]),
                    "permutations": int(qc.permutations.iloc[0]),
                    "Zsummary_pres": float(z.loc[module, "Zsummary.pres"]) if "Zsummary.pres" in z else np.nan,
                    "medianRank_pres": float(observed.loc[module, "medianRank.pres"]) if "medianRank.pres" in observed else np.nan,
                    "status": status,
                })
    return pd.DataFrame(rows)


def build_robustness_summary(base: Path, kind: str) -> pd.DataFrame:
    """Export only fold aggregates; unfinished analyses never become zero effects."""
    rows = []
    folder = "seed_repeats" if kind == "seed" else "depth_sensitivity"
    alignment_name = "seed_alignment" if kind == "seed" else "depth_alignment"
    for lineage in ("malignant", "myeloid"):
        for fold_no, reference in enumerate(list_folds(base, lineage), start=1):
            root = base / folder / lineage / reference.name
            qc = read_csv(root / alignment_name / "alignment_qc.csv")
            row = dict(lineage=lineage, fold=f"Fold_{fold_no:02d}", sensitivity=kind, status="PENDING")
            if not qc.empty:
                # Alignment QC includes valid all-grey outcomes, not just successful matches.
                row.update(qc.iloc[0].to_dict())
                row["status"] = "networks_aligned"
                pairs = read_csv(root / alignment_name / "module_alignment.csv")
                row["median_jaccard"] = float(pairs.jaccard.median()) if not pairs.empty else np.nan
                design = read_csv(root / "design.csv")
                if not design.empty:
                    row["repeat_seed"] = int(design.seed.iloc[0])
                if kind == "seed":
                    scores = read_csv(root / alignment_name / "patient_score_agreement.local.csv")
                    if not scores.empty and not design.empty:
                        test = scores.section_id.astype(str).eq(str(design.holdout.iloc[0]))
                        row["heldout_median_score_rho"] = float(scores.loc[test, "spearman_rho"].median())
                        row["training_median_score_rho"] = float(scores.loc[~test, "spearman_rho"].median())
                        row["status"] = "ok"
                    elif int(qc.reference_modules.iloc[0]) == 0 or int(qc.alternative_modules.iloc[0]) == 0:
                        row["status"] = "no_matched_modules"
                else:
                    depth = read_csv(root / "depth_design.csv")
                    if not depth.empty:
                        row["target_umi"] = int(depth.target_umi.iloc[0])
                    scores = read_csv(root / "depth_score_agreement.local.csv")
                    if not scores.empty:
                        for comparison, group in scores.groupby("comparison"):
                            for role in ("train", "heldout"):
                                row[f"{comparison}_{role}_median_rho"] = float(group.loc[group.role.eq(role), "spearman_rho"].median())
                        row["status"] = "ok"
                    elif int(qc.reference_modules.iloc[0]) == 0:
                        row["status"] = "no_reference_modules"
            rows.append(row)
    return pd.DataFrame(rows)


def main():
    """Write only anonymized aggregate CSVs to the requested public result directory."""
    parser = argparse.ArgumentParser()
    parser.add_argument("--private-root", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--fixed-state-matrix", type=Path)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    tables = {
        "network_summary.csv": build_network_summary(args.private_root),
        "network_size_sensitivity_summary.csv": build_network_size_sensitivity(args.private_root),
        "network_size_alignment_summary.csv": build_network_size_alignment(args.private_root),
        "metacell_summary.csv": build_metacell_summary(args.private_root),
        "mode_alignment_summary.csv": build_alignment_summary(args.private_root),
        "task32_evidence_summary.csv": build_task32_summary(args.private_root),
        "task32_score_correlation_summary.csv": build_task32_score_correlation_summary(args.private_root),
        "task33_spatial_model_summary.csv": build_task33_summary(args.private_root),
        "task34_spatial_effects_summary.csv": build_task34_summary(args.private_root),
        "task35_interaction_summary.csv": build_task35_summary(args.private_root),
        "task36_domain_support_summary.csv": build_task36_summary(args.private_root),
        "task31_compartment_summary.csv": build_compartment_summary(args.private_root),
        "fixed_proliferation_network_summary.csv": build_fixed_proliferation_network_summary(args.private_root),
        "module_preservation_summary.csv": build_preservation_summary(args.private_root),
        "task31_repeat_seed_summary.csv": build_robustness_summary(args.private_root, "seed"),
        "task31_depth_summary.csv": build_robustness_summary(args.private_root, "depth"),
    }
    if args.fixed_state_matrix:
        tables["fixed_state_support.csv"] = build_fixed_state_support(args.fixed_state_matrix)
    for name, frame in tables.items():
        frame.to_csv(args.out / name, index=False)
        print(f"wrote {name}: {len(frame)} rows")


if __name__ == "__main__":
    main()
