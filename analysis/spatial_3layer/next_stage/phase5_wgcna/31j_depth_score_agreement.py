"""Compare frozen training scores on identical reference/thinned metacell rows.

Uses the fixed-PC score definition in 31_project_modules.py. Never flips score
signs using held-out data. Section-specific Spearman correlations are descriptive.
"""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd


def project(expression, metadata, network):
    # --- Use frozen training means/scales/loadings; do not fit a test PCA ---
    loadings = pd.read_csv(network / "loadings.csv")
    design = pd.read_csv(network / "network_design.csv").iloc[0]
    result = pd.DataFrame(index=expression.index)
    for module, load in loadings.groupby("module", sort=True):
        values = expression.loc[:, load.gene].to_numpy().copy()
        if str(design.patient_centered).lower() == "true":
            for section in metadata.section_id.unique():
                rows = metadata.section_id.eq(section).to_numpy()
                values[rows] -= values[rows].mean(axis=0)
        result[module] = ((values - load["mean"].to_numpy()) / load.sd.to_numpy()) @ load.loading.to_numpy()
    return result


def run(args):
    # --- Require exact row correspondence for a depth-only comparison ---
    original = pd.read_csv(args.reference / "metacell_logexpr.local.csv.gz", index_col=0)
    thinned = pd.read_csv(args.depth / "metacell_logexpr.local.csv.gz", index_col=0)
    metadata = pd.read_csv(args.reference / "metacell_metadata.local.csv").set_index("metacell").loc[original.index]
    if not original.index.equals(thinned.index) or not original.columns.equals(thinned.columns):
        raise ValueError("Depth comparison requires identical metacells and training genes")
    ref_network = args.reference / "network_centered"
    baseline = project(original, metadata, ref_network)
    fixed_thin = project(thinned, metadata, ref_network)
    refit_thin = project(thinned, metadata, args.depth / "network_centered")
    alignment = pd.read_csv(args.depth / "depth_alignment/module_alignment.csv")

    # --- Separate sampling noise from changes in independently refitted modules ---
    comparisons = [("fixed_loading_depth", module, module, baseline, fixed_thin) for module in baseline]
    comparisons += [("refit_on_same_thinned_rows", row.reference_module, row.alternative_module, fixed_thin, refit_thin)
                    for row in alignment.itertuples()]
    rows = []
    for kind, left, right, first, second in comparisons:
        for section, ids in metadata.groupby("section_id", sort=True).groups.items():
            x, y = first.loc[ids, left], second.loc[ids, right]
            # Minimum support follows PHASE5_TASKS, rather than treating tiny groups as evidence.
            rho = x.corr(y, method="spearman") if len(ids) >= 30 else np.nan
            rows.append(dict(comparison=kind, reference_module=left, alternative_module=right,
                             section_id=section, role=metadata.loc[ids, "role"].iloc[0],
                             n_metacells=len(ids), spearman_rho=rho))
    pd.DataFrame(rows, columns=["comparison", "reference_module", "alternative_module", "section_id", "role", "n_metacells", "spearman_rho"]).to_csv(
        args.depth / "depth_score_agreement.local.csv", index=False)


if __name__ == "__main__":
    # --- Command-line paths stay local; public export must anonymize section IDs ---
    parser = argparse.ArgumentParser()
    parser.add_argument("--reference", type=Path, required=True)
    parser.add_argument("--depth", type=Path, required=True)
    run(parser.parse_args())
