"""Rank only fully audited candidates; retain incomplete evidence as unranked."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd


# Evidence dimensions are defined in PHASE4_TASKS.md; larger values mean stronger support.
EVIDENCE = [
    "interior_robustness",
    "patient_consistency",
    "state_specificity",
    "L1_adjusted",
    "LR_support",
    "novelty",
    "feasibility",
]


def run(args):
    # ---- Read and validate the manually reviewed evidence table ----
    table = pd.read_csv(args.evidence)
    required = ["candidate", "evidence_source", "known_control", *EVIDENCE]
    if not set(required).issubset(table.columns):
        raise ValueError("missing audited evidence columns")
    if table.candidate.duplicated().any():
        raise ValueError("candidate names must be unique")
    values = table[EVIDENCE].apply(pd.to_numeric, errors="coerce")
    if (table[EVIDENCE].notna() & values.isna()).any().any():
        raise ValueError("evidence values must be numeric or explicitly blank")
    table[EVIDENCE] = values

    # ---- Preserve missing evidence and separate established controls ----
    controls = table.known_control.astype(str).str.lower().isin(["true", "1", "yes"])
    complete = table[EVIDENCE].notna().all(axis=1) & table.evidence_source.notna()
    rankable = complete & ~controls
    table["evidence_complete"] = complete
    table["ranking_status"] = np.where(
        controls, "known_control",
        np.where(rankable, "ranked", "unrankable_missing_evidence"),
    )
    table["mean_ordinal_rank"] = np.nan
    table["pareto_dominators"] = np.nan

    # ---- Rank complete candidates without inventing numerical weights ----
    if rankable.any():
        ranked = table.loc[rankable, EVIDENCE].rank(axis=0, ascending=False, method="average")
        table.loc[rankable, "mean_ordinal_rank"] = ranked.mean(axis=1)
        matrix = table.loc[rankable, EVIDENCE].to_numpy(float)
        dominators = np.zeros(len(matrix), dtype=int)
        for i, candidate in enumerate(matrix):
            at_least_as_strong = (matrix >= candidate).all(axis=1)
            strictly_stronger = (matrix > candidate).any(axis=1)
            dominators[i] = int(np.sum(at_least_as_strong & strictly_stronger))
        table.loc[rankable, "pareto_dominators"] = dominators

        # Leave one evidence dimension out in turn to show ordinal-rank sensitivity.
        for dropped in EVIDENCE:
            retained = [key for key in EVIDENCE if key != dropped]
            column = f"mean_rank_without_{dropped}"
            table[column] = np.nan
            leave_one_out = table.loc[rankable, retained].rank(
                axis=0, ascending=False, method="average"
            ).mean(axis=1)
            table.loc[rankable, column] = leave_one_out

    # ---- Save all candidates, including controls and those lacking evidence ----
    args.out.parent.mkdir(parents=True, exist_ok=True)
    table.sort_values(
        ["ranking_status", "mean_ordinal_rank"],
        ascending=[True, True],
        na_position="last",
    ).to_csv(args.out, index=False)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--evidence", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    run(parser.parse_args())
