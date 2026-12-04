"""Write section-anonymized frozen lineage/state coverage tables."""
import argparse
from pathlib import Path

import pandas as pd


def run(args):
    # ---- Read only the frozen cell roster and verify its unique-cell keys ----
    cells = pd.read_parquet(args.baseline / "cell_metadata.parquet")
    key = ["sample_id", "cell_id"]
    if cells.duplicated(key).any():
        raise ValueError("frozen cell keys are not unique")
    required = {"section_id", "final_lineage", "state_fine"}
    if not required.issubset(cells.columns):
        raise ValueError("frozen cell roster lacks lineage/state labels")

    # ---- Replace section identifiers with stable anonymous tags before export ----
    sections = sorted(cells.section_id.astype(str).unique())
    section_tags = {section: f"S{index:02d}" for index, section in enumerate(sections, start=1)}
    cells["section_tag"] = cells.section_id.astype(str).map(section_tags)

    # ---- Aggregate section-by-lineage-by-state counts and global lineage totals ----
    args.out.mkdir(parents=True, exist_ok=True)
    # Make true zero-count section/state combinations explicit in the table.
    lineage_states = cells[["final_lineage", "state_fine"]].drop_duplicates()
    complete = pd.MultiIndex.from_tuples(
        [
            (section, row.final_lineage, row.state_fine)
            for section in sorted(section_tags.values())
            for row in lineage_states.itertuples(index=False)
        ],
        names=["section_tag", "final_lineage", "state_fine"],
    )
    by_section = (
        cells.groupby(["section_tag", "final_lineage", "state_fine"], observed=True)
        .size()
        .reindex(complete, fill_value=0)
        .rename("n_cells")
        .reset_index()
        .rename(columns={"final_lineage": "lineage", "state_fine": "state"})
        .sort_values(["section_tag", "lineage", "state"], ignore_index=True)
    )
    by_section.to_csv(args.out / "lineage_state_counts_by_section.csv", index=False)
    totals = (
        cells.groupby("final_lineage", observed=True)
        .size()
        .rename("n_cells")
        .reset_index()
        .rename(columns={"final_lineage": "lineage"})
        .sort_values("lineage", ignore_index=True)
    )
    totals.to_csv(args.out / "lineage_cell_totals.csv", index=False)
    pd.DataFrame([{
        "n_cells": len(cells),
        "n_unique_cell_keys": int(cells[key].drop_duplicates().shape[0]),
        "n_sections": len(sections),
        "n_lineages": cells.final_lineage.nunique(),
    }]).to_csv(args.out / "frozen_roster_summary.csv", index=False)


if __name__ == "__main__":
    # ---- Declare local source and aggregate result destinations ----
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--baseline", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    run(parser.parse_args())
