"""Annotate measured LIANA pairs with the local CellChatDB export and rank them."""
from pathlib import Path

import pandas as pd

LAYER1_MECHANISMS = {"Secreted Signaling", "ECM-Receptor"}
PAIR = ["ligand", "receptor"]
HERE = Path(__file__).resolve().parent
CATALOG = HERE.parent / "results/1108/three_level_pathways/cellchat_interaction.csv"


def rank_layer1(full: pd.DataFrame, out: Path) -> None:
    # Match complete molecular identifiers. Complexes are never split into subunits.
    db = pd.read_csv(CATALOG, usecols=PAIR + ["annotation"]).dropna()
    annotations = (
        db.groupby(PAIR)["annotation"]
        .agg(lambda values: "|".join(sorted(set(values))))
        .rename("cellchat_annotation")
        .reset_index()
    )
    annotated = full.merge(annotations, how="left", on=PAIR, validate="many_to_one")
    # Ambiguous pairs with a mechanism outside the admitted classes are excluded.
    allowed = annotated.cellchat_annotation.fillna("").map(
        lambda value: set(value.split("|")).issubset(LAYER1_MECHANISMS)
    )
    # The objective specifies these four gates and the product used for ranking.
    qualified = annotated.loc[
        allowed & annotated.pass_endog_gate.eq(True) & annotated.p_perm.lt(0.05)
        & annotated.z_perm_in_domain.gt(2.0) & annotated.domain_spec_z.gt(1.0)
    ].copy()
    qualified["rank_score"] = qualified.lr_score_50um * qualified.z_perm_in_domain
    qualified = qualified.sort_values(
        ["domain", "rank_score", "ligand", "receptor", "sender", "receiver"],
        ascending=[True, False, True, True, True, True],
    )
    # Keep the full gated ranking as well as the five displayed rows per domain.
    qualified.to_parquet(out / "layer1_cci_50um_gated_rank.parquet", index=False)
    qualified.groupby("domain", sort=False).head(5).to_csv(
        out / "layer1_cci_50um_top_by_domain.csv", index=False
    )
    hubs = qualified.groupby(["domain", "sender", "receiver"], as_index=False).agg(
        n_sig_lr=("lr_score_50um", "count"),
        sum_score=("lr_score_50um", "sum"),
        mean_z=("z_perm_in_domain", "mean"),
    )
    hubs.to_parquet(out / "layer1_cci_50um_lineage_hubs.parquet", index=False)
    print(f"CellChatDB-qualified rows: {len(qualified):,}; lineage hubs: {len(hubs):,}")


if __name__ == "__main__":
    # Existing pair-level scores and permutation statistics can be reused.
    output = HERE / "outputs"
    rank_layer1(pd.read_parquet(output / "layer1_cci_50um_lr_scores.parquet"), output)
