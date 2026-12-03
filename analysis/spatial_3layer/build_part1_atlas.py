"""Build the Part 1 roster, marker summary and exact section pseudobulks."""
import ast
from pathlib import Path

import anndata as ad
import h5py
import numpy as np
import pandas as pd
from scipy import sparse

import s3l_common as C

OUT = C.OUT / "part1_cell_atlas"
FIGURE_SECTIONS = ["2A", "1A", "1B", "2B", "2C", "1C"]
BLIND = set("HLA-DRA HLA-DRB1 HLA-DPA1 HLA-DPB1 HLA-DMA HLA-DMB FCN1 BNIP3".split())
MYE_AXES = ["LA_TAM", "Proinflammatory", "Proliferation", *C.MYE_SUPERVISED]
# The user named these representative genes for the supervised module figures.
MYE_DISPLAY = {
    "Hypoxia": ["VEGFA", "HILPDA"], "IFN": ["ISG15", "IFIT1"],
    "PVM": ["CD163", "MRC1", "LYVE1"], "Monocyte": ["S100A8", "S100A9", "VCAN"],
    "Homeostatic_microglia": ["P2RY12", "CX3CR1", "TMEM119"],
}
ENDOTHELIAL = {
    "Endothelial_BBB_capillary_like", "Endothelial_Arterial_like", "Endothelial_Venous_like"
}


def make_roster():
    """Use the frozen Layer 0 winner and keep the evidence used to assign it."""
    cells = pd.read_parquet(C.OUT / "layer0_cell_master.parquet")
    cells["state_fine"] = "Unresolved"
    mal = cells.final_lineage.eq("Malignant")
    mye = cells.final_lineage.eq("Myeloid")
    cells.loc[mal, "state_fine"] = cells.loc[mal, "mal_mp_state"]
    cells.loc[mye, "state_fine"] = cells.loc[mye, "mye_8state_label"].replace(
        "Unassigned_8state", "Unassigned"
    )
    for axis in MYE_AXES:
        if axis in C.MYE_SUPERVISED:
            score = cells[f"mye_mod_{axis}"]
            standardized = (score - score.mean()) / score.std(ddof=0)
        else:
            standardized = cells[f"mye_mp_z_UCell_{axis}"]
        cells[f"part1_mye_z_{axis}"] = standardized.where(mye)

    # Preserve the original fine state and collapse only confident endothelial subtypes.
    for lineage in C.LINEAGE_ORDER[2:]:
        path = C.PROJECT / f"lv1_{lineage}_final_v1201/{lineage}_final_annotation.parquet"
        annotations = pd.read_parquet(path, columns=C.KEY + ["state", "lv2_state"])
        annotations = annotations.rename(columns={"state": f"state_{lineage}",
                                                   "lv2_state": f"lv2_state_{lineage}"})
        cells = cells.merge(annotations, on=C.KEY, how="left", validate="one_to_one")
        current = cells.final_lineage.eq(lineage)
        cells.loc[current, "state_fine"] = cells.loc[current, f"state_{lineage}"].fillna("Unresolved")
    cells["state_de"] = cells.state_fine.replace(dict.fromkeys(ENDOTHELIAL, "Endothelial"))
    cells["state_de"] = cells.state_de.mask(
        cells.state_de.str.contains("Unassigned|Unresolved|Mixed|Ambient_Astro")
    )
    return cells


def get_panels():
    """Read the frozen panels and append the five supervised scoring panels."""
    panel = pd.read_csv(C.PROJECT / "v1201_summary/state_markers.csv")
    src = C.ROOT / "analysis/gpu_pilot/myeloid_module_scores.py"
    modules = next(ast.literal_eval(node.value) for node in ast.parse(src.read_text(encoding="utf-8")).body
                   if isinstance(node, ast.Assign) and any(
                       isinstance(target, ast.Name) and target.id == "MODULES" for target in node.targets))
    extras = pd.DataFrame([("Myeloid", k, ", ".join(dict.fromkeys(MYE_DISPLAY[k] + modules[k])))
                           for k in C.MYE_SUPERVISED],
                          columns=panel.columns)
    panel = pd.concat([panel, extras], ignore_index=True)
    ambient = set(panel.loc[panel.state.eq("Ambient_Astro_suspect"), "markers"].iat[0].split(", "))
    return panel, ambient


def summarize_counts(cells, panel, ambient):
    """Aggregate exactly from the raw sparse count layer, preserving all genes."""
    path = C.ROOT / "analysis/results/company_cell_level_qc/joint_cell_qc_preprocessed.h5ad"
    obj = ad.read_h5ad(path, backed="r")
    order = pd.MultiIndex.from_frame(obj.obs[C.KEY]).get_indexer(pd.MultiIndex.from_frame(cells[C.KEY]))
    if (order < 0).any():
        raise ValueError("Cell keys missing from raw counts")
    rowmeta = cells.iloc[np.argsort(order)].reset_index(drop=True)
    genes = pd.Index(obj.var["gene_name"].astype(str))
    obj.file.close()
    # Collapse repeated feature symbols by addition, before counting positive cells.
    gene_id, symbols = pd.factorize(genes, sort=False)
    collapse = sparse.csr_matrix((np.ones(len(genes), dtype=np.int64),
                                  (np.arange(len(genes)), gene_id)), shape=(len(genes), len(symbols)))
    fine_keys = ["final_lineage", "state_fine"]
    bulk_keys = ["section_id", "final_lineage", "state_de"]
    fine_code, fine_groups = pd.factorize(pd.MultiIndex.from_frame(rowmeta[fine_keys]))
    bulk_code, bulk_groups = pd.factorize(pd.MultiIndex.from_frame(rowmeta[bulk_keys]))
    bulk = np.zeros((len(bulk_groups), len(symbols)), dtype=np.int64)
    panel_symbols = {g for row in panel.markers for g in row.split(", ")} - BLIND
    marker_id = np.flatnonzero(symbols.isin(panel_symbols))
    detected = np.zeros((len(fine_groups), len(marker_id)), dtype=np.int64)
    logsum = np.zeros_like(detected, dtype=float)
    # Chunk size is only an I/O memory bound. It does not affect the sample definition.
    with h5py.File(path, "r") as handle:
        counts = ad.io.sparse_dataset(handle["layers/counts"])
        for start in range(0, len(rowmeta), 8192):
            end = min(start + 8192, len(rowmeta))
            x = counts[start:end].astype(np.int64) @ collapse
            for codes, groups, values, target in [
                (bulk_code, bulk_groups, x, bulk),
                (fine_code, fine_groups, x[:, marker_id] > 0, detected),
            ]:
                membership = sparse.csr_matrix((np.ones(end-start, dtype=np.int64),
                    (codes[start:end], np.arange(end-start))), shape=(len(groups), end-start))
                target += (membership @ values).toarray()
                if codes is fine_code:
                    # LogNormalize: log(1 + 10,000 * raw / cell library), Seurat convention.
                    sizes = np.asarray(x.sum(axis=1)).ravel()
                    inv = np.divide(10000.0, sizes, out=np.zeros_like(sizes, dtype=float), where=sizes > 0)
                    norm = x[:, marker_id].multiply(inv[:, None]).tocsr()
                    norm.data = np.log1p(norm.data)
                    logsum += (membership @ norm).toarray()
    labels = bulk_groups.to_frame(index=False)
    labels.columns = bulk_keys
    labels["n_cells"] = np.bincount(bulk_code)
    labels["library"] = [f"bulk_{i}" for i in range(len(labels))]
    labels.to_csv(OUT / "pseudobulk_samples.csv", index=False)
    eligibility = labels.dropna(subset=["state_de"]).pivot(
        index=["final_lineage", "state_de"], columns="section_id", values="n_cells"
    ).reindex(columns=FIGURE_SECTIONS).fillna(0).astype(int)
    eligibility["sections_ge_30"] = eligibility.ge(30).sum(axis=1)
    eligibility.to_csv(OUT / "part1_pseudobulk_eligibility.csv")
    pd.DataFrame(bulk.T, index=symbols, columns=labels.library).to_csv(OUT / "pseudobulk_counts.csv")

    # Select the first seven detectable genes in each frozen panel, keeping panel order.
    measured = set(symbols[marker_id[detected.sum(axis=0) > 0]])
    expanded = []
    for row in panel.itertuples(index=False):
        if row.state == "Ambient_Astro_suspect":
            continue
        excluded = BLIND | (ambient if row.lineage == "Malignant" else set())
        keep = [gene for gene in row.markers.split(", ") if gene in measured - excluded][:7]
        expanded.extend((row.lineage, row.state, gene) for gene in keep)
    marker = pd.DataFrame(expanded, columns=["final_lineage", "anchor_state", "gene"])
    marker.to_csv(OUT / "part1_marker_panel.csv", index=False)
    denominators = np.bincount(fine_code)
    lookup = {symbols[j]: i for i, j in enumerate(marker_id)}
    rows = []
    for i, (lineage, state) in enumerate(fine_groups):
        subset = marker.loc[marker.final_lineage.eq(lineage)]
        if state not in set(subset.anchor_state):
            continue
        for gene in subset.gene.drop_duplicates():
            j = lookup[gene]
            n = denominators[i]
            rows.append((lineage, state, gene, int(n), 100 * detected[i, j] / n, logsum[i, j] / n))
    dots = pd.DataFrame(rows, columns=[*fine_keys, "gene", "n_cells", "pct.exp", "avg.exp.log"])
    # Match R's scale() sample SD within each lineage and gene.
    by_gene = dots.groupby(["final_lineage", "gene"])["avg.exp.log"]
    dots["avg.exp.z"] = ((dots["avg.exp.log"] - by_gene.transform("mean")) /
                         by_gene.transform("std").replace(0, np.nan)).fillna(0)
    dots.to_csv(OUT / "part1_dotplot.csv", index=False)
    # Marker specificity is a descriptive check, using the same observed log means.
    best = dots.loc[dots.groupby(["final_lineage", "gene"])["avg.exp.log"].idxmax(),
                    ["final_lineage", "gene", "state_fine", "avg.exp.log", "pct.exp"]]
    audit = marker.merge(best, on=["final_lineage", "gene"])
    audit["anchor_has_max_mean"] = audit.anchor_state.eq(audit.state_fine)
    audit.to_csv(OUT / "part1_marker_specificity.csv", index=False)
    # Show measured non-malignant marker signal in malignant cells as a separate QC view.
    qc_genes = (set(marker.loc[marker.final_lineage.isin(["Astrocyte", "Myeloid"]), "gene"])
                | ambient) & measured
    qc = []
    for i, (lineage, state) in enumerate(fine_groups):
        if lineage != "Malignant":
            continue
        for gene in sorted(qc_genes):
            j = lookup[gene]
            qc.append((state, gene, gene in ambient, int(denominators[i]),
                       100 * detected[i, j] / denominators[i], logsum[i, j] / denominators[i]))
    pd.DataFrame(qc, columns=["state", "gene", "ambient_astro_panel", "n_cells",
                              "pct.exp", "avg.exp.log"]).to_csv(
        OUT / "part1_malignant_cross_lineage_qc.csv", index=False)
    pd.Series(sorted(ambient | BLIND)).to_csv(OUT / "exclude_malignant_genes.txt", index=False, header=False)
    pd.Series(sorted(BLIND)).to_csv(OUT / "exclude_blind_genes.txt", index=False, header=False)


if __name__ == "__main__":
    # Write state outputs before streaming the counts so mapping can be rendered independently.
    OUT.mkdir(parents=True, exist_ok=True)
    roster = make_roster()
    roster.to_parquet(OUT / "part1_cell_states.parquet", index=False)
    keys = ["final_lineage", "section_id", "state_fine", "state_de"]
    roster.groupby(keys, dropna=False).size().rename("n_cells").reset_index().to_csv(
        OUT / "part1_section_state_counts.csv", index=False)
    roster.groupby(["final_lineage", "section_id"]).size().unstack(fill_value=0).reindex(
        columns=FIGURE_SECTIONS
    ).to_csv(OUT / "part1_lineage_section_counts.csv")
    myeloid = roster.loc[roster.final_lineage.eq("Myeloid")]
    pd.crosstab(myeloid.mye_mp_state, myeloid.state_fine).to_csv(OUT / "myeloid_3state_to_8state.csv")
    # Report score coverage explicitly so unscored cells remain distinguishable downstream.
    score_cols = [f"part1_mye_z_{axis}" for axis in MYE_AXES]
    coverage = myeloid.assign(n_scores=myeloid[score_cols].notna().sum(axis=1))
    coverage.groupby(["section_id", "n_scores", "state_fine"]).size().rename("n_cells").reset_index().to_csv(
        OUT / "part1_myeloid_score_coverage.csv", index=False)
    summarize_counts(roster, *get_panels())
