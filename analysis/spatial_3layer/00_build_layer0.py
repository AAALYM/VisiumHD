"""Step 0 - Layer 0 base: one lineage per cell + the Space Ranger 2 um bin-to-cell grid index.

Outputs (analysis/spatial_3layer/outputs):
  layer0_cell_master.parquet      354,450 cells, unique final_lineage, dual-scale feature mount
  bin_to_cell_grid_{sample}.parquet   one row per 2 um bin inside the tissue footprint
  layer0_adjudication_report.md    the priority rules, their cell counts, and the audit trail
"""
from __future__ import annotations

import json
import tarfile

import numpy as np
import pandas as pd

import s3l_common as C

RULE_ABSORB = "R2_myeloid_absorbed"
RULE_176 = "R3_myeloid_176_retained_1A"
RULE_MOVED_OUT = "R4_myeloid_moved_out_confirmed"
RULE_BOUNDARY = "R5_malignant_astro_oligo_boundary"
RULE_BASE = "R1_manual_lv1"


# --------------------------------------------------------------------------- lineage adjudication
def adjudicate(manual: pd.DataFrame, mal: pd.DataFrame, mye: pd.DataFrame) -> tuple[pd.DataFrame, list[str]]:
    """Assign exactly one final_lineage per cell with an explicit, ordered rule set."""
    log: list[str] = []
    base = manual[["cell_key", "sample_id", "cell_id", "section_id", "cluster", "major_lineage", "annotation"]].copy()
    base["lv1_lineage"] = base.major_lineage.map(C.LINEAGE_CN)
    if base.lv1_lineage.isna().any():
        raise ValueError("unmapped manual lineage label: " +
                         str(base.loc[base.lv1_lineage.isna(), "major_lineage"].unique()))
    if base.duplicated(C.KEY).any():
        raise ValueError("duplicate (sample_id, cell_id) in the manual Lv1 roster")

    base["final_lineage"] = base.lv1_lineage
    base["lineage_rule"] = RULE_BASE
    base["is_ambiguous_boundary"] = False
    base["absorbed_by_myeloid"] = False
    base["is_pvm_absorbed"] = False
    base["myeloid_rule_conflict"] = ""

    mye_ctx = mye[C.KEY + ["manual_lineage", "lineage", "myeloid_review_status",
                           "moved_out_confirmed", "pending_boundary"]].copy()
    ctx = base.merge(mye_ctx, on=C.KEY, how="left", suffixes=("", "_mye"), indicator=True)
    in_mye = ctx._merge.eq("both").to_numpy()
    log.append(f"cells present in the myeloid final table: {int(in_mye.sum()):,} of {len(base):,}")

    # R2: every cell the myeloid table absorbed from another lineage becomes Myeloid.
    absorbed = in_mye & ctx.manual_lineage.notna() & ctx.manual_lineage.ne("Myeloid")
    ctx.loc[absorbed, "final_lineage"] = "Myeloid"
    ctx.loc[absorbed, "lineage_rule"] = RULE_ABSORB
    ctx.loc[absorbed, "absorbed_by_myeloid"] = True
    ctx.loc[absorbed & ctx.manual_lineage.eq("Vascular_Stromal"), "is_pvm_absorbed"] = True
    log.append(f"R2 absorbed into Myeloid: {int(absorbed.sum()):,}  "
               f"({ctx.loc[absorbed, 'manual_lineage'].value_counts().to_dict()})")
    log.append(f"   of which perivascular-macrophage (ex Vascular_Stromal): {int(ctx.is_pvm_absorbed.sum()):,}")

    # R3: the 176 cells the myeloid table withdrew in 1A are retained in Myeloid.
    conflict = in_mye & ctx.lineage.eq("Malignant") & ctx.manual_lineage.eq("Myeloid")
    ctx.loc[conflict, "lineage_rule"] = RULE_176
    ctx.loc[conflict, "myeloid_rule_conflict"] = "myeloid_table_verdict_Malignant"
    log.append(f"R3 myeloid-table 'Malignant' verdict retained in Myeloid: {int(conflict.sum()):,} "
               f"sections={ctx.loc[conflict, 'section_id'].value_counts().to_dict()}")

    # R4: cells the myeloid table moved out stay on the manual lineage but are flagged.
    moved = in_mye & ctx.moved_out_confirmed.fillna(False).astype(bool)
    ctx.loc[moved, "myeloid_rule_conflict"] = "myeloid_table_moved_out_confirmed"
    log.append(f"R4 myeloid-table moved-out but kept on manual Lv1: {int(moved.sum()):,} "
               f"({ctx.loc[moved, 'lineage'].value_counts().to_dict()})")

    # R5: malignant cells the malignant table reassigns to astro/oligo become flagged, not moved.
    mal_ctx = mal[C.KEY + ["lv1_reassigned_label", "is_ambient_astro_flagged"]].copy()
    ctx = ctx.merge(mal_ctx, on=C.KEY, how="left")
    boundary = ctx.lv1_reassigned_label.isin(["Astrocyte", "Oligodendrocyte"]).to_numpy()
    ctx.loc[boundary, "is_ambiguous_boundary"] = True
    log.append(f"R5 Ambiguous_boundary (malignant lv1_reassigned_label in astro/oligo): {int(boundary.sum()):,} "
               f"({ctx.loc[boundary, 'lv1_reassigned_label'].value_counts().to_dict()}, "
               f"ambient-flagged {int(ctx.loc[boundary, 'is_ambient_astro_flagged'].sum()):,})")

    n = len(ctx)
    if ctx.final_lineage.isna().any():
        raise ValueError("unassigned final_lineage")
    if not ctx.groupby("final_lineage").size().sum() == n:
        raise ValueError("lineage counts do not close")
    log.append("final_lineage tally: " + json.dumps(ctx.final_lineage.value_counts().to_dict(), ensure_ascii=False))
    return ctx, log


# --------------------------------------------------------------------------- feature mount
def mount_features(ctx: pd.DataFrame, mal: pd.DataFrame, mye: pd.DataFrame, log: list[str]) -> pd.DataFrame:
    """Mount continuous scores (preferred) and discrete states for both profiled lineages."""
    ctx = ctx.copy()

    mal_cols = {c: f"mal_{c}" for c in (
        ["barcode", "spatial_x", "spatial_y", "nUMI", "percent.mt", "manual_cluster",
         "in_cnmf_discovery", "is_hybrid", "is_ambient_astro_flagged",
         "qc_ambient_astro_logmean", "qc_ambient_astro_ucell", "qc_ambient_astro_z",
         "mp_state", "mp_z", "mp_state_second", "mp_z_margin", "mp_state_usage_based",
         "lv1_reassigned_label", "score_mean_abs_window_signal",
         "nonmalignant_neighbor_frac"]
        + [f"mp_score_LogMean_{p}" for p in C.MAL_PROGRAMS]
        + [f"mp_score_UCell_{p}" for p in C.MAL_PROGRAMS]
        + [f"mp_z_UCell_{p}" for p in C.MAL_PROGRAMS]
        + list(C.MAL_NEFTEL))}
    ctx = ctx.merge(mal[C.KEY + list(mal_cols)].rename(columns=mal_cols), on=C.KEY, how="left")

    mye_cols = {c: f"mye_{c}" for c in (
        ["myeloid_review_status", "myeloid_in_nmf_library", "v1201_ambiguous",
         "pending_boundary", "moved_out_confirmed", "argmax_lineage",
         "core_mp", "core_mp_z", "core_mp_z_margin", "core_mp_confident",
         "core_mp_ucell", "state_scoring", "mp_state", "mp_state_usage_verified", "mp_usage_z_verified"]
        + [f"mp_score_LogMean_{p}" for p in C.MYE_CORE_MP]
        + [f"mp_score_UCell_{p}" for p in C.MYE_CORE_MP]
        + [f"mp_z_UCell_{p}" for p in C.MYE_CORE_MP]
        + [f"mp_z_LogMean_{p}" for p in C.MYE_CORE_MP])}
    # Supervised module raw scores live in their own namespace: the table carries both a cNMF
    # core MP and a supervised panel called `Proliferation`.
    mye_cols.update({m: f"mye_mod_{m}" for m in C.MYE_MODULES})
    ctx = ctx.merge(mye[C.KEY + list(mye_cols)].rename(columns=mye_cols), on=C.KEY, how="left")

    log.append(f"malignant feature block non-null: {int(ctx.mal_mp_state.notna().sum()):,}")
    log.append(f"myeloid  feature block non-null: {int(ctx.mye_mp_state.notna().sum()):,}")

    # 8-state unified Z-score label for myeloid: 3 core MP + 5 supervised modules.
    # A supervised module is admitted only once its library Z-score reaches 1.0.
    panels = {"LA_TAM": "mye_mp_z_UCell_LA_TAM",
              "Proinflammatory": "mye_mp_z_UCell_Proinflammatory",
              "Proliferation": "mye_mp_z_UCell_Proliferation"}
    for m in C.MYE_SUPERVISED:
        panels[m] = None
    zmat = {}
    for name, col in panels.items():
        if col is not None:
            zmat[name] = ctx[col]
        else:
            raw = ctx[f"mye_mod_{name}"]
            mu, sd = raw.mean(), raw.std(ddof=0)
            zmat[name] = (raw - mu) / sd if sd and np.isfinite(sd) else raw * np.nan
    zdf = pd.DataFrame(zmat)
    zarr = zdf.to_numpy(dtype=float)
    fill = np.where(np.isfinite(zarr), zarr, -np.inf)
    best = fill.max(axis=1)
    second = np.sort(fill, axis=1)[:, -2]
    arg = fill.argmax(axis=1)
    names = zdf.columns.to_numpy()
    ctx["mye_8state_label"] = np.where(np.isfinite(best) & (best >= 1.0),
                                       names[arg], "Unassigned_8state")
    ctx["mye_8state_z"] = np.where(np.isfinite(best), best, np.nan)
    margin = np.full(len(best), np.nan, dtype=float)
    okm = np.isfinite(best) & np.isfinite(second)
    margin[okm] = best[okm] - second[okm]
    ctx["mye_8state_margin"] = margin
    log.append("myeloid 8-state label tally: " + json.dumps(ctx.mye_8state_label.value_counts().to_dict(), ensure_ascii=False))
    log.append("  (the 5 supervised modules are z-scored on the 41,001-cell myeloid library; "
               "context = max_z >= 1.0)")
    return ctx


# --------------------------------------------------------------------------- 2 um grid
def build_grid(sample: str, roster: pd.DataFrame, log: list[str]) -> pd.DataFrame:
    """One row per 2 um bin in the tissue footprint, with cell_id / in_nucleus / total UMI."""
    from scipy import sparse

    with tarfile.open(C.ROOT / "result" / f"{sample}.tar", "r:") as archive:
        with C.tar_member(archive, sample, "/" + C.FEATURE_SLICE) as src:
            import tempfile
            from pathlib import Path

            tmp = Path(tempfile.gettempdir()) / f"{sample}_{C.FEATURE_SLICE}"
            if not tmp.is_file() or tmp.stat().st_size == 0:
                import shutil
                with tmp.open("wb") as dst:
                    shutil.copyfileobj(src, dst)
    import h5py

    with h5py.File(tmp) as h:
        meta = json.loads(h.attrs["metadata_json"])
        nr, nc = int(meta["nrows"]), int(meta["ncols"])
        pitch = float(meta["spot_pitch"])
        crow, ccol, cid = C.read_slice(h["segmentations/cell_segmentation_mask"])
        nrow, ncol, _ = C.read_slice(h["segmentations/nucleus_segmentation_mask"])
        urow, ucol, uval = C.read_slice(h["umis/total"])
    if pitch != 2.0:
        raise ValueError(f"{sample}: expected a 2.0 um native pitch, found {pitch}")

    cell = np.full((nr, nc), -1, dtype=np.int32)
    cell[crow, ccol] = cid
    nuc = np.zeros((nr, nc), dtype=np.int8)
    nuc[nrow, ncol] = 1
    umi = np.zeros((nr, nc), dtype=np.int32)
    umi[urow, ucol] = uval

    occ = (cell > 0) | (umi > 0)
    r, c = np.nonzero(occ)
    del occ
    cid_bin = cell[r, c]
    out = pd.DataFrame({
        "sample_id": sample,
        "bin_2um_id": C.bin_barcode(r, c),
        "array_row": r.astype(np.int16),
        "array_col": c.astype(np.int16),
        "cell_id": cid_bin.astype(np.int32),
        "in_nucleus": nuc[r, c].astype(np.int8),
        "total_umi": umi[r, c].astype(np.int32),
    })
    del cell, nuc, umi
    part = roster.loc[roster.sample_id.eq(sample)]
    sec = part.set_index("cell_id").section_id
    out["section_id"] = out.cell_id.map(sec).astype("object")

    # Calibration check: the native grid must reproduce the calibrated micrometre coordinates
    # through the full-res -> spot affine (2.0 um pitch plus a ~0.004 rad stage rotation),
    # so the check is a least-squares affine fit, not a constant offset.
    owned = out.loc[out.cell_id > 0]
    cent = owned.groupby("cell_id")[["array_col", "array_row"]].mean() * 2.0
    cent = cent.join(part.set_index("cell_id")[["x_um", "y_um"]], how="inner")
    design = np.column_stack([cent.array_col.to_numpy(), cent.array_row.to_numpy(), np.ones(len(cent))])
    fits, resid = {}, {}
    for axis in ("x_um", "y_um"):
        target = cent[axis].to_numpy(dtype=float)
        keep = np.isfinite(target)
        coef, *_ = np.linalg.lstsq(design[keep], target[keep], rcond=None)
        r = target[keep] - design[keep] @ coef
        fits[axis] = coef
        resid[axis] = float(np.sqrt(np.mean(r ** 2)))
    # independent columns must be pure micrometres: sqrt(ax^2 + bx^2) == 2.0 per axis
    in_roster = int(owned.cell_id.nunique())
    gap = out.loc[out.cell_id < 0]
    log.append(
        f"{sample}: native grid {nr}x{nc} @ {pitch} um | "
        f"assigned bins {int((out.cell_id > 0).sum()):,} | "
        f"unassigned gap bins {len(gap):,} (of which UMI>0: {int((gap.total_umi > 0).sum()):,}) | "
        f"nucleus bins {int(out.in_nucleus.sum()):,} | "
        f"cells in mask {in_roster:,} | in roster {len(cent):,} | QC-dropped {in_roster - len(cent):,}")
    log.append(f"   calibration x_um = {fits['x_um'][0]:.5f}*col2um + {fits['x_um'][1]:.5f}*row2um "
               f"+ {fits['x_um'][2]:.2f} | residual RMS {resid['x_um']:.3f} um")
    log.append(f"   calibration y_um = {fits['y_um'][0]:.5f}*col2um + {fits['y_um'][1]:.5f}*row2um "
               f"+ {fits['y_um'][2]:.2f} | residual RMS {resid['y_um']:.3f} um")
    if max(resid.values()) > 2.0:
        raise ValueError(f"{sample}: 2 um grid does not reproduce calibrated coordinates "
                         f"(residual RMS {resid})")
    return out


def main() -> None:
    C.ensure_dirs()
    manual = pd.read_csv(C.MANUAL)
    mal = pd.read_parquet(C.MALIGNANT)
    mye = pd.read_parquet(C.MYELOID)
    roster = C.load_roster()

    ctx, log = adjudicate(manual, mal, mye)
    ctx = mount_features(ctx, mal, mye, log)
    ctx = ctx.drop(columns=["_merge"]).merge(
        roster[["sample_id", "cell_id", "x_um", "y_um"]], on=C.KEY, how="left", validate="one_to_one")
    if ctx[["x_um", "y_um"]].isna().any().any():
        raise ValueError("missing calibrated micrometre coordinates")
    ctx.insert(0, "cell_key2", ctx.sample_id + ":" + ctx.cell_id.astype(str))
    ctx = ctx.drop(columns=["cell_key"]).rename(columns={"cell_key2": "cell_key"})

    master = C.OUT / "layer0_cell_master.parquet"
    ctx.to_parquet(master, index=False)
    log.append(f"written {master}  rows={len(ctx):,}  cols={ctx.shape[1]}")

    for sample in C.SAMPLES:
        grid = build_grid(sample, roster, log)
        path = C.OUT / f"bin_to_cell_grid_{sample}.parquet"
        grid.to_parquet(path, index=False)
        log.append(f"written {path}  rows={len(grid):,}  size={path.stat().st_size/1e6:.0f} MB")
        del grid

    C.write_report("layer0_adjudication_report.md",
                   ["# Layer 0 底座裁决报告", "", "```", *log, "```", "",
                    "## final_lineage 计数", "",
                    C.md_table(ctx.final_lineage.value_counts().to_frame("n_cells")), "",
                    "## lineage_rule 计数", "",
                    C.md_table(ctx.lineage_rule.value_counts().to_frame("n_cells")), "",
                    "## section x final_lineage", "",
                    C.md_table(pd.crosstab(ctx.section_id, ctx.final_lineage), index=True), ""])
    print("\n".join(log))


if __name__ == "__main__":
    main()
