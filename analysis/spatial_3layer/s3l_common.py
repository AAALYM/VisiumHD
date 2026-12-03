"""Shared paths and helpers for the 1108 three-layer spatial pipeline."""
from __future__ import annotations

import json
import tarfile
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(r"C:\VisiumHD")
PROJECT = ROOT / "analysis" / "results" / "1108"
OUT = ROOT / "analysis" / "spatial_3layer" / "outputs"
WORK = ROOT / "analysis" / "spatial_3layer" / "_work"

SAMPLES = ("1_merged", "2_merged")
SECTIONS = ("1A", "1B", "1C", "2A", "2B", "2C")

# Manual Lv1 (record 001) is the only table that covers all 354,450 QC-passing cells.
MANUAL = PROJECT / "level1_reannotation" / "cell_level_annotations_manual.csv.gz"
MALIGNANT = PROJECT / "lv1_malignant_final_v1201" / "malignant_final_annotation.parquet"
MYELOID = PROJECT / "lv1_myeloid_final_v1201" / "myeloid_final_annotation.parquet"

# Layer 1 candidates.
NICHE_50UM = PROJECT / "003_six_patient_fixed_50um" / "cell_niches.csv.gz"
CC_6SECTION = PROJECT / "003_six_patient_native_cellcharter" / "cell_domains.csv.gz"
CC_4SECTION = PROJECT / "007-2_cellcharter_native" / "k09" / "cell_domains.csv.gz"
CC_BY_SECTION = PROJECT / "007-3_cellcharter_by_section"

# 2 um geometry: Space Ranger 4.x feature slice inside the vendor archive.
FEATURE_SLICE = "feature_slice.h5"
POSITIONS = "square_002um_tissue_positions.parquet"

LINEAGE_ORDER = ("Malignant", "Myeloid", "Vascular_Stromal", "Astrocyte", "Oligodendrocyte", "Neuron")
LINEAGE_CN = {
    "恶性": "Malignant",
    "髓系": "Myeloid",
    "血管/基质样": "Vascular_Stromal",
    "星形胶质细胞": "Astrocyte",
    "少突胶质细胞": "Oligodendrocyte",
    "神经元": "Neuron",
}
CN_OF = {v: k for k, v in LINEAGE_CN.items()}

MAL_PROGRAMS = ("Proliferation", "IFN_Response", "Hypoxia_Stress", "Injury_Reactive", "OPC_like", "OPC_AC_Progenitor")
MAL_NEFTEL = ("Hypoxia", "Proliferation", "IFN", "AC_like", "MES_like", "OPC_like", "NPC_like", "Stress")
MYE_CORE_MP = ("LA_TAM", "Proinflammatory", "Proliferation")
# Supervised modules carried as raw scores in the myeloid table. `Proliferation` appears twice in
# that table (a cNMF core MP and a supervised panel); the raw column is the supervised one.
MYE_MODULES = ("IFN", "Hypoxia", "Proliferation", "Homeostatic_microglia", "PVM", "Monocyte",
               "MHCII", "Inflammatory", "Lysosomal_TAM", "Astro_like", "Neuron_like")
MYE_SUPERVISED = ("IFN", "Hypoxia", "PVM", "Monocyte", "Homeostatic_microglia")

KEY = ["sample_id", "cell_id"]


def ensure_dirs() -> None:
    for d in (OUT, WORK):
        d.mkdir(parents=True, exist_ok=True)


def tar_member(archive: tarfile.TarFile, sample: str, suffix: str) -> tarfile.ExFileObject:
    """Open the unique member of `{sample}/2.Basic_analysis/...` ending with `suffix`."""
    prefix = f"{sample}/2.Basic_analysis/"
    for m in archive.getmembers():
        if m.name.startswith(prefix) and m.name.endswith(suffix):
            return archive.extractfile(m)
    raise KeyError(f"{sample}: no member ending with {suffix}")


def read_slice(group) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Space Ranger feature slices store row, column and value arrays on the native grid."""
    return tuple(group[n][:].astype(np.int32, copy=False) for n in ("row", "col", "data"))


def read_positions(sample: str) -> dict:
    """Cache the 2 um tissue-position table (barcode <-> array_row/array_col) outside the tar."""
    import shutil

    cached = WORK / f"{sample}_square_002um_tissue_positions.parquet"
    if not cached.is_file():
        with tarfile.open(ROOT / "result" / f"{sample}.tar", "r:") as archive, \
                tar_member(archive, sample, "/" + POSITIONS) as src, cached.open("wb") as dst:
            shutil.copyfileobj(src, dst)
    return {"path": cached}


def bin_barcode(row: np.ndarray, col: np.ndarray) -> np.ndarray:
    """Space Ranger square_002um barcode: s_002um_{array_row:05d}_{array_col:05d}-1."""
    return pd.Series(np.char.add(np.char.add(
        np.char.add(np.char.add("s_002um_", np.char.zfill(row.astype(str), 5)), "_"),
        np.char.zfill(col.astype(str), 5)), "-1")).to_numpy()


def write_report(name: str, lines: list[str]) -> Path:
    ensure_dirs()
    path = OUT / name
    path.write_text("\n".join(lines), encoding="utf-8")
    return path


def md_table(df: pd.DataFrame, index: bool = True) -> str:
    """Minimal markdown table writer (pandas.to_markdown needs the optional tabulate package)."""
    d = df.reset_index() if index else df.copy()
    cols = [str(c) for c in d.columns]
    out = ["| " + " | ".join(cols) + " |", "|" + "|".join(["---"] * len(cols)) + "|"]
    for _, row in d.iterrows():
        cells = [f"{v:.4g}" if isinstance(v, float) else str(v) for v in row]
        out.append("| " + " | ".join(cells) + " |")
    return "\n".join(out)


def load_roster() -> pd.DataFrame:
    """Canonical (sample_id, cell_id) roster with calibrated micrometre coordinates."""
    niche = pd.read_csv(NICHE_50UM, usecols=["sample_id", "cell_id", "section_id", "x_um", "y_um"])
    if niche.duplicated(KEY).any():
        raise ValueError("duplicate (sample_id, cell_id) in the 50 um niche table")
    return niche
