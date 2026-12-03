"""Per-cell functional-module scores for the gated myeloid cells.

NMF meta-programs are support-limited (>=3 of 6 sections), so states that are
strong in two sections but fragmented elsewhere (interferon: coherent in 1A and
2C only) disappear from the MP list even though the biology is present. This
script scores every myeloid cell for the functional modules directly, so such
states stay in the analysis as annotated module activity instead of an MP.
"""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, r"C:\VisiumHD\analysis")

import anndata as ad
import numpy as np
import pandas as pd

RES = Path(r"C:\VisiumHD\analysis\results\1108")
MATRIX = RES / "cnmf_myeloid_raw_v1201/myeloid_raw_counts.h5ad"
GATED = RES / "cnmf_myeloid_gated_v1201/00_prep/lv1_reassigned.parquet"
OUT = RES / "cnmf_myeloid_final_v1201"

MODULES = {
    "IFN": ["IFI6", "IFIT1", "IFIT2", "IFIT3", "MX1", "MX2", "ISG15", "CMPK2", "IFIH1",
            "HERC6", "PARP14", "IRF7", "OAS1", "BST2", "HELZ2", "CXCL10", "IFITM3"],
    "Hypoxia": ["VEGFA", "SLC2A1", "NDRG1", "ADM", "PGK1", "LDHA", "CA9", "HILPDA",
                "EGLN3", "PDK1", "ENO1", "ALDOA"],
    "Proliferation": ["MKI67", "TOP2A", "CCNB1", "CDK1", "BUB1", "ASPM", "PLK1", "AURKA",
                      "TPX2", "CENPF", "KIF20A"],
    "Homeostatic_microglia": ["P2RY12", "TMEM119", "CX3CR1", "GPR34", "SALL1", "OLFML3",
                              "TREM2", "GLDN"],
    "PVM": ["CD163", "MRC1", "LYVE1", "F13A1", "STAB1", "MERTK"],
    "Monocyte": ["S100A8", "S100A9", "VCAN", "CD14", "LYZ", "CSF3R"],
    "MHCII": ["CD74"],
    "Inflammatory": ["CCL3", "CCL4", "TNF", "IL1B", "NR4A1", "EGR2", "PTGS2"],
    "Lysosomal_TAM": ["CD68", "CTSB", "CTSD", "LIPA", "GPNMB", "APOC1", "A2M"],
    "Astro_like": ["SLC1A2", "SLC1A3", "GJA1", "ALDH1L1", "GFAP", "AQP4"],
    "Neuron_like": ["SNAP25", "SYT1", "NEFL", "NEFM", "OLFM1", "CHGA"],
}


def main() -> None:
    matrix = ad.read_h5ad(MATRIX, backed="r")
    roster = pd.read_parquet(GATED, columns=["cell_key", "section_id"])
    lookup = pd.Series(np.arange(len(matrix.obs_names)), index=matrix.obs_names.astype(str))
    index = lookup.reindex(roster.cell_key).to_numpy().astype(int)
    genes = sorted({gene for panel in MODULES.values() for gene in panel if gene in matrix.var_names})
    block = matrix[index][:, genes].to_memory()
    counts = block.X.tocsr()
    totals = np.asarray(counts.sum(axis=1)).ravel()
    totals[totals == 0] = 1
    normalized = counts.multiply(1e4 / totals[:, None]).tocsr()
    normalized.data = np.log1p(normalized.data)
    frame = pd.DataFrame(normalized.toarray(), columns=genes, index=roster.cell_key)
    matrix.file.close()

    scores = {}
    for module, panel in MODULES.items():
        present = [gene for gene in panel if gene in frame.columns]
        scores[module] = frame[present].mean(axis=1)
    table = pd.DataFrame(scores)
    table.insert(0, "section_id", roster.set_index("cell_key").section_id.reindex(table.index).to_numpy())
    table.to_parquet(OUT / "myeloid_module_scores.parquet")

    summary = []
    for module in MODULES:
        values = table[module]
        high = values >= values.quantile(0.9)
        row = {"module": module, "panel_genes": len([g for g in MODULES[module] if g in frame.columns]),
               "mean": round(float(values.mean()), 3),
               "cells_high_pct": round(float(high.mean()) * 100, 1)}
        for section, block in table.groupby("section_id"):
            row[section] = round(float((block[module] >= values.quantile(0.9)).mean()) * 100, 1)
        summary.append(row)
    summary = pd.DataFrame(summary)
    summary.to_csv(OUT / "myeloid_module_summary.csv", index=False)
    print("== module score summary (share of cells in the global top decile, %)")
    print(summary[["module", "panel_genes", "mean", "cells_high_pct",
                   "1A", "1B", "1C", "2A", "2B", "2C"]].to_string(index=False))


if __name__ == "__main__":
    main()
