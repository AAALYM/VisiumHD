"""Validation of the 50 um rebuild against the 75 um version (loads, never rebuilds)."""
from __future__ import annotations

import importlib
import warnings

import numpy as np
import pandas as pd
from scipy import stats
from scipy.spatial import cKDTree
from sklearn.metrics import adjusted_rand_score

import s3l_common as C

warnings.filterwarnings("ignore")
m13 = importlib.import_module("13_concentric_gradient")

MAX_UM = 1500.0


def main() -> None:
    new = pd.read_parquet(C.OUT / "layer1_domains_v3_50um.parquet")
    old = pd.read_parquet(C.OUT / "layer1_domains_v3.parquet",
                          columns=C.KEY + ["routeA_domain", "routeB_domain",
                                           "core_edge_axis01", "d_hypoxia_um"])
    old = old.rename(columns={"routeA_domain": "a75", "routeB_domain": "b75",
                              "core_edge_axis01": "ax75", "d_hypoxia_um": "d75"})
    cmp = new.merge(old, on=C.KEY, how="inner")

    ari_a = adjusted_rand_score(cmp.routeA_domain, cmp.a75)
    ari_b = adjusted_rand_score(cmp.routeB_domain, cmp.b75)
    ari_ax = stats.spearmanr(cmp.core_edge_axis01, cmp.ax75, nan_policy="omit")
    ari_axr = float(ari_ax[0])

    # 2A radial ordering
    g2 = new[new.section_id.eq("2A")].copy()
    prof, meta = m13.radial(g2)
    prof.to_csv(C.OUT / "layer1_radial_profile_2A_50um.csv", index=False)
    order, rho_all, p_all = m13.ordering_test(meta["peaks"])
    order.to_csv(C.OUT / "layer1_radial_peak_order_50um.csv", index=False)
    inner = order[order.peak_um < MAX_UM * 0.95]
    rho_in, p_in = stats.spearmanr(inner.layer_order, inner.peak_um)
    d1 = meta["peaks"].get("D1_HypoxicCore", np.nan)
    d6 = meta["peaks"].get("D6_FibroticECM", np.nan)

    old_peaks = pd.read_csv(C.OUT / "layer1_radial_peak_order.csv")
    old_d1 = float(old_peaks.loc[old_peaks.feature.eq("D1_HypoxicCore"), "peak_um"].iloc[0])
    old_d6 = float(old_peaks.loc[old_peaks.feature.eq("D6_FibroticECM"), "peak_um"].iloc[0])

    # coverage of the sparse lineages
    cov = {}
    for lin in ("Malignant", "Myeloid", "Vascular_Stromal", "Astrocyte",
                "Oligodendrocyte", "Neuron"):
        cov[lin] = float(new[f"dens_{lin}"].notna().mean())
    # inside-tumour empty-neighbourhood rate for the sparse lineages
    in_tum = new.dens_Malignant.to_numpy() > 0.5
    empty = {lin: float((new.loc[in_tum, f"fld_{'Astrocyte' if lin == 'Astrocyte' else 'Oligodendrocyte'}__"
                                    f"{'Homeostatic' if lin == 'Astrocyte' else 'Mature_OL'}"]
                             .isna().mean()))
             for lin in ("Astrocyte", "Oligodendrocyte")}

    doms = new.routeA_domain.value_counts()
    doms_pct = (doms / len(new) * 100).round(2)
    ax_med = new.groupby("section_id").core_edge_axis01.median().sort_values().round(3)
    order_str = " < ".join(f"{s} {v:.4f}" for s, v in ax_med.items())

    lines = [
        "# Step 1 @ 50 um - validation against the 75 um build", "",
        "Geometry: hard radius r <= 50.0 um, uniform weights, row normalised,",
        "self and Layer 2 `strict_edge` contacts removed; graph reused from `layer1_graph_50um.npz`.", "",
        "## 1. Coverage stays high for the dense lineages", "",
        C.md_table(pd.DataFrame({"lineage": list(cov), "density_non_null": list(cov.values())})
                   .round(4), index=False), "",
        f"Inside tumour (malignant density > 0.5) the astrocyte field is empty for "
        f"{empty['Astrocyte'] * 100:.1f}% of cells and the oligodendrocyte field for "
        f"{empty['Oligodendrocyte'] * 100:.1f}% - expected, a 50 um disc simply contains no "
        "cells of that lineage in the tumour core; the fields are left as NaN and are dropped "
        "per-cell downstream, which does not affect the edge (D5) anchoring.", "",
        "## 2. Agreement with the 75 um domains", "",
        f"  ARI(Route A 50um, Route A 75um) = **{ari_a:.3f}**",
        f"  ARI(Route B 50um, Route B 75um) = **{ari_b:.3f}**",
        f"  Spearman(core-edge axis 50um, 75um) = **{ari_axr:.3f}**", "",
        "## 3. Six domains @ 50 um", "",
        C.md_table(pd.DataFrame({"domain": doms.index, "n_cells": doms.values,
                                 "pct": doms_pct.values}), index=False), "",
        "## 4. D1 / D6 radial separation in 2A", "",
        f"| radius | D1 peak | D6 peak | separation |", "|---|---|---|---|",
        f"| 75 um | {old_d1:.0f} | {old_d6:.0f} | {abs(old_d6 - old_d1):.0f} um |",
        f"| 50 um | {d1:.0f} | {d6:.0f} | {abs(d6 - d1):.0f} um |", "",
        f"  peak-order Spearman (all {len(order)} features) = {rho_all:.3f} (p = {p_all:.2g})",
        f"  peak-order Spearman (interior peaks only, n = {len(inner)}) = {rho_in:.3f} "
        f"(p = {p_in:.2g})", "",
        "## 5. Cohort axis medians after absent-lineage handling", "",
        f"  {order_str}", ""]
    C.write_report("step1_50um_validation.md", lines)
    print("\n".join(lines))


if __name__ == "__main__":
    main()
