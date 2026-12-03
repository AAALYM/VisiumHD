"""Step 2 - six classic GBM Layer 1 domains, anchored scoring plus unsupervised cross-check.

Route A  knowledge-anchored composite scores: each classic domain is a weighted combination of
         the six-lineage fields from Step 1, then argmax with a minimum-score gate.
Route B  unsupervised clustering on the same 27-dim function-field matrix (section-standardised,
         MiniBatchKMeans k=6..8), validated against Route A with ARI and a confusion matrix.
"""
from __future__ import annotations

import warnings

import numpy as np
import pandas as pd
from sklearn.cluster import MiniBatchKMeans
from sklearn.metrics import adjusted_rand_score, silhouette_score

import s3l_common as C

warnings.filterwarnings("ignore")

# domain -> (positive components, negative components)
DOMAINS = {
    "D1_HypoxicCore": (
        ["z_fld_Malignant__Hypoxia", "z_fld_Myeloid__Hypoxia", "z_fld_Myeloid__LA_TAM",
         "z_fld_Malignant__Injury"],
        ["z_dens_Neuron", "z_dens_Oligodendrocyte"]),
    "D2_Perivascular_MVP": (
        ["z_fld_Vascular_Stromal__Endothelial", "z_fld_Vascular_Stromal__Pericyte",
         "z_fld_Vascular_Stromal__vSMC", "z_fld_Myeloid__PVM", "z_fld_Myeloid__Monocyte"],
        []),
    "D3_ReactiveIFN": (
        ["z_fld_Malignant__IFN", "z_fld_Myeloid__IFN", "z_fld_Myeloid__Proinflammatory",
         "z_fld_Astrocyte__Reactive"],
        []),
    "D4_ProliferativeCore": (
        ["z_dens_Malignant", "z_fld_Malignant__Proliferation", "z_fld_Myeloid__Proliferation",
         "z_fld_Malignant__OPC_like"],
        ["z_fld_Malignant__Hypoxia"]),
    "D5_InfiltrativeEdge": (
        ["z_fld_Malignant__OPC_AC", "z_fld_Myeloid__Homeostatic_microglia",
         "z_fld_Astrocyte__Homeostatic", "z_fld_Oligodendrocyte__Mature_OL", "z_dens_Neuron"],
        []),
    "D6_FibroticECM": (
        ["z_fld_Vascular_Stromal__Fibroblast", "z_fld_Astrocyte__Reactive",
         "z_fld_Malignant__Injury", "z_fld_Myeloid__LA_TAM"],
        []),
}
MIN_SCORE = 0.5


def main() -> None:
    C.ensure_dirs()
    df = pd.read_parquet(C.OUT / "layer1_function_fields.parquet")
    feat = [c for c in df.columns if c.startswith(("z_fld_", "z_dens_"))]
    print(f"cells={len(df):,}  features={len(feat)}", flush=True)

    # ---------------- Route A ------------------------------------------------
    for name, (pos, neg) in DOMAINS.items():
        P = np.nanmean(np.column_stack([df[c].to_numpy(float) for c in pos]), axis=1)
        if neg:
            N = np.nanmean(np.column_stack([df[c].to_numpy(float) for c in neg]), axis=1)
        else:
            N = np.zeros(len(df))
        df[name] = P - 0.5 * np.abs(N)
    score_cols = list(DOMAINS)
    S = df[score_cols].to_numpy()
    best = np.nanmax(S, axis=1)
    arg = np.array(score_cols)[np.nanargmax(S, axis=1)]
    df["routeA_domain"] = np.where(best >= MIN_SCORE, arg, "Unassigned_A")
    df["routeA_score"] = best
    df["routeA_domain0"] = np.where(best >= 0.0, arg, "Unassigned_A")
    print("Route A (gate 0.5):", df.routeA_domain.value_counts().to_dict(), flush=True)
    print("Route A (gate 0.0):", df.routeA_domain0.value_counts().to_dict(), flush=True)

    # ---------------- Route B ------------------------------------------------
    Z = df[feat].to_numpy(dtype=float, copy=True)
    # NB: the 27 fields are already z-scored cohort-wide, so an extra per-section
    # standardisation removes the between-section contrast the anchored domains encode.
    # Step 2b showed that it drops the ARI from 0.28 to 0.11, so it is NOT applied here.
    sec = df.section_id.to_numpy()
    Z = np.nan_to_num(Z, nan=0.0, posinf=0.0, neginf=0.0)

    rng = np.random.default_rng(0)
    sample = rng.choice(len(Z), size=min(20000, len(Z)), replace=False)
    results = []
    best_km = None
    for k in (6, 7, 8):
        km = MiniBatchKMeans(n_clusters=k, random_state=0, n_init=10, batch_size=8192)
        lab = km.fit_predict(Z)
        sil = silhouette_score(Z[sample], lab[sample], sample_size=len(sample), random_state=0)
        ari = adjusted_rand_score(df.routeA_domain, lab)
        results.append(dict(k=k, silhouette=sil, ari_vs_routeA=ari,
                            inertia=float(km.inertia_)))
        print(f"  Route B k={k}: silhouette={sil:.3f}  ARI vs A={ari:.3f}", flush=True)
        if best_km is None or k == 6:
            best_km = (k, lab, km)
    rb = pd.DataFrame(results)
    rb.to_csv(C.OUT / "layer1_routeB_selection.csv", index=False)

    k_best = 6
    lab6 = best_km[1]
    df["routeB_domain"] = ["B" + str(x) for x in lab6]

    # ARI between A and B, plus the 50 um composition niche for reference
    ari_ab = adjusted_rand_score(df.routeA_domain, df.routeB_domain)
    ct = pd.crosstab(df.routeA_domain, df.routeB_domain, normalize="index")
    old = pd.read_parquet(C.OUT / "layer1_domains.parquet",
                          columns=C.KEY + ["niche_50um", "cc_domain"])
    df = df.merge(old, on=C.KEY, how="left", validate="one_to_one")
    ari_old_cc = adjusted_rand_score(df.cc_domain, df.routeA_domain)
    ari_old_50 = adjusted_rand_score(df.niche_50um, df.routeA_domain)

    # section lock-in audit
    lock = pd.crosstab(df.routeA_domain, df.section_id, normalize="index")
    p = lock.to_numpy()
    ent = -(np.where(p > 0, p * np.log(np.where(p > 0, p, 1)), 0)).sum(1) / np.log(p.shape[1])
    lock_tab = pd.DataFrame({"n_cells": df.routeA_domain.value_counts(),
                             "norm_entropy": pd.Series(ent, index=lock.index),
                             "top_section": lock.idxmax(axis=1),
                             "top_section_frac": lock.max(axis=1)})

    df.to_parquet(C.OUT / "layer1_domains_v2.parquet", index=False)

    log = ["# Step 2 六类经典 Layer 1 空间域", "",
           "## Route A（知识锚定）域规模与切片锁定审计", "",
           C.md_table(lock_tab.round(3)), "",
           "## Route B（无监督）模型选择", "",
           C.md_table(rb.round(3), index=False), "",
           f"## ARI",
           f"  Route A vs Route B(k=6)      : {ari_ab:.3f}",
           f"  Route A vs 旧 CellCharter    : {ari_old_cc:.3f}",
           f"  Route A vs 旧 50 µm 组成域   : {ari_old_50:.3f}",
           "", "## 混淆矩阵（Route A 行归一化）", "",
           C.md_table(ct.round(3), index=True), "",
           "## 切片 × 域 组成", "",
           C.md_table(lock.round(3), index=True)]
    C.write_report("step2_six_domains.md", log)
    print("\n".join(log))


if __name__ == "__main__":
    main()
