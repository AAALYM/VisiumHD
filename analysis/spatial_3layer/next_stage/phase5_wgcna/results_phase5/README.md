# Phase 5 public summaries

These tables and PNGs are aggregate outputs made from the private Phase 4/5 workspace. Cell-level expression, coordinates, sample IDs, and the fold-to-section lookup remain outside this folder.

`Fold_01` through `Fold_06` are anonymous leave-one-section-out folds. The mapping is created in memory by `37_publish_summaries.py` and is never written. Some tables contain only the folds for which the corresponding model was supported.

- `network_summary.csv`: centered and uncentered WGCNA module counts, training-only power, and selected-gene counts.
- `network_size_sensitivity_summary.csv`, `network_size_alignment_summary.csv`: centered refits at 20/30 cells per metacell and alignment to the 25-cell baseline.
- `metacell_summary.csv`: count coverage for 20/25/30-cell metacells, by lineage and fold.
- `fixed_state_support.csv`: anonymous aggregate support for fixed Proliferation metacells and LOSO folds.
- `fixed_proliferation_network_summary.csv`: training-only descriptive fixed-Proliferation network fit and explicit held-out support status.
- `mode_alignment_summary.csv`: gene-set and fixed-score agreement between centered and uncentered networks.
- `task31_compartment_summary.csv`: same-cell fixed-loading scores across retained/random, whole-cell, and nuclear matrices for all folds with non-grey modules: five malignant and six myeloid. Malignant Fold_01 has no non-grey module and is therefore not projected.
- `task32_evidence_summary.csv`: cNMF, DE, and literature-resource availability with aggregate gene-overlap statistics.
- `task32_score_correlation_summary.csv`: per-section cNMF usage–WGCNA score correlations summarized across anonymous sections, with held-out and training sections shown separately; only malignant cNMF usage was available.
- `task33_spatial_model_summary.csv`: fold-specific M0–M4 held-out predictive metrics.
- `task34_spatial_effects_summary.csv`: patient-level spatial block model coefficient summaries by fold.
- `task35_interaction_summary.csv`: aggregate ligand–receptor, module membership, and paired-DE evidence.
- `task36_domain_support_summary.csv`: D4/D6 domain-pure metacell support and blocked status.
- `module_preservation_summary.csv`: WGCNA permutation-based module preservation Zsummary and medianRank, by anonymous lineage/fold/module; rows remain pending until their official run completes.
- `network_module_counts.png`, `metacell_coverage.png`, `module_count_by_metacell_size.png`, `compartment_score_concordance.png`: native ggplot2 summaries. The compartment plot shows supported folds across both lineages.

Interpretation, limitations, and status of unfinished permutation calculations are documented in the repository-level `PHASE5_RESULTS.md` and `PHASE5_AUDIT.md`.

Raw biological tables and private audit intermediates are not copied to this public folder.
