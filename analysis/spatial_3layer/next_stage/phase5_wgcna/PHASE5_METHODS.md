# Phase 5 Methods

## Scope and source files

This analysis uses the six-section Phase 4 outputs already present on disk. The primary malignant and myeloid inputs are the Phase 4 `retain_any_2.h5ad` matrices. The Phase 4 contact-feature parquet, cNMF spectra/usage files, DE exports, verified reference programs, ligand–receptor screen, and paired DE screen are reused without modifying Phase 4. No raw matrices, cell-level scores, coordinates, section labels, or donor-to-section mapping are included in the public result directory.

The task numbers, metacell sizes, filtering rules, and acceptance thresholds in this analysis come from the checked-in [`PHASE5_TASKS.md`](PHASE5_TASKS.md) and [`README.md`](README.md). The network workflow uses the R WGCNA implementation and follows the standard metacell-to-network approach described for hdWGCNA, while retaining the exact custom non-overlapping metacell implementation in this repository. This is not represented as a run of the hdWGCNA package itself. The 30-dimensional neighbor representation follows the common Seurat neighbor workflow (`dims=1:30`) ([Seurat neighbor workflow](https://satijalab.org/seurat/articles/essential_commands.html)). The WGCNA package documentation describes soft-threshold diagnostics and bicor; the original WGCNA papers describe weighted co-expression modules and preservation statistics ([WGCNA package documentation](https://cran.r-project.org/web/packages/WGCNA/refman/WGCNA.html), [WGCNA paper](https://doi.org/10.1186/1471-2105-9-559), [module preservation paper](https://doi.org/10.1371/journal.pcbi.1001057), [hdWGCNA paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC10326379/)).

## Metacells and network discovery

Malignant and myeloid cells are processed independently. For each leave-one-section-out fold, the held-out section is excluded from training gene selection and network discovery. Exact integer raw counts are aggregated into patient-specific, non-overlapping metacells by transcriptomic similarity. No spatial coordinates, contact edges, or domain labels are used to build these metacells. The 30-component truncated-SVD representation follows the Seurat `dims=1:30` neighbor workflow convention and the hdWGCNA recipe's use of a dimensional reduction. The KD-tree expands its candidate window until it contains the requested number of unused neighbors, so that window is an implementation detail and does not cap or approximate the chosen neighbors. Training metacells are balanced across the five training sections. The required 20-, 25-, and 30-cell sizes and gene-detection/dispersion rules are from the checked-in Phase 5 task specification. Leftover cells and cell-count conservation are recorded locally.

The fixed Proliferation-state analysis is attempted separately from the all-malignant network. A descriptive training-only fit was run on the three sections that met the task-defined 30-metacell support criterion, balancing to 85 metacells per section (255 total). The held-out section had only three metacells, so held-out projection, preservation, and LOSO validation are blocked; it was not used in training-gene selection, soft-threshold selection, or module discovery. Centered and uncentered networks are both reported as sensitivity fits; the uncentered network is not treated as biological evidence when the centered fit has no non-grey modules.

R WGCNA uses signed adjacency, biweight midcorrelation (`bicor`, `maxPOutliers=0.1`), signed topological overlap, `minModuleSize=30`, and `mergeCutHeight=0.25`, as specified in the task files. Soft-threshold candidates are diagnosed from the training data only, using the specified candidate range. The script selects the highest training scale-free fit among negative-slope candidates that retain mean connectivity of at least one; that connectivity floor is an explicit network-sparsity guard, not a biological threshold. The selected power and mean-connectivity diagnostics are exported for every fold. A fold with no non-grey modules remains a valid no-module result. Patient-centered networks are primary; uncentered networks are a sensitivity analysis.

The training module loadings, means, scales, and gene sets are frozen before held-out projection. Projection uses log1p counts per 10,000 and the frozen training coefficients. The returned fixed-loading score is a module score; it is not a refitted held-out module eigengene.

## Cross-validation and spatial association

Module alignment uses gene-set Jaccard overlap and one-to-one Hungarian matching between centered and uncentered networks. Patient-specific score agreement is computed on matched cell keys. For each fold with at least one non-grey module, the same frozen loadings are projected onto all seven Phase 4 expression matrices (retain-any-4/6, random-any-2/4/6, whole-cell, and nuclear) and paired against canonical retain-any-2 scores by `(sample_id, cell_id, section_id)`. This projection does not reselect genes or refit modules. A fold with no non-grey module has no module score to project and is reported as not applicable.

The training-to-heldout module-preservation check calls the official WGCNA `modulePreservation` expression-data procedure with the task-specified 200 permutations, full training-selected gene universe, and grey/unassigned background. The package documents that large permutation studies may take hours. Its native parallel option is used; WGCNA sets permutation seeds independently in parallel mode, so this is a reproducible 200-permutation run but its random draws need not match serial mode. The QC output records gene count, training/test metacell counts, and permutation count.

Task 32 compares modules with Phase 4 cNMF programs, available same-fold leave-one-out DE, and the verified literature reference program table over the measurable gene universe. Where cNMF usage scores are available, Spearman correlations are calculated separately within each section; the public table summarizes those section-level values and keeps the held-out section separate from training sections. Overlap statistics are descriptive because these resources can share genes and data-selection history. The Phase 4 DEG export is not a complete six-fold contrast set, and the Phase 4 cNMF files do not contain a myeloid usage matrix; missing comparisons are reported as missing rather than imputed.

Task 33 reuses the Phase 4 Task 24b model interface and compares M0–M4 using identical held-out rows within each fold. A separate model is fit for each training fold, and fold-specific module scores are not concatenated. The outputs are predictive associations and do not imply causal regulation.

Task 34 uses malignant cells as receivers and myeloid cells as senders. Strict observed contacts are kept separate from myeloid cells within the task-defined 50 μm centroid-distance neighborhood that are not strict-contact partners. Within-section models adjust for Phase 4 covariates and use spatial block clustered standard errors at the task-defined block widths. Section-specific coefficients are summarized across folds; the six sections, not the thousands of cells, are the biological replication units.

Task 35 joins module membership/hub metrics to Phase 4 ligand–receptor and paired-DE screens. Complex subunits are preserved when supplied by the input. No Phase 4 NicheNet target or ligand-activity result was present, so no NicheNet evidence is claimed.

Task 36 compares domain-pure D4 and D6 metacells only when the task-defined purity and per-domain support thresholds are met. The comparison is within section and descriptive; its connectivity calculation is a sensitivity metric, not a second module-discovery algorithm. Unsupported sections are explicitly marked BLOCKED.

## Compatibility checks and runtime

Before real-data execution, the Python scripts were syntax-checked and exercised on small synthetic count matrices, including a constructed two-program matrix that checked module projection and cross-method input orientation. The installed R environment was used for WGCNA and native `ggplot2` plots. Runtime versions: R 4.5.3 and WGCNA 1.74; Python 3.12 with the installed `anndata`, `pandas`, `numpy`, `scipy`, `scikit-learn`, `pyarrow`, and `statsmodels` stack. The current WGCNA/R build has no CUDA implementation; the available Python environment did not expose a supported GPU implementation of the exact WGCNA workflow, so the analysis stayed on the official CPU algorithm rather than changing methods.

## Terms in plain language

- **Metacell:** a small group of similar cells whose counts are added together to make noisy single-cell measurements easier to compare.
- **WGCNA module:** a group of genes whose expression tends to rise and fall together across metacells.
- **Bicor:** a correlation calculation that is less affected by unusually high or low observations than ordinary correlation.
- **Signed topological overlap (TOM):** a measure of how similar two genes' network neighborhoods are while keeping positive and negative relationships distinct.
- **Soft-threshold power:** the exponent that turns a correlation into a weighted network edge; it changes edge strength without making a hard yes/no cutoff.
- **kME:** the correlation between a gene and its module's summary score; higher values indicate a closer match to that module's pattern.
- **LOSO:** leave-one-section-out validation; one section is held aside while the other sections are used to discover the network.
- **Module preservation:** a permutation-based check of whether a module's network pattern is still present in a held-out dataset.
- **cNMF:** a matrix-factorization method that finds recurring expression programs and their usage across cells.
- **DEG:** a gene whose measured expression differs between the compared groups.
- **固定载荷投影:** apply the already learned module weights to new cells without relearning the module.
- **空间 block 标准误:** an uncertainty calculation that treats nearby locations as related, rather than pretending every nearby cell is independent.
