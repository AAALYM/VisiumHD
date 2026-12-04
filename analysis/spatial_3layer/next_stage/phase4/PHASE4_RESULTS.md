# Phase 4 results

**Scope:** this report describes the measured outputs from the Phase 4 run at baseline `af2f8af239d8a578d9797ab9acd33a85aa2b67f5`. Identifiers are anonymized in public tables (`S01`–`S06`). Raw matrices, coordinates, cell-level outputs, and the patient map remain local.

## Status

| Task | Status | Result |
|---|---|---|
| 22: malignant and myeloid compartment matrices | DONE | 17 matrices per lineage assembled from the whole, nuclear, retained, and equal-bin random compartments. Integer counts and per-batch conservation gates passed. |
| 23: source-verified program scoring | DONE with unavailable signatures | 35 source-derived programs scored (19 malignant, 16 myeloid), each full and marker-held-out; four requested sources without verified gene lists are explicitly blocked. |
| 24: state-aware spatial prediction | DONE, exploratory | Six-section held-out prediction, matched model rows, patient effects, and 50/100 μm block checks completed. |
| 25: paired pseudobulk DE | DONE, limited by paired support | Only three contrasts at 30 cells, one at 50, and none at 100 cells met the three-patient gate. Six DEGs were found in the one supported D4 contrast. |
| 25: patient-balanced cNMF | DONE for the 2 μm primary; DONE for a second seed; 4 μm sensitivity DONE; 6 μm consensus BLOCKED | The primary six-fold run and independent seed were completed with the official package. The 4 μm sensitivity used the same 82,409 common cell keys. The 6 μm factorization finished, but its official TPM consensus spectra were non-finite and could not be projected. |
| 26: spatial LR screen | DONE, descriptive | 193 LR/state/geometry combinations were present in at least three independent patients in the Task 25-supported receiver stratum. |
| 26: NicheNet | BLOCKED by its predeclared target minimum | Two nonfrozen upregulated targets were available, below the minimum of 10; ligand activity was not computed. |
| 27: candidate prioritization | DONE as an evidence ledger; ranking BLOCKED | Candidate and known-control rows are retained. Evidence dimensions without audited values are blank; no novel candidate was ranked. |
| 28: external and orthogonal validation | OUT OF SCOPE | Requires independent datasets and/or experiments not present in the authorized local inputs. |

## Roster and states

The locked roster has 354,450 unique cells across six lineages and six sections. Measured lineage totals are Malignant 156,082; Myeloid 41,001; Astrocyte 46,980; Neuron 43,758; Oligodendrocyte 32,596; and Vascular/Stromal 34,033. The complete lineage × state × section table is [`lineage_state_counts_by_section.csv`](results_phase4/lineage_state_counts_by_section.csv).

Myeloid uses the eight assigned states plus Unassigned: Unassigned 20,348 (49.6%); Proliferation 3,575; Homeostatic_microglia 3,389; IFN 2,687; PVM 2,470; Hypoxia 2,269; LA_TAM 2,169; Proinflammatory 2,127; Monocyte 1,967. Malignant Unassigned is 71,580 (45.9%); the six assigned malignant states are retained in the same section table. State proportions are calculated against the measured on-disk lineage totals.

## Task 22: compartment reconstruction

For each lineage, all 156,082 malignant and 41,001 myeloid anchor keys were matched, with 7,407,805 and 2,148,807 bin barcodes, respectively. Each key was covered by all expected bins; the whole-matrix zero-depth count was zero for both lineages. Raw counts were integer and all batch `conservation_pass` values were true. All 17 compartments were assembled for each lineage.

On 15,647 shared gene names, every cell matched the historical matrix exactly: malignant 156,082/156,082 and myeloid 41,001/41,001. Raw matrices had more total UMIs than the historical matrices by 3,955,364 (1.357% of raw total) for malignant and 1,098,282 (1.351%) for myeloid. Per-bin UMI totals differed for 2,635,655/7,407,805 (35.6%) malignant bins and 748,782/2,148,807 (34.9%) myeloid bins; none were lower in the raw reconstruction. This can coexist with exact agreement on the shared gene axis; the cause of the extra totals was not inferred. Aggregate audit tables are `task22_*_compartment_coverage.csv`, `task22_*_historical_concordance.csv`, and `task22_*_umi_reconciliation_aggregate.csv`.

## Task 23: literature program scoring

The run scored 19 malignant programs in full/held-out form and 16 myeloid programs in full/held-out form. Mean measured-gene coverage was 95.2% for malignant and 93.7% for myeloid; the minimum individual score coverage was 81.3% and 79.2%, respectively. Four programs were not scored: Gangoso myeloid-affiliated, Hara OSM-response, Hallmark controls without a frozen MSigDB release, and the context-specific CD74/AP-like signature without its author gene list. The full gene-level manifest and exclusions are `task23_program_manifest.csv`, `task23_unavailable_programs.csv`, and `task23_program_qc_all_lineages.csv`. Matching a published program is not evidence of a new mechanism.

## Task 24: patient-held-out models

All 38 malignant outcomes were compared on matched rows in six held-out folds. For the total-contact cohort without frozen state covariates, the mean incremental R-squared was +0.0295 for M1 and +0.0019 for M2; with state covariates it was −0.0080 for M1 and +0.0014 for M2. In the known-myeloid-neighbor composition cohort, the corresponding no-state increments were +0.0186 (M1), −0.0004 (M2), +0.0005 (M3), and −0.0095 (M4); with state covariates they were −0.0118, −0.0004, +0.0007, and −0.0072. These are averages across program outcomes, not pooled cell-level effects. Across exploratory model blocks, the median condition number was 63.65 and the median residual spatial correlation was 0.0624. The small six-patient set and negative held-out predictions make these exploratory model comparisons. Patient effect estimates and their ranges are reported separately in `task24_patient_effect_aggregate.csv`; model diagnostics are in `task24_model_qc_aggregate.csv`.

## Task 25: paired pseudobulk differential expression

At the 30-cell minimum, only three contrasts had at least three paired patients: `lineage|D4_ProliferativeCore|Proliferation`, `lineage|D6_FibroticECM|Proliferation`, and `Proliferation|D4_ProliferativeCore|Proliferation`. At 50 cells, only the first remained; at 100 cells, none remained. At the 30- and 50-cell thresholds, only `lineage|D4_ProliferativeCore|Proliferation` yielded genes with FDR < 0.05 and |log2FC| > 0.5. This target is Mye_high versus Mal_only in the paired D4 Proliferation stratum. Six genes were up in all three pairs: FCGBP (log2FC 1.520, FDR 4.09e−7), OLR1 (2.471, 4.61e−4), CD74 (1.218, 6.997e−4), C3 (1.133, 0.00941), SPP1 (0.918, 0.0295), and CSF1R (1.882, 0.0461). There were no significant downregulated genes. The three-pair support is limited; these are exploratory results, not a broad state-specific DEG atlas. Full gene tables, confidence intervals, per-patient direction, and threshold coverage are in `task25_de_30.csv`, `task25_de_50.csv`, `task25_de_coverage_*.csv`, and the anonymous patient/LOPO tables.

## Task 25: patient-balanced cNMF programs

The primary 2 μm cNMF run completed all six held-out folds using the official package's training-only silhouette choice: K=5 in two folds, K=8 in one, K=10 in two, and K=12 in one. Its 99 one-to-one cross-fold program matches had median cosine similarity 0.985 (25th–75th percentile 0.952–0.996) and median top-100 marker Jaccard 0.653. A full independent seed repeat gave median cosine 0.986 and marker Jaccard 0.587 across 99 cross-fold matches. Comparing matching programs from the same held-out section between the two seeds yielded 50 pairs with median cosine 0.997 and marker Jaccard 0.786. These checks support repeatability of the learned programs; they do not by themselves name biological states.

For compartment sensitivity, six folds at 4 μm were refit at the same K values using the same 82,409 eligible cell keys shared by the 2, 4, and 6 μm matrices. The 4 μm run's cross-fold median cosine was 0.951 and marker Jaccard 0.408. A complete 6 μm set of six factorizations was produced, but the first official consensus output had non-finite TPM spectra (all entries missing); eight of the 2,000 selected genes had zero training-set variance. The package's alternate no-refit usage option still returned non-finite TPM spectra, so no projection or six-fold stability claim is made for 6 μm. The 6 μm sensitivity is therefore blocked, not a negative biological result.

The fixed-basis projection QC aggregate reports 929,628 prediction rows for each 2 μm run and 494,454 for the six-fold 4 μm common-key run. Finite usage rows were 99.90%, 99.89%, and 99.89%, respectively; their median absolute usage-sum error was zero. Public tables are `task25_cnmf_k_selection_aggregate.csv`, `task25_cnmf_crossfold_stability_aggregate.csv`, `task25_cnmf_seed2_crossfold_stability_aggregate.csv`, `task25_cnmf_seed_pair_stability_aggregate.csv`, `task25_cnmf_any4_crossfold_stability_aggregate.csv`, `task25_cnmf_projection_qc_aggregate.csv`, and `task25_cnmf_top100_marker_frequency.csv`. Detailed fold spectra, cell-level usages, and the failed 6 μm intermediates remain local.

## Task 26: LR and NicheNet

The spatial screen was restricted to the paired-DE-supported D4_ProliferativeCore / Malignant Proliferation receiver; all myeloid states were retained as potential senders. It recorded 2,256 patient-level passing interaction/state/geometry rows representing 1,488 distinct combinations; 193 combinations were supported in at least three patients. Examples among the replicated screen include Unassigned myeloid PTN→PTPRZ1 at strict-contact geometry in all six patients, Hypoxia PTN→PTPRZ1 at noncontact geometry in four, and Proliferation SPP1→CD44 at strict-contact geometry in four. These are expression-and-opportunity candidates. The reported score is a descriptive unique-cell mean product, with no inferential p-value.

The paired D4 DE list contained six significant upregulated genes, four frozen scoring/reference genes, and two nonfrozen genes after the NicheNet gate (`CSF1R`, `OLR1`). Two eligible targets are below NicheNet's minimum of 10; the official script stopped with `BLOCKED`, so no ligand activities or target links were generated. Task 27 carries 193 replicated LR candidates forward. It marks 25 sender/geometry rows for known axes as controls and leaves all seven evidence dimensions unscored; the other 168 rows are `unrankable_missing_evidence`.

## Figures

R/ggplot2 PNG figures are in `results_phase4/figures/`: lineage/state coverage, source-signature gene coverage, patient-held-out incremental R-squared, paired-DE patient support, replicated LR ligand counts by myeloid sender/geometry, and training-only cNMF K selection. They were visually checked after rendering; no label/legend overlap was observed. There are no PDF plots.
