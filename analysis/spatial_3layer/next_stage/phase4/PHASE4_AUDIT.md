# Phase 4 audit

## Provenance and privacy

- Repository and frozen source revision: `AAALYM/VisiumHD`, `af2f8af239d8a578d9797ab9acd33a85aa2b67f5`.
- Executed code and generated public files are under this Phase 4 directory. Inputs, raw matrices, coordinates, cell-level matrices/scores, section map, and sensitive intermediates are held in the local `C:\VisiumHD\analysis\spatial_3layer\outputs\results_phase4\` tree and are not staged for GitHub.
- Public aggregate tables replace section identifiers with S01–S06 and do not contain cell keys, coordinates, or a patient map. Public LR tables report only aggregate support counts and median scores.
- A final CSV-column scan found no `sample_id`, `cell_id`, `section_id`, `patient_id`, `donor_id`, `x_um`, `y_um`, or cell-barcode fields among the public CSVs.
- No input file-integrity or SHA-256 checks were run. This follows the project instruction to perform those checks only when explicitly requested; the source commit ID above is the already-frozen Git revision, not a new file hash.
- Source gene lists were accepted only from author tables, source repositories, or a versioned source file. Unsupported published signatures are explicitly listed in `task23_unavailable_programs.csv`.

## Runtime compatibility

| Runtime/package | Observed version | Compatibility result |
|---|---:|---|
| Python | 3.12.14 | Local full-count matrix and sparse H5AD operations completed. |
| NumPy | 2.4.6 | Loaded in the analysis environment. |
| pandas | 3.0.6 | Loaded in the analysis environment. |
| SciPy | 1.18.1 | Sparse operations, spatial trees, and NNLS available. |
| AnnData | 0.13.4 | H5AD read/write and sparse matrices completed. |
| scikit-learn | 1.9.1 | Spatial prediction model pipeline ran. |
| cnmf | 1.7.1 | Official-package small real-count smoke passed; complete fold fitting is recorded in `PHASE4_RESULTS.md`. |
| pyUCell | 0.8.0 | Full and held-out signature scores completed on CPU with average tie handling. |
| R | 4.5.3 | DESeq2, NicheNet, and plotting runtime loaded after setting the environment-specific `R_HOME`. |
| DESeq2 | 1.50.2 | Paired pseudobulk fits completed; see model warning below. |
| NicheNet | 2.2.1.1 | Package and model were compatible. The evidence gate blocked activity scoring because only two eligible targets were found. |
| ggplot2 | 4.0.5 | R figure rendering completed. |

## Small real-data smoke checks

- Task 22: one 100-cell test batch used 4,584 native bins. Raw integer counts and whole/retained/removed conservation checks passed before whole-lineage assembly.
- Task 23: 100 real malignant cells were scored with both the full and held-out versions of the source-derived programs; chip-wide blind-spot genes were recorded as exclusions.
- Task 25 cNMF: the official package prepared/factorized 100 real-count cells at K=2 for two iterations. This smoke check validates software I/O only; it is not a cNMF result.
- Task 26: CellChatDB extraction and database schema checks completed; the focused exact-radius screen completed without permutation inference.
- Figures: six PNGs were rendered with ggplot2 and visually inspected. Labels and legends do not overlap.

## Method and data checks

- Task 22 assembler checks complete, nonoverlapping batch manifests, unique frozen keys, common raw feature axes, integer nonnegative matrices, per-batch conservation, and direct historical comparison on the shared gene axis. All expected whole/nuclear/retained/random compartments exist for both target lineages. Counts are stated in `PHASE4_RESULTS.md`.
- Task 23 records source selection, measured genes, probe exclusions, and held-out markers. Full and held-out are separate score matrices and are not independent validation cohorts.
- Task 24 keeps same-outcome, same-row model comparisons; all six sections serve as held-out folds. The modest number of patients and negative held-out increments require an exploratory reading.
- Task 25 uses patient-level pseudobulk libraries rather than treating cells as replicates. The paired-patient and cell-count gates were applied before DE. DESeq2 reported that its parametric dispersion trend could not be captured and automatically switched to a local fit; this warning is retained in the run log and the result is interpreted cautiously.
- Task 26 uses exact-radius, strict-edge-excluded noncontact pairs and reports descriptive support only. An LR candidate passing an expression screen does not demonstrate signaling or a causal effect.
- Task 26 NicheNet was executed with the official package/model and stopped at the prespecified minimum-target gate. This is a blocked analysis, not a negative ligand-activity result.
- Task 27 retains candidates with incomplete evidence as unrankable and keeps known controls separate. No numerical score was invented for missing evidence.

## Deviations and limitations

- Published Gangoso, Hara OSM, Hallmark control, and context-specific CD74/AP-like lists could not be verified from supplied author gene tables/releases. They were not reconstructed.
- Some individual lineage/state contrasts do not have three matched patient pairs. Such contrasts remain descriptive and do not yield inferential p-values.
- cNMF primary: all six held-out folds completed, with training-only selected K and official consensus. The independent seed repeat also completed all six consensus projections. Cosine and top-100 marker stability were computed both across folds and between matching fold programs across the two seeds.
- cNMF compartment sensitivities: six 4 μm folds were fitted, projected, and passed the stability summary on the shared 82,409-cell roster. Six 6 μm fits completed, but the first official consensus returned an all-non-finite TPM spectrum. The selected HVG list contained eight genes with zero standard deviation in that training set. Setting the package's documented `refit_usage=False` made its consensus usage finite but did not make its TPM spectrum finite; the fixed-spectrum NNLS projection was rejected by SciPy's finite-input check. No replacement spectra or values were imputed, and 6 μm is blocked from program-level interpretation.
- The official scikit-learn NMF solver emitted `ConvergenceWarning` at its package default `max_iter=1000` for primary fold 1C at K=25 and 6 μm fold 1A at K=10. Those warnings are retained; the iteration ceiling was not increased.
- The compartment filter implementation was revised after a real-data smoke exposed that the smallest training section had no unused replacement cells. The final code follows cNMF's explicit zero-overdispersed-gene filter and re-balances the remaining positive cells by patient. It uses the official `genes_file` option to pin the initial HVG list during that retry. The full 4 μm sensitivity completed using that behavior; 6 μm remained blocked at official consensus.
- Task 28 requires external data or validation experiments not included in this task scope.
- No GPU backend was used where it would change the specified method: pyUCell average tie ranks are CPU-only, official cNMF uses CPU factorization in this environment, and DESeq2 is an R CPU workflow. No substitute GPU approximation was introduced.
