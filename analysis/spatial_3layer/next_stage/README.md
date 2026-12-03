# VisiumHD next-stage analysis / 执行计划

Baseline: main @ 0756daa481d10e671d4dfd2bd79152f4d1cf053e (2026-12-03). Additive workflow; never overwrite existing outputs. This is a staged implementation, not a report of completed computations.

## Frozen definitions and gates

- Layer 1: anchor-centred 50 µm radius (100 µm diameter), excluding self and strict contacts in the non-contact exposure. Existing Route A has D1–D6 + Unassigned_A; the requested eight-domain version is not in this snapshot. Do not invent D7/D8 or silently switch Route B. To use an updated domain file supply --domains and --domain-col and archive its dictionary. Domain labels are assigned to individual anchor cells; domains are not necessarily disjoint physical polygons.
- Layer 2: segmented whole cells; strict_edge is a geometric proxy, not observed membrane contact. Retain mixed neighbours and no-contact cells. Counts are not shared perimeter length.
- Layer 3: 2 µm bins on either side of inferred boundaries, not proven organelles or membrane contact. First gate is bin/UMI coverage and exclusive assignment; gene-level analysis requires raw bin-by-gene counts.
- Keys: (sample_id, cell_id), section_id is the spatial coordinate frame; sample_id is a merged technical input (1_merged / 2_merged), NOT patient. Provide a section-to-patient CSV with section_id,patient_id; do not infer patient IDs from these labels. Without mapping, output descriptive section results only.
- Part1 atlas already exists; retain state_fine (and missing scores), use state_de for existing DE only where explicitly indicated. Malignant six MP states are not automatically Neftel four states. Myeloid lineage is broader than macrophages. Do not call all myeloid macrophages.

## Priority / dependencies

| Task | Method and acceptance |
|---|---|
| P0 | Run 01_build_anchor_table.py. Validate unique keys, join completeness, section/domain dictionary, lineage/state coverage, no cross-section contact edges. Report missing edges and unresolved states. |
| P1 | Existing Part1 spatial plots, marker dotplots, pseudobulk DE, GO/KEGG/GSEA: audit counts, marker circularity and patient mapping; rerun DE at patient level if necessary; do not recompute blindly. |
| P2 | 01 outputs section × domain × lineage × state count, fraction of domain and lineage, observed/expected vs section background. Report equal-patient summaries only after mapping. Distinguish dominant vs enriched states, including zeros. |
| P3 | Run 02_spatial_distance.py: anchor state × myeloid state × distance rings, same-domain neighbours, non-contact exposure vs contact separately; report per section, eligible anchors and nearest distance censored at 50 µm. Next implement spatial-block null (within section/domain/lineage, preserve local density and check autocorrelation), edge correction, >=999 permutations, BH and patient effect consistency. No p-values from pooled cells. |
| P4 | State-specific CCI: reuse CellChatDB candidate complexes, separate noncontact secreted/ECM vs contact membrane pairs; anchor domain plus direction, complete receptor subunits, detectability, spatial null, BH, patient replication. NicheNet receiver DE with held-out marker genes as target response; OSM axis as positive control. Do not claim induction from static RNA. Implementation after P3/QC, not included in starter. |
| P5/P6 | Run 03_pseudobulk.py with original raw counts H5AD and verified patient map. L1 same malignant state across domains; L2 within domain/state compare Mal-only vs myeloid-contact (>=20% of neighbour count for high group; not perimeter), also retain all groups for audit. Compare continuous neighbour fraction adjusted for non-contact myeloid fraction, cell density, cell size/UMIs and clone where available. The included R script runs paired patient contrasts; observational screening, not fully adjusted causal analysis. |
| P7 | Run 04_interface_pilot.py for local bin grids, one sample at a time. Counts/UMIs of unambiguously assigned bins immediately adjacent to opposite lineage; mixed facing bins excluded. Stratify by section/domain/state and evaluate support; no gene-level claims. |
| P8 | Extend pilot to gene counts and signed 0–2/2–4/4–6 µm bands; within-anchor Mal-facing vs Myeloid-facing paired contrast; match bin depth, area, distance to nucleus, boundary geometry. Calibrate cross-lineage leakage with held-out markers and pure interiors; exclude mixed bins, compare erosion/expansion and pseudo-interface controls. D5 calibration not assumed transferable; stratify by section/tissue. Validate with RNA imaging where possible. |
| P9 | Common eligible malignant anchors; nested M0 technical/identity + L1 noncontact field + L2 contact identity + L3 independent geometry. Use independent interior counts or nonoverlapping gene sets when using interface RNA as predictors. Patient-held-out prediction, block bootstrap and incremental held-out R² (can be negative); compare common genes/programs using comparable effect estimates with uncertainty, not DEG count. Not implemented until P7 passes. |

## Run order (from repository root)

```bash
python analysis/spatial_3layer/next_stage/01_build_anchor_table.py
python analysis/spatial_3layer/next_stage/02_spatial_distance.py
python analysis/spatial_3layer/next_stage/03_pseudobulk.py --h5ad /path/to/joint_cell_qc_preprocessed.h5ad --patient-map /path/to/section_patient.csv
Rscript analysis/spatial_3layer/next_stage/05_paired_de.R /path/to/next_stage_output L2 D4_ProliferativeCore Proliferation Mal_only Mye_high 30 --coverage-only
python analysis/spatial_3layer/next_stage/04_interface_pilot.py --grid /path/to/bin_to_cell_grid_1_merged.parquet
python analysis/spatial_3layer/next_stage/04_interface_pilot.py --grid /path/to/bin_to_cell_grid_2_merged.parquet
python analysis/spatial_3layer/next_stage/06_coverage_summary.py --out /path/to/next_stage_output --public /path/to/new_aggregate_output
Rscript analysis/spatial_3layer/next_stage/07_qc_figures.R /path/to/new_aggregate_output
```

For L1 paired DE use arguments: output_dir L1 any state_name reference_domain target_domain. For L2 use actual domain/state names from the output tables. The coverage-only mode reads the actual libraries and checks model rank without estimating differential expression. Python dependencies: pandas, numpy, scipy, pyarrow, anndata, h5py; R: DESeq2 and ggplot2. Use a fresh --out directory for each run. The cell, bin, patient map and raw pseudobulk tables stay local. The aggregate export and observed findings are in [the calculation report](RESULTS_06D441F.md).

## Release gates

- D1/D6 are 2A-heavy; D3 is 1A-heavy. D2/D5 broader; D4 1A/2A/2C. Domain-specific claims require eligible independent patients; if fewer than 3 paired patients, report descriptive effect only. Even >=3 is exploratory. No substitution of technical sections for patients.
- Pseudobulk raw integer counts, >=30 cells per patient/group default, sensitivity 50/100. Report eligible pairs, FDR, effect and patient directions. For final analysis add leave-one-patient-out and spatially matched sensitivity; if no covariate overlap no conditional inference.
- Layer3 proceed only if sufficient paired interfaces, bins and UMI per patient, report thresholds and sensitivity before gene DE; no fixed minimum claimed until pilot. Bin grids are local artifacts from 00_build_layer0.py; not present in published snapshot.
- Deliver a run manifest (commit, paths, versions, parameter values, sample map, domain dictionary), QC, per-section/patient effect tables, figures, and explicit blockers. Do not publish raw patient identifiers or raw counts in this public repo without authorization.
