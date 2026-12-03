# VisiumHD

Results and scripts for the six-lineage Part 1 cell atlas and the strict 50 µm Layer 1 spatial-domain analysis.

- [Part 1 results and figures](analysis/spatial_3layer/outputs/part1_cell_atlas)
- [Part 1 methods and entry points](analysis/spatial_3layer/PART1_CELL_ATLAS.md)
- [Layer 1 figures and audit tables](analysis/spatial_3layer/outputs/ppt_part1_50um)
- [Layer 1 50 µm validation](analysis/spatial_3layer/outputs/step1_50um_validation.md)
- [Layer 1 communication ranking](analysis/spatial_3layer/outputs/layer1_cci_50um_summary.md)
- [Part 2 and Part 3 analysis plan](analysis/spatial_3layer/PART2_PART3_50UM_PLAN.md)

The Parquet and NPZ files contain analysis outputs and selected intermediate results. A full rerun requires the original count data, annotation resources, histology inputs and local R/Python environments referenced in the scripts. The domain table uses lossless Zstandard Parquet compression.

