# CAR-T myeloid–fibroblast barrier: key analysis code

Analysis scripts curated from the [CART_ST2025](https://github.com/noorawang98/CART_ST2025) revision archive, following the methodological sequence: 
- scRNA-seq reference [DestVI](https://github.com/YosefLab/destvi_utils)–guided deconvolution and dominant cell-type annotation of bin50 Stereo-seq and Level13 BSTMatrix S1000 data.
- [Scissor](https://github.com/sunduanchen/Scissor)-based clinical-response label projection and functional stratification of CAR⁺ spots, including T-cell functional concordance tests and Fourier analysis of spatial associations between microenvironmental features and inferred response labels.
- Spatial CNV–based tumor-region annotation, deconvoluted proportion- marker- and neighborhood-based MIB definitions, and associated spatial neighborhood statistics.
- Functional correlation and enrichment analyses, imaging-data conversion, clinical pseudobulk analyses, and survival analyses.

## Start here

1. Read [the method-order guide](docs/METHOD_ORDER.md) and [input requirements](docs/INPUTS_AND_DEPENDENCIES.md).
2. Copy `configs/paths.example.env` to `.env` and supply absolute paths to the original input data and author helper modules. Load the variables into your shell before running an analysis.
3. Use `python run_analysis.py --check analysis/<folder>/<script>` to check prerequisites, then omit `--check` to run that script. This runner does not automatically execute every folder: mouse, clinical and pan-cancer workflows have separate inputs.
4. Run `python tests/test_fourier_core.py` for the data-independent Fourier checks.

Example:

```bash
set -a
source .env
set +a
python run_analysis.py --check analysis/06_spatial_neighbourhood/perivascular_permutation_test.py
python run_analysis.py analysis/06_spatial_neighbourhood/perivascular_permutation_test.py
```

Project data are not redistributed. The second archive supplied spatial CNV/region generation and `common.py`;.


## Processed Data

The processed data is available at [ZendoDOI:10.5281/zenodo.24997280](https://zenodo.org/records/24997281)
They were derived from mouse tumors following treatment with mCherry-labeled CD19 CAR-T cells, including:

- `normalized matrix for mouse scRNA.zip`: Normalized scRNA-seq expression matrix (Singleron platform).
- `mouseST_7sections_counts.h5ad`: Spatial transcriptomics data from seven mouse tumor sections (BMKS1000 chips, level 13).
- `CAR+ Spots matrix in post-treament mice tumor sections.zip`: Spatial expression matrix of CAR+ spots in post-treatment mouse tumor sections (BMKS1000 chips, level 13).

Associated metadata include cell type annotations, spatial region annotations, experimental group assignments, and Scissor-based stratification:

- `scRNA_metadata.csv`: Metadata for the scRNA-seq dataset.
- `metadata_CARpos_888.csv`: Metadata for CAR+ spatial spots. The column `GRPR_quad_M5` contains the CAR-T functional classification used in this study, where `GR` represents good-function CAR+ spots and `PR` represents poor-function CAR+ spots.

Raw sequencing data have been deposited in the Genome Sequence Archive (GSA) under accession numbers **CRA024264** and **CRA024266**.

The associated analysis code is available at https://github.com/noorawang98/CAR-T-MIB.
## Provenance and scope

- [Methods/code alignment](docs/METHOD_ALIGNMENT.md): differences that cannot be resolved by reorganizing code.
- [Validation](docs/VALIDATION.md): checks performed and their limits.
- [Final clinical GSEA update](docs/GSEA_UPDATE.md): user-confirmed adjusted path and a source sorting correction.
- [Second-archive update](docs/V2_UPDATE.md): added calculations, restored dependencies and remaining definition differences.
- `pending_entrypoint/analyze.py`: an additional user-supplied CSV interface; its imported source modules were not supplied, so it is not the executable entry point for this release.

No software licence was assigned on the author's behalf; see `LICENSE_TBD.md`.

## Script filenames

Scripts use descriptive filenames without step-number prefixes. See [the rename mapping](docs/script_rename_map.csv) and [rename notes](docs/SCRIPT_RENAMING.md).
