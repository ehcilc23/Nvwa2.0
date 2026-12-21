# 01_atlas — Multimodal Reference Atlas & Spatial Backbone

This module provides the complete, reproducible processing pipelines for constructing the wild-type adult mouse multimodal reference atlas used across **Nvwa2.0** (Manuscript Figures 1, 2, S1, and S2).

## Submodules

| Submodule | Scope | Key Outputs | Manuscript Reference |
|---|---|---|---|
| [`01_uurna_processing/`](01_uurna_processing/UURNA_GUIDE.md) | UURNA-seq DGE QC, tissue Seurat assembly, multi-chip merge, `scDblFinder` doublet filtering, PCA/UMAP clustering, annotation, canonical tissue naming, QC workbook, and `AnnData` `.h5ad` export | Standardized UURNA Seurat RDS & WT `.h5ad` | Fig. 1, S1 |
| [`02_uuatac_processing/`](02_uuatac_processing/UUATAC_GUIDE.md) | UUATAC-seq per-tissue TSS/fragment QC & read-only doublet filtering, per-sample Arrow cropping, 23-tissue global ArchR assembly (423,179 nuclei), IterativeLSI clustering, annotation, MACS2 peak calling, and tissue QC metrics | Global ArchR project (`TileMatrix`, `GeneScoreMatrix`, `PeakMatrix`) | Fig. 2A, 2C, 2D |
| [`03_cross_modal_integration/`](03_cross_modal_integration/INTEGRATION_GUIDE.md) | Balanced ATAC+RNA landmark sampling, JointCCA 3-modality alignment, fixed `uwot` UMAP model, proportionally stratified ST bridge projection, out-of-sample query projection, RNA-to-ATAC label transfer (46 blocks), and diagonal correspondence heatmap | Fixed JointCCA + UMAP coordinates; transferred `main_celltype` labels | Fig. 2B, S2A |
| [`04_spatial_enhancer_projection/`](04_spatial_enhancer_projection/SPATIAL_ENHANCER_GUIDE.md) | Overlap-bp-weighted called-peak enhancer matrix, MAGIC imputation in `IterativeLSI` space, chunked Seurat CCA transfer to spatial transcriptomics spots, and side-by-side UMAP/ST plotting | MAGIC enhancer reference & spot-level spatial enhancer maps | Fig. S2B |

## End-to-End Execution Order

```text
01_uurna_processing  ──┐
                       ├──► 03_cross_modal_integration ──► 04_spatial_enhancer_projection
02_uuatac_processing ──┘
```

1. **UURNA-seq processing (`01_uurna_processing`)**: Starts from per-library DGE matrices and produces the standardized WT UURNA Seurat RDS and `.h5ad` atlas.
2. **UUATAC-seq processing (`02_uuatac_processing`)**: Starts from per-library ArchR Arrow files (generated following Han et al., *Cell* 2025) and produces the QC-filtered global ArchR project with `GeneScoreMatrix` and `PeakMatrix`.
3. **Cross-modal integration & label transfer (`03_cross_modal_integration`)**: Aligns UUATAC, UURNA, and whole-body ST profiles into a shared JointCCA/UMAP coordinate system (Workflow A) and performs genome-wide read-only RNA-to-ATAC label transfer (Workflow B).
4. **Spatial enhancer projection (`04_spatial_enhancer_projection`)**: Aggregates called-peak enhancer accessibility from UUATAC, applies MAGIC smoothing, and transfers continuous enhancer activity onto ST sections.

## Configuration Templates (`configs/`)

Copy and customize the example templates under [`configs/`](configs/) before running the pipelines (local `.env`, `.json`, and `.tsv` files are excluded from Git tracking via `.gitignore`):

- `configs/uurna_pipeline.env.example` — Path and threshold template for `01_uurna_processing`
- `configs/uuatac_tissue_thresholds.example.tsv` — Per-tissue TSS, fragment, and doublet cutoffs for `02_uuatac_processing/01_tissue_qc_and_doublets.R`
- `configs/uuatac_pipeline.env.example` — Path and runtime settings for `02_uuatac_processing`
- `configs/cross_modal_integration.env.example` — Input/output paths for JointCCA 3-modality landmark integration
- `configs/label_transfer.example.json` — JSON configuration passed to `03_cross_modal_integration/10_rna_to_atac_label_transfer.R --config`
- `configs/spatial_enhancer_projection.env.example` — Configuration passed to `04_spatial_enhancer_projection/run_spatial_enhancer_pipeline.sh --config`

## Software Environments

- **R (`>= 4.3`)**:
  - `Seurat` v5 (`01_uurna_processing`) and `Seurat` 4.3.0.1 / `SeuratObject < 5.0.0` alongside `ArchR` 1.0.2 (`02_uuatac_processing`, `03_cross_modal_integration`, `04_spatial_enhancer_projection`)
  - Bioconductor / CRAN: `BSgenome.Mmusculus.UCSC.mm10`, `rhdf5`, `SingleCellExperiment`, `scDblFinder`, `BiocParallel`, `GenomicRanges`, `SummarizedExperiment`, `uwot`, `RANN`, `Matrix`, `data.table`, `dplyr`, `ggplot2`, `ggrastr`, `patchwork`, `gridExtra`, `ComplexHeatmap`, `circlize`, `openxlsx`, `hdf5r`, `optparse`, `jsonlite`, `future`, `yaml`
  - External CLI tools: `macs2` (peak calling), `pigz` (optional fast RDS compression)
- **Python (`>= 3.8`)**:
  - `anndata`, `h5py`, `numpy`, `pandas`, `scipy`, `matplotlib`

> **Note on Seurat versions:** ArchR 1.0.2 directly accesses Seurat v4 assay slots; therefore, `02_uuatac_processing`, `03_cross_modal_integration`, and `04_spatial_enhancer_projection` should run in an R environment with **Seurat v4** (`SeuratObject < 5.0.0`), whereas `01_uurna_processing` supports Seurat v5 `Assay5` objects.
