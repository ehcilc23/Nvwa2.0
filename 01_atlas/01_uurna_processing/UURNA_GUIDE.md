# UURNA-seq Atlas Processing Pipeline

This module contains the end-to-end R and Python pipeline used to process, filter, cluster, annotate, standardize, summarize, and export UURNA-seq single-cell/single-nucleus transcriptomic atlases for **Nvwa 2.0**.

> **Upstream preprocessing note:** Raw sequencing FASTQ demultiplexing, combinatorial barcode extraction, read alignment, and digital gene expression (DGE) quantification are performed upstream (e.g., with Drop-seq tools / UURNA-seq preprocessing), generating the per-library DGE summaries (`<library_id>_dge.summary.txt`), raw cell read counts (`<library_id>_out_cell_readcounts.txt`), and compressed DGE matrices (`<library_id>_dge.txt.gz`) consumed by Step 01 and Step 02 below.

## Pipeline Overview

| Step | Script | Purpose | Primary Inputs | Primary Outputs |
|---|---|---|---|---|
| 01 | `01_dge_qc.R` | Map 10-bp RT barcodes (positions 21–30 of `CELL_BARCODE`) to tissues, filter cells (`UMI >= 1000`, `Genes >= 400`), and generate QC summaries & violin plots | `*_dge.summary.txt`, `*_out_cell_readcounts.txt`, RT barcode list, tissue-to-`bc_index` TSV | `cell_qc_with_tissue.tsv`, `cell_qc_pass.tsv`, `tissue_qc_summary.tsv`, `library_qc_summary.tsv`, UMI/gene violin PDFs |
| 02 | `02_create_seurat_objects.R` | Build one raw Seurat object per tissue (skipping unmapped `other`), attaching `mouseID`, `sex`, and `pass_qc` | `*_dge.txt.gz`, Step 01 QC TSVs, tissue map (`tissue`, `bc_index`, `mouseID`, `sex`) | `raw_seurat_objects/<tissue>_seurat.rds`, `seurat_object_summary.tsv` |
| 03 | `03_merge_tissue_seurat.R` | Merge matching per-tissue Seurat objects across multiple chips/batches (when present in >= 2 directories) | Per-chip `raw_seurat_objects/` directories | `<tissue>_raw_merge.rds` |
| 04 | `04_cluster_and_filter.R` | Filter cells (`nCount_RNA >= 1000`, `nFeature_RNA >= 400`, `percent.mt < 10`), run per-library `scDblFinder` (`dbr = 0.1`), normalize, select non-MT HVGs, regress `percent.mt`, run PCA/UMAP/Louvain clustering, find cluster markers, and optionally apply manual `celltype` annotations | `<tissue>_raw_merge.rds`, optional manual annotation CSV | `<tissue>_filtered_counts.rds`, `<tissue>_clustered.rds`, optional `<tissue>_clustered_anno.rds`, QC/marker TSVs, PCA/UMAP PDFs |
| 05 | `05_annotate_celltypes.R` | Re-cluster from `<tissue>_filtered_counts.rds` with tuned UMAP/clustering parameters (and optional second-pass `scDblFinder`), generate `library_id` and `mouseID` UMAPs, discover markers, and write manual `celltype` + `lineage` annotations | `<tissue>_filtered_counts.rds` (or `--clustered-rds`), `<tissue>_filter_summary.tsv`, manual annotation CSV (`cluster`, `celltype`, `lineage`) | `<tissue>_clustered.rds`, `<tissue>_clustered_anno.rds`, marker TSVs, diagnostic/annotation PDFs |
| 06 | `06_standardize_tissues.R` | Standardize tissue names across source objects (`UURNA_L`, `UURNA_W`, `UURNA_Y`) and the merged reference RDS per `tissue_naming_standard.md`, with matrix/metadata invariance checks and staged read-back verification before atomic replacement | Atlas root containing `UURNA_{L,W,Y}/UURNA_{L,W,Y}_filtered_counts.rds` and `UURNA_merge/UURNA_reference_filtered_counts.rds` | Atomically updated standardized `.rds` objects |
| 07 | `07_add_main_celltype.R` | Map fine-grained `celltype_V1` labels to coarse `main_celltype` categories using an Excel mapping workbook (`celltype_mapping` sheet), with full S4 slot read-back verification and atomic replacement | Seurat RDS (`celltype_V1` column), mapping `.xlsx` (`celltype_v1`, `main_celltype`) | Updated Seurat RDS containing `main_celltype` |
| 08 | `08_summarize_qc.R` | Generate the 10-sheet `UURNA_reference_QC_summary.xlsx` workbook summarizing cutoffs, post-QC distributions, hierarchical cell counts, doublet provenance, and stepwise `UURNA_L` filtering with full read-back checks | Atlas root directory with standardized source and reference RDS files | `UURNA_reference_QC_summary.xlsx` (+ optional `.log`) |
| 09 | `09_export_rds_to_h5.R` | Export a Seurat v5 (`Assay5`) sparse RNA `counts` layer to CSC HDF5 along with `cell_metadata.csv` and `genes.txt` | Seurat v5 `.rds` file | `_counts_csc.h5`, `cell_metadata.csv`, `genes.txt` |
| 10 | `10_h5_to_h5ad.py` | Transpose CSC HDF5 (`genes x cells`) to CSR AnnData (`cells x genes`), align `obs` metadata, create sanitized `cell_type_run` (`+` -> `plus`, `;` / `,` -> `_`), and write `.h5ad` | `_counts_csc.h5`, `cell_metadata.csv` | `<output>.h5ad` |

See [`tissue_naming_standard.md`](tissue_naming_standard.md) for the complete cross-batch PascalCase tissue naming specification and alias tables (`UURNA_1`, `UURNA_1b`, `UURNA_2`, `UURNA_3`).

## Software Requirements

### R Packages
- Core QC and data handling: `data.table`, `ggplot2`, `Matrix`, `dplyr`, `patchwork`
- Single-cell processing & doublet detection: `Seurat` (v5 / `SeuratObject`), `SingleCellExperiment`, `scDblFinder`, `BiocParallel`
- Spreadsheet & HDF5 I/O: `openxlsx`, `hdf5r`
- Optional CLI tool: `pigz` (parallel gzip compression for Step 06; fallback `--compressor=gzip` supported)

### Python Packages (Step 10)
- `anndata`, `h5py`, `numpy`, `pandas`, `scipy`

## Usage Examples

Every script supports `-h` / `--help` with full CLI documentation and requires no hardcoded local paths.

```bash
# Step 01: DGE barcode-to-tissue assignment and QC filtering
Rscript 01_dge_qc.R \
  --base-dir=./data/chip01 \
  --output-dir=./results/per_chip/chip01 \
  --rt-barcode-file=./resources/rt_barcodes_768.txt \
  --tissue-map-file=./data/chip01/tissue_map.tsv \
  --umi-min=1000 --gene-min=400

# Step 02: Create per-tissue raw Seurat objects
Rscript 02_create_seurat_objects.R \
  --dge-dir=./data/chip01/dge \
  --analysis-dir=./results/per_chip/chip01 \
  --tissue-map-file=./data/chip01/tissue_map.tsv

# Step 03: Merge per-tissue Seurat objects across chips
Rscript 03_merge_tissue_seurat.R \
  --input-dirs=./results/per_chip/chip01/raw_seurat_objects,./results/per_chip/chip02/raw_seurat_objects \
  --output-dir=./results/tissue_merge/raw \
  --rds-names=Vasculature_seurat.rds,Large_intestine_seurat.rds

# Step 04: Single-tissue QC filtering, scDblFinder, PCA/UMAP, clustering, and markers
Rscript 04_cluster_and_filter.R \
  --tissue=Large_intestine \
  --input-rds=./results/tissue_merge/raw/Large_intestine_raw_merge.rds \
  --analysis-dir=./results/tissue_merge/analysis \
  --min-umi=1000 --min-genes=400 --max-percent-mt=10 --doublet-rate=0.1

# Step 05: Re-cluster from filtered counts and apply manual celltype + lineage annotations
Rscript 05_annotate_celltypes.R \
  --tissue=Ovary \
  --analysis-dir=./results/tissue_merge/analysis \
  --umap-dims=1:40 --neighbor-dims=1:40 --umap-n-neighbors=40 \
  --umap-min-dist=0.15 --cluster-resolution=0.7 \
  --manual-annotation-csv=./results/tissue_merge/analysis/Ovary/tables/Ovary_manual_annotation.csv

# Step 06: Standardize tissue labels across source objects and merged reference
Rscript 06_standardize_tissues.R \
  --root-dir=./atlas_root \
  --standard-doc=./tissue_naming_standard.md

# Step 07: Add coarse main_celltype categories with atomic verification
Rscript 07_add_main_celltype.R \
  --rna-rds=./atlas_root/UURNA_WT_atlas_final.rds \
  --mapping-xlsx=./atlas_root/UURNA_merge/celltype_v1_main_celltype_mapping.xlsx

# Step 08: Build multi-sheet reference QC summary workbook
Rscript 08_summarize_qc.R \
  --base-dir=./atlas_root \
  --output-xlsx=./atlas_root/UURNA_merge/UURNA_reference_QC_summary.xlsx

# Step 09 & 10: Export Seurat v5 RDS to CSC HDF5, then build AnnData .h5ad
Rscript 09_export_rds_to_h5.R \
  --input-rds=./merged/master_with_annotation.rds \
  --output-dir=./merged

python3 10_h5_to_h5ad.py \
  --h5-in=./merged/_counts_csc.h5 \
  --meta-in=./merged/cell_metadata.csv \
  --h5ad-out=./merged/master_with_annotation.h5ad \
  --source-rds=master_with_annotation.rds
```
