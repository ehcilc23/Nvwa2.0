# Spatial Enhancer Projection

This module projects enhancer-level chromatin accessibility from a balanced mouse scATAC-seq atlas onto whole-body spatial transcriptomics (ST) sections (reproducing the spatial enhancer maps in Fig. S2B).

Spatial transcriptomics does not measure chromatin accessibility directly. Instead, called-peak enhancer accessibility is aggregated from the scATAC-seq reference, smoothed via ArchR MAGIC imputation in `IterativeLSI` space, and projected onto ST spots using Seurat canonical correlation analysis (CCA) transfer anchors constructed from shared GeneScore and ST expression features.

## Pipeline Steps

| Script | Role | Key Parameters / Method |
| --- | --- | --- |
| `01_build_called_peak_reference.R` | Build raw called-peak enhancer reference | Deduplicates genomic intervals (merging multi-gene `Hbb-*` intervals into `Hbb_cluster_<enhancer_id>`), extracts binarized ArchR `PeakMatrix` on target chromosomes, computes overlap-bp-weighted means of overlapping called peaks per enhancer, and calculates expected-celltype enrichment/rank QC (`reference_pass`: target/other enrichment >= 1.5 or top 10% cell types). |
| `02_build_magic_reference.R` | MAGIC imputation in `IterativeLSI` space | Computes ArchR `addImputeWeights` strictly within the balanced scATAC reference cells (`sample_cells=5000`, `n_rep=2`, `k=15`, `td=3`, `ka=4`, `epsilon=1`, `seed=1`) without modifying the shared ArchR atlas, imputes the enhancer matrix (clamping numerical jitter to `[0, 1]`), recomputes QC, and exports `called_peak_magic_reference_umap.tsv.gz`. |
| `03_transfer_enhancers_to_st.R` | Chunked Seurat CCA transfer to ST | Runs `FindTransferAnchors(..., reduction="cca", dims=1:30)` and `TransferData` in resumable chunks (`chunk=150000`, `workers=2`), jointly transferring enhancer scores (`enh__*`) and continuous one-hot expected cell-type controls (`lineage__*`), while recording matched normalized ST target-gene expression (`gene__*`). |
| `04_plot_spatial_enhancers.py` | Side-by-side UMAP & ST PDF visualization | Plots lineage context followed by one page per enhancer comparing scATAC reference UMAP (left) and ST section (right, up to `300,000` spots with `random_state=101`), scaled per feature to the 99.5th pooled percentile (`display_vmax_q995`). |
| `run_spatial_enhancer_pipeline.sh` | End-to-end orchestration wrapper | Loads `--config <file.env>` or environment variables, validates inputs, runs Step 01 when the raw reference is absent, and executes Steps 02–04 with checkpointing. |

## Input Schemas

### 1. Candidate Enhancer Pairs TSV (`--pairs` / `ENHANCER_PAIRS`)

Tab-separated file containing 1-based inclusive enhancer intervals with the following required columns (additional columns are tolerated):

| Column | Type | Description |
| --- | --- | --- |
| `gene_key` | string | Unique gene-enhancer pair identifier (e.g., `Bcl11a_E01`) |
| `gene_name` | string | Target gene symbol (e.g., `Bcl11a`) |
| `enhancer_id` | string | Enhancer identifier (e.g., `E01`) |
| `chrom` | string | Chromosome matching ArchR seqnames (e.g., `chr11`) |
| `enh_start` | integer | Enhancer start coordinate (1-based inclusive) |
| `enh_end` | integer | Enhancer end coordinate (1-based inclusive) |
| `celltype` | string | Expected active cell type / lineage for reference QC |

Example:

```tsv
gene_key	gene_name	enhancer_id	chrom	enh_start	enh_end	celltype
Bcl11a_E01	Bcl11a	E01	chr11	24129954	24130745	Erythroid
Bcl11a_E02	Bcl11a	E02	chr11	24132299	24133424	Erythroid
```

### 2. ArchR Project RDS (`--project` / `ARCHR_PROJECT`)

An `ArchRProject` RDS containing:
- A called `PeakMatrix` covering target chromosomes (Step 01)
- `IterativeLSI` reduced dimensions for MAGIC weight calculation (Step 02)
- A 2D `UMAP` embedding covering all reference cells (Step 02)

### 3. Balanced GeneScore Seurat Reference RDS (`--seurat_ref` / `--ref` / `SEURAT_REF`)

A balanced scATAC-seq `Seurat` object (GeneScore assay) containing:
- `VariableFeatures(ref)` used to select shared CCA features with ST
- `@meta.data$celltype` (required for reference QC and one-hot cell-type positive controls)
- `@meta.data$lineage` (optional; used for the UMAP lineage context page in Step 04)

### 4. Spatial Transcriptomics Query Directory (`--query_dir` / `ST_QUERY_DIR`)

A directory per ST section containing standard 10x-format sparse count matrices and spot metadata:
- `matrix.mtx.gz` — Gene-by-spot UMI count matrix
- `barcodes.tsv.gz` — Spot barcodes
- `features.tsv.gz` — Feature table with gene symbols in column 2 (`feature.column = 2`)
- `obs.csv` — Spot metadata requiring `barcode` and spatial coordinates (`x_plotting`/`y_plotting`, `x_image`/`y_image`, or `x_scaled_image`/`y_scaled_image`; optional annotation columns `Organ`, `Subregion`, `clusters`, `Sample` are merged if present)

Large whole-body sections are automatically split into chunks of `<= 150,000` spots (`<sample>_chunks/chunk_XXX.tsv.gz`). Completed chunks are cached so interrupted runs resume automatically.

### 5. Lineage Predictions & Palette CSVs (Step 04)

- `LINEAGE_PREDICTIONS`: CSV with columns `barcode`, `pred_lineage`, and `score_lineage` from scATAC-to-ST lineage label transfer.
- `LINEAGE_PALETTE`: Two-column CSV (`label`, `color`) mapping lineage labels to hex color codes.

## Dependencies

- **R**: `optparse`, `ArchR`, `Seurat`, `Matrix`, `GenomicRanges`, `SummarizedExperiment`, `future` (plus base `parallel`).
- **Python (>= 3.8)**: `numpy`, `pandas`, `matplotlib`.

## Example Usage (Fig. S2B)

Create a configuration file `spatial_enhancer_projection.env`:

```bash
ARCHR_PROJECT="/path/to/archr_project/proj_final_peak.rds"
SEURAT_REF="/path/to/reference/atac_geneactivity_ref.rds"
ENHANCER_PAIRS="/path/to/configs/gene_enhancer_pairs.tsv"
ST_QUERY_DIR="/path/to/st_query/CTRL_2"
LINEAGE_PREDICTIONS="/path/to/st_results/CTRL_2_predictions.csv"
LINEAGE_PALETTE="/path/to/palette/pal_lineage.csv"
OUT_DIR="/path/to/output/spatial_enhancer_projection"

# Defaults reproducing Fig. S2B (CTRL_2)
SAMPLE="CTRL_2"
THREADS=8
WORKERS=2
CHUNK_SIZE=150000
DIMS=30
SAMPLE_CELLS=5000
N_REP=2
MAGIC_K=15
MAGIC_TD=3
MAGIC_KA=4
MAGIC_EPSILON=1
MAGIC_SEED=1
MAX_ST_POINTS=300000

# Optional: point to custom executables or a directory containing Arial.ttf
# RSCRIPT_BIN="Rscript"
# PYTHON_BIN="python3"
# FONT_DIR="/path/to/fonts"
```

Run the complete pipeline:

```bash
bash run_spatial_enhancer_pipeline.sh --config /path/to/spatial_enhancer_projection.env
```

Or run individual steps directly (for example, to re-plot with a different font directory or spot limit):

```bash
python3 04_plot_spatial_enhancers.py \
  --projection /path/to/output/results/CTRL_2/CTRL_2_called_peak_enhancer_projection.tsv.gz \
  --magic_reference_umap /path/to/output/magic_reference/called_peak_magic_reference_umap.tsv.gz \
  --reference_qc /path/to/output/magic_reference/called_peak_magic_reference_qc.tsv \
  --lineage_predictions /path/to/st_results/CTRL_2_predictions.csv \
  --lineage_palette /path/to/palette/pal_lineage.csv \
  --outdir /path/to/output/figures/CTRL_2 \
  --sample CTRL_2 \
  --max_st_points 300000 \
  --font-dir /path/to/fonts
```

## Key Outputs

Under `$OUT_DIR`:
- `raw_reference/called_peak_enhancer_reference.rds` & `called_peak_enhancer_overlap.tsv` — Overlap-bp-weighted raw enhancer reference and peak-overlap statistics.
- `magic_reference/called_peak_magic_enhancer_reference.rds`, `called_peak_magic_reference_qc.tsv`, & `called_peak_magic_reference_umap.tsv.gz` — MAGIC-smoothed enhancer reference, before/after QC comparison, and reference UMAP export.
- `results/<SAMPLE>/<SAMPLE>_called_peak_enhancer_projection.tsv.gz` — Spot-level table containing CCA-projected enhancer scores (`enh__*`), one-hot cell-type controls (`lineage__*`), normalized ST target-gene expression (`gene__*`), and spatial coordinates.
- `figures/<SAMPLE>/<SAMPLE>_MAGIC_called_peak_enhancer_ST_projection.pdf` & `<SAMPLE>_MAGIC_called_peak_display_scales.tsv` — Publication-style side-by-side UMAP/ST projection PDF and per-feature 99.5th percentile display caps.
