# UUATAC-seq Atlas Processing (`02_uuatac_processing`)

Reproducible ArchR processing pipeline for constructing the mouse UUATAC-seq chromatin accessibility atlas (**23 adult female mouse tissues**, **423,179 QC-passing nuclei**, reference genome `mm10`, RNG seed `42`).

> **Upstream preprocessing:** Raw UUATAC-seq barcode demultiplexing, BWA alignment, fragment file generation, and initial ArchR Arrow creation follow **Han et al., *Cell* 2025**. This module starts from per-library ArchR Arrow files and executes quality control, doublet removal, global atlas assembly, IterativeLSI clustering, first-pass cell-type annotation, MACS2 peak calling, and tissue-level QC summarization.

## Directory Layout

```text
02_uuatac_processing/
├── 01_tissue_qc_and_doublets.R   # Per-tissue TSS/nFrags QC and read-only doublet filtering
├── 02_build_global_atlas.R       # Per-sample Arrow cropping, verification, and 23-tissue merge
├── 03_initial_clustering.R       # Standard ArchR IterativeLSI, Seurat clustering, and UMAP
├── 04_annotate_celltypes.R       # First-pass C1-C50 major cell-type annotation (and optional ref audit)
├── 05_peak_calling.R             # Group coverages, MACS2 reproducible peak set, and PeakMatrix
├── 06_summarize_tissue_quality.R # Read-only tissue-level nuclei, TSS, UQ (nFrags), and FRiP summary
└── UUATAC_GUIDE.md
```

## Software Dependencies

- **R** (>= 4.3)
- **ArchR** (tested with 1.0.2)
- **BSgenome.Mmusculus.UCSC.mm10**
- **rhdf5** (Bioconductor)
- **MACS2** (on `PATH` or specified via `--macs2-path`)
- Additional R packages: `dplyr`, `ggplot2`, `gridExtra`, `data.table`, `openxlsx` (for XLSX export), `yaml` (optional, for `--palette-yaml`)

## Pipeline Workflow

Every script supports `-h` / `--help` for full option documentation.

### 1. Per-Tissue QC and Doublet Filtering (`01_tissue_qc_and_doublets.R`)

Applies tissue-specific `TSSEnrichment >= min_tss` and `nFrags >= min_frags` filters, computes doublet scores in an isolated local ArchR environment that intercepts HDF5 writes (keeping source Arrow files strictly read-only), and filters doublets (stage-1 and optional stage-2 `DoubletScore <= cutoff`, or ArchR's `filterDoublets` via `--doublet-method filterDoublets`).

Prepare a tab-separated configuration table (`tissue_config.tsv`) with columns:

```tsv
tissue	sample	arrow_path	min_tss	min_frags	max_doublet_score_stage1	max_doublet_score_stage2
Heart	Heart	/path/to/Heart.arrow	6	1000	100	20
Heart	Heart_948_831	/path/to/Heart_948_831.arrow	6	1000	100	90
Liver	Liver	/path/to/Liver.arrow	6	1000	80	NA
```

Leave `max_doublet_score_stage2` as `NA` for single-stage tissues (all tissues except `Heart` and `Stomach`).

```bash
Rscript 01_tissue_qc_and_doublets.R \
  --tissue Heart \
  --config-tsv tissue_config.tsv \
  --output-dir results/Tissue \
  --mode all \
  --threads 1 \
  --seed 42
```

Outputs are written under `results/Tissue/<tissue>/` (`proj_raw.rds`, `proj1.rds`, `barcode_use.rds`, `Proj/projHeme{1_doublet,2,2_doublet,3}.rda`, `Proj/proj_passQC_deDoublets.rds`, `Figure_qc.pdf`, and `Figure_QC_TSS<min_tss>_UQ<min_frags>.pdf`). Validate completed outputs across tissues with `--validate`.

### 2. Global Atlas Assembly (`02_build_global_atlas.R`)

Crops each sample Arrow file individually (preventing ArchR 1.0.2 bare-barcode collisions during multi-sample Metadata copying), removes stray empty-chromosome fragment records, embeds verified `DoubletScore`, `DoubletEnrichment`, and `tissue` metadata into the cropped Arrows, verifies source Arrow immutability, and merges all 23 tissues (423,179 QC-passing nuclei) into `Proj/proj_mouseFemale_initial.rds`.

```bash
# Dry-run input validation
Rscript 02_build_global_atlas.R \
  --tissue-dir results/Tissue \
  --work-dir results/Global \
  --check-only

# Full per-sample cropping and merge (pass --arrow-manifest if Arrows moved paths)
Rscript 02_build_global_atlas.R \
  --tissue-dir results/Tissue \
  --work-dir results/Global \
  --threads 1 \
  --expected-cells 423179
```

### 3. Global IterativeLSI Clustering and UMAP (`03_initial_clustering.R`)

Runs standard ArchR IterativeLSI (`TileMatrix`, `varFeatures = 9000`, `filterQuantile = 0.95`, `iterations = 2`, `dimsToUse = 1:30`), Seurat clustering (`resolution = 0.9`, `nOutlier = 200` -> `Clusters_filtered`), and UMAP (`nNeighbors = 210`, `minDist = 0.2`, `metric = "cosine"`). All dimensionality, resolution, and UMAP parameters are configurable via CLI flags.

```bash
Rscript 03_initial_clustering.R \
  --input-rds results/Global/Proj/proj_mouseFemale_initial.rds \
  --output-rds results/Global/Proj/proj_mouseFemale.rds \
  --threads 1 \
  --seed 42
```

### 4. First-Pass Major Cell-Type Annotation (`04_annotate_celltypes.R`)

Maps the 50 global clusters (`Clusters_filtered`, `C1`–`C50`) to major cell types (`celltype`) and optionally verifies cluster concordance against a reference annotated `ArchRProject` (`--reference-rds`).

```bash
Rscript 04_annotate_celltypes.R \
  --input-rds results/Global/Proj/proj_mouseFemale.rds \
  --output-rds results/Global/Proj/proj_mouseFemale_annotated.rds
```

### 5. Reproducible Peak Calling and PeakMatrix (`05_peak_calling.R`)

Drops nuclei lacking group labels in `--group-by` (default: `sub_celltype`), builds pseudo-bulk group coverages (`addGroupCoverages`), calls reproducible peaks via MACS2 (`addReproduciblePeakSet`), and writes `PeakMatrix` (`addPeakMatrix`, kept single-threaded with `data.table::setDTthreads(1)` for safe HDF5 Arrow updates), saving stage checkpoints after each step.

```bash
Rscript 05_peak_calling.R \
  --input-rds results/Global/Proj/proj_mouseFemale_annotated.rds \
  --output-dir results/Global/Proj \
  --group-by sub_celltype \
  --macs2-path "$(which macs2)" \
  --threads 8
```

### 6. Tissue-Level Quality Summary (`06_summarize_tissue_quality.R`)

Computes per-tissue and pooled `Total` nuclei counts and per-nucleus medians of `TSSEnrichment` (`TSS`), `nFrags` (`UQ`), and `FRiP` (strictly `NA` when no peak set/FRiP is present; never substituted with `0` or `PromoterRatio`), exporting verified `.xlsx` and/or `.tsv` tables without modifying the input `ArchRProject`.

```bash
Rscript 06_summarize_tissue_quality.R \
  --input-rds results/Global/Proj/proj_mouseFemale_peak.rds \
  --output-dir results/Global/summary
```
