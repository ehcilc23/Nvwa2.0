# Nvwa2.0 (Digital Mouse)

Official code repository for **Nvwa2.0**, a hierarchical digital mouse cell landscape framework for zero-shot prediction of genetic editing effects across the mammalian central dogma.

> **Manuscript:** *Construction of a digital mouse cell landscape for zero-shot prediction of genetic editing effect in silico*
> **Processed Data:** [Figshare (DOI: 10.6084/m9.figshare.35233585)](https://doi.org/10.6084/m9.figshare.35233585) *(available upon publication)*
> **Raw Sequencing Data:** NCBI GEO `GSE287434`
> **Web Portal:** *Link will be provided upon publication*

---

## Overview

Digital Mouse (Nvwa2.0) connects genetic variation and gene perturbation to multiscale molecular and organismal phenotypes by modeling biological information flow from unperturbed wild-type (WT) adult mouse single-nucleus multi-omics atlases:

![Digital Mouse Framework](docs/assets/digital_mouse_framework.png)

---

## Repository Structure

Each top-level module is decoupled with explicit data contracts ([`docs/ARCHITECTURE.md`](docs/ARCHITECTURE.md)) across the cis-regulatory, post-transcriptional, trans-regulatory, and intercellular layers:

| Module | Biological Scope | Manuscript Reference |
|---|---|---|
| [`01_atlas/`](01_atlas/ATLAS_GUIDE.md) | UURNA-seq & UUATAC-seq processing, JointCCA 3-modality integration, RNA→ATAC label transfer, MAGIC spatial enhancer projection | Fig. 1, 2, S1, S2 |
| [`02_nvwace/`](02_nvwace/NVWACE_OVERVIEW.md) | ResNeXt-34 sequence-to-accessibility model (500 bp), non-coding ISM, 1,344-bp scBasset & Evo 2 synthetic DNA benchmarks | Fig. 3A–C, 6D, S6A/E |
| [`03_nvwaex/`](03_nvwaex/NVWAEX_OVERVIEW.md) | Distance-weighted GeneScore (±1 Mb, 50-kb decay), UURNA calibration (`k_{g,c}`), enhancer / CRISPRi / GTEx / *Klf4* / PBMC benchmarks | Fig. 3D–F, S3A–G |
| [`04_nvwapro/`](04_nvwapro/NVWAPRO_OVERVIEW.md) | Whole-body tissue-specific PTR modeling (31,694 genes × 14 tissues) and proteome transfer validation | Fig. 3G–H, S3H |
| [`05_nvwanet/`](05_nvwanet/NVWANET_OVERVIEW.md) | Unified trans-regulatory & intercellular framework (`coding_variants/`, `intracellular/`, `intercellular/`) | Fig. 4–6, S4–S6 |

---

## Quick Start (Phase 1: `01_atlas`)

1. Review the data acquisition and external input specifications in [`docs/DATA_AND_WEIGHTS.md`](docs/DATA_AND_WEIGHTS.md).
2. Copy and edit the relevant configuration templates under [`01_atlas/configs/`](01_atlas/configs/).
3. Follow the step-by-step instructions in [`01_atlas/ATLAS_GUIDE.md`](01_atlas/ATLAS_GUIDE.md) for:
   - [`01_atlas/01_uurna_processing/`](01_atlas/01_uurna_processing/UURNA_GUIDE.md) — UURNA-seq QC, Seurat object construction, clustering, tissue standardization, and `h5ad` export
   - [`01_atlas/02_uuatac_processing/`](01_atlas/02_uuatac_processing/UUATAC_GUIDE.md) — UUATAC-seq tissue QC/doublet removal, whole-body ArchR integration, IterativeLSI clustering, peak calling, and QC summary
   - [`01_atlas/03_cross_modal_integration/`](01_atlas/03_cross_modal_integration/INTEGRATION_GUIDE.md) — JointCCA 3-modality landmark integration, out-of-sample UMAP projection, and RNA-to-ATAC label transfer
   - [`01_atlas/04_spatial_enhancer_projection/`](01_atlas/04_spatial_enhancer_projection/SPATIAL_ENHANCER_GUIDE.md) — Overlap-weighted enhancer reference construction, MAGIC imputation, Seurat CCA transfer to spatial transcriptomics, and visualization

---

## Documentation

- [`docs/ARCHITECTURE.md`](docs/ARCHITECTURE.md) — Multiscale architecture and inter-module input/output schemas
- [`docs/DATA_AND_WEIGHTS.md`](docs/DATA_AND_WEIGHTS.md) — Public data repositories, model weight hosting policy (GitHub Releases / Figshare), and expected directory layout

---

## Citation

If you use Nvwa2.0 or the UURNA-seq / UUATAC-seq mouse reference pipelines in your research, please cite the accompanying manuscript *(citation details will be updated upon publication)* and the published UUATAC-seq methodology (Han et al., *Cell* 2025).

---

## License

This codebase is released under the [MIT License](LICENSE).
