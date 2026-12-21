# 02_nvwace — Sequence-to-Chromatin Accessibility Model

> **Status:** Planned (Phase 2). This directory reserves the module structure and interface contract; code and GitHub Release checkpoint links will be added in Phase 2.

## Scope

**NvwaCE** learns cell-type- and single-cell-resolved chromatin accessibility directly from genomic DNA sequences and predicts the cis-regulatory impact of non-coding nucleotide variants (Manuscript Figures 3A–C, 6D, S6A, S6E).

## Planned Components

```text
02_nvwace/
├── src/                        # ResNeXt-34 sequence encoder and lightweight training utilities
├── training/                   # 500-bp mm10 dataset construction (1% peaks + lineage marker peaks,
│                               # FDR <= 0.01 & log2FC >= 1), training (no RC augmentation), chr8 evaluation
├── ism/                        # Standalone non-coding variant scoring & saturation ISM CLI
│                               # (phase-averaged 500-bp windows; Ldlr, Lep, Ins2 regulatory design)
└── benchmarks/
    ├── scbasset_1344bp/        # Matched 1,344-bp NvwaCE (17-bp conv1, 8-bin multibin, GELU, He) vs. scBasset
    └── synthetic_dna_evo2/     # Zero-shot sliding-window scan on 20-kb Evo 2 synthetic DNase square waves
```

## Interface Contract

- **Upstream input**: Binarized `PeakMatrix` from [`01_atlas/02_uuatac_processing`](../01_atlas/02_uuatac_processing/UUATAC_GUIDE.md) and mm10 reference FASTA.
- **Downstream output**: Per-cell accessibility predictions (HDF5) consumed by [`03_nvwaex`](../03_nvwaex/NVWAEX_OVERVIEW.md) and variant ISM delta scores (`ALT - REF`) used for regulatory knock-in design.
- **Weights hosting**: Pretrained model weights (`best_model.pth`, ~72 MB) and `cells_model_order.tsv.gz` will be published as **GitHub Release** assets (and mirrored on Figshare) rather than stored in Git history.
