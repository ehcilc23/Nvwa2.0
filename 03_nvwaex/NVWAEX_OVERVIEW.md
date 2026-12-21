# 03_nvwaex — Chromatin Accessibility to Gene Expression & Enhancer Linking

> **Status:** Planned (Phase 2). This directory reserves the module structure and interface contract; finalized code for the shared-38 cell-type pipeline and orthogonal benchmarks will be added in Phase 2.

## Scope

**NvwaEX** aggregates sequence-predicted or observed chromatin accessibility profiles into gene-level regulatory scores (`GeneScore`) and calibrates them onto physiological RNA expression scales using paired adult homeostatic UUATAC-seq and UURNA-seq atlases (Manuscript Figures 3D–F, S3A–G).

## Key Formulation (Manuscript STAR Methods)

- **Candidate windows**: Gene body (weight = 1) plus up to ±1 Mb flanking sequence constrained by adjacent gene midpoints, retaining flanking windows at or above the 20th percentile of activity in the target cell type.
- **Distance decay**: Exponential decay $w_i = \exp(-d_i / 50{,}000)$ from the nearest gene-body boundary, normalized so raw `GeneScore` sums to $10^6$ per cell type.
- **UURNA steady-state calibration**: Cell-type-specific conversion coefficients $k_{g,c} = (R_{g,c} + 10^{-6}) / (G_{g,c} + 10^{-6})$, non-negative and capped at the within-cell-type 95th percentile $Q_{0.95,c}$.

## Planned Components

```text
03_nvwaex/
├── src/nvwaex/                 # Installable Python package (GeneScore engine, calibration, I/O)
├── pipelines/                  # Shared-38 cell-type preparation, scoring, and internal validation
├── configs/                    # YAML/JSON parameter templates
└── benchmarks/
    ├── klf4_decay_validation/  # Klf4 42-kb deletion burst-frequency comparison for the 50-kb decay scale
    ├── mblood_alphagenome/     # External mouse PBMC snHH-seq validation vs. AlphaGenome tracks
    ├── enhancer_enformer/      # Functional enhancer prioritization across 9 loci vs. Enformer (incl. Hbb-y E01)
    ├── crispri_linking/        # K562 + 5 held-out cell types CRISPRi enhancer–gene linking (10,356 pairs)
    └── gtex_eqtl/              # GTEx 4-tissue eQTL target-gene ranking with 250-kb grouped bootstrap
```

## Interface Contract

- **Upstream input**: `01_atlas` UUATAC/UURNA anchor-matched reference and `02_nvwace` accessibility predictions.
- **Downstream output**: Uncalibrated `GeneScore` and calibrated expression matrices consumed by [`04_nvwapro`](../04_nvwapro/NVWAPRO_OVERVIEW.md) and [`05_nvwanet`](../05_nvwanet/NVWANET_OVERVIEW.md).
