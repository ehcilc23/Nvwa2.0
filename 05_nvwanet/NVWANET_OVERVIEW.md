# 05_nvwanet — Unified Trans-Regulatory & Intercellular Perturbation Framework

> **Status:** Under Active Optimization (Phase 3). The architecture below defines the unified module layout; finalized code will be merged here once ongoing algorithmic refinements and validation benchmarks are complete.

## Overview

**NvwaNET** is the trans-regulatory and intercellular perturbation engine of Digital Mouse (Manuscript Figures 4–6, S4–S6). Rather than splitting coding-variant scoring, intracellular network inference, and intercellular communication into disconnected repositories, Nvwa2.0 unifies all three tightly coupled components under `05_nvwanet/`:

```text
05_nvwanet/
├── coding_variants/            # Protein language model (ESM-C) missense scoring → target gene perturbation
├── intracellular/              # WT-only cell-type response prioritization, direction calibration & KO/MGI validation
└── intercellular/              # Ligand–receptor propagation (secreted / contact / ECM / non-protein) & spatial projection
```

## End-to-End Information Flow

```text
Missense / Coding Variant (optional)          Non-coding Variant / Gene Perturbation
          │                                                    │
          ▼                                                    │
  [coding_variants/]                                           │
  ESM-C WT-marginal LLR & s_A                                  │
          │                                                    │
          └──────────────────────► Target Gene Perturbation ◄──┘
                                           │
                                           ▼
                                  [intracellular/]
                 WT atlas contrast (M_g) + atlas calibration & direction (D_g, S_g)
                 + KO atlas (Mecp2, Lmna, Trp53) & MGI Mammalian Phenotype validation
                                           │
                                           ▼
                                  [intercellular/]
                 Sender perturbation → Ligand–Receptor routes (CellChat + spatial gating)
                 → Receiver-cell transcriptional programs (ob/ob & KI/OE spatial maps)
```

## Submodule Guides

- [`coding_variants/CODING_VARIANTS.md`](coding_variants/CODING_VARIANTS.md) — ESM-C protein coding-variant severity scoring
- [`intracellular/INTRACELLULAR.md`](intracellular/INTRACELLULAR.md) — Zero-shot intracellular perturbation response inference and benchmarks
- [`intercellular/INTERCELLULAR.md`](intercellular/INTERCELLULAR.md) — Multiscale intercellular signaling propagation and whole-body spatial response mapping

## Upstream Contract

All three submodules operate on frozen reference outputs from [`01_atlas/`](../01_atlas/ATLAS_GUIDE.md) (specifically the standardized WT UURNA-seq `AnnData` `.h5ad` atlas and integrated whole-body spatial reference) and optional variant effect inputs from [`02_nvwace/`](../02_nvwace/NVWACE_OVERVIEW.md) and [`03_nvwaex/`](../03_nvwaex/NVWAEX_OVERVIEW.md).
