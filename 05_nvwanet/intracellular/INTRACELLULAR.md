# 05_nvwanet/intracellular — Zero-Shot Intracellular Perturbation Inference

> **Status:** Under Active Optimization (Phase 3 — embedded inside `05_nvwanet/`).

## Scope

Infers cell-type-specific downstream transcriptional response rankings and perturbation directions directly from unperturbed wild-type (WT) single-cell transcriptomic atlases without requiring perturbation-labeled training pairs (Manuscript Figures 4A–D, 5A–I, S4, S5).

## Core Method Summary (Manuscript STAR Methods)

- **Target-positive vs. target-negative contrast**: Within each cell type (default $\ge 50$ target-positive and $\ge 50$ target-negative cells; candidate detection $\ge 5\%$ in both groups):
  $$w_g = \sqrt{d_{g,+} d_{g,-}}, \qquad A_g = w_g (\mu_{g,+} - \mu_{g,-}), \qquad M_g = |A_g|$$
- **Atlas background calibration & direction scoring**: Combines atlas-matched background state $C_g$ and chromosome-cross-fitted (5-fold) target-specific increment $I_g$ using a stability weight $\alpha$ estimated from balanced WT split resampling (299 chromosome-block replicates):
  $$D_g = (1 - \alpha) C_g + \alpha I_g, \qquad S_g = M_g \operatorname{sign}(D_g)$$

## Planned Components

- Installable `nvwanet` package (`predict`, `validate`, `report`, `verify` CLI) + unit tests
- Cross-model benchmarks (Geneformer, GeneCompass, scGPT, CellFM, GEARS, State, TxPert, Lasso/Ridge/Logistic regression) on mouse astrocyte *Mecp2* KO and human HCT116 CRISPRi (X-Atlas 100 targets & *TIMM44*)
- Independent whole-body KO atlas validation (*Mecp2*, *Lmna*, *Trp53*) and directional KEGG pathway concordance
- MGI Mammalian Phenotype (MP) tissue-level recovery across 100 target genes and *Lmna* G609G/+ KI validation
