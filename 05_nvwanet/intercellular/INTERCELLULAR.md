# 05_nvwanet/intercellular — Intercellular Communication & Spatial Response Propagation

> **Status:** Under Active Optimization (Phase 3 — embedded inside `05_nvwanet/`).

## Scope

Propagates intracellular perturbations in sender cell types across whole-body ligand–receptor communication networks to predict non-cell-autonomous transcriptional responses in receiver cell types and project predicted responses onto whole-body spatial sections (Manuscript Figures 4A, 6A–H, S6).

## Planned Components

- **Multimodal signaling routes**: Incorporates CellChat ligand–receptor interactions across four mechanistic modes with route-specific gating constraints:
  1. Secreted signaling (whole-body receiver receptor expression)
  2. Direct cell–cell contact (spatial transcriptomics neighborhood adjacency)
  3. Extracellular matrix (ECM)–receptor interactions
  4. Non-protein signaling (mediator availability)
- **In vivo endocrine validation (*ob/ob*)**: Sender-to-receiver propagation of *Lep* deficiency from adipocytes to 14 *Lepr*-expressing receiver cell types (including VLMCs; Figures 6A–C).
- **Synthetic phenotype design & spatial projection**: Coupling NvwaCE upstream ISM variant discovery with simulated overexpression (OE) and whole-body spatial response mapping for *Ldlr*, *Lep*, and *Ins2* knock-in mouse validation cohorts (Figures 6D–H, S6).
