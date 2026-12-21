# 05_nvwanet/coding_variants — Protein Coding Variant Scoring (ESM-C)

> **Status:** Placeholder (Phase 3 — embedded inside `05_nvwanet/`). Will be populated together with the unified NvwaNET release.

## Scope

Evaluates missense coding variants using the ESM-C protein language model (`esmc_600m` / `esmc_300m`) and maps variant severity scores onto target-gene perturbation inputs for downstream intracellular propagation (Manuscript Figure 4A).

## Planned Implementation

- **WT-marginal scoring**: Computes per-position amino-acid log-likelihood ratios and bounded severity scores from wild-type protein sequences:
  - $\mathrm{LLR} = \log P(\mathrm{mut} \mid \mathrm{WT\ context}) - \log P(\mathrm{wt} \mid \mathrm{WT\ context})$
  - $s_A = \operatorname{clip}(1 - \exp(\mathrm{LLR}), 0, 1)$
- **Long-sequence windowing**: Half-window sliding inference (`max_window = 1022`) retaining center-most predictions for overlapping residues.
- **Planned files**: `esm_scoring.py`, `saturation.py`, `sequence_db.py`, and target-perturbation bridge adapters into `../intracellular/`.
- **Weights**: Loaded dynamically via the `esm` SDK (Hugging Face Hub, with offline cache support via `HF_HUB_OFFLINE=1`).
