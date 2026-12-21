# 04_nvwapro — Tissue-Specific Protein-to-RNA Ratio (PTR) Modeling

> **Status:** Planned (Phase 2). This directory reserves the module structure and interface contract; the self-contained R pipeline and PaxDb reference tables will be added in Phase 2.

## Scope

**NvwaPRO** estimates protein abundance from single-nucleus RNA expression profiles using tissue-specific protein-to-RNA ratios (PTRs) constructed from whole-body UURNA-seq transcripts per million (TPM) and PaxDb v6.0 mouse integrated parts-per-million (PPM) references (Manuscript Figures 3G–H, S3H).

## Key Formulation (Manuscript STAR Methods)

$$\mathrm{PTR}_{g,t} = \log_{10}(\mathrm{PPM}_{g,t} + 0.1) - \log_{10}(\mathrm{TPM}_{g,t} + 0.1)$$

- Covers **31,694 genes across 14 tissues** (6 matched tissue proteomes, 4 organ proxy proteomes, and 4 whole-organism fallbacks, with gene-level fallback to whole-organism PPM when missing).
- Hemoglobin and albumin entries are removed; duplicate gene symbols retain the maximum PPM value.

## Planned Components

```text
04_nvwapro/
├── run_all.R                   # Unified entry point (calculate / validate / summary / all)
├── config/                     # Portable path configuration and 14-tissue PaxDb mapping table
├── data/protein_alltissues/    # Lightweight PaxDb reference files (or download helper)
└── scripts/
    ├── 01_calculate_ptr.R      # GRCm38 merged exon lengths, tissue TPM, and tissue-specific PTR matrix
    ├── 02_validate_ptr.R       # External astrocyte proteome (7,804 genes) & 4-tissue cross-transfer validation
    └── 03_summarize_results.R  # Summary tables and QC summaries
```

## Interface Contract

- **Upstream input**: UURNA-seq raw counts (`01_atlas/01_uurna_processing`), GRCm38 GTF, and PaxDb PPM files.
- **Downstream output**: Tissue-specific `UURNA_Tissue_Specific_PTR.csv` matrix for protein-level estimation from measured or `03_nvwaex`-predicted RNA profiles.
