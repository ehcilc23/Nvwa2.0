# Nvwa2.0 Architecture & Inter-Module Contracts

Nvwa2.0 organizes the Digital Mouse computational framework into five modular layers reflecting the mammalian central dogma and multicellular tissue organization. Every layer is designed to be trained, updated, and validated independently using explicit file-format contracts.

## 1. Module Hierarchy

```text
01_atlas/                         Multimodal reference & coordinate backbone
├── 01_uurna_processing/          UURNA-seq DGE → QC → tissue atlas RDS → WT H5AD
├── 02_uuatac_processing/         UUATAC-seq Arrow QC/doublets → global ArchR atlas → PeakMatrix
├── 03_cross_modal_integration/   JointCCA (UUATAC + UURNA + ST) → fixed UMAP & RNA→ATAC labels
└── 04_spatial_enhancer_projection/ Called-peak enhancers → MAGIC smoothing → ST projection

02_nvwace/                        [Phase 2] Sequence → chromatin accessibility (ResNeXt-34, 500 bp)
                                  + non-coding ISM + scBasset (1,344 bp) & synthetic DNA benchmarks

03_nvwaex/                        [Phase 2] Chromatin accessibility → GeneScore (±1 Mb, 50-kb decay)
                                  + UURNA calibration k_{g,c} + enhancer / CRISPRi / GTEx / Klf4 benchmarks

04_nvwapro/                       [Phase 2] RNA TPM + PaxDb PPM → tissue-specific PTR (14 tissues)
                                  + external astrocyte & cross-tissue proteome validation

05_nvwanet/                       [Phase 3 - Active Optimization] Unified multiscale perturbation module
├── coding_variants/              ESM-C protein language model missense scoring (LLR, s_A)
├── intracellular/                WT-only cell-type perturbation ranking (M_g), direction calibration (D_g, S_g),
│                                 cross-model benchmarks, KO atlas validation & MGI phenotype recovery
└── intercellular/                Ligand–receptor propagation (secreted / contact / ECM / non-protein),
                                  ob/ob validation, and regulatory-variant KI / OE spatial projection
```

## 2. Inter-Module Data Contracts

| Producer | Artifact / Interface | Consumers | Key Schema Requirements |
|---|---|---|---|
| `01_atlas/01_uurna_processing` | WT UURNA Seurat RDS & `AnnData` `.h5ad` | `01_atlas/03_cross_modal_integration`, `03_nvwaex`, `04_nvwapro`, `05_nvwanet` | Raw integer UMI counts in `X` / `counts` layer; canonical PascalCase `tissue` names; `celltype_V1` & `main_celltype` annotations |
| `01_atlas/02_uuatac_processing` | QC-filtered global ArchR project (`PassQC = 1`, 23 tissues, 423,179 nuclei) with `TileMatrix`, `GeneScoreMatrix`, `PeakMatrix` | `01_atlas/03_cross_modal_integration`, `01_atlas/04_spatial_enhancer_projection`, `02_nvwace`, `03_nvwaex` | Read-only Arrow files; `sub_celltype` and `Tissue` metadata; reproducible MACS2 peak set |
| `01_atlas/03_cross_modal_integration` | Fixed JointCCA embeddings, `uwot` UMAP model, and RNA-to-ATAC transferred `main_celltype` + `prediction.score.max` | `01_atlas/04_spatial_enhancer_projection`, `03_nvwaex` | Preserved cell barcodes; shared 2,000 HVG space; 30 CCA dimensions; fixed landmark UMAP for out-of-sample projection |
| `02_nvwace` | Per-cell accessibility predictions (HDF5) & variant ISM deltas (`ALT - REF`) | `03_nvwaex`, `05_nvwanet/intercellular` (regulatory KI/OE design) | 500-bp mm10 windows aligned to `cells_model_order.tsv.gz`; explicit variant coordinates & strand metadata |
| `03_nvwaex` | Uncalibrated `GeneScore` & UURNA-calibrated expression matrix (`k_{g,c}` with q95 cap) | `04_nvwapro`, `05_nvwanet` | Shared gene symbols across 38 reference cell types; unit-normalized gene-level scores (`sum = 1e6`) |
| `04_nvwapro` | Tissue-specific PTR matrix (`31,694 genes × 14 tissues`) | Downstream protein-abundance estimation | `PTR = log10(PPM + 0.1) - log10(TPM + 0.1)` with explicit tissue-proxy provenance |
| `05_nvwanet/coding_variants` | Per-variant missense severity (`LLR`, `s_A`) | `05_nvwanet/intracellular` | 1-based residue positions mapped to canonical protein sequence & target gene symbol |
| `05_nvwanet/intracellular` | Signed downstream gene table (`M_g`, `D_g`, `S_g`, detection support) | `05_nvwanet/intercellular` | Frozen WT-only predictions verified by checksums prior to external KO evaluation |

## 3. Design Principles for Staged Releases

1. **No hardcoded paths or machine state**: All scripts accept CLI arguments, environment variables, or JSON/TSV config files.
2. **Read-only source preservation**: Reference Arrow files, Seurat objects, and H5AD atlases are never mutated in place unless an atomic write-and-readback script is explicitly invoked.
3. **Separation of code and large artifacts**: Only reusable code, lightweight configuration templates, and documentation live in Git; datasets and model checkpoints are distributed via Figshare, GEO, and GitHub Releases.
4. **Decoupled optimization of `05_nvwanet`**: Ongoing algorithmic improvements inside `05_nvwanet` consume frozen outputs from `01_atlas` (and subsequently `02_nvwace`–`04_nvwapro`) without altering upstream formats.
