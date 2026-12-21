# Data & Model Weights Guide

To keep this Git repository lightweight, reproducible, and easy to clone, large datasets and trained model weights are **not** tracked in Git history. All datasets and weights are hosted on permanent public repositories or GitHub Releases.

---

## 1. Public Data Resources

| Resource | Content | Location |
|---|---|---|
| **NCBI GEO** | Raw BAM files, demultiplexed fragment files, and sample metadata | Accession `GSE287434` *(access provided via manuscript / upon publication)* |
| **Figshare** | Processed UURNA-seq / UUATAC-seq atlases, integrated embeddings, calibration matrices, and processed tables | [https://doi.org/10.6084/m9.figshare.35233585](https://doi.org/10.6084/m9.figshare.35233585) *(available upon publication)* |
| **Nvwa2.0 Web Portal** | Interactive mouse cell landscape explorer and in silico gene-editing prediction tools | *Available upon publication* |
| **Spatial Transcriptomics Reference** | Whole-body mouse spatial transcriptomics (`CTRL_1`, `CTRL_2`) | Clevenger et al., *Cell* 2026 |
| **Proteome Reference (for `04_nvwapro`)** | Mouse integrated tissue & whole-organism PPM references | PaxDb v6.0 |

---

## 2. Model Weights Policy (GitHub Releases / Figshare)

Pretrained neural network weights and cell-order index tables will be distributed as **GitHub Release assets** (and mirrored on Figshare) with SHA-256 checksums rather than committed directly to Git:

- **NvwaCE (`02_nvwace`, planned Phase 2)**:
  - `best_model.pth` (~72 MB, ResNeXt-34 500-bp single-cell chromatin accessibility encoder trained on 464,177 nuclei with marker peaks included)
  - `cells_model_order.tsv.gz` (barcode-to-output-neuron alignment table)
- **ESM-C (`05_nvwanet/coding_variants`, planned Phase 3)**:
  - Downloaded automatically at runtime via the official `esm` Python SDK (`esmc_600m` / `esmc_300m`) from Hugging Face Hub; supports offline execution via `HF_HUB_OFFLINE=1`.

---

## 3. Recommended Local Data Directory Layout

We recommend keeping all external inputs in a separate data directory outside the repository root (for example, `$NVWA_DATA_DIR`), and pointing the configuration templates in `01_atlas/configs/` to it:

```text
$NVWA_DATA_DIR/
├── reference_genome/
│   ├── mm10.fa
│   ├── mm10.fa.fai
│   └── Mus_musculus.GRCm38.gtf.gz
├── uurna/
│   ├── dge/
│   ├── summary/
│   └── UURNA_WT_atlas.rds
├── uuatac/
│   ├── arrow_files/
│   └── proj_mouseFemale_peak.rds
├── spatial_transcriptomics/
│   ├── CTRL_1.h5ad
│   └── CTRL_2.h5ad
└── checkpoints/                     # Downloaded from GitHub Releases in Phase 2+
    └── nvwace/
        ├── best_model.pth
        └── cells_model_order.tsv.gz
```
