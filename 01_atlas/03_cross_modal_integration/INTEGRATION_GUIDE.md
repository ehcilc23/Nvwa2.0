# Cross-Modal Integration & RNA-to-ATAC Label Transfer

This submodule implements the two cross-modal integration workflows of the Digital Mouse (`Nvwa2.0`) multimodal reference atlas:

1. **Workflow A (`01`–`09`): JointCCA Three-Modality Fixed Landmark UMAP Integration (Fig. 2B)** — builds a deterministic, balanced UUATAC + UURNA JointCCA coordinate backbone, fits a single fixed `uwot` UMAP model, and projects all remaining UUATAC nuclei, remaining UURNA nuclei, and 500,000 proportionally stratified whole-body spatial transcriptomics (ST) spots into the fixed coordinate system.
2. **Workflow B (`10`–`11`): Genome-Wide RNA-to-ATAC Label Transfer & Correspondence Heatmap (Fig. S2A)** — performs global unconstrained ArchR + Seurat CCA label transfer across the full UUATAC atlas (`addToArrow = FALSE`, read-only Arrow files) and visualizes the diagonally ordered cell-type correspondence matrix.

---

## Script Inventory & Execution Order

### Workflow A: Three-Modality Fixed Landmark UMAP (Fig. 2B)

| Step | Script | Role | Key Parameters |
|---|---|---|---|
| 1 | `01_make_balanced_reference.R` | Sample a deterministic, fine-label-balanced ATAC + RNA landmark cohort | `cap_per_label = 1500`, `seed = 20260818` |
| 2 | `02_run_jointcca.R` | Single-block ATAC-first ArchR `addGeneIntegrationMatrix` JointCCA + cosine kNN label transfer (`UUATAC -> UURNA`) | `dims = 30`, `n_genes = 2000`, `knn = 30`, `addToArrow = FALSE` |
| 3 | `03_fit_joint_umap_model.R` | Fit and serialize the fixed `uwot` UMAP model (`ret_model = TRUE`) on the 30D JointCCA landmark | `dims = 30`, `n_neighbors = 210`, `min_dist = 0.2`, `metric = "cosine"`, `n_sgd_threads = 1` |
| 4 | `04_export_st_subset.py` | Export an exact-size, proportionally stratified (`Sample × Organ`) control ST subset from `.h5ad` to MatrixMarket format | `samples = CTRL_1,CTRL_2`, `target_spots = 500000`, `seed = 20260831` |
| 5 | `05_project_st_via_rna_bridge.R` | Project ST spots into fixed 30D JointCCA coordinates via the landmark UURNA expression bridge | `dims = 30`, `nhvg = 3000`, `chunk = 25000`, `chunk_strategy = "stratified"`, `k_weight = 50` (`75` in manuscript run) |
| 6 | `06_audit_landmark_queries.R` | Audit full UUATAC and UURNA atlases against the fixed landmark and enumerate remaining query cells | Exact barcode set-difference against landmark |
| 7 | `07_project_remaining_rna.R` | Project all non-landmark UURNA cells onto the fixed RNA landmark in stratified, checkpointed chunks | `dims = 30`, `nhvg = 3000`, `chunk = 25000`, `k_weight = 75`, `seed = 20260901` |
| 8 | `08_project_remaining_atac.R` | Project all non-landmark UUATAC cells (`GeneScoreMatrix`) onto the fixed ATAC landmark in stratified, checkpointed chunks | `dims = 30`, `nhvg = 3000`, `chunk = 25000`, `k_weight = 50`, `seed = 20260901` |
| 9 | `09_transform_merge_plot.R` | Transform query ATAC, RNA, and ST coordinates with `uwot::umap_transform`, merge all modalities, and plot the overview UMAP PDF | `dims = 30`, `point_size = 0.035`, `alpha = 0.10`, `raster_dpi = 300` |

### Workflow B: Genome-Wide RNA-to-ATAC Label Transfer (Fig. S2A)

| Step | Script | Role | Key Parameters |
|---|---|---|---|
| 10 | `10_rna_to_atac_label_transfer.R` | Read-only global unconstrained ArchR `addGeneIntegrationMatrix` transfer from UURNA `main_celltype` to all eligible UUATAC nuclei (~46 blocks) | `dims_to_use = 1:30`, `n_genes = 2000`, `sample_cells_atac = 10000`, `sample_cells_rna = 100000`, `min_rna_per_type_scope = 25`, `seed = 42`, `addToArrow = FALSE` |
| 11 | `11_plot_label_transfer_heatmap.R` | Compute row-normalized UUATAC × UURNA-predicted confusion matrix, sort columns diagonally, and draw `ComplexHeatmap` PDF | Row-normalized fraction, `order(max_row_index, -max_val)` |

---

## Dependencies

### R Environment
- **R** `>= 4.3`
- **ArchR** `1.0.2`
- **Seurat** `4.3.0.1` / `4.4.0` and **SeuratObject** `< 5.0.0` (ArchR `1.0.2` accesses Seurat v4 assay slots directly; `10_rna_to_atac_label_transfer.R` explicitly rejects Seurat v5)
- **uwot**, **RANN**, **optparse**, **jsonlite**, **openxlsx**, **Matrix**, **S4Vectors**
- **ggplot2**, **ggrastr**, **ComplexHeatmap**, **circlize**, **grid**

### Python Environment (Step 04)
- **Python** `>= 3.8`
- **anndata**, **h5py**, **numpy**, **pandas**, **scipy**

Every script supports `--help` to display its complete CLI specification without requiring input files.

---

## Example Usage

### Workflow A: Three-Modality Fixed Landmark UMAP

```bash
# 1. Sample balanced ATAC + RNA landmark cohort
Rscript 01_make_balanced_reference.R \
  --atac path/to/proj_final_peak.rds \
  --rna path/to/uurna_wt_atlas.RData \
  --mapping path/to/label_harmonization.tsv \
  --outdir results/01_balanced_cells

# 2. Run single-block ATAC-first JointCCA (30 dims, 2000 HVGs)
Rscript 02_run_jointcca.R \
  --atac path/to/proj_final_peak.rds \
  --rna path/to/uurna_wt_atlas.RData \
  --atac_cells results/01_balanced_cells/ATAC_balanced_cells.tsv \
  --rna_cells results/01_balanced_cells/RNA_balanced_cells.tsv \
  --threads 16 \
  --outdir results/02_jointcca

# 3. Fit and save the fixed uwot UMAP model
Rscript 03_fit_joint_umap_model.R \
  --jointcca results/02_jointcca/archr_atac_first_joint_cca.tsv.gz \
  --threads 16 \
  --outdir results/03_reference_umap

# 4. Export proportionally stratified 500k control ST subset
python3 04_export_st_subset.py \
  --h5ad path/to/GSE248904_All_Samples.h5ad \
  --samples CTRL_1,CTRL_2 \
  --target-spots 500000 \
  --seed 20260831 \
  --outdir results/04_st_query

# 5. Project ST spots via the landmark UURNA expression bridge
Rscript 05_project_st_via_rna_bridge.R \
  --jointcca results/02_jointcca/archr_atac_first_joint_cca.tsv.gz \
  --rna_rdata path/to/uurna_wt_atlas.RData \
  --st_query results/04_st_query \
  --k_weight 75 \
  --seed 20260901 \
  --outdir results/05_st_bridge

# 6. Audit remaining non-landmark ATAC and RNA cells
Rscript 06_audit_landmark_queries.R \
  --atac path/to/proj_final_peak.rds \
  --rna path/to/uurna_wt_atlas.RData \
  --landmark results/03_reference_umap/reference_jointcca_umap.tsv.gz \
  --outdir results/06_query_audit

# 7. Project remaining UURNA cells
Rscript 07_project_remaining_rna.R \
  --landmark results/03_reference_umap/reference_jointcca_umap.tsv.gz \
  --rna path/to/uurna_wt_atlas.RData \
  --query_ids results/06_query_audit/RNA_remaining_cells.tsv \
  --outdir results/07_rna_projected

# 8. Project remaining UUATAC cells
Rscript 08_project_remaining_atac.R \
  --landmark results/03_reference_umap/reference_jointcca_umap.tsv.gz \
  --atac path/to/proj_final_peak.rds \
  --query_ids results/06_query_audit/ATAC_remaining_cells.tsv \
  --threads 16 \
  --outdir results/08_atac_projected

# 9. Transform all query modalities onto the fixed UMAP, merge, and plot
Rscript 09_transform_merge_plot.R \
  --reference_umap results/03_reference_umap/reference_jointcca_umap.tsv.gz \
  --umap_model results/03_reference_umap/reference_jointcca_umap_model.uwot \
  --atac_projection results/08_atac_projected/ATAC_remaining_projected_jointcca.tsv.gz \
  --rna_projection results/07_rna_projected/RNA_remaining_projected_jointcca.tsv.gz \
  --st_projection results/05_st_bridge/st_rna_bridge_jointcca.tsv.gz \
  --threads 16 \
  --outdir results/09_three_modality_umap
```

### Workflow B: RNA-to-ATAC Label Transfer & Correspondence Heatmap

Create a JSON configuration file (e.g., `label_transfer.json`):

```json
{
  "rna_rds": "path/to/UURNA_WT_atlas_final.rds",
  "atac_rds": "path/to/proj_final_peak.rds",
  "mapping_xlsx": "path/to/celltype_v1_main_celltype_mapping.xlsx",
  "output_dir": "results/10_label_transfer",
  "threads": 8,
  "seed": 42,
  "n_genes": 2000,
  "sample_cells_atac": 10000,
  "sample_cells_rna": 100000,
  "min_rna_per_type_scope": 25,
  "constraint_mode": "global",
  "use_imputation": true
}
```

Run preflight validation, execute label transfer, and plot the correspondence heatmap:

```bash
# 10a. Preflight validation only (no anchor computation, no writes)
Rscript 10_rna_to_atac_label_transfer.R \
  --config label_transfer.json \
  --check-only

# 10b. Run global unconstrained RNA -> ATAC label transfer
Rscript 10_rna_to_atac_label_transfer.R \
  --config label_transfer.json

# 11. Plot diagonally sorted correspondence heatmap
Rscript 11_plot_label_transfer_heatmap.R \
  --input-rds results/10_label_transfer/proj_UURNA_main_celltype_transfer.rds \
  --atac-col main_celltype \
  --pred-col UURNA_predicted_main_celltype \
  --output-pdf results/10_label_transfer/UURNA_UUATAC_correspondence_heatmap.pdf \
  --width 12 \
  --height 8
```

---

## Reproducibility & Integrity Notes

- **Read-only Arrow preservation:** Both `02_run_jointcca.R` and `10_rna_to_atac_label_transfer.R` set `addToArrow = FALSE`. Script `10` additionally verifies source Arrow file sizes and modification timestamps before and after integration and saves the output RDS atomically with read-back verification.
- **Label provenance in Workflow A:** All displayed biological labels in the three-modality UMAP originate from UUATAC (`UUATAC_lineage`, `UUATAC_celltype`, `UUATAC_subanno_abbr`). Landmark UURNA receives UUATAC labels via cosine kNN in JointCCA space, and ST spots inherit bridged UUATAC labels (`UUATAC_*_bridge`) through the landmark UURNA expression bridge.
- **Out-of-sample projection semantics:** In Workflow A, the balanced ATAC + RNA landmark defines the frozen JointCCA and UMAP manifold; remaining ATAC nuclei, remaining RNA nuclei, and the proportionally stratified 500k ST subset are projected out-of-sample. Visual point density reflects sampling design and must not be interpreted as raw tissue abundance.
