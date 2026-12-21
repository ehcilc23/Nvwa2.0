#!/usr/bin/env Rscript
# Construct a single-block ArchR/Seurat JointCCA coordinate space on the
# balanced ATAC + RNA landmark cohort, using UUATAC as the sole annotation
# reference. ATAC cells retain their native UUATAC labels; RNA cells obtain
# UUATAC labels via cosine kNN voting in JointCCA space.
#
# Note: ArchR's addGeneIntegrationMatrix requires an RNA grouping column
# (groupRNA) internally to build cross-modality anchors, but RNA labels are
# never exported as output annotations.

suppressPackageStartupMessages(library(optparse))

option_list <- list(
  make_option("--atac", type = "character", default = NULL,
              help = "Path to input ArchRProject .rds file (required)"),
  make_option("--rna", type = "character", default = NULL,
              help = "Path to input UURNA Seurat .RData or .rds file (required)"),
  make_option("--rna_object", type = "character", default = "pbmc_all",
              help = "Object name inside --rna when loading an .RData file [default: %default]"),
  make_option("--atac_cells", type = "character", default = NULL,
              help = "Path to ATAC_balanced_cells.tsv from step 01 (required)"),
  make_option("--rna_cells", type = "character", default = NULL,
              help = "Path to RNA_balanced_cells.tsv from step 01 (required)"),
  make_option("--rna_group", type = "character", default = "celltype",
              help = "RNA column used internally by ArchR anchors; never exported as annotation [default: %default]"),
  make_option("--atac_labels", type = "character", default = "lineage,celltype,subanno_abbr",
              help = "Comma-separated native UUATAC metadata columns to transfer to RNA [default: %default]"),
  make_option("--dims", type = "integer", default = 30L,
              help = "Number of IterativeLSI / CCA dimensions [default: %default]"),
  make_option("--n_genes", type = "integer", default = 2000L,
              help = "Number of variable genes passed to addGeneIntegrationMatrix [default: %default]"),
  make_option("--knn", type = "integer", default = 30L,
              help = "Number of cosine nearest ATAC neighbors for RNA label voting [default: %default]"),
  make_option("--threads", type = "integer", default = 8L,
              help = "Number of ArchR parallel threads [default: %default]"),
  make_option("--seed", type = "integer", default = 20260818L,
              help = "Random seed [default: %default]"),
  make_option("--outdir", type = "character", default = NULL,
              help = "Output directory for JointCCA coordinates and manifests (required)"),
  make_option("--force", action = "store_true", default = FALSE,
              help = "Overwrite existing completed output in --outdir")
)

opt <- parse_args(OptionParser(
  usage = "%prog --atac PATH --rna PATH --atac_cells TSV --rna_cells TSV --outdir DIR [options]",
  description = "Run one-block ATAC-first ArchR JointCCA integration and kNN label transfer.",
  option_list = option_list
))

required_opts <- c("atac", "rna", "atac_cells", "rna_cells", "outdir")
missing_opts <- required_opts[vapply(required_opts, function(k) {
  is.null(opt[[k]]) || !nzchar(trimws(opt[[k]]))
}, logical(1))]
if (length(missing_opts)) {
  stop("Missing required option(s): ", paste0("--", missing_opts, collapse = ", "))
}
for (path_key in c("atac", "rna", "atac_cells", "rna_cells")) {
  if (!file.exists(opt[[path_key]])) {
    stop("Input file not found for --", path_key, ": ", opt[[path_key]])
  }
}
if (opt$dims < 2L || opt$n_genes < 200L || opt$knn < 1L || opt$threads < 1L) {
  stop("Invalid JointCCA parameters (--dims, --n_genes, --knn, --threads)")
}

labels <- trimws(strsplit(opt$atac_labels, ",", fixed = TRUE)[[1]])
labels <- labels[nzchar(labels)]
if (!length(labels)) stop("--atac_labels is empty")

suppressPackageStartupMessages({
  library(ArchR)
  library(Seurat)
  library(RANN)
})

dir.create(opt$outdir, recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(opt$outdir, "logs"), recursive = TRUE, showWarnings = FALSE)
donefile <- file.path(opt$outdir, "RUN_COMPLETE")
if (file.exists(donefile) && !opt$force) {
  stop("Output is already complete: ", opt$outdir, " (use a new --outdir or --force)")
}

set.seed(opt$seed)
addArchRThreads(opt$threads, force = TRUE)

load_seurat_input <- function(path, object_name) {
  if (grepl("\\.rds$", path, ignore.case = TRUE)) {
    obj <- readRDS(path)
  } else {
    env <- new.env(parent = emptyenv())
    load(path, envir = env)
    if (!exists(object_name, envir = env, inherits = FALSE)) {
      stop("RNA object not found in RData: ", object_name)
    }
    obj <- get(object_name, envir = env, inherits = FALSE)
  }
  if (!inherits(obj, "Seurat")) {
    stop("Loaded RNA input is not a Seurat object: ", path)
  }
  obj
}

normalise_rows <- function(x) {
  n <- sqrt(rowSums(x * x))
  x / pmax(n, 1e-12)
}

mode_label <- function(x) {
  x <- sort(as.character(x[!is.na(x) & nzchar(x)]))
  if (!length(x)) return("Unassigned")
  tab <- table(x)
  # Names are sorted, giving a deterministic tie-break.
  names(tab)[which.max(tab)]
}

transfer_atac_labels <- function(atac_cc, rna_cc, atac_meta, fields, k) {
  atac_norm <- normalise_rows(atac_cc)
  rna_norm <- normalise_rows(rna_cc)
  k <- min(as.integer(k), nrow(atac_norm))
  if (k < 1L) stop("No ATAC cells available for kNN transfer")
  nn <- RANN::nn2(data = atac_norm, query = rna_norm, k = k, searchtype = "standard")
  out <- data.frame(stringsAsFactors = FALSE, row.names = rownames(rna_cc))
  for (field in fields) {
    reference <- as.character(atac_meta[[field]])
    predicted <- vapply(seq_len(nrow(nn$nn.idx)), function(i) {
      mode_label(reference[nn$nn.idx[i, ]])
    }, character(1))
    vote <- vapply(seq_len(nrow(nn$nn.idx)), function(i) {
      mean(reference[nn$nn.idx[i, ]] == predicted[i], na.rm = TRUE)
    }, numeric(1))
    cosine <- rowMeans(1 - (nn$nn.dists ^ 2) / 2)
    out[[paste0("UUATAC_predicted_", field)]] <- predicted
    out[[paste0("UUATAC_", field, "_vote_score")]] <- vote
    out[[paste0("UUATAC_", field, "_mean_neighbor_cosine")]] <- cosine
  }
  out
}

message("Loading selected ATAC and RNA cell manifests")
atac_selected <- read.delim(opt$atac_cells, check.names = FALSE, stringsAsFactors = FALSE)
rna_selected <- read.delim(opt$rna_cells, check.names = FALSE, stringsAsFactors = FALSE)
if (anyDuplicated(atac_selected$cell_id) || anyDuplicated(rna_selected$cell_id)) {
  stop("Selected-cell files contain duplicate IDs")
}

atac <- readRDS(opt$atac)
if (!inherits(atac, "ArchRProject") || !all(atac_selected$cell_id %in% atac$cellNames)) {
  stop("ATAC project does not contain all selected cells")
}
atac <- atac[atac_selected$cell_id, ]
atac@projectMetadata$outputDirectory <- normalizePath(opt$outdir, mustWork = TRUE)
atac_meta <- as.data.frame(getCellColData(atac))
atac_meta$cell_id <- rownames(atac_meta)
missing_labels <- setdiff(labels, colnames(atac_meta))
if (length(missing_labels)) {
  stop("UUATAC metadata columns missing: ", paste(missing_labels, collapse = ", "))
}

message("Loading selected RNA cells")
rna <- load_seurat_input(opt$rna, opt$rna_object)
if (!all(rna_selected$cell_id %in% colnames(rna))) {
  stop("RNA object does not contain all selected cells")
}
if (!opt$rna_group %in% colnames(rna@meta.data)) {
  stop("RNA group column missing: ", opt$rna_group)
}
rna <- subset(rna, cells = rna_selected$cell_id)
DefaultAssay(rna) <- "RNA"

# Setting sampleCellsATAC above the cohort size forces a single global CCA block
# so Save-Block1-JointCCA.rds defines one shared coordinate system.
message("Running single-block ArchR JointCCA")
joint_proj <- addGeneIntegrationMatrix(
  ArchRProj = atac,
  useMatrix = "GeneScoreMatrix",
  matrixName = "ArchRJointCCA_ATACFirst",
  reducedDims = "IterativeLSI",
  seRNA = rna,
  groupRNA = opt$rna_group,
  sampleCellsATAC = nrow(atac_selected) + 1L,
  sampleCellsRNA = nrow(rna_selected),
  nGenes = opt$n_genes,
  dimsToUse = seq_len(opt$dims),
  nameCell = "RNA_anchor_cell_internal",
  nameGroup = "RNA_group_internal",
  nameScore = "RNA_anchor_score_internal",
  plotUMAP = FALSE,
  addToArrow = FALSE,
  threads = opt$threads,
  force = opt$force,
  logFile = file.path(opt$outdir, "logs", "ArchR-joint-CCA.log")
)

joint_file <- file.path(
  opt$outdir, "RNAIntegration", "ArchRJointCCA_ATACFirst", "Save-Block1-JointCCA.rds"
)
if (!file.exists(joint_file)) {
  stop("Expected JointCCA block was not created: ", joint_file)
}
joint <- as.data.frame(readRDS(joint_file))
cc_cols <- grep("^CC_[0-9]+$", colnames(joint), value = TRUE)
if (length(cc_cols) < opt$dims) {
  stop("Only ", length(cc_cols), " CCA dimensions were saved")
}
cc_cols <- cc_cols[seq_len(opt$dims)]
joint$modality <- toupper(as.character(joint$Assay))
joint$cell_id <- sub("_(reference|query)$", "", rownames(joint))
ia <- joint$modality == "ATAC"
ir <- joint$modality == "RNA"
if (!all(ia | ir) || !any(ia) || !any(ir)) {
  stop("Unexpected modality labels in JointCCA block")
}

atac_match <- match(joint$cell_id[ia], atac_meta$cell_id)
if (anyNA(atac_match)) {
  stop("Could not map JointCCA ATAC rows to UUATAC metadata")
}
for (field in labels) {
  joint[[paste0("UUATAC_", field)]] <- NA_character_
  joint[[paste0("UUATAC_", field)]][ia] <- as.character(atac_meta[[field]][atac_match])
}

atac_cc <- as.matrix(joint[ia, cc_cols, drop = FALSE])
rna_cc <- as.matrix(joint[ir, cc_cols, drop = FALSE])
rownames(atac_cc) <- joint$cell_id[ia]
rownames(rna_cc) <- joint$cell_id[ir]
transfer <- transfer_atac_labels(
  atac_cc, rna_cc, atac_meta[atac_match, , drop = FALSE], labels, opt$knn
)
for (column in colnames(transfer)) {
  joint[[column]] <- if (is.numeric(transfer[[column]])) NA_real_ else NA_character_
  joint[[column]][ir] <- transfer[[column]]
}
for (field in labels) {
  destination <- paste0("UUATAC_", field)
  joint[[destination]][ir] <- transfer[[paste0("UUATAC_predicted_", field)]]
}

out_cols <- c(
  "cell_id", "modality", paste0("UUATAC_", labels),
  grep("^UUATAC_.*_(vote_score|mean_neighbor_cosine)$", colnames(joint), value = TRUE),
  cc_cols
)
out_cols <- unique(intersect(out_cols, colnames(joint)))
write.table(
  joint[, out_cols, drop = FALSE],
  gzfile(file.path(opt$outdir, "archr_atac_first_joint_cca.tsv.gz")),
  sep = "\t", quote = FALSE, row.names = FALSE
)
rna_out <- joint[ir, out_cols, drop = FALSE]
write.table(
  rna_out,
  gzfile(file.path(opt$outdir, "UURNA_with_UUATAC_labels.tsv.gz")),
  sep = "\t", quote = FALSE, row.names = FALSE
)
saveRDS(joint_proj, file.path(opt$outdir, "balanced_ArchR_atac_first_joint_project.rds"))

manifest <- c(
  paste("ATAC_cells", sum(ia), sep = "\t"),
  paste("RNA_cells", sum(ir), sep = "\t"),
  paste("CCA_dimensions", length(cc_cols), sep = "\t"),
  paste("n_genes", opt$n_genes, sep = "\t"),
  paste("kNN_ATAC_to_RNA", opt$knn, sep = "\t"),
  paste("UUATAC_label_columns", paste(labels, collapse = ","), sep = "\t"),
  paste("seed", opt$seed, sep = "\t"),
  paste("one_global_block", TRUE, sep = "\t"),
  paste("RNA_labels_used_for_output", FALSE, sep = "\t")
)
writeLines(manifest, file.path(opt$outdir, "run_manifest.tsv"))
writeLines(format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"), donefile)
message("Completed ATAC-first ArchR JointCCA: ", opt$outdir)
