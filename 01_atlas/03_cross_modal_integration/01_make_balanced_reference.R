#!/usr/bin/env Rscript
# Build a deterministic, fine-label-balanced ATAC + RNA landmark reference cohort
# for cross-modal JointCCA integration. Full-atlas RNA-to-ATAC label transfer
# (10_rna_to_atac_label_transfer.R) does not use this subsampled cohort.

suppressPackageStartupMessages(library(optparse))

option_list <- list(
  make_option("--atac", type = "character", default = NULL,
              help = "Path to input ArchRProject .rds file (required)"),
  make_option("--rna", type = "character", default = NULL,
              help = "Path to input UURNA Seurat .RData or .rds file (required)"),
  make_option("--rna_object", type = "character", default = "pbmc_all",
              help = "Object name inside --rna when loading an .RData file [default: %default]"),
  make_option("--atac_label", type = "character", default = "celltype",
              help = "Fine cell-type metadata column in ATAC [default: %default]"),
  make_option("--rna_label", type = "character", default = "celltype",
              help = "Fine cell-type metadata column in RNA [default: %default]"),
  make_option("--atac_broad", type = "character", default = "lineage",
              help = "Broad lineage metadata column in ATAC [default: %default]"),
  make_option("--rna_broad", type = "character", default = "celllineage",
              help = "Broad lineage metadata column in RNA [default: %default]"),
  make_option("--atac_tissue", type = "character", default = "Tissue",
              help = "Tissue metadata column in ATAC [default: %default]"),
  make_option("--rna_tissue", type = "character", default = "tissue",
              help = "Tissue metadata column in RNA [default: %default]"),
  make_option("--cap_per_label", type = "integer", default = 1500L,
              help = "Maximum cells sampled per fine label (<=0 disables capping) [default: %default]"),
  make_option("--seed", type = "integer", default = 20260818L,
              help = "Random seed for deterministic sampling [default: %default]"),
  make_option("--mapping", type = "character", default = NULL,
              help = "Path to broad-label harmonization TSV (required)"),
  make_option("--outdir", type = "character", default = NULL,
              help = "Output directory for balanced reference manifests and tables (required)")
)

opt <- parse_args(OptionParser(
  usage = "%prog --atac PATH --rna PATH --mapping PATH --outdir DIR [options]",
  description = "Sample a deterministic, fine-label-balanced ATAC and RNA landmark cohort.",
  option_list = option_list
))

required_opts <- c("atac", "rna", "mapping", "outdir")
missing_opts <- required_opts[vapply(required_opts, function(k) {
  is.null(opt[[k]]) || !nzchar(trimws(opt[[k]]))
}, logical(1))]
if (length(missing_opts)) {
  stop("Missing required option(s): ", paste0("--", missing_opts, collapse = ", "))
}
for (path_key in c("atac", "rna", "mapping")) {
  if (!file.exists(opt[[path_key]])) {
    stop("Input file not found for --", path_key, ": ", opt[[path_key]])
  }
}

suppressPackageStartupMessages({
  library(ArchR)
  library(Seurat)
})

dir.create(opt$outdir, showWarnings = FALSE, recursive = TRUE)
set.seed(opt$seed)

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

read_mapping <- function(path, modality, source_col) {
  x <- read.delim(path, check.names = FALSE, stringsAsFactors = FALSE)
  x <- x[x$modality == modality & x$source_column == source_col, , drop = FALSE]
  if (!nrow(x) || anyDuplicated(x$source_value)) {
    stop("Invalid harmonization map for ", modality, "/", source_col)
  }
  setNames(x$broad_label, x$source_value)
}

balanced_ids <- function(meta, label_col, cap) {
  lab <- trimws(as.character(meta[[label_col]]))
  lab[is.na(lab) | !nzchar(lab)] <- "Unlabelled"
  ids <- rownames(meta)
  unname(unlist(lapply(split(ids, lab), function(z) {
    if (cap <= 0L || length(z) <= cap) z else sample(z, cap)
  }), use.names = FALSE))
}

decorate <- function(meta, ids, fine_col, broad_col, broad_map, tissue_col) {
  z <- meta[ids, , drop = FALSE]
  source_broad <- trimws(as.character(z[[broad_col]]))
  harmonised <- unname(broad_map[source_broad])
  harmonised[is.na(harmonised)] <- paste0("Unmapped:", source_broad[is.na(harmonised)])
  data.frame(
    cell_id = rownames(z),
    celltype = trimws(as.character(z[[fine_col]])),
    source_broad_label = source_broad,
    broad_label = harmonised,
    tissue = trimws(as.character(z[[tissue_col]])),
    stringsAsFactors = FALSE
  )
}

message("Loading ATAC ArchRProject")
atac <- readRDS(opt$atac)
stopifnot(inherits(atac, "ArchRProject"))
atac_meta <- as.data.frame(getCellColData(atac))
for (nm in c(opt$atac_label, opt$atac_broad, opt$atac_tissue)) {
  if (!nm %in% colnames(atac_meta)) stop("ATAC metadata column missing: ", nm)
}

message("Loading RNA Seurat object")
rna <- load_seurat_input(opt$rna, opt$rna_object)
rna_meta <- rna@meta.data
for (nm in c(opt$rna_label, opt$rna_broad, opt$rna_tissue)) {
  if (!nm %in% colnames(rna_meta)) stop("RNA metadata column missing: ", nm)
}

atac_ids <- balanced_ids(atac_meta, opt$atac_label, opt$cap_per_label)
rna_ids <- balanced_ids(rna_meta, opt$rna_label, opt$cap_per_label)
atac_map <- read_mapping(opt$mapping, "ATAC", opt$atac_broad)
rna_map <- read_mapping(opt$mapping, "RNA", opt$rna_broad)

atac_out <- decorate(atac_meta, atac_ids, opt$atac_label, opt$atac_broad, atac_map, opt$atac_tissue)
rna_out <- decorate(rna_meta, rna_ids, opt$rna_label, opt$rna_broad, rna_map, opt$rna_tissue)

write.table(
  atac_out,
  file.path(opt$outdir, "ATAC_balanced_cells.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)
write.table(
  rna_out,
  file.path(opt$outdir, "RNA_balanced_cells.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)
write.table(
  as.data.frame(table(
    modality = rep("ATAC", nrow(atac_out)),
    fine_label = atac_out$celltype,
    broad_label = atac_out$broad_label
  )),
  file.path(opt$outdir, "ATAC_sampling_table.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)
write.table(
  as.data.frame(table(
    modality = rep("RNA", nrow(rna_out)),
    fine_label = rna_out$celltype,
    broad_label = rna_out$broad_label
  )),
  file.path(opt$outdir, "RNA_sampling_table.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

writeLines(c(
  paste("seed", opt$seed, sep = "\t"),
  paste("cap_per_fine_label", opt$cap_per_label, sep = "\t"),
  paste("ATAC_cells", nrow(atac_out), sep = "\t"),
  paste("RNA_cells", nrow(rna_out), sep = "\t"),
  paste("ATAC_fine_labels", length(unique(atac_out$celltype)), sep = "\t"),
  paste("RNA_fine_labels", length(unique(rna_out$celltype)), sep = "\t")
), file.path(opt$outdir, "balanced_manifest.tsv"))

message("Balanced cohort ready: ", nrow(atac_out), " ATAC and ", nrow(rna_out), " RNA cells")
