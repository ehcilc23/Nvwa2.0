#!/usr/bin/env Rscript
# Audit the fixed ATAC + RNA landmark table against the full UUATAC and UURNA
# atlases and enumerate the remaining out-of-sample query cells for projection.

suppressPackageStartupMessages(library(optparse))

option_list <- list(
  make_option("--atac", type = "character", default = NULL,
              help = "Path to full UUATAC ArchRProject .rds file (required)"),
  make_option("--rna", type = "character", default = NULL,
              help = "Path to full UURNA Seurat .RData or .rds file (required)"),
  make_option("--rna_object", type = "character", default = "pbmc_all",
              help = "Object name inside --rna when loading an .RData file [default: %default]"),
  make_option("--landmark", type = "character", default = NULL,
              help = "Path to reference_jointcca_umap.tsv.gz (or archr_atac_first_joint_cca.tsv.gz) (required)"),
  make_option("--outdir", type = "character", default = NULL,
              help = "Output directory for remaining cell ID tables and audit summary (required)")
)

opt <- parse_args(OptionParser(
  usage = "%prog --atac PATH --rna PATH --landmark TSV.GZ --outdir DIR [options]",
  description = "Audit landmark coverage and enumerate remaining ATAC and RNA cells for projection.",
  option_list = option_list
))

required_opts <- c("atac", "rna", "landmark", "outdir")
missing_opts <- required_opts[vapply(required_opts, function(k) {
  is.null(opt[[k]]) || !nzchar(trimws(opt[[k]]))
}, logical(1))]
if (length(missing_opts)) {
  stop("Missing required option(s): ", paste0("--", missing_opts, collapse = ", "))
}
for (path_key in c("atac", "rna", "landmark")) {
  if (!file.exists(opt[[path_key]])) {
    stop("Input file not found for --", path_key, ": ", opt[[path_key]])
  }
}

suppressPackageStartupMessages({
  library(ArchR)
  library(Seurat)
})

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

dir.create(opt$outdir, recursive = TRUE, showWarnings = FALSE)
landmark <- read.delim(
  gzfile(opt$landmark),
  check.names = FALSE,
  stringsAsFactors = FALSE
)
if (!all(c("cell_id", "modality") %in% names(landmark))) {
  stop("Landmark table lacks cell_id/modality columns")
}
landmark_atac <- landmark$cell_id[landmark$modality == "ATAC"]
landmark_rna <- landmark$cell_id[landmark$modality == "RNA"]
if (!length(landmark_atac) || !length(landmark_rna) ||
    anyDuplicated(landmark_atac) || anyDuplicated(landmark_rna)) {
  stop("Landmark must contain unique ATAC and RNA cell IDs")
}

message("Reading full UUATAC ArchRProject")
atac <- readRDS(opt$atac)
if (!inherits(atac, "ArchRProject")) stop("--atac is not an ArchRProject")
atac_all <- as.character(atac$cellNames)
if (!all(landmark_atac %in% atac_all)) {
  stop("Some landmark ATAC cells are absent from the full ArchRProject")
}

message("Reading full UURNA Seurat object")
rna <- load_seurat_input(opt$rna, opt$rna_object)
rna_all <- colnames(rna)
if (!all(landmark_rna %in% rna_all)) {
  stop("Some landmark RNA cells are absent from the full Seurat object")
}

atac_query <- setdiff(atac_all, landmark_atac)
rna_query <- setdiff(rna_all, landmark_rna)

write.table(
  data.frame(cell_id = atac_query),
  file.path(opt$outdir, "ATAC_remaining_cells.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)
write.table(
  data.frame(cell_id = rna_query),
  file.path(opt$outdir, "RNA_remaining_cells.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)
writeLines(c(
  paste("landmark", normalizePath(opt$landmark), sep = "\t"),
  paste("ATAC_landmark", length(landmark_atac), sep = "\t"),
  paste("ATAC_remaining", length(atac_query), sep = "\t"),
  paste("ATAC_total", length(atac_all), sep = "\t"),
  paste("RNA_landmark", length(landmark_rna), sep = "\t"),
  paste("RNA_remaining", length(rna_query), sep = "\t"),
  paste("RNA_total", length(rna_all), sep = "\t")
), file.path(opt$outdir, "query_audit.tsv"))

message(
  "Audit complete: ", length(atac_query), " ATAC and ",
  length(rna_query), " RNA query cells remain"
)
