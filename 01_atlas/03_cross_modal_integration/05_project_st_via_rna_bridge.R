#!/usr/bin/env Rscript
# Project spatial transcriptomics (ST) spots into the fixed ATAC-first JointCCA
# coordinate space using the exact landmark UURNA cells as an expression bridge.
# Every label carried by UURNA was previously transferred from UUATAC.

suppressPackageStartupMessages(library(optparse))

option_list <- list(
  make_option("--jointcca", type = "character", default = NULL,
              help = "Path to archr_atac_first_joint_cca.tsv.gz from step 02 (required)"),
  make_option("--rna_rdata", type = "character", default = NULL,
              help = "Path to UURNA Seurat .RData or .rds file (required)"),
  make_option("--rna_object", type = "character", default = "pbmc_all",
              help = "Object name inside --rna_rdata when loading an .RData file [default: %default]"),
  make_option("--st_query", type = "character", default = NULL,
              help = "Directory containing MatrixMarket ST subset from step 04 (required)"),
  make_option("--outdir", type = "character", default = NULL,
              help = "Output directory for projected ST coordinates and checkpoints (required)"),
  make_option("--labels", type = "character", default = "lineage,celltype,subanno_abbr",
              help = "Comma-separated UUATAC label fields to bridge onto ST spots [default: %default]"),
  make_option("--dims", type = "integer", default = 30L,
              help = "Number of CCA dimensions [default: %default]"),
  make_option("--nhvg", type = "integer", default = 3000L,
              help = "Number of variable features on the RNA bridge reference [default: %default]"),
  make_option("--chunk", type = "integer", default = 25000L,
              help = "Maximum ST spots per transfer chunk [default: %default]"),
  make_option("--chunk_strategy", type = "character", default = "stratified",
              help = "Chunking strategy: 'stratified' (mix Sample x Organ) or 'sequential' [default: %default]"),
  make_option("--k_weight", type = "integer", default = 50L,
              help = "Number of anchor neighbors for TransferData weighting [default: %default]"),
  make_option("--threads", type = "integer", default = 8L,
              help = "Number of threads recorded in run settings [default: %default]"),
  make_option("--seed", type = "integer", default = 20260818L,
              help = "Random seed [default: %default]"),
  make_option("--rebuild_ref", action = "store_true", default = FALSE,
              help = "Rebuild cached RNA expression bridge reference even if present"),
  make_option("--force", action = "store_true", default = FALSE,
              help = "Recompute completed chunks and overwrite existing output")
)

opt <- parse_args(OptionParser(
  usage = "%prog --jointcca TSV.GZ --rna_rdata PATH --st_query DIR --outdir DIR [options]",
  description = "Project ST spots into fixed JointCCA space via the landmark UURNA expression bridge.",
  option_list = option_list
))

required_opts <- c("jointcca", "rna_rdata", "st_query", "outdir")
missing_opts <- required_opts[vapply(required_opts, function(k) {
  is.null(opt[[k]]) || !nzchar(trimws(opt[[k]]))
}, logical(1))]
if (length(missing_opts)) {
  stop("Missing required option(s): ", paste0("--", missing_opts, collapse = ", "))
}
if (!file.exists(opt$jointcca)) stop("JointCCA table not found: ", opt$jointcca)
if (!file.exists(opt$rna_rdata)) stop("RNA file not found: ", opt$rna_rdata)
if (!dir.exists(opt$st_query)) stop("ST query directory not found: ", opt$st_query)

if (opt$dims < 2L || opt$nhvg < 200L || opt$chunk < 1L ||
    opt$k_weight < 1L || opt$threads < 1L) {
  stop("Invalid projection parameters")
}
if (!opt$chunk_strategy %in% c("stratified", "sequential")) {
  stop("--chunk_strategy must be 'stratified' or 'sequential'")
}
labels <- trimws(strsplit(opt$labels, ",", fixed = TRUE)[[1]])
labels <- labels[nzchar(labels)]
if (!length(labels)) stop("--labels is empty")

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
})

dir.create(opt$outdir, recursive = TRUE, showWarnings = FALSE)
chunk_dir <- file.path(opt$outdir, "chunks")
dir.create(chunk_dir, recursive = TRUE, showWarnings = FALSE)
ref_cache <- file.path(opt$outdir, "exact_jointcca_rna_expression_ref.rds")
donefile <- file.path(opt$outdir, "RUN_COMPLETE")
if (file.exists(donefile) && !opt$force) {
  stop(
    "RNA-bridge projection is already complete: ", opt$outdir,
    " (use a new --outdir for a parameter variant)"
  )
}

set.seed(opt$seed)
options(future.globals.maxSize = 100 * 1024^3)
log_msg <- function(...) message(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ...)
cc_cols <- paste0("CC_", seq_len(opt$dims))
label_cols <- paste0("UUATAC_", labels)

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

log_msg("Reading fixed ATAC-first JointCCA table")
joint <- read.delim(
  gzfile(opt$jointcca),
  check.names = FALSE,
  stringsAsFactors = FALSE
)
required_joint <- c("cell_id", "modality", label_cols, cc_cols)
missing_joint <- setdiff(required_joint, colnames(joint))
if (length(missing_joint)) {
  stop("JointCCA input lacks: ", paste(missing_joint, collapse = ", "))
}
rna_joint <- joint[joint$modality == "RNA", required_joint, drop = FALSE]
if (!nrow(rna_joint) || anyDuplicated(rna_joint$cell_id)) {
  stop("JointCCA RNA rows are missing or duplicated")
}
if (any(!is.finite(as.matrix(rna_joint[, cc_cols, drop = FALSE])))) {
  stop("JointCCA RNA coordinates contain non-finite values")
}

build_reference <- function() {
  log_msg("Loading UURNA Seurat object: ", opt$rna_rdata)
  rna <- load_seurat_input(opt$rna_rdata, opt$rna_object)
  if (!"RNA" %in% Assays(rna)) stop("UURNA object has no RNA assay")
  missing_cells <- setdiff(rna_joint$cell_id, colnames(rna))
  if (length(missing_cells)) {
    stop(length(missing_cells), " JointCCA RNA cells are absent from the UURNA object")
  }

  rna <- subset(rna, cells = rna_joint$cell_id)
  DefaultAssay(rna) <- "RNA"
  rna <- rna[, rna_joint$cell_id]
  counts <- GetAssayData(rna, assay = "RNA", slot = "counts")
  if (!nrow(counts) || !ncol(counts)) stop("UURNA RNA counts are empty")

  meta <- rna_joint[
    match(colnames(counts), rna_joint$cell_id),
    c(label_cols, cc_cols),
    drop = FALSE
  ]
  rownames(meta) <- colnames(counts)
  for (column in label_cols) {
    value <- as.character(meta[[column]])
    value[is.na(value) | !nzchar(trimws(value))] <- "Unassigned"
    meta[[column]] <- value
  }

  log_msg("Building RNA-expression bridge reference: ", ncol(counts), " cells")
  ref <- CreateSeuratObject(counts = counts, meta.data = meta, assay = "RNA")
  ref <- NormalizeData(ref, verbose = FALSE)
  ref <- FindVariableFeatures(ref, nfeatures = opt$nhvg, verbose = FALSE)
  ref <- ScaleData(ref, features = VariableFeatures(ref), verbose = FALSE)
  ref@misc$source_rdata <- normalizePath(opt$rna_rdata)
  ref@misc$source_object <- opt$rna_object
  ref@misc$jointcca <- normalizePath(opt$jointcca)
  ref@misc$dims <- opt$dims
  ref@misc$nhvg <- opt$nhvg
  ref@misc$labels <- labels
  saveRDS(ref, ref_cache)
  log_msg("Cached RNA bridge reference: ", ref_cache)
  ref
}

if (file.exists(ref_cache) && !opt$rebuild_ref) {
  log_msg("Loading cached RNA-expression bridge reference")
  ref <- readRDS(ref_cache)
  cache_ok <- setequal(colnames(ref), rna_joint$cell_id) &&
    identical(as.integer(ref@misc$dims), as.integer(opt$dims)) &&
    identical(as.integer(ref@misc$nhvg), as.integer(opt$nhvg)) &&
    identical(as.character(ref@misc$labels), as.character(labels)) &&
    identical(as.character(ref@misc$jointcca), normalizePath(opt$jointcca)) &&
    identical(as.character(ref@misc$source_rdata), normalizePath(opt$rna_rdata))
  if (!cache_ok) stop("Cached RNA reference settings differ; use a new --outdir")
} else {
  ref <- build_reference()
}

query_files <- file.path(
  opt$st_query,
  c("matrix.mtx.gz", "barcodes.tsv.gz", "features.tsv.gz", "obs.csv.gz")
)
missing_query <- query_files[!file.exists(query_files)]
if (length(missing_query)) {
  stop("Missing ST query files: ", paste(missing_query, collapse = ", "))
}

log_msg("Reading ST query")
st_counts <- ReadMtx(
  mtx = file.path(opt$st_query, "matrix.mtx.gz"),
  cells = file.path(opt$st_query, "barcodes.tsv.gz"),
  features = file.path(opt$st_query, "features.tsv.gz"),
  feature.column = 2,
  unique.features = TRUE
)
obs <- read.csv(
  gzfile(file.path(opt$st_query, "obs.csv.gz")),
  check.names = FALSE,
  stringsAsFactors = FALSE
)
if (!"barcode" %in% colnames(obs) || anyDuplicated(obs$barcode)) {
  stop("ST obs must contain unique barcode values")
}
if (!setequal(colnames(st_counts), obs$barcode)) {
  stop("ST matrix and obs barcodes differ")
}
obs <- obs[match(colnames(st_counts), obs$barcode), , drop = FALSE]
rownames(obs) <- obs$barcode
st <- CreateSeuratObject(counts = st_counts, meta.data = obs, assay = "ST")
st <- NormalizeData(st, verbose = FALSE)

shared <- intersect(VariableFeatures(ref), rownames(st))
log_msg(
  "RNA reference cells: ", ncol(ref), "; ST spots: ", ncol(st),
  "; shared RNA HVGs: ", length(shared)
)
if (length(shared) < 500L) stop("Fewer than 500 shared RNA HVGs")

make_chunks <- function(cells, meta, max_chunk, strategy, seed) {
  n_chunks <- ceiling(length(cells) / max_chunk)
  if (n_chunks <= 1L) return(list(cells))
  if (strategy == "sequential") {
    return(split(cells, ceiling(seq_along(cells) / max_chunk)))
  }
  group_columns <- intersect(c("Sample", "Organ"), colnames(meta))
  if (!length(group_columns)) {
    warning("Sample/Organ metadata unavailable; falling back to sequential chunks")
    return(split(cells, ceiling(seq_along(cells) / max_chunk)))
  }
  group_frame <- meta[cells, group_columns, drop = FALSE]
  group_key <- do.call(
    interaction,
    c(unname(group_frame), list(drop = TRUE, lex.order = TRUE, sep = "\r"))
  )
  out <- vector("list", n_chunks)
  set.seed(seed)
  for (level in levels(group_key)) {
    group_cells <- cells[group_key == level]
    group_cells <- sample(group_cells, length(group_cells), replace = FALSE)
    destination <- rep(seq_len(n_chunks), length.out = length(group_cells))
    for (i in seq_len(n_chunks)) {
      out[[i]] <- c(out[[i]], group_cells[destination == i])
    }
  }
  # Restore input barcode order within each mixed chunk for deterministic output.
  lapply(out, function(x) x[order(match(x, cells))])
}

cells <- colnames(st)
chunks <- make_chunks(cells, st@meta.data, opt$chunk, opt$chunk_strategy, opt$seed)
chunk_file <- function(i) file.path(chunk_dir, sprintf("chunk_%03d.tsv.gz", i))
log_msg(
  "Projection chunks: ", length(chunks),
  " (strategy=", opt$chunk_strategy,
  "; sizes=", paste(lengths(chunks), collapse = ","), ")"
)

checkpoint_config <- c(
  paste("jointcca_md5", unname(tools::md5sum(opt$jointcca)), sep = "\t"),
  paste("rna_rdata", normalizePath(opt$rna_rdata), sep = "\t"),
  paste("rna_object", opt$rna_object, sep = "\t"),
  paste("st_barcodes_md5", unname(tools::md5sum(file.path(opt$st_query, "barcodes.tsv.gz"))), sep = "\t"),
  paste("ST_spots", length(cells), sep = "\t"),
  paste("dims", opt$dims, sep = "\t"),
  paste("nhvg", opt$nhvg, sep = "\t"),
  paste("shared_HVGs", length(shared), sep = "\t"),
  paste("chunk", opt$chunk, sep = "\t"),
  paste("chunk_strategy", opt$chunk_strategy, sep = "\t"),
  paste("k_weight", opt$k_weight, sep = "\t"),
  paste("labels", paste(labels, collapse = ","), sep = "\t"),
  paste("seed", opt$seed, sep = "\t")
)
config_file <- file.path(opt$outdir, "checkpoint_config.tsv")
existing_chunks <- list.files(chunk_dir, pattern = "^chunk_[0-9]+\\.tsv\\.gz$", full.names = TRUE)
if (length(existing_chunks) && !opt$force) {
  if (!file.exists(config_file) ||
      !identical(readLines(config_file, warn = FALSE), checkpoint_config)) {
    stop("Existing chunk settings differ; use a new --outdir")
  }
}
writeLines(checkpoint_config, config_file)

coord_ref <- t(as.matrix(ref@meta.data[, cc_cols, drop = FALSE]))
rownames(coord_ref) <- paste0("latent", seq_len(nrow(coord_ref)))
colnames(coord_ref) <- rownames(ref@meta.data)

project_chunk <- function(i) {
  outfile <- chunk_file(i)
  if (file.exists(outfile) && !opt$force) {
    log_msg("Chunk ", i, "/", length(chunks), " cached")
    return(invisible(outfile))
  }
  query_cells <- chunks[[i]]
  log_msg("Chunk ", i, "/", length(chunks), ": ", length(query_cells), " ST spots")
  q <- subset(st, cells = query_cells)
  anchors <- FindTransferAnchors(
    reference = ref,
    query = q,
    reduction = "cca",
    features = shared,
    dims = seq_len(opt$dims),
    verbose = TRUE
  )

  coord_assay <- TransferData(
    anchorset = anchors,
    refdata = coord_ref,
    weight.reduction = "cca",
    dims = seq_len(opt$dims),
    k.weight = opt$k_weight,
    prediction.assay = TRUE,
    verbose = FALSE
  )
  coord <- t(as.matrix(GetAssayData(coord_assay, slot = "data")))
  coord <- coord[match(query_cells, rownames(coord)), , drop = FALSE]
  if (anyNA(coord)) stop("Transferred coordinates could not be aligned in chunk ", i)
  colnames(coord) <- cc_cols

  out <- data.frame(
    cell_id = query_cells,
    modality = "ST",
    stringsAsFactors = FALSE,
    row.names = query_cells
  )
  for (label in labels) {
    source_column <- paste0("UUATAC_", label)
    pred <- TransferData(
      anchorset = anchors,
      refdata = ref@meta.data[[source_column]],
      weight.reduction = "cca",
      dims = seq_len(opt$dims),
      k.weight = opt$k_weight,
      verbose = FALSE
    )
    pred <- pred[match(query_cells, rownames(pred)), , drop = FALSE]
    if (anyNA(pred$predicted.id)) stop("Missing bridge label in chunk ", i)
    out[[paste0(source_column, "_bridge")]] <- as.character(pred$predicted.id)
    out[[paste0(source_column, "_bridge_score")]] <- pred$prediction.score.max
  }
  out <- cbind(out, as.data.frame(coord, check.names = FALSE))
  meta_keep <- intersect(
    c(
      "Sample", "Treatment", "Organ", "Organ_Full_Name",
      "Subregion", "clusters", "Selected", "x_image", "y_image",
      "x_plotting", "y_plotting"
    ),
    colnames(q@meta.data)
  )
  out <- cbind(out, q@meta.data[query_cells, meta_keep, drop = FALSE])
  write.table(out, gzfile(outfile), sep = "\t", quote = FALSE, row.names = FALSE)
  rm(q, anchors, coord_assay, coord, out)
  gc(verbose = FALSE)
  outfile
}

for (i in seq_along(chunks)) project_chunk(i)
missing_chunks <- which(!vapply(
  seq_along(chunks),
  function(i) file.exists(chunk_file(i)),
  logical(1)
))
if (length(missing_chunks)) {
  stop("Missing chunks: ", paste(missing_chunks, collapse = ","))
}

log_msg("Combining RNA-bridge ST chunks")
projected <- do.call(rbind, lapply(seq_along(chunks), function(i) {
  read.delim(gzfile(chunk_file(i)), check.names = FALSE, stringsAsFactors = FALSE)
}))
if (nrow(projected) != length(cells) || anyDuplicated(projected$cell_id)) {
  stop("Combined chunks do not contain exactly one row per ST spot")
}
projected <- projected[match(cells, projected$cell_id), , drop = FALSE]
out_table <- file.path(opt$outdir, "st_rna_bridge_jointcca.tsv.gz")
write.table(
  projected, gzfile(out_table),
  sep = "\t", quote = FALSE, row.names = FALSE
)

manifest <- c(
  paste("method", "UURNA_expression_bridge_to_ATAC_first_JointCCA", sep = "\t"),
  paste("label_origin", "UUATAC_via_UURNA", sep = "\t"),
  paste("jointcca", normalizePath(opt$jointcca), sep = "\t"),
  paste("UURNA_reference_cells", ncol(ref), sep = "\t"),
  paste("ST_spots", nrow(projected), sep = "\t"),
  paste("dimensions", opt$dims, sep = "\t"),
  paste("requested_HVGs", opt$nhvg, sep = "\t"),
  paste("shared_HVGs", length(shared), sep = "\t"),
  paste("chunk_size_requested", opt$chunk, sep = "\t"),
  paste("chunk_strategy", opt$chunk_strategy, sep = "\t"),
  paste("k_weight", opt$k_weight, sep = "\t"),
  paste("labels", paste(labels, collapse = ","), sep = "\t"),
  paste("seed", opt$seed, sep = "\t")
)
writeLines(manifest, file.path(opt$outdir, "projection_manifest.tsv"))
writeLines(format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"), donefile)
log_msg("DONE: ", out_table)
