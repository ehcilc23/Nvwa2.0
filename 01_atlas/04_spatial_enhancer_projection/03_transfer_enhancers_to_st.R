#!/usr/bin/env Rscript
#
# Step 03: Transfer enhancer accessibility onto spatial transcriptomics (ST) spots.
#
# Uses Seurat CCA anchor finding and TransferData in chunked, resumable batches
# to project enhancer accessibility (raw or MAGIC-imputed) and continuous one-hot
# expected cell-type controls from the balanced scATAC GeneScore reference onto
# whole-body ST sections, alongside matched normalized ST target-gene expression.

suppressPackageStartupMessages({
  library(optparse)
  library(Seurat)
  library(Matrix)
  library(future)
})

option_list <- list(
  make_option("--ref", type = "character", default = NULL,
              help = "Path to balanced scATAC GeneScore Seurat reference RDS."),
  make_option("--enhancer_ref", type = "character", default = NULL,
              help = "Path to raw or MAGIC-imputed enhancer reference RDS (Step 01 or Step 02)."),
  make_option("--query_dir", type = "character", default = NULL,
              help = "Directory containing 10x ST files (matrix.mtx.gz, barcodes.tsv.gz, features.tsv.gz) and obs.csv."),
  make_option("--sample", type = "character", default = NULL,
              help = "ST section/sample identifier (e.g., CTRL_2)."),
  make_option("--outdir", type = "character", default = NULL,
              help = "Output directory for chunk checkpoints, merged projection TSV.gz, and manifest."),
  make_option("--dims", type = "integer", default = 30L,
              help = "Number of CCA dimensions for anchor finding and transfer [default: %default]."),
  make_option("--chunk", type = "integer", default = 150000L,
              help = "Maximum number of ST spots per transfer chunk [default: %default]."),
  make_option("--workers", type = "integer", default = 2L,
              help = "Number of parallel chunk workers via parallel::mclapply [default: %default]."),
  make_option("--threads", type = "integer", default = 8L,
              help = "OMP/BLAS/MKL thread count [default: %default]."),
  make_option("--exclude_target_genes", action = "store_true", default = FALSE,
              help = "Exclude enhancer target genes from CCA features [default: use full shared VariableFeatures].")
)

opt <- parse_args(OptionParser(
  option_list = option_list,
  description = "Transfer enhancer accessibility from a balanced scATAC GeneScore reference to ST spots via Seurat CCA."
))

required_opts <- c("ref", "enhancer_ref", "query_dir", "sample", "outdir")
missing_opts <- required_opts[vapply(required_opts, function(k) {
  is.null(opt[[k]]) || !nzchar(opt[[k]])
}, logical(1))]
if (length(missing_opts) > 0L) {
  stop("Missing required argument(s): ", paste0("--", missing_opts, collapse = ", "))
}

dir.create(opt$outdir, recursive = TRUE, showWarnings = FALSE)
options(future.globals.maxSize = 100 * 1024^3)
Sys.setenv(
  OMP_NUM_THREADS = opt$threads,
  OPENBLAS_NUM_THREADS = opt$threads,
  MKL_NUM_THREADS = opt$threads
)

log_msg <- function(...) {
  cat(sprintf("[%s] ", format(Sys.time(), "%F %T")), ..., "\n", sep = "")
}

clean_label <- function(x) {
  x <- gsub("\u00a0", " ", as.character(x), fixed = TRUE)
  x <- gsub("_", " ", x, fixed = TRUE)
  trimws(gsub("[[:space:]]+", " ", x))
}

utc_timestamp <- function() {
  format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")
}

dims <- seq_len(opt$dims)

log_msg("Loading balanced scATAC GeneScore Seurat reference and enhancer matrix")
ref <- readRDS(opt$ref)
enh <- readRDS(opt$enhancer_ref)
enh_mat <- as(enh$matrix, "CsparseMatrix")
regions <- enh$transfer_regions
if (!identical(colnames(enh_mat), colnames(ref))) {
  if (!all(colnames(ref) %in% colnames(enh_mat))) {
    stop("Enhancer reference lacks cells present in the Seurat reference")
  }
  enh_mat <- enh_mat[, colnames(ref), drop = FALSE]
}
if (!"celltype" %in% colnames(ref@meta.data)) {
  stop("Reference metadata lacks required 'celltype' column")
}

# Continuous one-hot cell-type scores are transferred with the enhancer matrix
# using the exact same anchor weights as spatial positive controls.
ref_labels <- clean_label(ref@meta.data[colnames(ref), "celltype"])
target_types <- unique(clean_label(regions$expected_celltype))
target_types <- target_types[target_types %in% unique(ref_labels)]
target_cells <- which(ref_labels %in% target_types)
target_mat <- sparseMatrix(
  i = match(ref_labels[target_cells], target_types),
  j = target_cells,
  x = 1,
  dims = c(length(target_types), length(ref_labels)),
  dimnames = list(target_types, colnames(ref))
)

log_msg("Reading ST query: ", opt$query_dir)
st_counts <- ReadMtx(
  mtx = file.path(opt$query_dir, "matrix.mtx.gz"),
  cells = file.path(opt$query_dir, "barcodes.tsv.gz"),
  features = file.path(opt$query_dir, "features.tsv.gz"),
  feature.column = 2
)
obs <- read.csv(
  file.path(opt$query_dir, "obs.csv"),
  stringsAsFactors = FALSE,
  check.names = FALSE
)
st <- CreateSeuratObject(counts = st_counts, assay = "ST")
st <- NormalizeData(st, verbose = FALSE)
rm(st_counts)
invisible(gc())
log_msg("Query spots: ", ncol(st), "; genes: ", nrow(st))

shared <- intersect(VariableFeatures(ref), rownames(st))
if (opt$exclude_target_genes) {
  target_genes <- unique(unlist(strsplit(regions$genes, ";", fixed = TRUE)))
  shared <- setdiff(shared, target_genes)
  log_msg("Excluded ", length(intersect(VariableFeatures(ref), target_genes)),
          " target genes from CCA features")
}
log_msg("Shared CCA features: ", length(shared))
if (length(shared) < 200L) {
  stop("Too few shared features (", length(shared), "); verify gene naming conventions")
}

cells <- colnames(st)
chunks <- split(cells, ceiling(seq_along(cells) / opt$chunk))
ckpt_dir <- file.path(opt$outdir, paste0(opt$sample, "_chunks"))
dir.create(ckpt_dir, recursive = TRUE, showWarnings = FALSE)
ckpt_file <- function(i) file.path(ckpt_dir, sprintf("chunk_%03d.tsv.gz", i))
log_msg("Transfer plan: ", length(chunks), " chunks, <= ", opt$chunk,
        " spots/chunk, ", opt$workers, " worker(s)")

transfer_chunk <- function(i) {
  cf <- ckpt_file(i)
  if (file.exists(cf)) {
    log_msg(sprintf("chunk %d/%d cached", i, length(chunks)))
    return(invisible(TRUE))
  }
  log_msg(sprintf("chunk %d/%d start (%d spots)", i, length(chunks), length(chunks[[i]])))
  q <- subset(st, cells = chunks[[i]])
  anchors <- FindTransferAnchors(
    reference = ref,
    query = q,
    reduction = "cca",
    features = shared,
    dims = dims,
    verbose = FALSE
  )

  # Passing a refdata list instructs Seurat to compute anchor weights once.
  transferred <- TransferData(
    anchorset = anchors,
    refdata = list(enhancer = enh_mat, target_celltype = target_mat),
    weight.reduction = "cca",
    dims = dims,
    prediction.assay = FALSE,
    store.weights = FALSE,
    verbose = FALSE
  )
  enh_pred <- t(as.matrix(GetAssayData(transferred$enhancer, slot = "data")))
  target_pred <- t(as.matrix(GetAssayData(transferred$target_celltype, slot = "data")))
  if (ncol(enh_pred) != nrow(enh_mat) || ncol(target_pred) != nrow(target_mat)) {
    stop("Transferred assay dimensions do not match reference matrices")
  }
  # Seurat replaces underscores in assay feature names; restore exact names by row order.
  colnames(enh_pred) <- paste0("enh__", rownames(enh_mat))
  colnames(target_pred) <- paste0("lineage__", rownames(target_mat))

  # Retain matched normalized target-gene expression for independent spatial concordance;
  # multi-gene intervals (e.g., Hbb cluster) use the mean across available genes.
  q_data <- GetAssayData(q, assay = "ST", slot = "data")
  gene_pred <- vapply(regions$genes, function(gene_string) {
    genes <- intersect(strsplit(gene_string, ";", fixed = TRUE)[[1]], rownames(q_data))
    if (!length(genes)) return(rep(NA_real_, ncol(q_data)))
    as.numeric(Matrix::colMeans(q_data[genes, , drop = FALSE]))
  }, numeric(ncol(q_data)))
  if (is.null(dim(gene_pred))) {
    gene_pred <- matrix(gene_pred, ncol = 1L)
  }
  colnames(gene_pred) <- paste0("gene__", regions$feature)
  rownames(gene_pred) <- colnames(q)

  out <- data.frame(
    barcode = colnames(q),
    enh_pred[colnames(q), , drop = FALSE],
    target_pred[colnames(q), , drop = FALSE],
    gene_pred[colnames(q), , drop = FALSE],
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
  tmp <- paste0(cf, ".tmp.gz")
  con <- gzfile(tmp, open = "wt")
  write.table(out, con, sep = "\t", quote = FALSE, row.names = FALSE)
  close(con)
  if (!file.rename(tmp, cf)) {
    stop("Could not finalize checkpoint: ", cf)
  }
  rm(q, anchors, transferred, enh_pred, target_pred, gene_pred, q_data, out)
  invisible(gc())
  log_msg(sprintf("chunk %d/%d done", i, length(chunks)))
  invisible(TRUE)
}

todo <- which(!vapply(seq_along(chunks), function(i) file.exists(ckpt_file(i)), logical(1)))
log_msg("Chunks remaining: ", length(todo), "/", length(chunks))
if (length(todo)) {
  if (opt$workers > 1L) {
    status <- parallel::mclapply(
      todo,
      function(i) {
        tryCatch(
          transfer_chunk(i),
          error = function(e) structure(conditionMessage(e), class = "try-error")
        )
      },
      mc.cores = opt$workers,
      mc.preschedule = FALSE
    )
    bad <- todo[vapply(status, inherits, logical(1), what = "try-error")]
    if (length(bad)) {
      stop("Failed chunks: ", paste(bad, collapse = ", "))
    }
  } else {
    for (i in todo) {
      transfer_chunk(i)
    }
  }
}

missing <- which(!vapply(seq_along(chunks), function(i) file.exists(ckpt_file(i)), logical(1)))
if (length(missing)) {
  stop("Missing chunks after transfer: ", paste(missing, collapse = ", "))
}

log_msg("Assembling chunk checkpoints")
res <- do.call(rbind, lapply(seq_along(chunks), function(i) {
  read.delim(ckpt_file(i), check.names = FALSE, stringsAsFactors = FALSE)
}))
keep_cols <- intersect(
  c("barcode", "x_image", "y_image", "x_plotting", "y_plotting",
    "x_scaled_image", "y_scaled_image", "Organ", "Subregion", "clusters", "Sample"),
  colnames(obs)
)
if (!"barcode" %in% keep_cols) {
  stop("obs.csv lacks required 'barcode' column")
}
res <- merge(res, obs[, keep_cols, drop = FALSE], by = "barcode", all.x = TRUE, sort = FALSE)

out_file <- file.path(opt$outdir, paste0(opt$sample, "_called_peak_enhancer_projection.tsv.gz"))
tmp <- paste0(out_file, ".tmp.gz")
con <- gzfile(tmp, open = "wt")
write.table(res, con, sep = "\t", quote = FALSE, row.names = FALSE)
close(con)
if (!file.rename(tmp, out_file)) {
  stop("Could not finalize output: ", out_file)
}

writeLines(c(
  paste("sample", opt$sample, sep = "\t"),
  paste("spots", nrow(res), sep = "\t"),
  paste("transferred_enhancers", nrow(enh_mat), sep = "\t"),
  paste("cca_features", length(shared), sep = "\t"),
  paste("dims", opt$dims, sep = "\t"),
  paste("chunk_size", opt$chunk, sep = "\t"),
  paste("workers", opt$workers, sep = "\t"),
  paste("exclude_target_genes", opt$exclude_target_genes, sep = "\t")
), file.path(opt$outdir, paste0(opt$sample, "_manifest.tsv")))
writeLines(utc_timestamp(), file.path(opt$outdir, "RUN_COMPLETE"))

log_msg("DONE: ", out_file)
