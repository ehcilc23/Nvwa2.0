#!/usr/bin/env Rscript
# Project all non-landmark UUATAC cells into the fixed JointCCA space via
# ArchR GeneScoreMatrix profiles in stratified, checkpointed chunks.

suppressPackageStartupMessages(library(optparse))

option_list <- list(
  make_option("--landmark", type = "character", default = NULL,
              help = "Path to reference_jointcca_umap.tsv.gz (or archr_atac_first_joint_cca.tsv.gz) (required)"),
  make_option("--atac", type = "character", default = NULL,
              help = "Path to full UUATAC ArchRProject .rds file (required)"),
  make_option("--query_ids", type = "character", default = NULL,
              help = "Path to ATAC_remaining_cells.tsv from step 06 (required)"),
  make_option("--outdir", type = "character", default = NULL,
              help = "Output directory for projected ATAC coordinates and checkpoints (required)"),
  make_option("--dims", type = "integer", default = 30L,
              help = "Number of CCA dimensions [default: %default]"),
  make_option("--nhvg", type = "integer", default = 3000L,
              help = "Number of variable features on the fixed ATAC GeneScore reference [default: %default]"),
  make_option("--chunk", type = "integer", default = 25000L,
              help = "Maximum query cells per transfer chunk [default: %default]"),
  make_option("--chunk_strategy", type = "character", default = "stratified",
              help = "Chunking strategy: 'stratified' (Organ/Tissue x Sample) or 'random' [default: %default]"),
  make_option("--k_weight", type = "integer", default = 50L,
              help = "Number of anchor neighbors for TransferData weighting [default: %default]"),
  make_option("--threads", type = "integer", default = 8L,
              help = "Number of ArchR parallel threads [default: %default]"),
  make_option("--seed", type = "integer", default = 20260901L,
              help = "Base random seed for chunking and per-chunk projection [default: %default]")
)

opt <- parse_args(OptionParser(
  usage = "%prog --landmark TSV.GZ --atac PATH --query_ids TSV --outdir DIR [options]",
  description = "Project remaining UUATAC cells onto the fixed landmark JointCCA space.",
  option_list = option_list
))

required_opts <- c("landmark", "atac", "query_ids", "outdir")
missing_opts <- required_opts[vapply(required_opts, function(k) {
  is.null(opt[[k]]) || !nzchar(trimws(opt[[k]]))
}, logical(1))]
if (length(missing_opts)) {
  stop("Missing required option(s): ", paste0("--", missing_opts, collapse = ", "))
}
for (path_key in c("landmark", "atac", "query_ids")) {
  if (!file.exists(opt[[path_key]])) {
    stop("Input file not found for --", path_key, ": ", opt[[path_key]])
  }
}
if (opt$dims < 2L || opt$nhvg < 200L || opt$chunk < 1L ||
    opt$k_weight < 1L || opt$threads < 1L) {
  stop("Invalid projection parameters")
}
if (!opt$chunk_strategy %in% c("stratified", "random")) {
  stop("--chunk_strategy must be 'stratified' or 'random'")
}

suppressPackageStartupMessages({
  library(ArchR)
  library(Seurat)
})

dir.create(opt$outdir, recursive = TRUE, showWarnings = FALSE)
done <- file.path(opt$outdir, "RUN_COMPLETE")
if (file.exists(done)) stop("Output already complete: ", opt$outdir)

addArchRThreads(opt$threads, force = TRUE)
set.seed(opt$seed)
read_tsv <- function(path) read.delim(gzfile(path), check.names = FALSE, stringsAsFactors = FALSE)
cc_cols <- paste0("CC_", seq_len(opt$dims))
labels <- c("lineage", "celltype", "subanno_abbr")

landmark <- read_tsv(opt$landmark)
need <- c("cell_id", "modality", cc_cols, paste0("UUATAC_", labels))
if (length(missing <- setdiff(need, names(landmark)))) {
  stop("Landmark lacks: ", paste(missing, collapse = ", "))
}
ref_rows <- landmark[landmark$modality == "ATAC", , drop = FALSE]
if (!nrow(ref_rows) || anyDuplicated(ref_rows$cell_id)) {
  stop("Invalid ATAC landmark rows")
}
query_ids <- read.delim(opt$query_ids, stringsAsFactors = FALSE)$cell_id
if (!length(query_ids) || anyDuplicated(query_ids)) {
  stop("Query ID table is empty or duplicated")
}

message("Loading full UUATAC ArchRProject")
proj <- readRDS(opt$atac)
if (!inherits(proj, "ArchRProject") ||
    !all(c(ref_rows$cell_id, query_ids) %in% proj$cellNames)) {
  stop("ArchRProject lacks required reference or query cells")
}

gene_scores <- function(project, ids) {
  x <- project[ids, ]
  se <- getMatrixFromProject(x, useMatrix = "GeneScoreMatrix", threads = opt$threads)
  assay_name <- grep("GeneScore", assayNames(se), value = TRUE)[1]
  mat <- as(assay(se, assay_name), "CsparseMatrix")
  gene_col <- intersect(c("name", "symbol", "gene_name"), colnames(as.data.frame(rowData(se))))[1]
  if (is.na(gene_col)) stop("Gene symbol column unavailable in GeneScoreMatrix rowData")
  rownames(mat) <- as.character(rowData(se)[[gene_col]])
  mat[!is.na(rownames(mat)) & nzchar(rownames(mat)) & !duplicated(rownames(mat)), , drop = FALSE]
}

message("Building fixed ATAC landmark GeneScore reference")
ref_counts <- gene_scores(proj, ref_rows$cell_id)
ref_rows <- ref_rows[match(colnames(ref_counts), ref_rows$cell_id), , drop = FALSE]
ref_meta <- ref_rows[, c(paste0("UUATAC_", labels), cc_cols), drop = FALSE]
for (column in paste0("UUATAC_", labels)) {
  ref_meta[[column]][is.na(ref_meta[[column]])] <- "Unassigned"
}
rownames(ref_meta) <- colnames(ref_counts)

ref <- CreateSeuratObject(counts = ref_counts, meta.data = ref_meta, assay = "ATAC_GA")
ref <- NormalizeData(ref, verbose = FALSE)
ref <- FindVariableFeatures(ref, nfeatures = opt$nhvg, verbose = FALSE)
ref <- ScaleData(ref, features = VariableFeatures(ref), verbose = FALSE)
coord_ref <- t(as.matrix(ref@meta.data[, cc_cols, drop = FALSE]))
rownames(coord_ref) <- paste0("latent", seq_len(opt$dims))
colnames(coord_ref) <- colnames(ref)

atac_meta <- as.data.frame(getCellColData(proj))
atac_meta$cell_id <- rownames(atac_meta)
if (length(missing <- setdiff(labels, names(atac_meta)))) {
  stop("ATAC native labels missing: ", paste(missing, collapse = ", "))
}

pick_meta_column <- function(meta, candidates) {
  index <- match(tolower(candidates), tolower(colnames(meta)), nomatch = 0L)
  index <- index[index > 0L]
  if (length(index)) colnames(meta)[index[1L]] else character()
}
organ_col <- pick_meta_column(atac_meta, c("organ_full_name", "organ", "tissue", "tissue_name"))
sample_col <- pick_meta_column(atac_meta, c("sample", "sample_id", "orig.ident", "batch"))
available_strata_cols <- unique(c(organ_col, sample_col))
strata_cols <- if (opt$chunk_strategy == "stratified") available_strata_cols else character()
if (opt$chunk_strategy == "stratified" && !length(strata_cols)) {
  warning("No Organ/Tissue/Sample metadata found; using deterministic random chunks")
}

make_chunks <- function(cells, meta, max_chunk, strategy, strata, seed) {
  n_chunks <- ceiling(length(cells) / max_chunk)
  if (n_chunks <= 1L) {
    return(list(chunks = list(cells), group = setNames(rep("all", length(cells)), cells)))
  }
  use_strata <- strategy == "stratified" && length(strata)
  if (use_strata) {
    group_frame <- lapply(meta[cells, strata, drop = FALSE], function(value) {
      value <- as.character(value)
      value[is.na(value) | !nzchar(trimws(value))] <- "Unknown"
      value
    })
    group_key <- do.call(paste, c(group_frame, sep = " | "))
  } else {
    group_key <- rep("all", length(cells))
  }
  names(group_key) <- cells
  groups <- split(cells, group_key)
  groups <- groups[order(names(groups))]
  out <- vector("list", n_chunks)
  offset <- 0L
  set.seed(seed)
  for (group_cells in groups) {
    group_cells <- sample(group_cells, length(group_cells), replace = FALSE)
    destination <- ((offset + seq_along(group_cells) - 1L) %% n_chunks) + 1L
    for (i in seq_len(n_chunks)) {
      out[[i]] <- c(out[[i]], group_cells[destination == i])
    }
    offset <- (offset + length(group_cells)) %% n_chunks
  }
  out <- lapply(out, function(x) x[order(match(x, cells))])
  if (!identical(sort(unlist(out, use.names = FALSE)), sort(cells)) ||
      any(lengths(out) > max_chunk) || max(lengths(out)) - min(lengths(out)) > 1L) {
    stop("Internal error while constructing balanced ATAC chunks")
  }
  list(chunks = out, group = group_key)
}

chunk_plan <- make_chunks(
  query_ids, atac_meta, opt$chunk, opt$chunk_strategy, strata_cols, opt$seed
)
chunks <- chunk_plan$chunks
chunk_dir <- file.path(opt$outdir, "chunks")
dir.create(chunk_dir, recursive = TRUE, showWarnings = FALSE)
chunk_file <- function(i) file.path(chunk_dir, sprintf("chunk_%03d.tsv.gz", i))
source_info <- file.info(opt$atac)
checkpoint_config <- c(
  paste("landmark_md5", unname(tools::md5sum(opt$landmark)), sep = "\t"),
  paste("query_ids_md5", unname(tools::md5sum(opt$query_ids)), sep = "\t"),
  paste("atac", normalizePath(opt$atac), sep = "\t"),
  paste("atac_size", format(source_info$size, scientific = FALSE, trim = TRUE), sep = "\t"),
  paste("atac_mtime", format(source_info$mtime, tz = "UTC", usetz = TRUE), sep = "\t"),
  paste("Seurat_version", as.character(packageVersion("Seurat")), sep = "\t"),
  paste("ArchR_version", as.character(packageVersion("ArchR")), sep = "\t"),
  paste("ATAC_query_cells", length(query_ids), sep = "\t"),
  paste("dims", opt$dims, sep = "\t"),
  paste("nhvg", opt$nhvg, sep = "\t"),
  paste("chunk", opt$chunk, sep = "\t"),
  paste("chunk_strategy", opt$chunk_strategy, sep = "\t"),
  paste("strata_columns", if (length(strata_cols)) paste(strata_cols, collapse = ",") else "none", sep = "\t"),
  paste("chunk_sizes", paste(lengths(chunks), collapse = ","), sep = "\t"),
  paste("k_weight", opt$k_weight, sep = "\t"),
  paste("threads", opt$threads, sep = "\t"),
  paste("seed", opt$seed, sep = "\t")
)
config_file <- file.path(opt$outdir, "checkpoint_config.tsv")
existing_chunks <- list.files(chunk_dir, pattern = "^chunk_[0-9]+\\.tsv\\.gz$", full.names = TRUE)
if (length(existing_chunks) &&
    (!file.exists(config_file) || !identical(readLines(config_file, warn = FALSE), checkpoint_config))) {
  stop("Existing ATAC chunks were created with different or unknown settings; use a new --outdir")
}
writeLines(checkpoint_config, config_file)

assignment <- data.frame(
  cell_id = unlist(chunks, use.names = FALSE),
  chunk = rep(seq_along(chunks), lengths(chunks)),
  stringsAsFactors = FALSE
)
assignment$stratum <- unname(chunk_plan$group[assignment$cell_id])
write.table(
  assignment,
  gzfile(file.path(opt$outdir, "chunk_assignment.tsv.gz")),
  sep = "\t", quote = FALSE, row.names = FALSE
)

read_valid_chunk <- function(outfile, expected_cells) {
  if (!file.exists(outfile)) return(NULL)
  x <- tryCatch(
    read.delim(gzfile(outfile), check.names = FALSE, stringsAsFactors = FALSE),
    error = function(e) NULL
  )
  required <- c("cell_id", "modality", paste0("UUATAC_", labels), cc_cols)
  if (is.null(x) || length(setdiff(required, names(x))) ||
      !identical(x$cell_id, expected_cells) || !all(x$modality == "ATAC") ||
      any(!is.finite(as.matrix(x[, cc_cols, drop = FALSE])))) {
    return(NULL)
  }
  x
}

project_chunk <- function(i) {
  outfile <- chunk_file(i)
  ids <- chunks[[i]]
  cached <- read_valid_chunk(outfile, ids)
  if (!is.null(cached)) {
    message("ATAC chunk ", i, "/", length(chunks), " cached and validated")
    return(invisible(outfile))
  }
  if (file.exists(outfile)) warning("Recomputing invalid ATAC checkpoint: ", outfile)
  set.seed(opt$seed + i - 1L)
  message("ATAC chunk ", i, "/", length(chunks), ": ", length(ids), " cells")
  q_counts <- gene_scores(proj, ids)
  q <- CreateSeuratObject(counts = q_counts, assay = "ATAC_GA")
  q <- NormalizeData(q, verbose = FALSE)
  shared <- intersect(VariableFeatures(ref), rownames(q))
  if (length(shared) < 500L) stop("Fewer than 500 shared HVGs in ATAC chunk ", i)
  anchors <- FindTransferAnchors(
    reference = ref,
    query = q,
    reduction = "cca",
    features = shared,
    dims = seq_len(opt$dims),
    verbose = TRUE
  )
  transferred <- TransferData(
    anchorset = anchors,
    refdata = coord_ref,
    weight.reduction = "cca",
    dims = seq_len(opt$dims),
    k.weight = opt$k_weight,
    prediction.assay = TRUE,
    verbose = FALSE
  )
  coord <- t(as.matrix(GetAssayData(transferred, slot = "data")))
  coord <- coord[match(ids, rownames(coord)), , drop = FALSE]
  colnames(coord) <- cc_cols

  out <- data.frame(cell_id = ids, modality = "ATAC", stringsAsFactors = FALSE)
  native <- atac_meta[match(ids, atac_meta$cell_id), labels, drop = FALSE]
  names(native) <- paste0("UUATAC_", labels)
  out <- cbind(out, native, as.data.frame(coord, check.names = FALSE))
  write.table(out, gzfile(outfile), sep = "\t", quote = FALSE, row.names = FALSE)
  rm(q, q_counts, anchors, transferred, coord, out)
  gc(verbose = FALSE)
  invisible(outfile)
}

for (i in seq_along(chunks)) project_chunk(i)
projected <- do.call(rbind, lapply(seq_along(chunks), function(i) {
  x <- read_valid_chunk(chunk_file(i), chunks[[i]])
  if (is.null(x)) stop("ATAC chunk failed final validation: ", i)
  x
}))
if (nrow(projected) != length(query_ids) || anyDuplicated(projected$cell_id)) {
  stop("Projected ATAC chunks are incomplete")
}
projected <- projected[match(query_ids, projected$cell_id), , drop = FALSE]
write.table(
  projected,
  gzfile(file.path(opt$outdir, "ATAC_remaining_projected_jointcca.tsv.gz")),
  sep = "\t", quote = FALSE, row.names = FALSE
)

writeLines(c(
  paste("ATAC_query_cells", nrow(projected), sep = "\t"),
  paste("chunk", opt$chunk, sep = "\t"),
  paste("chunk_strategy", opt$chunk_strategy, sep = "\t"),
  paste("strata_columns", if (length(strata_cols)) paste(strata_cols, collapse = ",") else "none", sep = "\t"),
  paste("chunk_sizes", paste(lengths(chunks), collapse = ","), sep = "\t"),
  paste("k_weight", opt$k_weight, sep = "\t"),
  paste("threads", opt$threads, sep = "\t"),
  paste("seed", opt$seed, sep = "\t"),
  paste("landmark", normalizePath(opt$landmark), sep = "\t")
), file.path(opt$outdir, "run_manifest.tsv"))
writeLines(format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"), done)
message("Completed out-of-sample ATAC landmark projection: ", opt$outdir)
