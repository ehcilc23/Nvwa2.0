#!/usr/bin/env Rscript
#
# Step 01: Build called-peak enhancer accessibility reference from an ArchR project.
#
# Deduplicates candidate gene-enhancer intervals, extracts the binarized ArchR
# PeakMatrix across balanced scATAC reference cells on target chromosomes,
# computes overlap-bp-weighted averages of overlapping called peaks per enhancer,
# and evaluates expected-celltype specificity QC.

suppressPackageStartupMessages({
  library(optparse)
  library(ArchR)
  library(Seurat)
  library(Matrix)
  library(GenomicRanges)
  library(SummarizedExperiment)
})

option_list <- list(
  make_option("--pairs", type = "character", default = NULL,
              help = "Path to gene-enhancer pairs TSV (required columns: gene_key, gene_name, enhancer_id, chrom, enh_start, enh_end, celltype)."),
  make_option("--project", type = "character", default = NULL,
              help = "Path to ArchR project RDS containing a called PeakMatrix."),
  make_option("--seurat_ref", type = "character", default = NULL,
              help = "Path to balanced scATAC GeneScore Seurat reference RDS."),
  make_option("--outdir", type = "character", default = NULL,
              help = "Output directory for reference RDS, overlap table, and QC files."),
  make_option("--threads", type = "integer", default = 8L,
              help = "Number of ArchR threads [default: %default].")
)

opt <- parse_args(OptionParser(
  option_list = option_list,
  description = "Build an overlap-bp-weighted called-peak enhancer reference matrix across balanced scATAC reference cells."
))

required_opts <- c("pairs", "project", "seurat_ref", "outdir")
missing_opts <- required_opts[vapply(required_opts, function(k) {
  is.null(opt[[k]]) || !nzchar(opt[[k]])
}, logical(1))]
if (length(missing_opts) > 0L) {
  stop("Missing required argument(s): ", paste0("--", missing_opts, collapse = ", "))
}

dir.create(opt$outdir, recursive = TRUE, showWarnings = FALSE)
addArchRThreads(opt$threads, force = TRUE)

msg <- function(...) {
  message(sprintf("[%s] %s", format(Sys.time(), "%F %T"), paste0(..., collapse = "")))
}

clean_label <- function(x) {
  x <- gsub("\u00a0", " ", as.character(x), fixed = TRUE)
  x <- gsub("_", " ", x, fixed = TRUE)
  trimws(gsub("[[:space:]]+", " ", x))
}

utc_timestamp <- function() {
  format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")
}

msg("Reading and deduplicating enhancer pairs")
pairs <- read.delim(opt$pairs, check.names = FALSE, stringsAsFactors = FALSE)
needed <- c("gene_key", "gene_name", "enhancer_id", "chrom", "enh_start", "enh_end", "celltype")
if (!all(needed %in% colnames(pairs))) {
  stop("Missing required columns in --pairs: ", paste(setdiff(needed, colnames(pairs)), collapse = ", "))
}

pairs$coord_key <- paste(pairs$chrom, pairs$enh_start, pairs$enh_end, sep = ":")
coord_order <- unique(pairs$coord_key)
regions <- do.call(rbind, lapply(coord_order, function(k) {
  z <- pairs[pairs$coord_key == k, , drop = FALSE]
  genes <- unique(z$gene_name)
  feature <- if (length(genes) > 1L && all(grepl("^Hbb-", genes))) {
    paste0("Hbb_cluster_", z$enhancer_id[1])
  } else {
    paste0(z$gene_name[1], "_", z$enhancer_id[1])
  }
  data.frame(
    feature = feature,
    coord_key = k,
    chrom = z$chrom[1],
    start = z$enh_start[1],
    end = z$enh_end[1],
    enhancer_length = z$enh_end[1] - z$enh_start[1] + 1L,
    enhancer_id = z$enhancer_id[1],
    genes = paste(genes, collapse = ";"),
    gene_keys = paste(unique(z$gene_key), collapse = ";"),
    expected_celltype = z$celltype[1],
    n_pairs = nrow(z),
    stringsAsFactors = FALSE
  )
}))
if (anyDuplicated(regions$feature)) {
  stop("Deduplicated feature names are not unique")
}
enh_gr <- GRanges(regions$chrom, IRanges(regions$start, regions$end), feature = regions$feature)

msg("Loading Seurat reference and ArchR project")
ref <- readRDS(opt$seurat_ref)
ref_cells <- colnames(ref)
proj <- readRDS(opt$project)
proj_cells <- rownames(as.data.frame(getCellColData(proj)))
if (!all(ref_cells %in% proj_cells)) {
  stop("Some Seurat reference cells are absent from the ArchR project")
}
proj_sub <- proj[ref_cells, ]

msg("Reading binarized PeakMatrix for reference cells on target chromosomes")
se <- getMatrixFromProject(
  ArchRProj = proj_sub,
  useMatrix = "PeakMatrix",
  useSeqnames = unique(regions$chrom),
  binarize = TRUE,
  threads = opt$threads,
  verbose = TRUE,
  logFile = file.path(opt$outdir, "ArchR-getPeakMatrix.log")
)
assay_name <- grep("PeakMatrix", assayNames(se), value = TRUE)[1]
if (is.na(assay_name)) {
  stop("ArchR SummarizedExperiment does not contain a PeakMatrix assay")
}
peak_mat <- assay(se, assay_name)
peak_gr <- rowRanges(se)
if (is.null(peak_gr)) {
  stop("PeakMatrix did not return genomic rowRanges")
}
peak_mat <- as(peak_mat, "CsparseMatrix")
peak_mat@x[] <- 1
if (!identical(colnames(peak_mat), ref_cells)) {
  if (!all(ref_cells %in% colnames(peak_mat))) {
    stop("PeakMatrix lacks reference cells")
  }
  peak_mat <- peak_mat[, ref_cells, drop = FALSE]
}

hits <- findOverlaps(enh_gr, peak_gr, ignore.strand = TRUE)
overlap_bp <- width(pintersect(enh_gr[queryHits(hits)], peak_gr[subjectHits(hits)]))
weight_mat <- sparseMatrix(
  i = queryHits(hits),
  j = subjectHits(hits),
  x = as.numeric(overlap_bp),
  dims = c(length(enh_gr), length(peak_gr)),
  dimnames = list(regions$feature, NULL)
)
weight_total <- Matrix::rowSums(weight_mat)
# Normalize each enhancer row by its total overlapped base pairs. Left
# multiplication is important here because dgCMatrix slots are column-oriented.
row_scale <- ifelse(weight_total > 0, 1 / weight_total, 0)
weight_norm <- Diagonal(x = row_scale) %*% weight_mat
enhancer_mat_all <- weight_norm %*% peak_mat
rownames(enhancer_mat_all) <- regions$feature
colnames(enhancer_mat_all) <- ref_cells

n_peaks <- tabulate(queryHits(hits), nbins = nrow(regions))
regions$n_overlapping_peaks <- n_peaks
regions$overlap_bp <- as.numeric(weight_total)
regions$overlap_fraction <- regions$overlap_bp / regions$enhancer_length
regions$has_called_peak <- regions$n_overlapping_peaks > 0L
write.table(
  regions,
  file.path(opt$outdir, "called_peak_enhancer_overlap.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

transfer_regions <- regions[regions$has_called_peak, , drop = FALSE]
enhancer_mat <- enhancer_mat_all[transfer_regions$feature, , drop = FALSE]
rm(se, peak_mat, enhancer_mat_all, weight_mat, weight_norm)
invisible(gc())

msg("Computing expected-celltype reference QC")
meta <- ref@meta.data[ref_cells, , drop = FALSE]
if (!"celltype" %in% colnames(meta)) {
  stop("Seurat reference metadata lacks required 'celltype' column")
}
labels <- clean_label(meta$celltype)
expected <- clean_label(transfer_regions$expected_celltype)
groups <- sort(unique(labels[!is.na(labels) & labels != ""]))
label_index <- match(labels, groups)
valid_labels <- which(!is.na(label_index))
design <- sparseMatrix(
  i = valid_labels,
  j = label_index[valid_labels],
  x = 1,
  dims = c(length(labels), length(groups)),
  dimnames = list(NULL, groups)
)
group_n <- Matrix::colSums(design)
group_mean <- as.matrix(enhancer_mat %*% design)
group_mean <- sweep(group_mean, 2, group_n, "/")

qc <- do.call(rbind, lapply(seq_len(nrow(transfer_regions)), function(i) {
  target <- expected[i]
  target_cells <- which(!is.na(labels) & labels == target)
  other_cells <- which(!is.na(labels) & labels != target)
  target_mean <- mean(as.numeric(enhancer_mat[i, target_cells]))
  other_mean <- mean(as.numeric(enhancer_mat[i, other_cells]))
  ranks <- rank(-group_mean[i, ], ties.method = "min")
  data.frame(
    feature = transfer_regions$feature[i],
    expected_celltype_clean = target,
    n_target_cells = length(target_cells),
    target_peak_score = target_mean,
    other_peak_score = other_mean,
    target_other_enrichment = (target_mean + 1e-5) / (other_mean + 1e-5),
    target_rank = ranks[match(target, groups)],
    n_celltypes = length(groups),
    target_top10pct = ranks[match(target, groups)] <= ceiling(0.1 * length(groups)),
    stringsAsFactors = FALSE
  )
}))
qc <- merge(transfer_regions, qc, by = "feature", sort = FALSE)
qc <- qc[match(transfer_regions$feature, qc$feature), ]
qc$reference_pass <- qc$target_other_enrichment >= 1.5 | qc$target_top10pct
write.table(
  qc,
  file.path(opt$outdir, "called_peak_reference_qc.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

group_long <- do.call(rbind, lapply(seq_len(nrow(transfer_regions)), function(i) {
  data.frame(
    feature = transfer_regions$feature[i],
    celltype = groups,
    n_cells = as.numeric(group_n),
    mean_peak_score = as.numeric(group_mean[i, ]),
    stringsAsFactors = FALSE
  )
}))
prof_con <- gzfile(file.path(opt$outdir, "called_peak_celltype_profiles.tsv.gz"), open = "wt")
write.table(group_long, prof_con, sep = "\t", quote = FALSE, row.names = FALSE)
close(prof_con)

now_utc <- utc_timestamp()
saveRDS(
  list(
    matrix = enhancer_mat,
    regions = regions,
    transfer_regions = transfer_regions,
    qc = qc,
    reference_cells = ref_cells,
    aggregation = "overlap-bp-weighted mean of binarized called PeakMatrix rows",
    created = now_utc
  ),
  file.path(opt$outdir, "called_peak_enhancer_reference.rds"),
  compress = TRUE
)

writeLines(c(
  paste("input_pairs", nrow(pairs), sep = "\t"),
  paste("unique_regions", nrow(regions), sep = "\t"),
  paste("regions_with_called_peak", sum(regions$has_called_peak), sep = "\t"),
  paste("regions_without_called_peak", paste(regions$feature[!regions$has_called_peak], collapse = ";"), sep = "\t"),
  paste("reference_cells", length(ref_cells), sep = "\t"),
  paste("aggregation", "overlap-bp-weighted mean of binarized PeakMatrix", sep = "\t")
), file.path(opt$outdir, "called_peak_reference_manifest.tsv"))
writeLines(now_utc, file.path(opt$outdir, "RUN_COMPLETE"))

msg("Finished: ", sum(regions$has_called_peak), "/", nrow(regions), " regions have called peaks")
