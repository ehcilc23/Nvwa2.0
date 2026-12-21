#!/usr/bin/env Rscript
# Fit one fixed reference UMAP on the UUATAC + UURNA JointCCA coordinates and
# serialize the exact uwot model (ret_model = TRUE). Out-of-sample cells and
# spatial transcriptomics spots are subsequently projected via uwot::umap_transform.

suppressPackageStartupMessages(library(optparse))

option_list <- list(
  make_option("--jointcca", type = "character", default = NULL,
              help = "Path to archr_atac_first_joint_cca.tsv.gz from step 02 (required)"),
  make_option("--outdir", type = "character", default = NULL,
              help = "Output directory for reference UMAP table and saved uwot model (required)"),
  make_option("--dims", type = "integer", default = 30L,
              help = "Number of JointCCA dimensions [default: %default]"),
  make_option("--n_neighbors", type = "integer", default = 210L,
              help = "Number of nearest neighbors for uwot::umap [default: %default]"),
  make_option("--min_dist", type = "double", default = 0.2,
              help = "Effective minimum distance between embedded points [default: %default]"),
  make_option("--spread", type = "double", default = 1.0,
              help = "Effective scale of embedded points [default: %default]"),
  make_option("--repulsion_strength", type = "double", default = 1.0,
              help = "Weighting applied to negative samples in UMAP optimization [default: %default]"),
  make_option("--threads", type = "integer", default = 8L,
              help = "Number of threads for nearest-neighbor search [default: %default]"),
  make_option("--seed", type = "integer", default = 20260818L,
              help = "Random seed [default: %default]"),
  make_option("--force", action = "store_true", default = FALSE,
              help = "Overwrite existing completed output in --outdir")
)

opt <- parse_args(OptionParser(
  usage = "%prog --jointcca TSV.GZ --outdir DIR [options]",
  description = "Fit and save the fixed uwot UMAP model on JointCCA landmark coordinates.",
  option_list = option_list
))

required_opts <- c("jointcca", "outdir")
missing_opts <- required_opts[vapply(required_opts, function(k) {
  is.null(opt[[k]]) || !nzchar(trimws(opt[[k]]))
}, logical(1))]
if (length(missing_opts)) {
  stop("Missing required option(s): ", paste0("--", missing_opts, collapse = ", "))
}
if (!file.exists(opt$jointcca)) {
  stop("JointCCA table not found: ", opt$jointcca)
}
if (opt$dims < 2L || opt$n_neighbors < 2L || opt$min_dist < 0 ||
    opt$spread <= 0 || opt$repulsion_strength <= 0 || opt$threads < 1L) {
  stop("Invalid UMAP parameters")
}

suppressPackageStartupMessages(library(uwot))

dir.create(opt$outdir, recursive = TRUE, showWarnings = FALSE)
donefile <- file.path(opt$outdir, "RUN_COMPLETE")
out_table <- file.path(opt$outdir, "reference_jointcca_umap.tsv.gz")
model_file <- file.path(opt$outdir, "reference_jointcca_umap_model.uwot")
manifest_file <- file.path(opt$outdir, "run_manifest.tsv")
if (file.exists(donefile) && !opt$force) {
  stop(
    "Reference UMAP is already complete: ", opt$outdir,
    " (use a new --outdir or --force to replace)"
  )
}

log_msg <- function(...) message(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ...)
log_msg("Reading fixed UUATAC+UURNA JointCCA: ", opt$jointcca)
joint <- read.delim(
  gzfile(opt$jointcca),
  check.names = FALSE,
  stringsAsFactors = FALSE
)
cc_cols <- paste0("CC_", seq_len(opt$dims))
required <- c(
  "cell_id", "modality", "UUATAC_lineage", "UUATAC_celltype",
  "UUATAC_subanno_abbr", cc_cols
)
missing <- setdiff(required, colnames(joint))
if (length(missing)) {
  stop("JointCCA input lacks: ", paste(missing, collapse = ", "))
}
if (anyDuplicated(paste(joint$modality, joint$cell_id, sep = "\r"))) {
  stop("JointCCA contains duplicate modality/cell_id keys")
}
if (!setequal(unique(joint$modality), c("ATAC", "RNA"))) {
  stop("Expected exactly ATAC and RNA modalities")
}

embedding <- as.matrix(joint[, cc_cols, drop = FALSE])
if (any(!is.finite(embedding))) {
  stop("JointCCA coordinates contain non-finite values")
}

set.seed(opt$seed)
log_msg("Fitting reference UMAP with ret_model = TRUE")
fit <- uwot::umap(
  embedding,
  n_neighbors = opt$n_neighbors,
  min_dist = opt$min_dist,
  spread = opt$spread,
  repulsion_strength = opt$repulsion_strength,
  metric = "cosine",
  n_threads = opt$threads,
  n_sgd_threads = 1L,
  seed = opt$seed,
  ret_model = TRUE,
  verbose = TRUE
)
if (is.null(fit$embedding) || nrow(fit$embedding) != nrow(joint)) {
  stop("uwot model did not return a reference embedding with the expected row count")
}

joint$UMAP1 <- fit$embedding[, 1]
joint$UMAP2 <- fit$embedding[, 2]
log_msg("Saving reference coordinates: ", out_table)
write.table(
  joint, gzfile(out_table),
  sep = "\t", quote = FALSE, row.names = FALSE
)

log_msg("Saving reusable uwot model: ", model_file)
invisible(uwot::save_uwot(fit, model_file, unload = FALSE, verbose = TRUE))
# Verify model reload immediately on this installation.
loaded <- uwot::load_uwot(model_file, verbose = FALSE)
if (is.null(loaded)) stop("Saved uwot model could not be reloaded")
uwot::unload_uwot(loaded)

manifest <- c(
  paste("method", "jointcca_reference_umap_with_saved_uwot_model", sep = "\t"),
  paste("jointcca", normalizePath(opt$jointcca), sep = "\t"),
  paste("jointcca_md5", unname(tools::md5sum(opt$jointcca)), sep = "\t"),
  paste("ATAC_cells", sum(joint$modality == "ATAC"), sep = "\t"),
  paste("RNA_cells", sum(joint$modality == "RNA"), sep = "\t"),
  paste("dimensions", opt$dims, sep = "\t"),
  paste("n_neighbors", opt$n_neighbors, sep = "\t"),
  paste("min_dist", opt$min_dist, sep = "\t"),
  paste("spread", opt$spread, sep = "\t"),
  paste("repulsion_strength", opt$repulsion_strength, sep = "\t"),
  paste("metric", "cosine", sep = "\t"),
  paste("n_sgd_threads", 1L, sep = "\t"),
  paste("seed", opt$seed, sep = "\t"),
  paste("uwot_version", as.character(packageVersion("uwot")), sep = "\t")
)
writeLines(manifest, manifest_file)
writeLines(format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"), donefile)
log_msg("DONE: reference UMAP coordinates and reusable uwot model saved")
