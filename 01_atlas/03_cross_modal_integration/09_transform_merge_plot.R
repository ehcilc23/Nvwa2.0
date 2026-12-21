#!/usr/bin/env Rscript
# Transform out-of-sample ATAC, RNA, and ST JointCCA coordinates using the
# saved fixed uwot UMAP model, merge all three modalities, and plot the
# modality-colored overview UMAP.

suppressPackageStartupMessages(library(optparse))

option_list <- list(
  make_option("--reference_umap", type = "character", default = NULL,
              help = "Path to reference_jointcca_umap.tsv.gz from step 03 (required)"),
  make_option("--umap_model", type = "character", default = NULL,
              help = "Path to reference_jointcca_umap_model.uwot from step 03 (required)"),
  make_option("--atac_projection", type = "character", default = NULL,
              help = "Path to ATAC_remaining_projected_jointcca.tsv.gz from step 08 (required)"),
  make_option("--rna_projection", type = "character", default = NULL,
              help = "Path to RNA_remaining_projected_jointcca.tsv.gz from step 07 (required)"),
  make_option("--st_projection", type = "character", default = NULL,
              help = "Path to st_rna_bridge_jointcca.tsv.gz from step 05 (required)"),
  make_option("--outdir", type = "character", default = NULL,
              help = "Output directory for merged UMAP coordinates and PDF plot (required)"),
  make_option("--dims", type = "integer", default = 30L,
              help = "Number of JointCCA dimensions [default: %default]"),
  make_option("--threads", type = "integer", default = 8L,
              help = "Number of threads for uwot::umap_transform [default: %default]"),
  make_option("--seed", type = "integer", default = 20260901L,
              help = "Random seed for UMAP transform and point drawing order [default: %default]"),
  make_option("--point_size", type = "double", default = 0.035,
              help = "Point size for rasterized scatter plot [default: %default]"),
  make_option("--alpha", type = "double", default = 0.10,
              help = "Point transparency (0 < alpha <= 1) [default: %default]"),
  make_option("--raster_dpi", type = "integer", default = 300L,
              help = "DPI for rasterized point layer [default: %default]")
)

opt <- parse_args(OptionParser(
  usage = paste(
    "%prog --reference_umap TSV.GZ --umap_model UWOT",
    "--atac_projection TSV.GZ --rna_projection TSV.GZ",
    "--st_projection TSV.GZ --outdir DIR [options]"
  ),
  description = "Project all query modalities onto the fixed UMAP model, merge, and plot.",
  option_list = option_list
))

required_opts <- c(
  "reference_umap", "umap_model", "atac_projection",
  "rna_projection", "st_projection", "outdir"
)
missing_opts <- required_opts[vapply(required_opts, function(k) {
  is.null(opt[[k]]) || !nzchar(trimws(opt[[k]]))
}, logical(1))]
if (length(missing_opts)) {
  stop("Missing required option(s): ", paste0("--", missing_opts, collapse = ", "))
}
files <- c(
  opt$reference_umap, opt$umap_model, opt$atac_projection,
  opt$rna_projection, opt$st_projection
)
if (length(missing <- files[!file.exists(files)])) {
  stop("Missing input file(s): ", paste(missing, collapse = ", "))
}
if (opt$dims < 2L || opt$threads < 1L || opt$point_size <= 0 ||
    opt$alpha <= 0 || opt$alpha > 1 || opt$raster_dpi < 72L) {
  stop("Invalid parameters")
}

suppressPackageStartupMessages({
  library(uwot)
  library(ggplot2)
  library(ggrastr)
})

dir.create(opt$outdir, recursive = TRUE, showWarnings = FALSE)
done <- file.path(opt$outdir, "RUN_COMPLETE")
if (file.exists(done)) stop("Output already complete: ", opt$outdir)

read_tsv <- function(path) read.delim(gzfile(path), check.names = FALSE, stringsAsFactors = FALSE)
cc_cols <- paste0("CC_", seq_len(opt$dims))
reference <- read_tsv(opt$reference_umap)
if (length(missing <- setdiff(c("cell_id", "modality", "UMAP1", "UMAP2", cc_cols), names(reference)))) {
  stop("Reference lacks: ", paste(missing, collapse = ", "))
}
if (!all(reference$modality %in% c("ATAC", "RNA"))) {
  stop("Reference must contain ATAC and RNA modalities only")
}

model <- uwot::load_uwot(opt$umap_model, verbose = TRUE)

project_one <- function(path, expected_modality, prefix) {
  message("Transforming ", prefix)
  x <- read_tsv(path)
  if (length(missing <- setdiff(c("cell_id", "modality", cc_cols), names(x)))) {
    stop(prefix, " lacks: ", paste(missing, collapse = ", "))
  }
  if (!all(x$modality == expected_modality) || anyDuplicated(x$cell_id)) {
    stop(prefix, " has invalid cell IDs or modality")
  }
  coords <- as.matrix(x[, cc_cols, drop = FALSE])
  if (any(!is.finite(coords))) stop(prefix, " has non-finite coordinates")
  set.seed(opt$seed)
  xy <- uwot::umap_transform(
    coords,
    model = model,
    n_threads = opt$threads,
    n_sgd_threads = 1L,
    seed = opt$seed,
    verbose = TRUE
  )
  if (nrow(xy) != nrow(x) || any(!is.finite(xy))) {
    stop(prefix, " UMAP transform failed")
  }
  x$UMAP1 <- xy[, 1]
  x$UMAP2 <- xy[, 2]
  write.table(
    x,
    gzfile(file.path(opt$outdir, paste0(prefix, "_umap.tsv.gz"))),
    sep = "\t", quote = FALSE, row.names = FALSE
  )
  x
}

projected <- tryCatch(
  list(
    atac = project_one(opt$atac_projection, "ATAC", "ATAC_remaining"),
    rna = project_one(opt$rna_projection, "RNA", "RNA_remaining"),
    st = project_one(opt$st_projection, "ST", "ST_500k")
  ),
  finally = uwot::unload_uwot(model)
)
atac <- projected$atac
rna <- projected$rna
st <- projected$st

union_rbind <- function(a, b) {
  cols <- union(names(a), names(b))
  for (column in setdiff(cols, names(a))) a[[column]] <- NA
  for (column in setdiff(cols, names(b))) b[[column]] <- NA
  rbind(a[, cols, drop = FALSE], b[, cols, drop = FALSE])
}

combined <- Reduce(union_rbind, list(reference, atac, rna, st))
combined$modality <- factor(combined$modality, levels = c("ATAC", "RNA", "ST"))
write.table(
  combined,
  gzfile(file.path(opt$outdir, "three_modality_landmark_umap.tsv.gz")),
  sep = "\t", quote = FALSE, row.names = FALSE
)

set.seed(opt$seed)
plot_frame <- combined[sample.int(nrow(combined)), , drop = FALSE]
plot <- ggplot(plot_frame, aes(UMAP1, UMAP2)) +
  ggrastr::geom_point_rast(
    aes(color = modality),
    size = opt$point_size,
    alpha = opt$alpha,
    raster.dpi = opt$raster_dpi
  ) +
  scale_color_manual(
    values = c(ATAC = "#76B7B2", RNA = "#59A14F", ST = "#B07AA1"),
    drop = FALSE
  ) +
  labs(
    title = "Full UUATAC + UURNA landmark projection with 500k ST",
    color = NULL,
    caption = "Balanced ATAC+RNA landmark fixed; remaining ATAC, RNA, and ST are out-of-sample projections. Point density is not abundance."
  ) +
  theme_classic(base_family = "Arial") +
  theme(
    axis.title = element_blank(),
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    legend.key.height = grid::unit(0.34, "cm"),
    plot.title = element_text(size = 13),
    plot.caption = element_text(size = 8)
  )

ggsave(
  file.path(opt$outdir, "three_modality_modality.pdf"),
  plot,
  device = cairo_pdf,
  width = 9,
  height = 7,
  family = "Arial"
)

writeLines(c(
  paste("method", "fixed_balanced_landmark_out_of_sample_projection", sep = "\t"),
  paste("ATAC_landmark", sum(reference$modality == "ATAC"), sep = "\t"),
  paste("RNA_landmark", sum(reference$modality == "RNA"), sep = "\t"),
  paste("ATAC_projected", nrow(atac), sep = "\t"),
  paste("RNA_projected", nrow(rna), sep = "\t"),
  paste("ST_projected", nrow(st), sep = "\t"),
  paste("reference_umap", normalizePath(opt$reference_umap), sep = "\t"),
  paste("umap_model", normalizePath(opt$umap_model), sep = "\t")
), file.path(opt$outdir, "run_manifest.tsv"))
writeLines(format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"), done)
message("Completed three-modality UMAP merge and plot: ", opt$outdir)
