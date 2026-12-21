#!/usr/bin/env Rscript
# Plot a diagonally ordered RNA-to-ATAC label-transfer correspondence heatmap
# from a transferred ArchRProject (or Seurat / data.frame) RDS file.
#
# Each ATAC cell-type row of the confusion matrix is normalized to sum to 1,
# transposed so rows represent predicted RNA cell types and columns represent
# reference ATAC cell types, and columns are ordered by modal predicted class
# and descending maximum fraction.

suppressPackageStartupMessages(library(optparse))

option_list <- list(
  make_option("--input-rds", dest = "input_rds", type = "character", default = NULL,
              help = "Path to transferred ArchRProject, Seurat, or metadata data.frame .rds file (required)"),
  make_option("--atac-col", dest = "atac_col", type = "character", default = "main_celltype",
              help = "Metadata column with reference UUATAC cell-type labels [default: %default]"),
  make_option("--pred-col", dest = "pred_col", type = "character", default = "UURNA_predicted_main_celltype",
              help = "Metadata column with UURNA-predicted cell-type labels [default: %default]"),
  make_option("--output-pdf", dest = "output_pdf", type = "character", default = NULL,
              help = "Output PDF path for the correspondence heatmap (required)"),
  make_option("--width", type = "double", default = 12,
              help = "Output PDF width in inches [default: %default]"),
  make_option("--height", type = "double", default = 8,
              help = "Output PDF height in inches [default: %default]"),
  make_option("--palette", type = "character", default = "whiteBlue",
              help = "ArchR continuous palette name when ArchR is available [default: %default]"),
  make_option("--include-na", dest = "include_na", action = "store_true", default = FALSE,
              help = "Include cells with NA labels instead of restricting to transferred cells")
)

opt <- parse_args(OptionParser(
  usage = "%prog --input-rds PATH --output-pdf PATH [options]",
  description = "Render a row-normalized, diagonally sorted RNA-to-ATAC correspondence heatmap.",
  option_list = option_list
))

required_opts <- c("input_rds", "output_pdf")
missing_opts <- required_opts[vapply(required_opts, function(k) {
  is.null(opt[[k]]) || !nzchar(trimws(opt[[k]]))
}, logical(1))]
if (length(missing_opts)) {
  stop("Missing required option(s): ", paste0("--", gsub("_", "-", missing_opts), collapse = ", "))
}
if (!file.exists(opt$input_rds)) stop("Input RDS not found: ", opt$input_rds)
if (opt$width <= 0 || opt$height <= 0) stop("--width and --height must be positive")

suppressPackageStartupMessages({
  library(ComplexHeatmap)
  library(circlize)
  library(grid)
})

extract_metadata <- function(obj) {
  if (inherits(obj, "ArchRProject")) {
    return(as.data.frame(obj@cellColData))
  }
  if (inherits(obj, "Seurat")) {
    return(as.data.frame(obj@meta.data))
  }
  if (is.data.frame(obj) || methods::is(obj, "DataFrame")) {
    return(as.data.frame(obj))
  }
  stop("Unsupported RDS object class: ", paste(class(obj), collapse = ", "))
}

resolve_color_scale <- function(palette_name) {
  pal <- NULL
  if (requireNamespace("ArchR", quietly = TRUE)) {
    pal <- tryCatch(
      ArchR::paletteContinuous(set = palette_name),
      error = function(e) NULL
    )
  }
  if (is.null(pal) || length(pal) < 2L) {
    pal <- grDevices::colorRampPalette(
      c("#FFFFFF", "#DCEAF7", "#6BAED6", "#2171B5", "#08306B")
    )(256L)
  }
  circlize::colorRamp2(seq(0, 1, length.out = length(pal)), unname(pal))
}

obj <- readRDS(opt$input_rds)
meta <- extract_metadata(obj)
for (col_name in c(opt$atac_col, opt$pred_col)) {
  if (!col_name %in% colnames(meta)) {
    stop("Metadata column not found: ", col_name)
  }
}

atac_labels <- as.character(meta[[opt$atac_col]])
pred_labels <- as.character(meta[[opt$pred_col]])
if (!isTRUE(opt$include_na)) {
  keep <- !is.na(atac_labels) & nzchar(trimws(atac_labels)) &
    !is.na(pred_labels) & nzchar(trimws(pred_labels))
  atac_labels <- atac_labels[keep]
  pred_labels <- pred_labels[keep]
} else {
  atac_labels <- paste0(atac_labels)
  pred_labels <- paste0(pred_labels)
}
if (!length(atac_labels)) stop("No valid cell pairs remain after label filtering")

# 1. Build ATAC x predicted-RNA confusion matrix and row-normalize each ATAC class.
cM <- table(atac_labels, pred_labels)
cM <- cM / rowSums(cM)
# 2. Transpose so rows = predicted RNA cell types, columns = reference ATAC cell types.
cM <- as.matrix(t(cM))

# 3. Diagonal sorting: order columns by modal predicted row, then descending max fraction.
max_row_index <- apply(cM, 2L, which.max)
max_val <- apply(cM, 2L, max)
col_order <- order(max_row_index, -max_val)
cM_ordered <- cM[, col_order, drop = FALSE]

col_fun <- resolve_color_scale(opt$palette)
max_labels <- rownames(cM_ordered)[max_row_index[col_order]]
label_colors <- setNames(grDevices::rainbow(nrow(cM_ordered)), rownames(cM_ordered))

ht <- ComplexHeatmap::Heatmap(
  cM_ordered,
  name = "Fraction",
  col = col_fun,
  border = TRUE,
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  column_title = "UUATAC Cell Types (Ordered by Predicted Cell Type)",
  column_title_side = "bottom",
  row_title = "UURNA Predicted Cell Types",
  row_names_gp = grid::gpar(fontsize = 10),
  column_names_gp = grid::gpar(fontsize = 8),
  top_annotation = ComplexHeatmap::HeatmapAnnotation(
    Max_Label = max_labels,
    col = list(Max_Label = label_colors),
    show_legend = FALSE
  ),
  rect_gp = grid::gpar(col = "black", lwd = 0.5)
)

out_dir <- dirname(opt$output_pdf)
if (nzchar(out_dir) && !dir.exists(out_dir)) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
}

grDevices::pdf(opt$output_pdf, width = opt$width, height = opt$height)
tryCatch(
  ComplexHeatmap::draw(ht),
  finally = grDevices::dev.off()
)
message("Saved correspondence heatmap: ", opt$output_pdf)
