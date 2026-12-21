#!/usr/bin/env Rscript

# =============================================================================
# 09_export_rds_to_h5.R
#
# Stage 9: Export a Seurat v5 (Assay5) RDS object's sparse RNA counts layer to
# CSC HDF5 (_counts_csc.h5) along with cell_metadata.csv and genes.txt for
# downstream AnnData (.h5ad) conversion by 10_h5_to_h5ad.py.
# =============================================================================

print_usage <- function() {
  cat(
    paste(
      "Usage: Rscript 09_export_rds_to_h5.R --input-rds=FILE [options]",
      "",
      "Required options:",
      "  --input-rds=FILE       Input Seurat v5 RDS file",
      "",
      "Optional options:",
      "  --output-dir=DIR       Directory for default output files (default: dirname(--input-rds))",
      "  --h5-out=FILE          Output CSC HDF5 file (default: <output-dir>/_counts_csc.h5)",
      "  --meta-out=FILE        Output cell metadata CSV (default: <output-dir>/cell_metadata.csv)",
      "  --genes-out=FILE       Output gene list text file (default: <output-dir>/genes.txt)",
      "  --assay=NAME           Seurat assay name (default: RNA)",
      "  --layer=NAME           Assay5 layer name to export (default: counts)",
      "  -h, --help             Show this help message and exit",
      sep = "\n"
    ),
    "\n",
    sep = ""
  )
}

parse_cli_args <- function(args) {
  opts <- list(
    help = FALSE,
    input_rds = NULL,
    output_dir = NULL,
    h5_out = NULL,
    meta_out = NULL,
    genes_out = NULL,
    assay = "RNA",
    layer = "counts"
  )

  value_keys <- c(
    "--input-rds" = "input_rds",
    "--output-dir" = "output_dir",
    "--h5-out" = "h5_out",
    "--meta-out" = "meta_out",
    "--genes-out" = "genes_out",
    "--assay" = "assay",
    "--layer" = "layer"
  )

  i <- 1L
  while (i <= length(args)) {
    arg <- args[i]
    if (arg %in% c("-h", "--help")) {
      opts$help <- TRUE
      return(opts)
    }

    if (grepl("^--[^=]+=", arg)) {
      key <- sub("=.*$", "", arg)
      val <- sub("^--[^=]+=", "", arg)
    } else if (arg %in% names(value_keys)) {
      if (i == length(args)) stop("Missing value for option: ", arg)
      key <- arg
      i <- i + 1L
      val <- args[i]
    } else {
      stop("Unknown argument: ", arg, " (use --help for usage)")
    }

    if (!key %in% names(value_keys)) {
      stop("Unknown argument: ", key, " (use --help for usage)")
    }

    opts[[value_keys[[key]]]] <- val
    i <- i + 1L
  }

  opts
}

logmap_names <- function(x, axis = 1L) {
  dn <- tryCatch(dimnames(x), error = function(e) NULL)
  if (!is.null(dn) && length(dn[[axis]])) return(as.character(dn[[axis]]))
  data <- tryCatch(x@.Data, error = function(e) attr(x, ".Data"))
  dn <- tryCatch(dimnames(data), error = function(e) NULL)
  if (!is.null(dn) && length(dn[[axis]])) return(as.character(dn[[axis]]))
  character(0L)
}

main <- function() {
  opts <- parse_cli_args(commandArgs(trailingOnly = TRUE))
  if (opts$help) {
    print_usage()
    return(invisible(NULL))
  }

  if (is.null(opts$input_rds) || !nzchar(opts$input_rds)) {
    stop("--input-rds is required (use --help for usage).")
  }
  if (!file.exists(opts$input_rds)) {
    stop("Input RDS file does not exist: ", opts$input_rds)
  }

  for (pkg in c("Matrix", "hdf5r")) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
      stop("Required R package not installed: ", pkg)
    }
  }

  suppressPackageStartupMessages({
    library(Matrix)
    library(hdf5r)
  })

  out_dir <- if (!is.null(opts$output_dir) && nzchar(opts$output_dir)) {
    opts$output_dir
  } else {
    dirname(opts$input_rds)
  }
  h5_path <- if (!is.null(opts$h5_out) && nzchar(opts$h5_out)) opts$h5_out else file.path(out_dir, "_counts_csc.h5")
  meta_path <- if (!is.null(opts$meta_out) && nzchar(opts$meta_out)) opts$meta_out else file.path(out_dir, "cell_metadata.csv")
  gene_path <- if (!is.null(opts$genes_out) && nzchar(opts$genes_out)) opts$genes_out else file.path(out_dir, "genes.txt")

  for (p in c(h5_path, meta_path, gene_path)) {
    dir.create(dirname(p), recursive = TRUE, showWarnings = FALSE)
  }

  message(format(Sys.time()), " Reading RDS: ", opts$input_rds)
  obj <- readRDS(opts$input_rds)
  rna <- obj@assays[[opts$assay]]
  if (is.null(rna)) {
    stop("Assay not found in Seurat object: ", opts$assay)
  }

  layers <- attr(rna, "layers")
  counts <- if (!is.null(layers)) layers[[opts$layer]] else NULL
  if (is.null(counts) && opts$layer == "counts") {
    counts <- tryCatch(attr(rna, "counts"), error = function(e) NULL)
  }
  if (is.null(counts)) {
    stop("No '", opts$layer, "' layer found in assay '", opts$assay, "'.")
  }

  genes <- logmap_names(attr(rna, "features"), 1L)
  cells <- logmap_names(attr(rna, "cells"), 1L)
  if (!length(genes)) genes <- rownames(counts)
  if (!length(cells)) cells <- colnames(counts)
  if (length(genes) != nrow(counts) || length(cells) != ncol(counts)) {
    stop("Gene/cell names do not match counts matrix dimensions.")
  }

  meta <- obj@meta.data
  if (!identical(rownames(meta), cells)) {
    meta <- meta[cells, , drop = FALSE]
  }
  meta$cell_barcode <- rownames(meta)
  write.csv(meta, meta_path, row.names = FALSE)
  writeLines(genes, gene_path)

  if (file.exists(h5_path)) file.remove(h5_path)
  message(format(Sys.time()), " Writing CSC HDF5: ", h5_path)
  h5 <- H5File$new(h5_path, mode = "w")
  on.exit(try(h5$close_all(), silent = TRUE), add = TRUE)

  h5[["shape"]] <- as.integer(c(nrow(counts), ncol(counts)))
  h5[["i"]] <- as.integer(counts@i)
  h5[["p"]] <- as.numeric(counts@p)
  h5[["x"]] <- as.numeric(counts@x)
  h5[["genes"]] <- genes
  h5[["cells"]] <- cells
  h5$close_all()

  message("Export complete.")
  message("  HDF5:     ", h5_path)
  message("  Metadata: ", meta_path)
  message("  Genes:    ", gene_path)
}

main()
