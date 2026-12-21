#!/usr/bin/env Rscript

# =============================================================================
# 03_merge_tissue_seurat.R
#
# Stage 3: Merge per-tissue raw Seurat objects across multiple sequencing chips
# or batches. For each target RDS filename, locates matching files across the
# provided input directories and merges them when at least --min-sources
# directories contain that tissue, preserving all cell metadata (including sex
# and mouseID).
# =============================================================================

print_usage <- function() {
  cat(
    paste(
      "Usage: Rscript 03_merge_tissue_seurat.R [options]",
      "",
      "Required options:",
      "  --input-dirs=LIST      Comma-separated input directories containing per-tissue .rds files",
      "  --output-dir=DIR       Output directory for merged <tissue>_raw_merge.rds files",
      "",
      "Optional options:",
      "  --rds-names=LIST       Comma-separated .rds filenames to merge (e.g.,",
      "                         Vasculature_seurat.rds,Large_intestine_seurat.rds).",
      "                         Default: auto-discover all *_seurat.rds across --input-dirs",
      "  --min-sources=INT      Minimum number of matching directories required to merge",
      "                         (default: 2)",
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
    input_dirs = NULL,
    output_dir = NULL,
    rds_names = NULL,
    min_sources = 2L
  )

  value_keys <- c(
    "--input-dirs" = "input_dirs",
    "--output-dir" = "output_dir",
    "--rds-names" = "rds_names",
    "--min-sources" = "min_sources"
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
      if (i == length(args)) {
        stop("Missing value for option: ", arg)
      }
      key <- arg
      i <- i + 1L
      val <- args[i]
    } else {
      stop("Unknown argument: ", arg, " (use --help for usage)")
    }

    if (!key %in% names(value_keys)) {
      stop("Unknown argument: ", key, " (use --help for usage)")
    }

    target <- value_keys[[key]]
    if (target == "min_sources") {
      parsed <- suppressWarnings(as.integer(val))
      if (is.na(parsed) || parsed < 2L) {
        stop("--min-sources must be an integer >= 2, got: ", val)
      }
      opts[[target]] <- parsed
    } else {
      opts[[target]] <- val
    }
    i <- i + 1L
  }

  opts
}

split_csv_arg <- function(x) {
  vals <- trimws(unlist(strsplit(x, ",", fixed = TRUE), use.names = FALSE))
  vals[nzchar(vals)]
}

# Reconstruct an Assay5 Seurat object in memory if serialized colnames are empty,
# without modifying the original RDS file on disk.
restore_seurat_object <- function(object) {
  if (length(colnames(object)) > 0L) {
    return(object)
  }

  old_metadata <- object@meta.data
  assay <- object@assays[[object@active.assay]]
  counts <- slot(assay, "layers")[["counts"]]
  rownames(counts) <- rownames(slot(assay, "features"))
  colnames(counts) <- rownames(slot(assay, "cells"))

  old_ident <- object@active.ident
  project_name <- as.character(object@meta.data$orig.ident[1L])

  object <- CreateSeuratObject(
    counts = counts,
    project = project_name
  )

  object@meta.data <- old_metadata[colnames(object), , drop = FALSE]
  Idents(object) <- old_ident[colnames(object)]

  object
}

main <- function() {
  opts <- parse_cli_args(commandArgs(trailingOnly = TRUE))
  if (opts$help) {
    print_usage()
    return(invisible(NULL))
  }

  if (is.null(opts$input_dirs) || !nzchar(opts$input_dirs) ||
      is.null(opts$output_dir) || !nzchar(opts$output_dir)) {
    stop("Both --input-dirs and --output-dir are required (use --help for usage).")
  }

  input_dirs <- split_csv_arg(opts$input_dirs)
  if (length(input_dirs) < 2L) {
    stop("--input-dirs must specify at least 2 directories.")
  }

  missing_dirs <- input_dirs[!dir.exists(input_dirs)]
  if (length(missing_dirs) > 0L) {
    stop("Input directory does not exist:\n", paste(missing_dirs, collapse = "\n"))
  }

  if (!requireNamespace("Seurat", quietly = TRUE)) {
    stop("Required R package not installed: Seurat")
  }

  suppressPackageStartupMessages({
    library(Seurat)
  })
  options(stringsAsFactors = FALSE)

  dir.create(opts$output_dir, recursive = TRUE, showWarnings = FALSE)

  if (!is.null(opts$rds_names) && nzchar(opts$rds_names)) {
    all_rds_names <- unique(split_csv_arg(opts$rds_names))
  } else {
    discovered <- unlist(
      lapply(input_dirs, list.files, pattern = "_seurat\\.rds$", full.names = FALSE),
      use.names = FALSE
    )
    all_rds_names <- sort(unique(discovered))
  }

  if (length(all_rds_names) == 0L) {
    stop("No .rds filenames specified or discovered in --input-dirs.")
  }

  for (rds_name in all_rds_names) {
    candidate_files <- file.path(input_dirs, rds_name)
    matching_input_ids <- which(file.exists(candidate_files))

    if (length(matching_input_ids) < opts$min_sources) {
      message(
        "Skipping ",
        rds_name,
        ": found ",
        length(matching_input_ids),
        " file(s) (minimum required: ",
        opts$min_sources,
        ")"
      )
      next
    }

    input_files <- candidate_files[matching_input_ids]
    source_ids <- make.unique(
      basename(input_dirs[matching_input_ids]),
      sep = "_"
    )

    message("Merging: ", rds_name)
    print(input_files)

    seurat_objects <- lapply(input_files, function(input_file) {
      restore_seurat_object(readRDS(input_file))
    })

    merged_seurat <- merge(
      x = seurat_objects[[1L]],
      y = seurat_objects[-1L],
      add.cell.ids = source_ids,
      project = tools::file_path_sans_ext(rds_name)
    )

    tissue_label <- tools::file_path_sans_ext(rds_name)
    tissue_label <- sub("_seurat$", "", tissue_label)

    output_file <- file.path(
      opts$output_dir,
      paste0(tissue_label, "_raw_merge.rds")
    )

    saveRDS(merged_seurat, file = output_file)

    print(data.frame(
      rds_name = rds_name,
      n_input_objects = length(seurat_objects),
      n_cells = ncol(merged_seurat),
      n_genes = nrow(merged_seurat),
      n_metadata_columns = ncol(merged_seurat@meta.data),
      output_file = output_file
    ))

    rm(seurat_objects, merged_seurat)
    gc()
  }

  message("Tissue Seurat merge complete.")
}

main()
