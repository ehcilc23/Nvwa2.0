#!/usr/bin/env Rscript

# =============================================================================
# 02_create_seurat_objects.R
#
# Stage 2: Construct per-tissue raw Seurat objects from UURNA-seq DGE matrices.
# Runs after 01_dge_qc.R:
#   - Uses cell_qc_with_tissue.tsv to define candidate barcodes per tissue.
#   - Uses cell_qc_pass.tsv to annotate each barcode with pass_qc.
#   - Attaches mouseID and sex metadata from the RT barcode tissue map.
#   - Saves one raw Seurat object per tissue (skipping unmapped "other") and a
#     summary table; does not perform normalization, PCA, UMAP, or clustering.
# =============================================================================

print_usage <- function() {
  cat(
    paste(
      "Usage: Rscript 02_create_seurat_objects.R [options]",
      "",
      "Required options:",
      "  --dge-dir=DIR                Directory containing <library_id>_dge.txt.gz",
      "  --analysis-dir=DIR           Analysis directory from step 01 (contains tables/,",
      "                               and receives raw_seurat_objects/)",
      "  --tissue-map-file=FILE       TSV with required columns: tissue, bc_index, mouseID, sex",
      "",
      "Optional options:",
      "  --table-dir=DIR              Directory for QC tables (default: <analysis-dir>/tables)",
      "  --seurat-dir=DIR             Output directory for per-tissue RDS files",
      "                               (default: <analysis-dir>/raw_seurat_objects)",
      "  --cell-qc-files=LIST         Comma-separated cell_qc_with_tissue.tsv paths",
      "                               (default: <table-dir>/cell_qc_with_tissue.tsv)",
      "  --cell-qc-pass-files=LIST    Comma-separated cell_qc_pass.tsv paths",
      "                               (default: <table-dir>/cell_qc_pass.tsv)",
      "  --tissues=LIST               Comma-separated subset of tissues to build",
      "                               (default: all non-'other' tissues)",
      "  -h, --help                   Show this help message and exit",
      sep = "\n"
    ),
    "\n",
    sep = ""
  )
}

parse_cli_args <- function(args) {
  opts <- list(
    help = FALSE,
    dge_dir = NULL,
    analysis_dir = NULL,
    table_dir = NULL,
    seurat_dir = NULL,
    cell_qc_files = NULL,
    cell_qc_pass_files = NULL,
    tissue_map_file = NULL,
    tissues = NULL
  )

  value_keys <- c(
    "--dge-dir" = "dge_dir",
    "--analysis-dir" = "analysis_dir",
    "--table-dir" = "table_dir",
    "--seurat-dir" = "seurat_dir",
    "--cell-qc-files" = "cell_qc_files",
    "--cell-qc-pass-files" = "cell_qc_pass_files",
    "--tissue-map-file" = "tissue_map_file",
    "--tissues" = "tissues"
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

    opts[[value_keys[[key]]]] <- val
    i <- i + 1L
  }

  opts
}

split_csv_arg <- function(x) {
  vals <- trimws(unlist(strsplit(x, ",", fixed = TRUE), use.names = FALSE))
  vals[nzchar(vals)]
}

format_count <- function(x) {
  format(x, big.mark = ",", scientific = FALSE)
}

safe_file_label <- function(x) {
  x <- gsub("[^A-Za-z0-9._-]+", "_", x)
  x <- gsub("_+", "_", x)
  gsub("^_|_$", "", x)
}

read_dge_columns <- function(dge_file, cell_table) {
  requested_barcodes <- cell_table$CELL_BARCODE
  requested_cell_ids <- cell_table$cell_id

  dge_header <- names(fread(dge_file, nrows = 0L))
  missing_barcodes <- setdiff(requested_barcodes, dge_header)
  if (length(missing_barcodes) > 0L) {
    stop(
      "Requested barcode(s) not found in ",
      basename(dge_file),
      ":\n",
      paste(head(missing_barcodes, 20L), collapse = "\n")
    )
  }

  dge_data <- fread(dge_file, select = c("GENE", requested_barcodes))
  setcolorder(dge_data, c("GENE", requested_barcodes))

  gene_names <- make.unique(as.character(dge_data$GENE))
  count_data <- as.matrix(dge_data[, ..requested_barcodes])
  storage.mode(count_data) <- "integer"
  rownames(count_data) <- gene_names
  colnames(count_data) <- requested_cell_ids

  Matrix(count_data, sparse = TRUE)
}

align_sparse_matrix <- function(count_matrix, target_genes) {
  output <- Matrix(
    0,
    nrow = length(target_genes),
    ncol = ncol(count_matrix),
    sparse = TRUE
  )
  rownames(output) <- target_genes
  colnames(output) <- colnames(count_matrix)

  matched_rows <- match(rownames(count_matrix), target_genes)
  output[matched_rows, ] <- count_matrix
  output
}

main <- function() {
  opts <- parse_cli_args(commandArgs(trailingOnly = TRUE))
  if (opts$help) {
    print_usage()
    return(invisible(NULL))
  }

  required_opts <- c("dge_dir", "analysis_dir", "tissue_map_file")
  missing_opts <- required_opts[vapply(required_opts, function(k) is.null(opts[[k]]) || !nzchar(opts[[k]]), logical(1))]
  if (length(missing_opts) > 0L) {
    stop(
      "Missing required option(s): ",
      paste(paste0("--", gsub("_", "-", missing_opts)), collapse = ", "),
      " (use --help for usage)"
    )
  }

  table_dir <- if (!is.null(opts$table_dir) && nzchar(opts$table_dir)) {
    opts$table_dir
  } else {
    file.path(opts$analysis_dir, "tables")
  }
  seurat_dir <- if (!is.null(opts$seurat_dir) && nzchar(opts$seurat_dir)) {
    opts$seurat_dir
  } else {
    file.path(opts$analysis_dir, "raw_seurat_objects")
  }

  cell_qc_files <- if (!is.null(opts$cell_qc_files) && nzchar(opts$cell_qc_files)) {
    split_csv_arg(opts$cell_qc_files)
  } else {
    file.path(table_dir, "cell_qc_with_tissue.tsv")
  }
  cell_qc_pass_files <- if (!is.null(opts$cell_qc_pass_files) && nzchar(opts$cell_qc_pass_files)) {
    split_csv_arg(opts$cell_qc_pass_files)
  } else {
    file.path(table_dir, "cell_qc_pass.tsv")
  }

  for (pkg in c("data.table", "Matrix", "Seurat")) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
      stop("Required R package not installed: ", pkg)
    }
  }

  suppressPackageStartupMessages({
    library(data.table)
    library(Matrix)
    library(Seurat)
  })
  options(stringsAsFactors = FALSE)

  dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(seurat_dir, recursive = TRUE, showWarnings = FALSE)

  # 1. Read stage 1 QC tables and tissue metadata -----------------------------
  input_files <- c(cell_qc_files, cell_qc_pass_files, opts$tissue_map_file)
  missing_input_files <- input_files[!file.exists(input_files)]
  if (length(missing_input_files) > 0L) {
    stop("Missing required input file(s):\n", paste(missing_input_files, collapse = "\n"))
  }

  cell_qc <- rbindlist(lapply(cell_qc_files, fread), fill = TRUE)
  cell_qc_pass <- rbindlist(lapply(cell_qc_pass_files, fread), fill = TRUE)

  tissue_map <- fread(
    opts$tissue_map_file,
    sep = "\t",
    header = TRUE,
    colClasses = "character"
  )
  map_needed_cols <- c("tissue", "bc_index", "mouseID", "sex")
  if (!all(map_needed_cols %in% names(tissue_map))) {
    stop(
      "Tissue map file is missing required column(s): ",
      paste(setdiff(map_needed_cols, names(tissue_map)), collapse = ", ")
    )
  }

  tissue_map[, tissue := sub("_[0-9]+$", "", trimws(tissue))]

  tissue_metadata <- tissue_map[
    , {
      index_tokens <- unlist(
        strsplit(gsub("\\s+", "", bc_index), ",", fixed = TRUE),
        use.names = FALSE
      )
      expanded_index <- unlist(lapply(index_tokens, function(token) {
        bounds <- as.integer(unlist(strsplit(token, "[-_]", perl = TRUE)))
        if (length(bounds) == 1L) bounds else seq.int(bounds[1L], bounds[2L])
      }), use.names = FALSE)
      .(bc_index = expanded_index)
    },
    by = .(tissue, mouseID, sex)
  ]
  tissue_metadata <- unique(tissue_metadata)

  if (anyDuplicated(tissue_metadata$bc_index)) {
    stop("Duplicate bc_index mapped to multiple tissues/metadata rows in: ", opts$tissue_map_file)
  }

  cell_qc[, tissue := NULL]
  cell_qc <- merge(
    cell_qc,
    tissue_metadata,
    by = "bc_index",
    all.x = TRUE,
    sort = FALSE
  )
  cell_qc[is.na(tissue) | tissue == "", tissue := "other"]

  unmapped_tissue_metadata <- cell_qc[
    tissue != "other" & (is.na(mouseID) | is.na(sex)),
    unique(tissue)
  ]
  if (length(unmapped_tissue_metadata) > 0L) {
    stop(
      "Failed to resolve mouseID/sex for tissue(s):\n",
      paste(unmapped_tissue_metadata, collapse = "\n")
    )
  }

  needed_cols <- c(
    "library_id",
    "CELL_BARCODE",
    "cell_id",
    "rt_barcode",
    "bc_index",
    "tissue",
    "NUM_GENIC_READS",
    "NUM_TRANSCRIPTS",
    "NUM_GENES",
    "RAW_READS"
  )
  if (!all(needed_cols %in% names(cell_qc))) {
    stop(
      "cell_qc_with_tissue.tsv is missing required column(s): ",
      paste(setdiff(needed_cols, names(cell_qc)), collapse = ", ")
    )
  }
  if (!"cell_id" %in% names(cell_qc_pass)) {
    stop("cell_qc_pass.tsv must contain a 'cell_id' column.")
  }

  cell_qc <- unique(cell_qc, by = "cell_id")
  cell_qc[, pass_qc := cell_id %in% cell_qc_pass$cell_id]
  cell_qc[, tissue := as.character(tissue)]

  dge_files <- file.path(opts$dge_dir, paste0(sort(unique(cell_qc$library_id)), "_dge.txt.gz"))
  missing_dge_files <- dge_files[!file.exists(dge_files)]
  if (length(missing_dge_files) > 0L) {
    stop("Missing DGE matrix file(s):\n", paste(missing_dge_files, collapse = "\n"))
  }

  message("Loaded stage 1 QC tables:")
  print(cell_qc[, .(n_barcodes = .N, n_pass_qc = sum(pass_qc)), by = tissue][order(tissue)])

  # 2. Build one raw Seurat object per tissue ---------------------------------
  tissue_list <- sort(setdiff(unique(cell_qc$tissue), "other"))
  if (!is.null(opts$tissues) && nzchar(opts$tissues)) {
    requested_tissues <- split_csv_arg(opts$tissues)
    tissue_list <- intersect(requested_tissues, unique(cell_qc$tissue))
  }
  if (length(tissue_list) == 0L) {
    stop("No eligible tissues found to create Seurat objects (default skips 'other').")
  }

  seurat_object_summary <- list()

  for (current_tissue in tissue_list) {
    message("Creating Seurat object for tissue: ", current_tissue)

    current_cells <- copy(cell_qc[tissue == current_tissue])
    current_cells <- unique(current_cells, by = "cell_id")
    setorder(current_cells, library_id, CELL_BARCODE)

    tissue_counts <- list()
    tissue_libraries <- sort(unique(current_cells$library_id))

    for (current_library in tissue_libraries) {
      library_cells <- current_cells[library_id == current_library]
      library_cells <- unique(library_cells, by = "CELL_BARCODE")
      setorder(library_cells, CELL_BARCODE)

      dge_file <- file.path(opts$dge_dir, paste0(current_library, "_dge.txt.gz"))
      message(
        "  Reading ",
        current_library,
        ": ",
        format_count(nrow(library_cells)),
        " barcodes"
      )

      tissue_counts[[current_library]] <- read_dge_columns(dge_file, library_cells)
    }

    tissue_genes <- sort(unique(unlist(lapply(tissue_counts, rownames))))
    gene_count_summary <- data.table(
      library_id = names(tissue_counts),
      n_genes = vapply(tissue_counts, nrow, integer(1L))
    )
    message("  Union gene count: ", format_count(length(tissue_genes)))
    print(gene_count_summary)

    tissue_counts <- lapply(tissue_counts, align_sparse_matrix, target_genes = tissue_genes)

    counts_sparse <- do.call(cbind, tissue_counts)
    current_metadata <- as.data.frame(current_cells)
    rownames(current_metadata) <- current_metadata$cell_id
    current_metadata <- current_metadata[colnames(counts_sparse), , drop = FALSE]

    seurat_obj <- CreateSeuratObject(
      counts = counts_sparse,
      project = current_tissue,
      meta.data = current_metadata
    )

    tissue_file_label <- safe_file_label(current_tissue)
    seurat_file <- file.path(seurat_dir, paste0(tissue_file_label, "_seurat.rds"))
    saveRDS(seurat_obj, file = seurat_file)

    seurat_object_summary[[current_tissue]] <- data.table(
      tissue = current_tissue,
      n_cells = ncol(seurat_obj),
      n_genes = nrow(seurat_obj),
      n_libraries = length(tissue_libraries),
      pass_qc_cells = sum(seurat_obj$pass_qc),
      seurat_rds = seurat_file
    )

    rm(tissue_counts, counts_sparse, current_metadata, seurat_obj)
    gc()
  }

  seurat_object_summary <- rbindlist(seurat_object_summary)
  setorder(seurat_object_summary, tissue)

  fwrite(
    seurat_object_summary,
    file = file.path(table_dir, "seurat_object_summary.tsv"),
    sep = "\t",
    quote = FALSE,
    na = "NA"
  )

  message("Per-tissue Seurat object creation complete:")
  print(seurat_object_summary)
  message("Objects directory: ", seurat_dir)
}

main()
