#!/usr/bin/env Rscript

# =============================================================================
# 07_add_main_celltype.R
#
# Stage 7: Map fine-grained cell-type annotations (default: celltype_V1) in a
# Seurat RDS object to coarse main_celltype categories from an Excel workbook.
#
# Writes the updated Seurat object to a gzip-compressed temporary RDS file,
# performs full read-back verification of meta.data and every other S4 slot,
# confirms the source file was not modified concurrently, preserves file
# permissions, and atomically replaces the target RDS file.
# =============================================================================

options(stringsAsFactors = FALSE)

print_usage <- function() {
  cat(
    paste(
      "Usage:",
      "  Rscript 07_add_main_celltype.R --rna-rds=FILE --mapping-xlsx=FILE [options]",
      "  Rscript 07_add_main_celltype.R <RNA_RDS> <MAPPING_XLSX>",
      "",
      "Required inputs (named flags or positional arguments):",
      "  --rna-rds=FILE               Input Seurat RDS file containing celltype_V1 metadata",
      "  --mapping-xlsx=FILE          Excel workbook containing cell-type mapping sheet",
      "",
      "Optional options:",
      "  --output-rds=FILE            Output RDS path (default: atomic in-place update of --rna-rds)",
      "  --sheet=NAME                 Worksheet name in mapping workbook (default: celltype_mapping)",
      "  --source-col=NAME            Source metadata column in Seurat object (default: celltype_V1)",
      "  --mapping-source-col=NAME    Source label column in mapping sheet (default: celltype_v1)",
      "  --mapping-target-col=NAME    Target label column in mapping sheet (default: main_celltype)",
      "  --target-col=NAME            Target metadata column written to Seurat object (default: main_celltype)",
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
    rna_rds = NULL,
    mapping_xlsx = NULL,
    output_rds = NULL,
    sheet = "celltype_mapping",
    source_col = "celltype_V1",
    mapping_source_col = "celltype_v1",
    mapping_target_col = "main_celltype",
    target_col = "main_celltype"
  )

  value_keys <- c(
    "--rna-rds" = "rna_rds",
    "--mapping-xlsx" = "mapping_xlsx",
    "--output-rds" = "output_rds",
    "--sheet" = "sheet",
    "--source-col" = "source_col",
    "--mapping-source-col" = "mapping_source_col",
    "--mapping-target-col" = "mapping_target_col",
    "--target-col" = "target_col"
  )

  positional <- character()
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
      if (!key %in% names(value_keys)) {
        stop("Unknown argument: ", key, " (use --help for usage)")
      }
      opts[[value_keys[[key]]]] <- val
    } else if (arg %in% names(value_keys)) {
      if (i == length(args)) {
        stop("Missing value for option: ", arg)
      }
      i <- i + 1L
      opts[[value_keys[[arg]]]] <- args[i]
    } else if (startsWith(arg, "-")) {
      stop("Unknown argument: ", arg, " (use --help for usage)")
    } else {
      positional <- c(positional, arg)
    }
    i <- i + 1L
  }

  if (length(positional) > 2L) {
    stop("At most two positional arguments are accepted: <RNA_RDS> <MAPPING_XLSX>.")
  }
  if (length(positional) >= 1L && is.null(opts$rna_rds)) {
    opts$rna_rds <- positional[1L]
  }
  if (length(positional) >= 2L && is.null(opts$mapping_xlsx)) {
    opts$mapping_xlsx <- positional[2L]
  }

  opts
}

main <- function() {
  opts <- parse_cli_args(commandArgs(trailingOnly = TRUE))
  if (opts$help) {
    print_usage()
    return(invisible(NULL))
  }

  if (is.null(opts$rna_rds) || !nzchar(opts$rna_rds) ||
      is.null(opts$mapping_xlsx) || !nzchar(opts$mapping_xlsx)) {
    stop("Both --rna-rds and --mapping-xlsx are required (use --help for usage).")
  }

  rna_path <- opts$rna_rds
  mapping_path <- opts$mapping_xlsx
  out_path <- if (!is.null(opts$output_rds) && nzchar(opts$output_rds)) opts$output_rds else rna_path
  in_place <- identical(
    normalizePath(rna_path, mustWork = FALSE),
    normalizePath(out_path, mustWork = FALSE)
  )

  stopifnot(file.exists(rna_path), file.exists(mapping_path))

  for (pkg in c("SeuratObject", "openxlsx")) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
      stop("Required R package not installed: ", pkg)
    }
  }

  mapping <- openxlsx::read.xlsx(mapping_path, sheet = opts$sheet)
  required <- c(opts$mapping_source_col, opts$mapping_target_col)
  if (!all(required %in% names(mapping))) {
    stop(
      "Mapping sheet '", opts$sheet, "' is missing required column(s): ",
      paste(setdiff(required, names(mapping)), collapse = ", ")
    )
  }

  src_keys <- mapping[[opts$mapping_source_col]]
  tgt_vals <- mapping[[opts$mapping_target_col]]
  if (anyNA(src_keys) || anyDuplicated(src_keys) ||
      anyNA(tgt_vals) || any(!nzchar(as.character(tgt_vals)))) {
    stop("Mapping sheet contains NA, empty target values, or duplicate source labels.")
  }

  original_info <- file.info(rna_path)
  message(format(Sys.time()), " Reading Seurat RDS: ", rna_path)
  obj <- readRDS(rna_path)
  if (!inherits(obj, "Seurat")) {
    stop("Input RDS is not a Seurat object.")
  }

  metadata <- obj@meta.data
  if (!opts$source_col %in% names(metadata)) {
    stop("Metadata column not found in Seurat object: ", opts$source_col)
  }

  idx <- match(as.character(metadata[[opts$source_col]]), as.character(src_keys))
  if (anyNA(idx)) {
    unmapped <- unique(as.character(metadata[[opts$source_col]])[is.na(idx)])
    stop(
      "Cell label(s) not covered by mapping table: ",
      paste(head(unmapped, 20L), collapse = ", ")
    )
  }

  values <- as.character(tgt_vals[idx])
  if (in_place &&
      opts$target_col %in% names(metadata) &&
      identical(as.character(metadata[[opts$target_col]]), values)) {
    message(opts$target_col, " already matches the mapping table exactly; no rewrite needed.")
    return(invisible(NULL))
  }

  obj@meta.data[[opts$target_col]] <- values
  stopifnot(identical(rownames(obj@meta.data), colnames(obj)), !anyNA(values))
  message(
    "Mapped ", nrow(metadata), " cells: ",
    length(unique(metadata[[opts$source_col]])), " source labels -> ",
    length(unique(values)), " ", opts$target_col, " categories."
  )

  dir.create(dirname(out_path), recursive = TRUE, showWarnings = FALSE)
  tmp <- tempfile(pattern = ".UURNA_main_celltype_", tmpdir = dirname(out_path), fileext = ".rds.tmp")
  on.exit(if (file.exists(tmp)) unlink(tmp), add = TRUE)

  message(format(Sys.time()), " Writing temporary gzip-compressed RDS...")
  saveRDS(obj, tmp, compress = "gzip")

  message(format(Sys.time()), " Performing full read-back verification...")
  check <- readRDS(tmp)
  stopifnot(identical(check@meta.data, obj@meta.data))
  unchanged_slots <- setdiff(slotNames(obj), "meta.data")
  for (nm in unchanged_slots) {
    if (!identical(slot(check, nm), slot(obj, nm))) {
      stop("Slot mismatch after read-back verification: ", nm)
    }
  }

  if (in_place) {
    # Guard against overwriting concurrent modifications made while processing.
    current_info <- file.info(rna_path)
    if (!identical(original_info$size, current_info$size) ||
        !identical(original_info$mtime, current_info$mtime)) {
      stop("Source RDS changed on disk during processing; aborting replacement.")
    }
    Sys.chmod(tmp, mode = original_info$mode)
  }

  if (!file.rename(tmp, out_path)) {
    stop("Temporary RDS verified, but atomic rename failed: ", out_path)
  }
  message(format(Sys.time()), " Updated: ", out_path)
  message(
    "Verification passed: all metadata columns other than '",
    opts$target_col,
    "' and all other S4 slots are identical."
  )
}

main()
