#!/usr/bin/env Rscript

# =============================================================================
# 06_standardize_tissues.R
#
# Stage 6: Standardize tissue labels across the three source-level filtered
# count Seurat objects (UURNA_L, UURNA_W, UURNA_Y) and their merged reference
# Seurat object according to the cross-batch tissue naming standard.
#
# All four updated objects are staged to temporary files and verified in full
# (expression matrices, metadata, cell names, identities, cross-object metadata
# consistency, and read-back equality) before any original file is atomically
# replaced.
# =============================================================================

print_usage <- function() {
  cat(
    paste(
      "Usage: Rscript 06_standardize_tissues.R [options]",
      "",
      "Required options:",
      "  --root-dir=DIR           Atlas root directory containing:",
      "                             UURNA_<S>/UURNA_<S>_filtered_counts.rds (for S in --sources)",
      "                             UURNA_merge/UURNA_reference_filtered_counts.rds",
      "",
      "Optional options:",
      "  --sources=LIST           Comma-separated source codes (default: L,W,Y)",
      "  --reference-rds=FILE     Override merged reference RDS path",
      "                           (default: <root-dir>/UURNA_merge/UURNA_reference_filtered_counts.rds)",
      "  --standard-doc=FILE      Path to tissue_naming_standard.md recorded in @misc$tissue_naming",
      "                           (default: tissue_naming_standard.md alongside this script)",
      "  --compressor=MODE        RDS compression: pigz or gzip (default: pigz)",
      "  --threads=INT            Threads for pigz compression (default: 8)",
      "  -h, --help               Show this help message and exit",
      sep = "\n"
    ),
    "\n",
    sep = ""
  )
}

get_script_dir <- function() {
  full_args <- commandArgs(trailingOnly = FALSE)
  file_arg <- full_args[startsWith(full_args, "--file=")]
  if (length(file_arg) > 0L) {
    return(dirname(normalizePath(substring(file_arg[1L], 8L), mustWork = FALSE)))
  }
  getwd()
}

parse_cli_args <- function(args) {
  opts <- list(
    help = FALSE,
    root_dir = NULL,
    sources = "L,W,Y",
    reference_rds = NULL,
    standard_doc = NULL,
    compressor = "pigz",
    threads = 8L
  )

  value_keys <- c(
    "--root-dir" = "root_dir",
    "--sources" = "sources",
    "--reference-rds" = "reference_rds",
    "--standard-doc" = "standard_doc",
    "--compressor" = "compressor",
    "--threads" = "threads"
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
    if (target == "threads") {
      parsed <- suppressWarnings(as.integer(val))
      if (is.na(parsed) || parsed < 1L) stop("Invalid --threads value: ", val)
      opts[[target]] <- parsed
    } else {
      opts[[target]] <- val
    }
    i <- i + 1L
  }

  opts
}

main <- function() {
  opts <- parse_cli_args(commandArgs(trailingOnly = TRUE))
  if (opts$help) {
    print_usage()
    return(invisible(NULL))
  }

  if (is.null(opts$root_dir) || !nzchar(opts$root_dir)) {
    stop("--root-dir is required (use --help for usage).")
  }
  if (!opts$compressor %in% c("pigz", "gzip")) {
    stop("--compressor must be 'pigz' or 'gzip', got: ", opts$compressor)
  }

  Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1")

  if (!requireNamespace("Seurat", quietly = TRUE)) {
    stop("Required R package not installed: Seurat")
  }
  suppressPackageStartupMessages(library(Seurat))

  root <- normalizePath(opts$root_dir, mustWork = TRUE)
  sources <- trimws(unlist(strsplit(opts$sources, ",", fixed = TRUE), use.names = FALSE))
  sources <- sources[nzchar(sources)]
  stopifnot(length(sources) > 0L)

  reference_path <- if (!is.null(opts$reference_rds) && nzchar(opts$reference_rds)) {
    opts$reference_rds
  } else {
    file.path(root, "UURNA_merge", "UURNA_reference_filtered_counts.rds")
  }

  paths <- c(
    setNames(
      file.path(root, paste0("UURNA_", sources), paste0("UURNA_", sources, "_filtered_counts.rds")),
      sources
    ),
    reference = reference_path
  )

  rule <- if (!is.null(opts$standard_doc) && nzchar(opts$standard_doc)) {
    opts$standard_doc
  } else {
    file.path(get_script_dir(), "tissue_naming_standard.md")
  }

  stopifnot(all(file.exists(paths)), file.exists(rule))
  if (opts$compressor == "pigz") {
    stopifnot(nzchar(Sys.which("pigz")))
  }

  original_info <- file.info(paths)[, c("size", "mtime")]

  # Explicit aliases defined in tissue_naming_standard.md, including UURNA_W's Lymph alias.
  aliases <- c(
    "Adrenal gland" = "AdrenalGland",
    Adrenal = "AdrenalGland",
    Aorta = "Vasculature",
    Brainstem = "BrainStem",
    Colon = "LargeIntestine",
    Large_intestine = "LargeIntestine",
    Hypothalamus = "Diencephalon",
    "Pituitary gland" = "PituitaryGland",
    Pituitary = "PituitaryGland",
    "Spinal cord" = "SpinalCord",
    Spinal_cord = "SpinalCord",
    "Thyroid gland" = "ThyroidGland",
    Thyroid = "ThyroidGland",
    Lymph = "LymphNode",
    Lymph_node = "LymphNode"
  )

  allowed <- c(
    unname(aliases),
    "BAT", "WAT", "Brain", "Heart", "Kidney", "Liver",
    "Ovary", "Lung", "Muscle", "Prostate", "Stomach", "Testis", "Thymus",
    "Cerebellum", "Epididymis", "Telencephalon"
  )

  standard <- function(v) {
    v <- as.character(v)
    k <- !is.na(v) & v %in% names(aliases)
    v[k] <- unname(aliases[v[k]])
    v
  }

  # Map complete tissue and <source>_<tissue> labels; leave raw sample IDs and paths intact.
  labels <- c(
    aliases,
    unlist(lapply(sources, function(s) {
      setNames(paste0(s, "_", aliases), paste0(s, "_", names(aliases)))
    }))
  )

  map_labels <- function(v) {
    k <- !is.na(v) & v %in% names(labels)
    v[k] <- unname(labels[v[k]])
    v
  }

  update_misc <- function(z) {
    if (is.factor(z)) {
      levels(z) <- map_labels(levels(z))
      return(z)
    }
    if (is.character(z)) return(map_labels(z))
    if (is.data.frame(z)) {
      for (field in names(z)) z[[field]] <- update_misc(z[[field]])
      return(z)
    }
    if (is.list(z) && !isS4(z)) {
      z <- lapply(z, update_misc)
      if (!is.null(names(z))) names(z) <- map_labels(names(z))
    }
    z
  }

  staged <- setNames(rep("", length(paths)), names(paths))
  on.exit(
    for (p in staged[nzchar(staged)]) if (file.exists(p)) unlink(p),
    add = TRUE
  )

  source_metadata <- list()
  comp_label <- if (opts$compressor == "pigz") {
    paste0("pigz -p ", opts$threads, " -1")
  } else {
    "gzip"
  }
  message(
    "Started: ", Sys.time(),
    "; Seurat ", packageVersion("Seurat"),
    "; SeuratObject ", packageVersion("SeuratObject"),
    "; ", comp_label
  )

  for (key in names(paths)) {
    path <- paths[[key]]
    message("Reading ", key, ": ", Sys.time())
    x <- readRDS(path)
    stopifnot(inherits(x, "Seurat"), validObject(x), identical(names(x@assays), "RNA"))

    old_md <- x@meta.data
    old_ids <- colnames(x)
    old_tissue <- as.character(old_md$tissue)
    source <- as.character(old_md$source)

    stopifnot(
      !anyNA(old_tissue),
      !anyNA(source),
      all(source %in% sources),
      identical(rownames(old_md), old_ids),
      identical(as.character(old_md$orig.ident), paste(source, old_tissue, sep = "_"))
    )
    if (key != "reference") stopifnot(all(source == key))

    new_tissue <- standard(old_tissue)
    stopifnot(all(new_tissue %in% allowed))

    old_prefix <- paste0(source, "_", old_tissue, "_")
    stopifnot(all(startsWith(old_ids, old_prefix)))
    new_ids <- paste0(
      source, "_", new_tissue, "_",
      substring(old_ids, nchar(old_prefix) + 1L)
    )
    stopifnot(!anyDuplicated(new_ids))

    tbl <- table(source, old_tissue, new_tissue)
    print(as.data.frame(tbl)[as.vector(tbl) > 0, ])

    # Retain references to assay matrices for exact before/after verification.
    matrices <- lapply(c("counts", "data", "scale.data"), function(s) slot(x[["RNA"]], s))
    names(matrices) <- c("counts", "data", "scale.data")

    old_ident <- Idents(x)
    message("Identity labels before update: ", paste(head(levels(old_ident), 25L), collapse = ", "))

    x <- RenameCells(x, new.names = new_ids)
    x$tissue <- new_tissue
    x$orig.ident <- paste(source, new_tissue, sep = "_")
    if ("tissue_original" %in% names(x@meta.data)) x[["tissue_original"]] <- NULL
    if ("tissue_standard" %in% names(x@meta.data)) x$tissue_standard <- new_tissue

    expected_ident <- old_ident
    names(expected_ident) <- new_ids
    levels(expected_ident) <- map_labels(levels(expected_ident))
    Idents(x) <- expected_ident

    x@misc <- update_misc(x@misc)
    if (!is.null(x@misc$merge)) x@misc$merge$cell_names_preserved <- FALSE
    x@misc$tissue_naming <- list(
      standard = basename(rule),
      updated = as.character(Sys.time()),
      fields = c("tissue", "orig.ident", "cell names", "identity labels", "misc tissue labels"),
      tissue_original_stored = FALSE,
      counts_unchanged = TRUE
    )

    stopifnot(
      validObject(x),
      identical(colnames(x), new_ids),
      identical(rownames(x@meta.data), new_ids),
      identical(names(Idents(x)), new_ids),
      identical(as.character(Idents(x)), as.character(expected_ident))
    )

    # Confirm only tissue-naming metadata columns changed.
    untouched <- setdiff(names(old_md), c("tissue", "orig.ident", "tissue_original", "tissue_standard"))
    for (field in untouched) {
      stopifnot(identical(x@meta.data[[field]], old_md[[field]]))
    }

    for (s in names(matrices)) {
      before <- matrices[[s]]
      after <- slot(x[["RNA"]], s)
      stopifnot(identical(dim(before), dim(after)), identical(rownames(before), rownames(after)))
      if (inherits(before, "sparseMatrix")) {
        stopifnot(
          identical(before@x, after@x),
          identical(before@i, after@i),
          identical(before@p, after@p)
        )
      } else {
        stopifnot(identical(unname(before), unname(after)))
      }
      if (ncol(after)) stopifnot(identical(colnames(after), new_ids))
    }

    if (key != "reference") {
      source_metadata[[key]] <- x@meta.data
    } else {
      expected_ids <- unlist(lapply(source_metadata, rownames), use.names = FALSE)
      stopifnot(identical(colnames(x), expected_ids))
      for (md in source_metadata) {
        for (field in names(md)) {
          stopifnot(identical(
            as.character(x@meta.data[rownames(md), field]),
            as.character(md[[field]])
          ))
        }
      }
      message("Reference metadata matches all standardized source objects.")
    }

    message(
      "Counts, data, scale.data, metadata, and cell references verified: ",
      key, "; ", nrow(x), " genes x ", ncol(x), " cells"
    )

    rm(matrices, before, after, old_md, old_ident, expected_ident)
    invisible(gc())

    tmp <- tempfile(paste0(".tissue_", key, "_"), tmpdir = dirname(path), fileext = ".rds")
    staged[[key]] <- tmp
    message("Saving staged ", key, ": ", Sys.time())
    if (opts$compressor == "pigz") {
      con <- pipe(paste("pigz -p", opts$threads, "-1 >", shQuote(tmp)), open = "wb")
      tryCatch(saveRDS(x, con), finally = close(con))
    } else {
      saveRDS(x, tmp, compress = "gzip")
    }

    message("Read-back validation ", key, ": ", Sys.time())
    check <- readRDS(tmp)
    stopifnot(validObject(check), identical(check, x))
    message("Staged and verified ", key, ": ", file.info(tmp)$size, " bytes")

    rm(x, check)
    invisible(gc())
  }

  # All staged objects verified; check originals were not modified concurrently.
  stopifnot(identical(file.info(paths)[, c("size", "mtime")], original_info))
  message("All objects verified; replacing originals: ", Sys.time())
  for (key in names(paths)) {
    if (!file.rename(staged[[key]], paths[[key]])) {
      stop("Cannot replace original file: ", paths[[key]])
    }
    staged[[key]] <- ""
    message("Updated: ", paths[[key]])
  }

  message("Finished: ", Sys.time())
}

main()
