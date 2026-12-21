#!/usr/bin/env Rscript
# Merge QC-passing, doublet-filtered nuclei across tissues into the global mouse
# UUATAC-seq ArchRProject by cropping each sample Arrow file individually.
#
# Each sample Arrow is cropped separately (avoiding ArchR 1.0.2 bare-barcode
# collisions across samples during multi-sample Metadata copying), stripped of
# stray empty-chromosome fragment records, updated with verified doublet and
# tissue metadata, and strictly validated while keeping source Arrows read-only.

DEFAULT_TISSUES <- c(
  "AdrenalGland", "Bladder", "BoneMarrow", "BrainStem", "Cerebellum",
  "Heart", "Hypothalamus", "Kidney", "LargeIntestine", "Liver", "Lung",
  "LymphNode", "Muscle", "Ovary", "Pancreas", "Pituitary", "SmallIntestine",
  "SpinalCord", "Spleen", "Stomach", "Telencephalon", "Thymus", "Uterus"
)

print_usage <- function() {
  cat(
    paste(
      "Usage:",
      "  Rscript 02_build_global_atlas.R --tissue-dir <DIR> --work-dir <DIR> [options]",
      "",
      "Required arguments:",
      "  --tissue-dir DIR          Directory containing per-tissue subdirectories",
      "                            (<tissue>/barcode_use.rds and <tissue>/Proj/projHeme{2,3}.rda)",
      "  --work-dir DIR            Output working directory for cropped Arrow files, merged",
      "                            ArchRProject RDS, manifests, and logs",
      "",
      "Optional arguments:",
      "  --arrow-manifest FILE     Optional TSV mapping sample -> arrow_path (columns: sample,",
      "                            arrow_path, and optional tissue). Overrides Arrow paths stored",
      "                            inside per-tissue ArchR .rda objects.",
      "  --output-rds FILE         Output merged ArchRProject RDS path",
      "                            (default: <work-dir>/Proj/proj_mouseFemale_initial.rds)",
      "  --tissues CSV             Comma-separated list of tissues to merge",
      "                            (default: all 23 mouse atlas tissues)",
      "  --stage2-tissues CSV      Comma-separated tissues using projHeme3.rda instead of",
      "                            projHeme2.rda (default: Heart,Stomach)",
      "  --expected-cells INT      Expected total unique QC-passing nuclei (default: 423179 for",
      "                            full 23-tissue atlas; set 0 to disable exact count check)",
      "  --expected-samples INT    Optional expected total number of sample Arrow files",
      "                            (e.g., 81 for the published 23-tissue atlas)",
      "  --threads INT             Number of ArchR threads (default: 1)",
      "  --seed INT                Random seed (default: 42)",
      "  --check-only              Validate all inputs and exit without cropping",
      "  --validate-only           Validate existing cropped Arrows and merged RDS only",
      "  -h, --help                Show this help message and exit",
      sep = "\n"
    ),
    "\n",
    sep = ""
  )
}

parse_cli_args <- function(args) {
  opts <- list(
    tissue_dir = NULL,
    work_dir = NULL,
    arrow_manifest = NULL,
    output_rds = NULL,
    tissues = DEFAULT_TISSUES,
    tissues_explicit = FALSE,
    stage2_tissues = c("Heart", "Stomach"),
    expected_cells = 423179L,
    expected_cells_explicit = FALSE,
    expected_samples = NULL,
    threads = 1L,
    seed = 42L,
    check_only = FALSE,
    validate_only = FALSE,
    help = FALSE
  )

  i <- 1L
  n <- length(args)
  while (i <= n) {
    arg <- args[i]
    if (arg %in% c("-h", "--help")) {
      opts$help <- TRUE
      return(opts)
    } else if (arg == "--check-only") {
      opts$check_only <- TRUE
      i <- i + 1L
      next
    } else if (arg == "--validate-only") {
      opts$validate_only <- TRUE
      i <- i + 1L
      next
    }

    if (grepl("^--[^=]+=", arg)) {
      key <- sub("=.*$", "", arg)
      val <- sub("^[^=]+=", "", arg)
      i <- i + 1L
    } else if (startsWith(arg, "--")) {
      key <- arg
      if (i + 1L > n) stop("Missing value for option: ", key, call. = FALSE)
      val <- args[i + 1L]
      i <- i + 2L
    } else {
      stop("Unexpected positional argument: ", arg, call. = FALSE)
    }

    if (key == "--tissue-dir") {
      opts$tissue_dir <- val
    } else if (key == "--work-dir") {
      opts$work_dir <- val
    } else if (key == "--arrow-manifest") {
      opts$arrow_manifest <- val
    } else if (key == "--output-rds") {
      opts$output_rds <- val
    } else if (key == "--tissues") {
      opts$tissues <- trimws(unlist(strsplit(val, ",", fixed = TRUE)))
      opts$tissues <- opts$tissues[nzchar(opts$tissues)]
      opts$tissues_explicit <- TRUE
    } else if (key == "--stage2-tissues") {
      opts$stage2_tissues <- trimws(unlist(strsplit(val, ",", fixed = TRUE)))
      opts$stage2_tissues <- opts$stage2_tissues[nzchar(opts$stage2_tissues)]
    } else if (key == "--expected-cells") {
      opts$expected_cells <- suppressWarnings(as.integer(val))
      opts$expected_cells_explicit <- TRUE
    } else if (key == "--expected-samples") {
      opts$expected_samples <- suppressWarnings(as.integer(val))
    } else if (key == "--threads") {
      opts$threads <- suppressWarnings(as.integer(val))
    } else if (key == "--seed") {
      opts$seed <- suppressWarnings(as.integer(val))
    } else {
      stop("Unknown option: ", key, call. = FALSE)
    }
  }

  if (is.null(opts$tissue_dir) || !nzchar(opts$tissue_dir)) {
    stop("Missing required option: --tissue-dir", call. = FALSE)
  }
  if (is.null(opts$work_dir) || !nzchar(opts$work_dir)) {
    stop("Missing required option: --work-dir", call. = FALSE)
  }
  if (opts$check_only && opts$validate_only) {
    stop("--check-only and --validate-only are mutually exclusive.", call. = FALSE)
  }
  if (length(opts$tissues) == 0L || anyDuplicated(opts$tissues)) {
    stop("Invalid --tissues list: must contain unique non-empty tissue names.", call. = FALSE)
  }
  if (is.na(opts$threads) || opts$threads < 1L) {
    stop("Invalid --threads: must be a positive integer.", call. = FALSE)
  }
  if (is.na(opts$seed)) {
    stop("Invalid --seed: must be an integer.", call. = FALSE)
  }
  if (opts$tissues_explicit && !opts$expected_cells_explicit &&
      !setequal(opts$tissues, DEFAULT_TISSUES)) {
    opts$expected_cells <- 0L
  }
  if (is.na(opts$expected_cells) || opts$expected_cells < 0L) {
    stop("Invalid --expected-cells: must be a non-negative integer (0 to disable).", call. = FALSE)
  }
  if (!is.null(opts$expected_samples) && (is.na(opts$expected_samples) || opts$expected_samples < 1L)) {
    stop("Invalid --expected-samples: must be a positive integer.", call. = FALSE)
  }

  opts
}

read_arrow_manifest <- function(manifest_path) {
  if (!file.exists(manifest_path)) {
    stop("Arrow manifest file not found: ", manifest_path, call. = FALSE)
  }
  df <- utils::read.delim(
    manifest_path,
    sep = "\t",
    header = TRUE,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
  required_cols <- c("sample", "arrow_path")
  missing_cols <- setdiff(required_cols, colnames(df))
  if (length(missing_cols) > 0L) {
    stop(
      "Arrow manifest missing required column(s): ",
      paste(missing_cols, collapse = ", "),
      call. = FALSE
    )
  }
  df$sample <- trimws(as.character(df$sample))
  df$arrow_path <- trimws(as.character(df$arrow_path))
  stopifnot(
    nrow(df) > 0L,
    !anyNA(df$sample), all(nzchar(df$sample)), !anyDuplicated(df$sample),
    !anyNA(df$arrow_path), all(nzchar(df$arrow_path))
  )
  stats::setNames(df$arrow_path, df$sample)
}

main <- function(opts) {
  suppressPackageStartupMessages({
    library(ArchR)
    library(rhdf5)
  })

  tissue_dir_root <- normalizePath(opts$tissue_dir, mustWork = TRUE)
  dir.create(opts$work_dir, recursive = TRUE, showWarnings = FALSE)
  work_dir <- normalizePath(opts$work_dir, mustWork = TRUE)
  project_file <- if (!is.null(opts$output_rds) && nzchar(opts$output_rds)) {
    opts$output_rds
  } else {
    file.path(work_dir, "Proj", "proj_mouseFemale_initial.rds")
  }
  dir.create(dirname(project_file), recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(work_dir, "Logs"), recursive = TRUE, showWarnings = FALSE)

  arrow_override <- if (!is.null(opts$arrow_manifest) && nzchar(opts$arrow_manifest)) {
    read_arrow_manifest(opts$arrow_manifest)
  } else {
    NULL
  }

  cwd <- getwd()
  setwd(work_dir)
  on.exit(setwd(cwd), add = TRUE)

  set.seed(opts$seed)
  addArchRThreads(threads = opts$threads)
  addArchRGenome("mm10")

  # Prevent concurrent global builds in the same working directory.
  lock_dir <- file.path(work_dir, ".build.lock")
  if (!dir.create(lock_dir, showWarnings = FALSE)) {
    stop("Build lock already exists; check if another build is running: ", lock_dir, call. = FALSE)
  }
  writeLines(
    c(paste("PID", Sys.getpid()), paste("Started", Sys.time())),
    file.path(lock_dir, "owner.txt")
  )
  on.exit(unlink(lock_dir, recursive = TRUE), add = TRUE)

  # ---- Utility helpers ----
  file_state <- function(paths) {
    paths <- normalizePath(paths, mustWork = TRUE)
    info <- file.info(paths)
    stopifnot(!anyNA(info$size))
    data.frame(
      Path = paths,
      Bytes = info$size,
      MTime = as.numeric(info$mtime),
      stringsAsFactors = FALSE,
      row.names = NULL
    )
  }

  arrow_cells <- function(arrow_file, dataset = "Metadata/CellNames") {
    sample_name <- as.character(h5read(arrow_file, "Metadata/Sample"))
    barcodes <- as.character(h5read(arrow_file, dataset))
    if (length(barcodes) == 0L) return(character())
    paste0(sample_name, "#", barcodes)
  }

  check_arrow <- function(arrow_file, cells, source_groups, matrix_cells) {
    stopifnot(file.exists(arrow_file))
    actual <- arrow_cells(arrow_file)
    stopifnot(
      !anyDuplicated(actual),
      length(actual) == length(cells),
      setequal(actual, cells)
    )

    info <- h5ls(arrow_file, recursive = FALSE)
    groups <- info$name[info$otype == "H5I_GROUP"]
    stopifnot(setequal(groups, source_groups), "TileMatrix" %in% groups)
    for (matrix_name in names(matrix_cells)) {
      mat_actual <- arrow_cells(arrow_file, paste0(matrix_name, "/Info/CellNames"))
      mat_expected <- matrix_cells[[matrix_name]]
      stopifnot(
        !anyDuplicated(mat_actual),
        length(mat_actual) == length(mat_expected),
        setequal(mat_actual, mat_expected)
      )
    }

    frag_info <- h5ls(arrow_file, recursive = 1)
    chromosomes <- frag_info$name[frag_info$group == "/Fragments" & frag_info$otype == "H5I_GROUP"]
    sample_name <- as.character(h5read(arrow_file, "Metadata/Sample"))
    for (chr in chromosomes) {
      barcodes <- h5read(arrow_file, paste0("Fragments/", chr, "/RGValues"))
      stopifnot(length(barcodes) == 0L || all(paste0(sample_name, "#", barcodes) %in% cells))
    }
    h5closeAll()
  }

  save_rds_atomic <- function(object, path) {
    temp_file <- paste0(path, ".tmp-", Sys.getpid())
    saveRDS(object, temp_file)
    stopifnot(file.rename(temp_file, path))
  }

  # ---- Step 1: Collect per-tissue whitelists and ArchRProject metadata ----
  barcode_use_global <- character()
  arrow_files_source <- character()
  sample_info <- list()

  for (tissue in opts$tissues) {
    message("Reading tissue: ", tissue)
    t_dir <- file.path(tissue_dir_root, tissue)
    barcode_file <- file.path(t_dir, "barcode_use.rds")
    if (!file.exists(barcode_file)) {
      stop("Missing whitelist file: ", barcode_file, call. = FALSE)
    }
    barcode_use <- readRDS(barcode_file)
    stopifnot(
      is.character(barcode_use),
      length(barcode_use) > 0L,
      !anyNA(barcode_use),
      !anyDuplicated(barcode_use)
    )

    proj_name <- if (tissue %in% opts$stage2_tissues) "projHeme3" else "projHeme2"
    proj_file <- file.path(t_dir, "Proj", paste0(proj_name, ".rda"))
    if (!file.exists(proj_file)) {
      stop("Missing selection project file: ", proj_file, call. = FALSE)
    }
    proj_env <- new.env()
    load(proj_file, envir = proj_env)
    proj_tissue <- proj_env[[proj_name]]
    stopifnot(
      inherits(proj_tissue, "ArchRProject"),
      setequal(barcode_use, proj_tissue$cellNames)
    )

    tissue_samples <- unique(as.character(proj_tissue$Sample))
    if (!is.null(arrow_override)) {
      missing_samples <- setdiff(tissue_samples, names(arrow_override))
      if (length(missing_samples) > 0L) {
        stop(
          "Sample(s) missing from --arrow-manifest for tissue ", tissue, ": ",
          paste(missing_samples, collapse = ", "),
          call. = FALSE
        )
      }
      arrow_files <- normalizePath(unname(arrow_override[tissue_samples]), mustWork = TRUE)
    } else {
      arrow_files <- normalizePath(unname(getArrowFiles(proj_tissue)), mustWork = TRUE)
    }

    sample_names <- vapply(arrow_files, function(x) {
      as.character(h5read(x, "Metadata/Sample"))
    }, character(1))
    stopifnot(
      !anyDuplicated(sample_names),
      setequal(sample_names, tissue_samples)
    )

    cell_col_data <- proj_tissue@cellColData[barcode_use, , drop = FALSE]
    cell_col_data$tissue <- tissue
    stopifnot(
      all(c("DoubletScore", "DoubletEnrichment") %in% colnames(cell_col_data)),
      all(is.finite(cell_col_data$DoubletScore)),
      all(is.finite(cell_col_data$DoubletEnrichment))
    )

    for (i in seq_along(arrow_files)) {
      sample_name <- sample_names[i]
      cells_use <- barcode_use[as.character(cell_col_data$Sample) == sample_name]
      available <- arrow_cells(arrow_files[i])
      stopifnot(
        length(cells_use) > 0L,
        !anyDuplicated(available),
        all(startsWith(cells_use, paste0(sample_name, "#"))),
        all(cells_use %in% available)
      )

      # Core matrices (TileMatrix, GeneScoreMatrix) must cover every target cell;
      # any additional matrices preserve their intersection with target cells.
      info <- h5ls(arrow_files[i], recursive = FALSE)
      groups <- info$name[info$otype == "H5I_GROUP"]
      matrix_names <- setdiff(groups, c("Metadata", "Fragments"))
      stopifnot(all(c("TileMatrix", "GeneScoreMatrix") %in% matrix_names))

      matrix_cells <- list()
      for (matrix_name in matrix_names) {
        mat_avail <- arrow_cells(arrow_files[i], paste0(matrix_name, "/Info/CellNames"))
        matrix_cells[[matrix_name]] <- mat_avail[mat_avail %in% cells_use]
      }
      stopifnot(
        setequal(cells_use, matrix_cells$TileMatrix),
        setequal(cells_use, matrix_cells$GeneScoreMatrix)
      )

      sample_info[[sample_name]] <- list(
        tissue = tissue,
        sample = sample_name,
        source = arrow_files[i],
        source_state = file_state(arrow_files[i]),
        whitelist = barcode_file,
        selection_project = proj_file,
        input_md5 = unname(tools::md5sum(c(barcode_file, proj_file))),
        cells = cells_use,
        metadata = cell_col_data[cells_use, , drop = FALSE],
        groups = groups,
        matrix_cells = matrix_cells,
        output_dir = file.path(work_dir, "Tissues", tissue, sample_name)
      )
    }

    barcode_use_global <- c(barcode_use_global, barcode_use)
    arrow_files_source <- c(arrow_files_source, arrow_files)
    message(tissue, ": ", length(barcode_use), " cells; ", length(arrow_files), " Arrows")
    rm(proj_tissue, proj_env)
    h5closeAll()
  }

  # ---- Step 2: Global cell count check and unified cellColData ----
  stopifnot(
    length(barcode_use_global) > 0L,
    !anyDuplicated(barcode_use_global),
    !anyDuplicated(arrow_files_source)
  )
  if (opts$expected_cells > 0L) {
    stopifnot(
      length(barcode_use_global) == opts$expected_cells,
      length(unique(barcode_use_global)) == opts$expected_cells
    )
  }
  if (!is.null(opts$expected_samples)) {
    stopifnot(length(sample_info) == opts$expected_samples)
  }

  source_state <- file_state(arrow_files_source)

  metadata_columns <- unique(unlist(lapply(sample_info, function(x) colnames(x$metadata))))
  metadata_list <- list()
  for (sample_name in names(sample_info)) {
    ccd <- sample_info[[sample_name]]$metadata
    for (col_nm in setdiff(metadata_columns, colnames(ccd))) {
      ccd[[col_nm]] <- rep(NA, nrow(ccd))
    }
    metadata_list[[sample_name]] <- ccd[, metadata_columns, drop = FALSE]
  }
  cell_col_data_global <- do.call(rbind, metadata_list)
  cell_col_data_global <- cell_col_data_global[barcode_use_global, , drop = FALSE]
  stopifnot(
    identical(rownames(cell_col_data_global), barcode_use_global),
    !anyNA(cell_col_data_global$Sample),
    !anyNA(cell_col_data_global$tissue)
  )

  message(
    "Input validation passed: ", length(opts$tissues), " tissues; ",
    length(sample_info), " samples; ",
    length(barcode_use_global), " unique cellNames"
  )
  if (opts$check_only) {
    return(invisible(NULL))
  }

  saved_project <- if (file.exists(project_file)) readRDS(project_file) else NULL
  if (opts$validate_only && is.null(saved_project)) {
    stop("Global project RDS does not exist: ", project_file, call. = FALSE)
  }
  if (!is.null(saved_project)) {
    saved_manifest <- saved_project@projectMetadata$globalV2$sampleManifest
    stopifnot(
      nrow(saved_manifest) == length(sample_info),
      !anyDuplicated(saved_manifest$Sample),
      setequal(unname(getArrowFiles(saved_project)), saved_manifest$CroppedArrow),
      identical(saved_project$cellNames, barcode_use_global),
      identical(saved_project@cellColData, cell_col_data_global),
      identical(saved_project@projectMetadata$globalV2$sourceArrowState, source_state)
    )
  }

  # ---- Step 3: Crop each sample Arrow individually ----
  # Individual per-sample cropping is required because ArchR 1.0.2 matches
  # Metadata rows on bare barcodes; multi-sample cropping can retain stray cells.
  records <- list()
  for (sample_name in names(sample_info)) {
    item <- sample_info[[sample_name]]
    cells_use <- item$cells
    out_dir <- item$output_dir
    proj_rds <- file.path(out_dir, "Save-ArchR-Project.rds")
    marker_file <- file.path(out_dir, "crop_complete.rds")
    owner_file <- file.path(out_dir, ".global_v2_crop")
    staging_dir <- file.path(work_dir, ".staging", sample_name)
    fingerprint <- item[c(
      "source", "source_state", "whitelist", "selection_project",
      "input_md5", "cells", "groups", "matrix_cells"
    )]
    completed <- file.exists(marker_file)
    message("Processing sample: ", sample_name, " (", length(cells_use), " cells)")

    reuse_final <- !is.null(saved_project)
    if (reuse_final) {
      idx <- match(sample_name, saved_manifest$Sample)
      stopifnot(
        !is.na(idx),
        saved_manifest$Tissue[idx] == item$tissue,
        saved_manifest$SourceArrow[idx] == item$source
      )
      cropped_arrow <- saved_manifest$CroppedArrow[idx]
      stopifnot(
        file.exists(cropped_arrow),
        file.info(cropped_arrow)$size == saved_manifest$CroppedBytes[idx],
        identical(
          saved_project@cellColData[cells_use, , drop = FALSE],
          cell_col_data_global[cells_use, , drop = FALSE]
        )
      )
      message("Reusing cropped Arrow from global project: ", sample_name)
    } else if (completed) {
      stopifnot(identical(readRDS(marker_file), fingerprint))
      proj_crop <- readRDS(proj_rds)
      message("Reusing completed crop checkpoint: ", sample_name)
    } else {
      if (opts$validate_only) {
        stop("Sample crop not completed: ", sample_name, call. = FALSE)
      }
      stopifnot(
        identical(item$source_state, file_state(item$source)),
        identical(
          item$input_md5,
          unname(tools::md5sum(c(item$whitelist, item$selection_project)))
        )
      )

      if (dir.exists(out_dir)) {
        stopifnot(
          file.exists(owner_file),
          startsWith(normalizePath(out_dir, mustWork = TRUE), paste0(work_dir, "/"))
        )
        unlink(out_dir, recursive = TRUE)
      }
      dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
      writeLines("Created by 02_build_global_atlas.R", owner_file)
      stopifnot(startsWith(normalizePath(staging_dir, mustWork = FALSE), paste0(work_dir, "/")))
      dir.create(staging_dir, recursive = TRUE, showWarnings = FALSE)

      proj_raw <- ArchRProject(
        ArrowFiles = item$source,
        outputDirectory = staging_dir,
        copyArrows = FALSE,
        threads = opts$threads,
        showLogo = FALSE
      )
      proj_raw <- proj_raw[cells_use, ]
      proj_raw@cellColData <- item$metadata

      proj_crop <- subsetArchRProject(
        ArchRProj = proj_raw,
        cells = cells_use,
        outputDirectory = out_dir,
        dropCells = TRUE,
        threads = opts$threads,
        force = TRUE,
        logFile = file.path(work_dir, "Logs", paste0(sample_name, ".log"))
      )
      writeLines("Created by 02_build_global_atlas.R", owner_file)
      proj_crop@cellColData <- item$metadata
      cropped_arrow <- unname(getArrowFiles(proj_crop))
      stopifnot(
        length(cropped_arrow) == 1L,
        startsWith(normalizePath(cropped_arrow, mustWork = TRUE), paste0(work_dir, "/")),
        normalizePath(cropped_arrow, mustWork = TRUE) != item$source
      )

      # Remove stray non-target fragment records that ArchR retains when a
      # chromosome has zero target fragments, keeping the empty HDF5 group.
      frag_info <- h5ls(cropped_arrow, recursive = 1)
      chromosomes <- frag_info$name[frag_info$group == "/Fragments" & frag_info$otype == "H5I_GROUP"]
      for (chr in chromosomes) {
        group <- paste0("Fragments/", chr)
        values <- h5read(cropped_arrow, paste0(group, "/RGValues"))
        if (length(values) == 0L) next
        keep_barcode <- paste0(sample_name, "#", values) %in% cells_use
        if (all(keep_barcode)) next

        lengths_vec <- h5read(cropped_arrow, paste0(group, "/RGLengths"))
        ranges_mat <- h5read(cropped_arrow, paste0(group, "/Ranges"))
        keep_fragment <- rep(keep_barcode, times = lengths_vec)
        stopifnot(length(keep_fragment) == nrow(ranges_mat))
        for (ds_name in c("RGValues", "RGLengths", "Ranges")) {
          h5delete(cropped_arrow, paste0(group, "/", ds_name))
        }
        h5write(values[keep_barcode], cropped_arrow, paste0(group, "/RGValues"))
        h5write(lengths_vec[keep_barcode], cropped_arrow, paste0(group, "/RGLengths"))
        h5write(ranges_mat[keep_fragment, , drop = FALSE], cropped_arrow, paste0(group, "/Ranges"))
      }

      # Write verified per-tissue doublet scores and tissue labels into the new Arrow.
      idx <- match(arrow_cells(cropped_arrow), rownames(item$metadata))
      stopifnot(!anyNA(idx))
      meta_info <- h5ls(cropped_arrow, recursive = 1)
      for (col_nm in c("DoubletScore", "DoubletEnrichment", "tissue")) {
        dataset <- paste0("Metadata/", col_nm)
        if (any(meta_info$group == "/Metadata" & meta_info$name == col_nm)) {
          h5delete(cropped_arrow, dataset)
        }
        h5write(as.vector(item$metadata[[col_nm]])[idx], cropped_arrow, dataset)
      }
      h5closeAll()
    }

    if (!reuse_final) {
      cropped_arrow <- unname(getArrowFiles(proj_crop))
      stopifnot(
        identical(proj_crop$cellNames, cells_use),
        identical(proj_crop@cellColData, item$metadata)
      )
    }
    stopifnot(
      length(cropped_arrow) == 1L,
      startsWith(normalizePath(cropped_arrow, mustWork = TRUE), paste0(work_dir, "/"))
    )
    check_arrow(cropped_arrow, cells_use, item$groups, item$matrix_cells)
    stopifnot(identical(item$source_state, file_state(item$source)))

    if (!completed && !reuse_final) {
      save_rds_atomic(proj_crop, proj_rds)
      save_rds_atomic(fingerprint, marker_file)
      unlink(staging_dir, recursive = TRUE)
    }

    records[[sample_name]] <- data.frame(
      Tissue = item$tissue,
      Sample = sample_name,
      Cells = length(cells_use),
      SourceArrow = item$source,
      CroppedArrow = normalizePath(cropped_arrow, mustWork = TRUE),
      SourceBytes = item$source_state$Bytes,
      CroppedBytes = file.info(cropped_arrow)$size,
      Whitelist = item$whitelist,
      SelectionProject = item$selection_project,
      stringsAsFactors = FALSE
    )
    if (!reuse_final) rm(proj_crop)
    gc(verbose = FALSE)
  }

  manifest <- do.call(rbind, records)
  rownames(manifest) <- NULL

  # ---- Step 4: Assemble merged global ArchRProject ----
  if (!is.null(saved_project)) {
    proj_merge <- saved_project
  } else {
    utils::write.table(
      manifest,
      file.path(work_dir, "sample_manifest.tsv"),
      sep = "\t",
      row.names = FALSE,
      quote = FALSE
    )
    proj_merge <- ArchRProject(
      ArrowFiles = manifest$CroppedArrow,
      outputDirectory = file.path(work_dir, "Proj"),
      copyArrows = FALSE,
      threads = opts$threads,
      showLogo = FALSE
    )
    stopifnot(setequal(proj_merge$cellNames, barcode_use_global))
    proj_merge <- proj_merge[barcode_use_global, ]
    proj_merge@cellColData <- cell_col_data_global
    proj_merge@projectMetadata$globalV2 <- list(
      expectedCells = length(barcode_use_global),
      seed = opts$seed,
      whitelistPolicy = "Per-tissue barcode_use.rds; no cell reselection",
      referencePolicy = paste0(
        "projHeme2; stage-2 tissues (",
        paste(opts$stage2_tissues, collapse = ", "),
        ") use projHeme3; exact whitelist match"
      ),
      sourceArrowState = source_state,
      sourceCheck = "File size and mtime",
      sampleManifest = manifest,
      ArchR = as.character(packageVersion("ArchR")),
      built = as.character(Sys.time())
    )
  }

  # ---- Step 5: Final end-to-end verification ----
  arrow_files_filtered <- unname(getArrowFiles(proj_merge))
  stopifnot(
    identical(proj_merge$cellNames, barcode_use_global),
    !anyDuplicated(proj_merge$cellNames),
    length(arrow_files_filtered) == length(sample_info),
    !anyDuplicated(arrow_files_filtered),
    all(startsWith(normalizePath(arrow_files_filtered, mustWork = TRUE), paste0(work_dir, "/"))),
    length(unique(as.character(proj_merge$tissue))) == length(opts$tissues),
    identical(proj_merge@cellColData, cell_col_data_global),
    identical(source_state, file_state(arrow_files_source))
  )
  if (opts$expected_cells > 0L) {
    stopifnot(nCells(proj_merge) == opts$expected_cells)
  }
  for (sample_name in names(sample_info)) {
    item <- sample_info[[sample_name]]
    stopifnot(identical(
      item$input_md5,
      unname(tools::md5sum(c(item$whitelist, item$selection_project)))
    ))
  }

  # ---- Step 6: Save merged project and summary tables ----
  if (!opts$validate_only) {
    save_rds_atomic(proj_merge, project_file)
    cell_counts <- stats::aggregate(Cells ~ Tissue, manifest, sum)
    utils::write.table(
      cell_counts,
      file.path(work_dir, "tissue_cell_counts.tsv"),
      sep = "\t",
      row.names = FALSE,
      quote = FALSE
    )
    writeLines(
      c(
        "BUILD_COMPLETE",
        paste("Cells:", nCells(proj_merge)),
        paste("Samples:", nrow(manifest)),
        paste("Tissues:", nrow(cell_counts)),
        "Source Arrow size and modification time unchanged.",
        paste("Finished:", Sys.time())
      ),
      file.path(work_dir, "BUILD_COMPLETE.txt")
    )
  }

  message(
    "Complete: ", nCells(proj_merge), " unique cellNames; ",
    nrow(manifest), " cropped Arrows"
  )
  invisible(proj_merge)
}

if (sys.nframe() == 0L) {
  opts <- parse_cli_args(commandArgs(trailingOnly = TRUE))
  if (opts$help) {
    print_usage()
    quit(save = "no", status = 0L)
  }
  main(opts)
}
