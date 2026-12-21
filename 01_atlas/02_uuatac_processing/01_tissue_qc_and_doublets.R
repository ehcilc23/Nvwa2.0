#!/usr/bin/env Rscript
# Per-tissue UUATAC-seq quality control (TSS enrichment & unique nuclear fragments)
# and read-only doublet scoring / filtering using ArchR (genome: mm10).
#
# Source Arrow files are never modified: an isolated local ArchR environment
# intercepts HDF5 writes to Metadata/DoubletScore and Metadata/DoubletEnrichment,
# keeping recomputed scores solely in the returned ArchRProject objects.

print_usage <- function() {
  cat(
    paste(
      "Usage:",
      "  Rscript 01_tissue_qc_and_doublets.R --tissue <NAME> --config-tsv <FILE> --output-dir <DIR> [options]",
      "  Rscript 01_tissue_qc_and_doublets.R --validate --config-tsv <FILE> --output-dir <DIR> [--tissue <NAME>]",
      "",
      "Required arguments:",
      "  --config-tsv FILE          Tab-separated sample configuration table with columns:",
      "                             tissue, sample, arrow_path, min_tss, min_frags,",
      "                             max_doublet_score_stage1, max_doublet_score_stage2",
      "  --output-dir DIR           Root output directory; per-tissue results are written to",
      "                             <output-dir>/<tissue>/",
      "  --tissue NAME              Tissue name to process (required unless --validate is set)",
      "",
      "Optional arguments:",
      "  --mode MODE                Pipeline stage: 'all' (default), 'qc', or 'doublets'",
      "  --doublet-method METHOD    Doublet filtering mode: 'threshold' (default; stage-1 and",
      "                             optional stage-2 DoubletScore <= cutoff, dims 1:10, 5000/4000",
      "                             features) or 'filterDoublets' (ArchR::filterDoublets,",
      "                             dims 1:7, 3000 features)",
      "  --threads INT              Number of ArchR threads (default: 1)",
      "  --seed INT                 Random seed for reproducible LSI and doublet scoring (default: 42)",
      "  --diagnostics              Keep ArchR addDoubletScores diagnostic RDS/PDF outputs (default: off)",
      "  --palette-yaml FILE        Optional YAML palette with continuous.heatmap_low_to_high.colors",
      "  --validate                 Validate completed output(s) and source Arrow immutability",
      "  -h, --help                 Show this help message and exit",
      "",
      "Outputs (under <output-dir>/<tissue>/):",
      "  proj_raw.rds                             Unfiltered ArchRProject for the tissue",
      "  proj1.rds                                QC-passing ArchRProject (TSS >= min_tss & nFrags >= min_frags)",
      "  barcode_use.rds                          Final QC-passing, doublet-filtered cellNames vector",
      "  Figure_QC_TSS<min_tss>_UQ<min_frags>.pdf Pooled density QC scatter plot",
      "  Figure_qc.pdf                            Per-sample QC density, count table, and doublet histograms",
      "  Proj/projHeme1_doublet.rda               Round-1 doublet-scored ArchRProject checkpoint",
      "  Proj/projHeme2.rda                       Post-round-1 filtered ArchRProject",
      "  Proj/projHeme2_doublet.rda               Round-2 doublet-scored checkpoint (when stage 2 configured)",
      "  Proj/projHeme3.rda                       Post-round-2 filtered ArchRProject (when stage 2 configured)",
      "  Proj/proj_passQC_deDoublets.rds          Final filtered ArchRProject",
      "  Proj/<tissue>_cellsPass_deDoublets.rds   Final filtered cellNames vector",
      sep = "\n"
    ),
    "\n",
    sep = ""
  )
}

parse_cli_args <- function(args) {
  opts <- list(
    tissue = NULL,
    config_tsv = NULL,
    output_dir = NULL,
    mode = "all",
    doublet_method = "threshold",
    threads = 1L,
    seed = 42L,
    diagnostics = FALSE,
    palette_yaml = NULL,
    validate = FALSE,
    help = FALSE
  )

  i <- 1L
  n <- length(args)
  while (i <= n) {
    arg <- args[i]
    if (arg %in% c("-h", "--help")) {
      opts$help <- TRUE
      return(opts)
    } else if (arg == "--diagnostics") {
      opts$diagnostics <- TRUE
      i <- i + 1L
      next
    } else if (arg == "--validate") {
      opts$validate <- TRUE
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

    if (key == "--tissue") {
      opts$tissue <- val
    } else if (key == "--config-tsv") {
      opts$config_tsv <- val
    } else if (key == "--output-dir") {
      opts$output_dir <- val
    } else if (key == "--mode") {
      opts$mode <- val
    } else if (key == "--doublet-method") {
      opts$doublet_method <- val
    } else if (key == "--threads") {
      opts$threads <- suppressWarnings(as.integer(val))
    } else if (key == "--seed") {
      opts$seed <- suppressWarnings(as.integer(val))
    } else if (key == "--palette-yaml") {
      opts$palette_yaml <- val
    } else {
      stop("Unknown option: ", key, call. = FALSE)
    }
  }

  if (is.null(opts$config_tsv) || !nzchar(opts$config_tsv)) {
    stop("Missing required option: --config-tsv", call. = FALSE)
  }
  if (is.null(opts$output_dir) || !nzchar(opts$output_dir)) {
    stop("Missing required option: --output-dir", call. = FALSE)
  }
  if (!opts$validate && (is.null(opts$tissue) || !nzchar(opts$tissue))) {
    stop("Missing required option: --tissue (required unless --validate is set)", call. = FALSE)
  }
  if (!opts$mode %in% c("all", "qc", "doublets")) {
    stop("Invalid --mode '", opts$mode, "'. Expected one of: all, qc, doublets", call. = FALSE)
  }
  if (!opts$doublet_method %in% c("threshold", "filterDoublets")) {
    stop("Invalid --doublet-method '", opts$doublet_method, "'. Expected: threshold or filterDoublets", call. = FALSE)
  }
  if (is.na(opts$threads) || opts$threads < 1L) {
    stop("Invalid --threads: must be a positive integer.", call. = FALSE)
  }
  if (is.na(opts$seed)) {
    stop("Invalid --seed: must be an integer.", call. = FALSE)
  }

  opts
}

read_tissue_config <- function(config_tsv, tissue = NULL) {
  if (!file.exists(config_tsv)) {
    stop("Configuration TSV does not exist: ", config_tsv, call. = FALSE)
  }
  cfg <- utils::read.delim(
    config_tsv,
    sep = "\t",
    header = TRUE,
    stringsAsFactors = FALSE,
    check.names = FALSE,
    na.strings = c("", "NA", "NaN", "NULL", "null", ".")
  )
  required_cols <- c(
    "tissue", "sample", "arrow_path", "min_tss", "min_frags",
    "max_doublet_score_stage1", "max_doublet_score_stage2"
  )
  missing_cols <- setdiff(required_cols, colnames(cfg))
  if (length(missing_cols) > 0L) {
    stop(
      "Missing required column(s) in config TSV: ",
      paste(missing_cols, collapse = ", "),
      call. = FALSE
    )
  }

  cfg$tissue <- trimws(as.character(cfg$tissue))
  cfg$sample <- trimws(as.character(cfg$sample))
  cfg$arrow_path <- trimws(as.character(cfg$arrow_path))
  cfg$min_tss <- suppressWarnings(as.numeric(cfg$min_tss))
  cfg$min_frags <- suppressWarnings(as.numeric(cfg$min_frags))
  cfg$max_doublet_score_stage1 <- suppressWarnings(as.numeric(cfg$max_doublet_score_stage1))
  cfg$max_doublet_score_stage2 <- suppressWarnings(as.numeric(cfg$max_doublet_score_stage2))

  if (!is.null(tissue)) {
    cfg <- cfg[cfg$tissue == tissue, , drop = FALSE]
    if (nrow(cfg) == 0L) {
      stop("Tissue '", tissue, "' not found in ", config_tsv, call. = FALSE)
    }
  }
  cfg
}

load_density_colors <- function(palette_yaml = NULL) {
  default_colors <- c(
    "#FFF7E6", "#FEE8B0", "#FDCB74", "#F5A44A", "#E87532", "#C84A24", "#96351F"
  )
  if (!is.null(palette_yaml) && nzchar(palette_yaml)) {
    if (!file.exists(palette_yaml)) {
      stop("Palette YAML file not found: ", palette_yaml, call. = FALSE)
    }
    if (!requireNamespace("yaml", quietly = TRUE)) {
      stop("Package 'yaml' is required to read --palette-yaml.", call. = FALSE)
    }
    pal <- yaml::read_yaml(palette_yaml)
    cols <- pal$continuous$heatmap_low_to_high$colors
    if (is.character(cols) && length(cols) >= 2L) {
      return(cols)
    }
  }
  default_colors
}

build_readonly_doublet_scorer <- function(arrows, seed, diagnostics = FALSE) {
  # Construct an isolated environment inheriting from ArchR's namespace so
  # installed ArchR functions remain unmodified and source Arrow HDF5 files
  # are never written to.
  local_archr <- new.env(parent = asNamespace("ArchR"))
  state <- new.env(parent = emptyenv())
  state$skipped_writes <- 0L
  norm_arrows <- normalizePath(arrows, mustWork = TRUE)

  local_archr$h5write <- function(obj, file, name, ...) {
    stopifnot(
      name %in% c("Metadata/DoubletScore", "Metadata/DoubletEnrichment"),
      normalizePath(file, mustWork = TRUE) %in% norm_arrows
    )
    state$skipped_writes <- state$skipped_writes + 1L
    invisible(TRUE)
  }

  code <- paste(deparse(ArchR:::.addDoubScores), collapse = "\n")
  stopifnot(
    grepl("set.seed(1)", code, fixed = TRUE),
    grepl("seed = 1,", code, fixed = TRUE)
  )
  code <- gsub("set.seed(1)", sprintf("set.seed(%d)", seed), code, fixed = TRUE)
  code <- gsub("seed = 1,", sprintf("seed = %d,", seed), code, fixed = TRUE)
  local_archr$.addDoubScores <- eval(parse(text = code), envir = local_archr)

  if (!diagnostics) {
    # Optionally drop only diagnostic RDS/PDF summary writes to avoid ggplot2
    # legend-layout incompatibilities in ArchR 1.0.2; scoring is unaffected.
    statements <- as.list(body(local_archr$.addDoubScores))[-1]
    diagnostic_stmt <- vapply(statements, function(x) {
      txt <- paste(deparse(x), collapse = " ")
      startsWith(txt, ".safeSaveRDS(summaryList,") ||
        (startsWith(txt, "o <- tryCatch(") && grepl("pdf(file.path(outDir,", txt, fixed = TRUE))
    }, logical(1))
    if (sum(diagnostic_stmt) == 2L) {
      body(local_archr$.addDoubScores) <- as.call(
        c(list(as.name("{")), statements[!diagnostic_stmt])
      )
    }
  }

  score_fun <- ArchR::addDoubletScores
  environment(score_fun) <- local_archr
  list(score_fun = score_fun, state = state)
}

write_threshold_qc_plot <- function(raw, tissue, cut_tss, cut_uq, root, expected_qc, seed = 42L) {
  stopifnot(
    all(is.finite(raw$nFrags)),
    all(raw$nFrags > 0),
    all(is.finite(raw$TSS))
  )
  pass <- raw$nFrags >= cut_uq & raw$TSS >= cut_tss
  stopifnot(sum(pass) == expected_qc)

  median_frags <- round(10^median(log10(raw$nFrags[pass])))
  median_tss <- round(median(raw$TSS[pass]), 2)
  dest <- file.path(
    root,
    sprintf(
      "Figure_QC_TSS%s_UQ%s.pdf",
      format(cut_tss, trim = TRUE, scientific = FALSE),
      format(cut_uq, trim = TRUE, scientific = FALSE)
    )
  )
  tmp <- tempfile(".threshold_qc_", tmpdir = root, fileext = ".pdf")
  on.exit(if (file.exists(tmp)) unlink(tmp), add = TRUE)

  # Build ArchR::ggPoint on a null device to prevent an empty leading PDF page.
  grDevices::pdf(NULL, width = 8, height = 8)
  null_dev <- grDevices::dev.cur()
  on.exit(if (null_dev %in% grDevices::dev.list()) grDevices::dev.off(null_dev), add = TRUE)

  p <- ArchR::ggPoint(
    x = log10(raw$nFrags),
    y = raw$TSS,
    colorDensity = TRUE,
    rastr = TRUE,
    continuousSet = "sambaNight",
    seed = seed,
    xlabel = "Log10 Unique Fragments",
    ylabel = "TSS Enrichment"
  ) +
    ggplot2::geom_hline(yintercept = cut_tss, linetype = "dashed") +
    ggplot2::geom_vline(xintercept = log10(cut_uq), linetype = "dashed") +
    ggplot2::labs(
      title = paste0("scATAC-QC of ", tissue),
      tag = paste0(
        "nCells Pass Filter = ", sum(pass), "\n",
        "Median Frags = ", median_frags, "\n",
        "Median TSS Enrichment = ", median_tss, "\n",
        "Cut-off: TSS\u2265", cut_tss, ", UQ\u2265", cut_uq
      )
    ) +
    ggplot2::theme(
      text = ggplot2::element_text(family = "Arial"),
      plot.title = ggplot2::element_text(size = 15, hjust = 0.5),
      plot.tag = ggplot2::element_text(size = 13)
    )
  grDevices::dev.off(null_dev)

  grDevices::cairo_pdf(tmp, width = 8, height = 8, family = "Arial", onefile = TRUE)
  out_dev <- grDevices::dev.cur()
  on.exit(if (out_dev %in% grDevices::dev.list()) grDevices::dev.off(out_dev), add = TRUE)
  print(p)
  grDevices::dev.off(out_dev)

  stopifnot(file.rename(tmp, dest))
  invisible(dest)
}

run_tissue <- function(opts) {
  suppressPackageStartupMessages({
    library(ArchR)
    library(ggplot2)
  })

  tissue <- opts$tissue
  cfg <- read_tissue_config(opts$config_tsv, tissue = tissue)

  samples <- cfg$sample
  arrows <- cfg$arrow_path
  stopifnot(
    !anyNA(samples), all(nzchar(samples)), !anyDuplicated(samples),
    !anyNA(arrows), all(nzchar(arrows)), !anyDuplicated(arrows)
  )
  missing_arrows <- arrows[!file.exists(arrows)]
  if (length(missing_arrows) > 0L) {
    stop("Arrow file(s) not found: ", paste(missing_arrows, collapse = ", "), call. = FALSE)
  }

  if (anyNA(cfg$min_tss) || any(!is.finite(cfg$min_tss)) || length(unique(cfg$min_tss)) != 1L) {
    stop("Column 'min_tss' must have a single finite value per tissue for ", tissue, call. = FALSE)
  }
  if (anyNA(cfg$min_frags) || any(!is.finite(cfg$min_frags)) || length(unique(cfg$min_frags)) != 1L) {
    stop("Column 'min_frags' must have a single finite value per tissue for ", tissue, call. = FALSE)
  }
  cut_tss <- cfg$min_tss[1L]
  cut_uq <- cfg$min_frags[1L]

  use_filter_doublets <- identical(opts$doublet_method, "filterDoublets")
  limits1 <- NULL
  limits2 <- NULL
  stage2 <- FALSE

  if (!use_filter_doublets) {
    has_s1 <- !is.na(cfg$max_doublet_score_stage1)
    if (opts$mode != "qc" || any(has_s1)) {
      if (anyNA(cfg$max_doublet_score_stage1) || any(!is.finite(cfg$max_doublet_score_stage1)) ||
          any(cfg$max_doublet_score_stage1 < 0)) {
        stop(
          "In --doublet-method threshold, 'max_doublet_score_stage1' must be finite and >= 0 for all samples of ",
          tissue, ". Use --doublet-method filterDoublets to apply ArchR::filterDoublets instead.",
          call. = FALSE
        )
      }
      limits1 <- stats::setNames(cfg$max_doublet_score_stage1, samples)
    }

    has_s2 <- !is.na(cfg$max_doublet_score_stage2)
    if (any(has_s2) && !all(has_s2)) {
      stop(
        "Column 'max_doublet_score_stage2' must be either all NA or finite >= 0 for every sample of ",
        tissue,
        call. = FALSE
      )
    }
    if (all(has_s2)) {
      if (any(!is.finite(cfg$max_doublet_score_stage2)) || any(cfg$max_doublet_score_stage2 < 0)) {
        stop("Invalid finite >= 0 values required in 'max_doublet_score_stage2' for ", tissue, call. = FALSE)
      }
      stage2 <- TRUE
      limits2 <- stats::setNames(cfg$max_doublet_score_stage2, samples)
    }
  }

  arrows <- normalizePath(arrows, mustWork = TRUE)
  source_stat <- file.info(arrows)[, c("size", "mtime")]

  root <- file.path(opts$output_dir, tissue)
  dir.create(file.path(root, "Proj"), recursive = TRUE, showWarnings = FALSE)
  root <- normalizePath(root, mustWork = TRUE)

  tmp_base <- Sys.getenv("TMPDIR", unset = tempdir())
  if (!dir.exists(tmp_base)) tmp_base <- tempdir()
  lock_dir <- file.path(tmp_base, paste0("uuatac_qc_", tissue, ".lock"))
  while (!dir.create(lock_dir, showWarnings = FALSE)) Sys.sleep(5)
  on.exit(unlink(lock_dir, recursive = TRUE), add = TRUE)

  completed_file <- file.path(root, "Proj", "proj_passQC_deDoublets.rds")
  if (opts$mode == "all" && file.exists(completed_file) && file.exists(file.path(root, "Figure_qc.pdf"))) {
    done <- readRDS(completed_file)
    dm <- done@projectMetadata$rerunQC
    if (identical(dm$status, "complete") &&
        identical(dm$sourceFileInfo, source_stat) &&
        identical(dm$cutTSS, cut_tss) &&
        identical(dm$cutUQ, cut_uq) &&
        identical(dm$doubletMethod, opts$doublet_method) &&
        identical(dm$stage1_limits, limits1) &&
        identical(dm$stage2_limits, limits2) &&
        file.exists(file.path(root, "barcode_use.rds")) &&
        identical(readRDS(file.path(root, "barcode_use.rds")), done$cellNames)) {
      cat(format(Sys.time(), "%F %T"), tissue, "SKIP: already complete and validated\n")
      return(invisible(dm$newCounts))
    }
  }

  scratch <- tempfile(paste0("qc_", tissue, "_"), tmpdir = tmp_base)
  dir.create(scratch, recursive = TRUE)
  cwd <- getwd()
  setwd(scratch)
  success <- FALSE
  on.exit({
    setwd(cwd)
    if (success) unlink(scratch, recursive = TRUE)
  }, add = TRUE)

  set.seed(opts$seed)
  addArchRThreads(threads = opts$threads)
  addArchRGenome("mm10")
  addArchRLogging(FALSE)
  options(ArchR.verbose = FALSE)

  logmsg <- function(...) cat(format(Sys.time(), "%F %T"), tissue, ..., "\n")
  logmsg(
    "START mode =", opts$mode,
    "| method =", opts$doublet_method,
    "| TSS >=", cut_tss, "| UQ >=", cut_uq,
    "| seed =", opts$seed, "| threads =", opts$threads,
    "| ArchR", as.character(packageVersion("ArchR")),
    "| R", as.character(getRversion())
  )
  if (!use_filter_doublets && !is.null(limits1)) {
    logmsg("Doublet stage-1 cutoffs:", paste(names(limits1), limits1, collapse = "; "))
    if (stage2) {
      logmsg("Doublet stage-2 cutoffs:", paste(names(limits2), limits2, collapse = "; "))
    }
  }

  meta <- list(
    tissue = tissue,
    sourceArrows = arrows,
    sourceFileInfo = source_stat,
    cutTSS = cut_tss,
    cutUQ = cut_uq,
    QC_operator = ">=",
    doubletMethod = opts$doublet_method,
    doublet_operator = if (use_filter_doublets) "ArchR::filterDoublets" else "<=",
    stage1_limits = limits1,
    stage2_limits = limits2,
    seed = opts$seed,
    threads = opts$threads,
    ArchR = as.character(packageVersion("ArchR")),
    score_adapter = paste0(
      "ArchR .addDoubScores: RNG seed ", opts$seed,
      "; suppress only source HDF5 DoubletScore/DoubletEnrichment writes"
    ),
    status = "running"
  )

  density_colors <- load_density_colors(opts$palette_yaml)
  qcplot <- NULL

  if (opts$mode == "doublets") {
    proj1_path <- file.path(root, "proj1.rds")
    proj_raw_path <- file.path(root, "proj_raw.rds")
    barcode_path <- file.path(root, "barcode_use.rds")
    if (file.exists(proj1_path)) {
      proj1 <- readRDS(proj1_path)
    } else if (file.exists(proj_raw_path) && file.exists(barcode_path)) {
      proj_raw <- readRDS(proj_raw_path)
      barcode_use <- readRDS(barcode_path)
      proj1 <- proj_raw[rownames(proj_raw@cellColData) %in% barcode_use, ]
      saveRDS(proj1, proj1_path)
      rm(proj_raw)
    } else {
      stop(
        "Mode 'doublets' requires existing proj1.rds (or proj_raw.rds + barcode_use.rds) under ",
        root,
        call. = FALSE
      )
    }
  } else {
    proj_raw <- ArchRProject(
      ArrowFiles = arrows,
      outputDirectory = file.path(root, "Output"),
      copyArrows = FALSE,
      threads = opts$threads,
      showLogo = FALSE
    )
    stopifnot(setequal(unique(proj_raw$Sample), samples))

    # Strip any pre-existing doublet columns from Arrow metadata before scoring.
    for (col_nm in intersect(c("DoubletScore", "DoubletEnrichment"), colnames(proj_raw@cellColData))) {
      proj_raw@cellColData[[col_nm]] <- NULL
    }
    proj_raw$tissue <- tissue
    proj_raw@projectMetadata$rerunQC <- meta

    raw <- data.frame(
      Sample = proj_raw$Sample,
      nFrags = proj_raw$nFrags,
      TSS = proj_raw$TSSEnrichment,
      stringsAsFactors = FALSE
    )
    pass <- proj_raw$TSSEnrichment >= cut_tss & proj_raw$nFrags >= cut_uq
    proj1 <- proj_raw[proj_raw$cellNames[pass], ]

    sample_counts <- table(factor(proj1$Sample, levels = samples))
    stopifnot(all(sample_counts > 0L), !anyDuplicated(proj1$cellNames))
    if (any(sample_counts <= 100L)) {
      warning(
        "Low QC-passing cell count (<= 100) in sample(s): ",
        paste(names(sample_counts)[sample_counts <= 100L], collapse = ", ")
      )
    }

    saveRDS(proj_raw, file.path(root, "proj_raw.rds"))
    saveRDS(proj1, file.path(root, "proj1.rds"))

    qcplot <- ggplot2::ggplot(raw, ggplot2::aes(x = log10(nFrags), y = TSS)) +
      ggplot2::geom_bin_2d(bins = 100) +
      ggplot2::scale_fill_gradientn(colours = density_colors, trans = "log10") +
      ggplot2::geom_hline(yintercept = cut_tss, linetype = "dashed", linewidth = 0.3) +
      ggplot2::geom_vline(xintercept = log10(cut_uq), linetype = "dashed", linewidth = 0.3) +
      ggplot2::facet_wrap(~Sample, ncol = 2) +
      ggplot2::theme_bw(base_size = 10, base_family = "Arial") +
      ggplot2::labs(
        title = paste(tissue, "QC"),
        subtitle = sprintf(
          "TSS >= %g; UQ >= %g; QC pass = %s",
          cut_tss, cut_uq, format(nCells(proj1), big.mark = ",")
        ),
        x = "log10(unique nuclear fragments)",
        y = "TSS enrichment",
        fill = "Barcodes"
      )

    write_threshold_qc_plot(raw, tissue, cut_tss, cut_uq, root, nCells(proj1), seed = opts$seed)
    rm(proj_raw, raw)
    gc(verbose = FALSE)
  }

  logmsg("QC PASS:", nCells(proj1), "cells")
  if (opts$mode == "qc") {
    success <- TRUE
    return(invisible(proj1))
  }

  scorer <- build_readonly_doublet_scorer(
    arrows = arrows,
    seed = opts$seed,
    diagnostics = opts$diagnostics
  )

  run_score_round <- function(proj_obj, features, dims, lsi_method, round_idx) {
    logmsg(
      "SCORING round", round_idx,
      "| features =", features,
      "| dims = 1:", max(dims),
      "| LSIMethod =", lsi_method
    )
    round_dir <- file.path(scratch, paste0("round", round_idx))
    dir.create(round_dir, recursive = TRUE, showWarnings = FALSE)
    set.seed(opts$seed)
    result <- scorer$score_fun(
      input = proj_obj,
      dimsToUse = dims,
      knnMethod = "LSI",
      LSIMethod = lsi_method,
      LSIParams = list(
        iterations = 1,
        varFeatures = features,
        dimsToUse = dims,
        filterQuantile = 0.95,
        seed = opts$seed
      ),
      force = TRUE,
      verbose = TRUE,
      threads = opts$threads,
      outDir = round_dir,
      logFile = file.path(scratch, paste0("round", round_idx, ".log"))
    )
    stopifnot(
      all(is.finite(result$DoubletScore)),
      all(result$DoubletScore >= 0),
      all(is.finite(result$DoubletEnrichment)),
      all(result$DoubletEnrichment >= 0)
    )
    logmsg("SCORED round", round_idx, ":", nCells(result), "cells")
    result
  }

  checkpoint1 <- file.path(root, "Proj", "projHeme1_doublet.rda")
  if (file.exists(checkpoint1)) {
    env1 <- new.env()
    load(checkpoint1, env1)
    projHeme1 <- env1$projHeme1
    stopifnot(
      identical(projHeme1$cellNames, proj1$cellNames),
      identical(projHeme1@projectMetadata$rerunQC$sourceFileInfo, source_stat),
      identical(projHeme1@projectMetadata$rerunQC$doubletMethod, opts$doublet_method),
      identical(projHeme1@projectMetadata$rerunQC$stage1_limits, limits1)
    )
    logmsg("Resumed round-1 doublet checkpoint")
  } else {
    if (use_filter_doublets) {
      projHeme1 <- run_score_round(proj1, features = 3000L, dims = 1:7, lsi_method = 2L, round_idx = 1L)
    } else {
      projHeme1 <- run_score_round(proj1, features = 5000L, dims = 1:10, lsi_method = 1L, round_idx = 1L)
    }
    projHeme1@projectMetadata$rerunQC <- meta
    save(projHeme1, file = checkpoint1)
  }

  if (use_filter_doublets) {
    projHeme2 <- filterDoublets(ArchRProj = projHeme1)
    keep1 <- projHeme1$cellNames %in% projHeme2$cellNames
  } else {
    keep1 <- projHeme1$DoubletScore <= unname(limits1[projHeme1$Sample])
    projHeme2 <- projHeme1[projHeme1$cellNames[keep1], ]
  }
  save(projHeme2, file = file.path(root, "Proj", "projHeme2.rda"))

  first_scores <- as.data.frame(projHeme1@cellColData)[, c("Sample", "DoubletScore"), drop = FALSE]
  first_scores$Round <- "Round 1"
  final <- projHeme2
  second_scores <- NULL

  if (stage2) {
    checkpoint2 <- file.path(root, "Proj", "projHeme2_doublet.rda")
    if (file.exists(checkpoint2)) {
      env2 <- new.env()
      load(checkpoint2, env2)
      stopifnot(identical(env2$projHeme2$cellNames, projHeme2$cellNames))
      projHeme2 <- env2$projHeme2
      logmsg("Resumed round-2 doublet checkpoint")
    } else {
      projHeme2 <- run_score_round(projHeme2, features = 4000L, dims = 1:10, lsi_method = 1L, round_idx = 2L)
      save(projHeme2, file = checkpoint2)
    }
    second_scores <- as.data.frame(projHeme2@cellColData)[, c("Sample", "DoubletScore"), drop = FALSE]
    second_scores$Round <- "Round 2"
    keep2 <- projHeme2$DoubletScore <= unname(limits2[projHeme2$Sample])
    projHeme3 <- projHeme2[projHeme2$cellNames[keep2], ]
    final <- projHeme3
  }

  counts <- data.frame(
    Sample = samples,
    QC = as.integer(table(factor(proj1$Sample, levels = samples))),
    AfterRound1 = as.integer(table(factor(projHeme1$Sample[keep1], levels = samples))),
    Final = as.integer(table(factor(final$Sample, levels = samples))),
    stringsAsFactors = FALSE
  )
  counts$Removed <- counts$QC - counts$Final
  counts$RemovedFraction <- counts$Removed / counts$QC

  stopifnot(
    all(counts$Final > 0L),
    all(counts$Final <= counts$AfterRound1),
    all(counts$AfterRound1 <= counts$QC),
    all(final$cellNames %in% proj1$cellNames),
    !anyDuplicated(final$cellNames),
    identical(source_stat, file.info(arrows)[, c("size", "mtime")])
  )

  meta$newCounts <- counts
  meta$finished <- as.character(Sys.time())
  meta$status <- "complete"
  meta$sourceArrowsUnchanged <- TRUE
  meta$suppressedSourceWrites <- scorer$state$skipped_writes
  final@projectMetadata$rerunQC <- meta

  if (stage2) {
    projHeme3 <- final
    save(projHeme3, file = file.path(root, "Proj", "projHeme3.rda"))
  } else {
    projHeme2 <- final
    save(projHeme2, file = file.path(root, "Proj", "projHeme2.rda"))
  }

  saveRDS(final, completed_file)
  barcode_use <- final$cellNames
  saveRDS(barcode_use, file.path(root, "barcode_use.rds"))
  saveRDS(barcode_use, file.path(root, "Proj", paste0(tissue, "_cellsPass_deDoublets.rds")))

  stopifnot(
    identical(readRDS(file.path(root, "barcode_use.rds")), final$cellNames),
    identical(readRDS(completed_file)$cellNames, final$cellNames)
  )

  grDevices::cairo_pdf(file.path(root, "Figure_qc.pdf"), width = 8, height = 7, family = "Arial", onefile = TRUE)
  if (!is.null(qcplot)) print(qcplot)
  grid::grid.newpage()
  grid::grid.text(
    paste(tissue, "QC and doublet filtering"),
    y = 0.95,
    gp = grid::gpar(fontfamily = "Arial", fontsize = 16)
  )
  shown <- counts
  shown$RemovedFraction <- sprintf("%.2f%%", 100 * shown$RemovedFraction)
  gridExtra::grid.table(
    shown,
    rows = NULL,
    theme = gridExtra::ttheme_minimal(base_size = 10, base_family = "Arial")
  )
  grid::grid.text(
    sprintf(
      "TSS >= %g; UQ >= %g; seed = %d; %s final cells",
      cut_tss, cut_uq, opts$seed, format(nCells(final), big.mark = ",")
    ),
    y = 0.12,
    gp = grid::gpar(fontfamily = "Arial", fontsize = 10)
  )

  scores <- rbind(first_scores, second_scores)
  p_hist <- ggplot2::ggplot(scores, ggplot2::aes(x = log10(1 + DoubletScore))) +
    ggplot2::geom_histogram(bins = 60, fill = "grey50") +
    ggplot2::facet_grid(Round ~ Sample) +
    ggplot2::theme_bw(base_family = "Arial", base_size = 9) +
    ggplot2::labs(
      title = paste(tissue, "doublet score distribution"),
      x = "log10(1 + DoubletScore)",
      y = "Cells"
    )
  if (!use_filter_doublets) {
    cut_lines <- data.frame(
      Sample = names(limits1),
      Cutoff = unname(limits1),
      Round = "Round 1",
      stringsAsFactors = FALSE
    )
    if (stage2) {
      cut_lines <- rbind(
        cut_lines,
        data.frame(
          Sample = names(limits2),
          Cutoff = unname(limits2),
          Round = "Round 2",
          stringsAsFactors = FALSE
        )
      )
    }
    p_hist <- p_hist + ggplot2::geom_vline(
      data = cut_lines,
      ggplot2::aes(xintercept = log10(1 + Cutoff)),
      linetype = "dashed"
    )
  }
  print(p_hist)
  grDevices::dev.off()

  logmsg(
    "COMPLETE | QC =", nCells(proj1),
    "| FINAL =", nCells(final),
    "| source Arrows unchanged = TRUE"
  )
  print(counts, row.names = FALSE)
  success <- TRUE
  invisible(counts)
}

validate_tissues <- function(opts) {
  suppressPackageStartupMessages(library(ArchR))
  cfg_all <- read_tissue_config(opts$config_tsv, tissue = opts$tissue)
  tissues <- unique(cfg_all$tissue)
  summary_list <- list()

  for (t in tissues) {
    root <- file.path(opts$output_dir, t)
    p <- readRDS(file.path(root, "Proj", "proj_passQC_deDoublets.rds"))
    z <- p@projectMetadata$rerunQC
    cells <- readRDS(file.path(root, "barcode_use.rds"))
    passed <- readRDS(file.path(root, "Proj", paste0(t, "_cellsPass_deDoublets.rds")))

    final_name <- if (!is.null(z$stage2_limits)) "projHeme3" else "projHeme2"
    env <- new.env()
    load(file.path(root, "Proj", paste0(final_name, ".rda")), env)

    expected_samples <- cfg_all$sample[cfg_all$tissue == t]
    stopifnot(
      identical(z$status, "complete"),
      identical(cells, p$cellNames),
      identical(cells, passed),
      identical(cells, env[[final_name]]$cellNames),
      setequal(unique(p$Sample), expected_samples),
      !anyDuplicated(cells),
      all(p$TSSEnrichment >= z$cutTSS),
      all(p$nFrags >= z$cutUQ),
      all(is.finite(p$DoubletScore)),
      all(p$DoubletScore >= 0),
      all(file.exists(getArrowFiles(p))),
      identical(z$sourceFileInfo, file.info(z$sourceArrows)[, c("size", "mtime")])
    )

    if (!identical(z$doubletMethod, "filterDoublets")) {
      bounds <- if (is.null(z$stage2_limits)) z$stage1_limits else z$stage2_limits
      stopifnot(all(p$DoubletScore <= unname(bounds[p$Sample])))
    }

    summary_list[[t]] <- data.frame(
      Tissue = t,
      TSS = z$cutTSS,
      UQ = z$cutUQ,
      QC = sum(z$newCounts$QC),
      Final = nCells(p),
      Removed = sum(z$newCounts$Removed),
      stringsAsFactors = FALSE
    )
  }

  ans <- do.call(rbind, summary_list)
  rownames(ans) <- NULL
  cat("VALIDATION_PASSED: filenames, barcode sets, QC/doublet bounds, and source Arrow immutability verified.\n")
  print(ans, row.names = FALSE)
  cat(
    "TOTAL_QC", sum(ans$QC),
    "TOTAL_FINAL", sum(ans$Final),
    "TOTAL_REMOVED", sum(ans$Removed), "\n"
  )
  invisible(ans)
}

if (sys.nframe() == 0L) {
  opts <- parse_cli_args(commandArgs(trailingOnly = TRUE))
  if (opts$help) {
    print_usage()
    quit(save = "no", status = 0L)
  }
  if (opts$validate) {
    validate_tissues(opts)
  } else {
    run_tissue(opts)
  }
}
