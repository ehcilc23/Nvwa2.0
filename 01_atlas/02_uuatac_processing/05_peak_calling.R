#!/usr/bin/env Rscript
# Pseudo-bulk group coverage generation, MACS2 reproducible peak calling, and
# PeakMatrix construction on an annotated mouse UUATAC-seq ArchRProject (mm10).
#
# Saves stage checkpoints after addGroupCoverages, addReproduciblePeakSet, and
# addPeakMatrix. Keeps data.table OpenMP threads = 1 and addPeakMatrix threads = 1
# for safe forked MACS2 execution and reliable HDF5 Arrow updates.

print_usage <- function() {
  cat(
    paste(
      "Usage:",
      "  Rscript 05_peak_calling.R --input-rds <FILE> --output-dir <DIR> [options]",
      "",
      "Required arguments:",
      "  --input-rds FILE          Input annotated ArchRProject RDS",
      "  --output-dir DIR          Directory for stage checkpoint RDS files",
      "                            (<prefix>_coverages.rds, <prefix>_peakset.rds, <prefix>_peak.rds)",
      "",
      "Optional arguments:",
      "  --group-by COL            cellColData column for pseudo-bulk peak calling",
      "                            (default: sub_celltype)",
      "  --macs2-path PATH         Path to MACS2 executable (default: Sys.which('macs2'))",
      "  --threads INT             Worker threads for addReproduciblePeakSet (default: 8;",
      "                            addPeakMatrix and data.table stay single-threaded)",
      "  --prefix STR              Output RDS filename prefix (default: proj_mouseFemale)",
      "  --archr-output-dir DIR    Optional override for ArchRProject outputDirectory",
      "  --seed INT                Random seed (default: 42)",
      "  --compute-marker-peaks    Also run Wilcoxon getMarkerFeatures on PeakMatrix",
      "                            (default: off)",
      "  -h, --help                Show this help message and exit",
      sep = "\n"
    ),
    "\n",
    sep = ""
  )
}

parse_cli_args <- function(args) {
  opts <- list(
    input_rds = NULL,
    output_dir = NULL,
    group_by = "sub_celltype",
    macs2_path = unname(Sys.which("macs2")),
    threads = 8L,
    prefix = "proj_mouseFemale",
    archr_output_dir = NULL,
    seed = 42L,
    compute_marker_peaks = FALSE,
    help = FALSE
  )

  i <- 1L
  n <- length(args)
  while (i <= n) {
    arg <- args[i]
    if (arg %in% c("-h", "--help")) {
      opts$help <- TRUE
      return(opts)
    } else if (arg == "--compute-marker-peaks") {
      opts$compute_marker_peaks <- TRUE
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

    if (key == "--input-rds") {
      opts$input_rds <- val
    } else if (key == "--output-dir") {
      opts$output_dir <- val
    } else if (key == "--group-by") {
      opts$group_by <- val
    } else if (key == "--macs2-path") {
      opts$macs2_path <- val
    } else if (key == "--threads") {
      opts$threads <- suppressWarnings(as.integer(val))
    } else if (key == "--prefix") {
      opts$prefix <- val
    } else if (key == "--archr-output-dir") {
      opts$archr_output_dir <- val
    } else if (key == "--seed") {
      opts$seed <- suppressWarnings(as.integer(val))
    } else {
      stop("Unknown option: ", key, call. = FALSE)
    }
  }

  if (is.null(opts$input_rds) || !nzchar(opts$input_rds)) {
    stop("Missing required option: --input-rds", call. = FALSE)
  }
  if (is.null(opts$output_dir) || !nzchar(opts$output_dir)) {
    stop("Missing required option: --output-dir", call. = FALSE)
  }
  if (is.null(opts$group_by) || !nzchar(opts$group_by)) {
    stop("Invalid --group-by: must be a non-empty column name.", call. = FALSE)
  }
  if (is.na(opts$threads) || opts$threads < 1L) {
    stop("Invalid --threads: must be a positive integer.", call. = FALSE)
  }
  if (is.na(opts$seed)) {
    stop("Invalid --seed: must be an integer.", call. = FALSE)
  }

  opts
}

main <- function(opts) {
  if (!file.exists(opts$input_rds)) {
    stop("Input RDS file not found: ", opts$input_rds, call. = FALSE)
  }
  if (is.null(opts$macs2_path) || !nzchar(opts$macs2_path)) {
    stop("MACS2 executable not found on PATH; specify --macs2-path explicitly.", call. = FALSE)
  }
  if (!file.exists(opts$macs2_path) || file.access(opts$macs2_path, 1) != 0L) {
    stop("MACS2 path is missing or not executable: ", opts$macs2_path, call. = FALSE)
  }

  suppressPackageStartupMessages({
    library(ArchR)
    library(parallel)
    library(BSgenome.Mmusculus.UCSC.mm10)
  })

  set.seed(opts$seed)
  # Prevent OpenMP thread oversubscription under forked mclapply workers in MACS2 peak calling.
  data.table::setDTthreads(1L)
  addArchRThreads(threads = 1L)
  addArchRGenome("mm10")

  dir.create(opts$output_dir, recursive = TRUE, showWarnings = FALSE)
  output_dir <- normalizePath(opts$output_dir, mustWork = TRUE)

  proj <- readRDS(opts$input_rds)
  stopifnot(inherits(proj, "ArchRProject"))
  if (!opts$group_by %in% colnames(proj@cellColData)) {
    stop("Grouping column '", opts$group_by, "' not found in cellColData.", call. = FALSE)
  }

  # Drop cells with missing group labels prior to coverage and peak calling.
  group_vals <- proj@cellColData[[opts$group_by]]
  n_na <- sum(is.na(group_vals))
  if (n_na > 0L) {
    message("Removing ", n_na, " cells with NA in '", opts$group_by, "'.")
    proj <- proj[!is.na(group_vals), ]
  }

  if (!is.null(opts$archr_output_dir) && nzchar(opts$archr_output_dir)) {
    dir.create(opts$archr_output_dir, recursive = TRUE, showWarnings = FALSE)
    proj@projectMetadata$outputDirectory <- normalizePath(opts$archr_output_dir, mustWork = TRUE)
  }
  dir.create(getOutputDirectory(proj), recursive = TRUE, showWarnings = FALSE)

  # Pre-flight verification before long-running peak calling stages.
  arrows <- getArrowFiles(proj)
  stopifnot(
    dir.exists(getOutputDirectory(proj)),
    all(file.exists(arrows)),
    all(file.access(arrows, 2) == 0L),
    !anyNA(proj@cellColData[[opts$group_by]])
  )

  message(
    "tempdir = ", tempdir(),
    " | DTthreads = ", data.table::getDTthreads(),
    " | peakThreads = ", opts$threads,
    " | groupBy = ", opts$group_by,
    " | nCells = ", nCells(proj)
  )

  # Stage 1: Pseudo-bulk group coverages
  message("Stage 1/3 - Running addGroupCoverages...")
  proj <- addGroupCoverages(ArchRProj = proj, groupBy = opts$group_by)
  cov_rds <- file.path(output_dir, paste0(opts$prefix, "_coverages.rds"))
  saveRDS(proj, cov_rds)
  message("Saved coverage checkpoint: ", cov_rds)

  # Stage 2: Reproducible peak set via MACS2
  message("Stage 2/3 - Running addReproduciblePeakSet with MACS2 (", opts$threads, " threads)...")
  proj <- addReproduciblePeakSet(
    ArchRProj = proj,
    groupBy = opts$group_by,
    pathToMacs2 = opts$macs2_path,
    threads = opts$threads
  )
  peakset_rds <- file.path(output_dir, paste0(opts$prefix, "_peakset.rds"))
  saveRDS(proj, peakset_rds)
  message("Saved peakset checkpoint: ", peakset_rds)

  # Stage 3: PeakMatrix written single-threaded to Arrow files
  message("Stage 3/3 - Running addPeakMatrix (threads = 1)...")
  proj <- addPeakMatrix(proj, threads = 1L)
  peak_rds <- file.path(output_dir, paste0(opts$prefix, "_peak.rds"))
  saveRDS(proj, peak_rds)
  message("Saved peak-matrix project: ", peak_rds)

  print(getAvailableMatrices(proj))

  if (opts$compute_marker_peaks) {
    message("Computing Wilcoxon marker peaks by '", opts$group_by, "'...")
    markers_peaks <- getMarkerFeatures(
      ArchRProj = proj,
      useMatrix = "PeakMatrix",
      groupBy = opts$group_by,
      bias = c("TSSEnrichment", "log10(nFrags)"),
      testMethod = "wilcoxon"
    )
    marker_rds <- file.path(output_dir, paste0("markersPeaks_by_", opts$group_by, ".rds"))
    saveRDS(markers_peaks, file = marker_rds)
    message("Saved marker peaks: ", marker_rds)
  }

  invisible(proj)
}

if (sys.nframe() == 0L) {
  opts <- parse_cli_args(commandArgs(trailingOnly = TRUE))
  if (opts$help) {
    print_usage()
    quit(save = "no", status = 0L)
  }
  main(opts)
}
