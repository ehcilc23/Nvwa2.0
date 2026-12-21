#!/usr/bin/env Rscript
# Global UUATAC-seq IterativeLSI dimensionality reduction, Seurat clustering,
# and UMAP embedding using standard ArchR routines (genome: mm10).

print_usage <- function() {
  cat(
    paste(
      "Usage:",
      "  Rscript 03_initial_clustering.R --input-rds <FILE> --output-rds <FILE> [options]",
      "",
      "Required arguments:",
      "  --input-rds FILE          Input merged initial ArchRProject RDS",
      "                            (e.g., Proj/proj_mouseFemale_initial.rds)",
      "  --output-rds FILE         Output clustered ArchRProject RDS",
      "                            (e.g., Proj/proj_mouseFemale.rds)",
      "",
      "Optional arguments:",
      "  --output-dir DIR          ArchR output/log directory",
      "                            (default: <dirname(output-rds)>/Output)",
      "  --var-features INT        Number of variable tiles for IterativeLSI (default: 9000)",
      "  --filter-quantile NUM     Upper quantile threshold for tile filtering (default: 0.95)",
      "  --iterations INT          Number of IterativeLSI iterations (default: 2)",
      "  --dims INT                Maximum LSI dimension to compute and use (default: 30)",
      "  --resolution NUM          Seurat clustering resolution (default: 0.9)",
      "  --n-outlier INT           Minimum cluster size / outlier threshold (default: 200)",
      "  --umap-neighbors INT      UMAP nNeighbors parameter (default: 210)",
      "  --umap-min-dist NUM       UMAP minDist parameter (default: 0.2)",
      "  --threads INT             Number of ArchR threads (default: 1)",
      "  --seed INT                Random seed for IterativeLSI, clustering, and UMAP (default: 42)",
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
    output_rds = NULL,
    output_dir = NULL,
    var_features = 9000L,
    filter_quantile = 0.95,
    iterations = 2L,
    dims = 30L,
    resolution = 0.9,
    n_outlier = 200L,
    umap_neighbors = 210L,
    umap_min_dist = 0.2,
    threads = 1L,
    seed = 42L,
    help = FALSE
  )

  i <- 1L
  n <- length(args)
  while (i <= n) {
    arg <- args[i]
    if (arg %in% c("-h", "--help")) {
      opts$help <- TRUE
      return(opts)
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
    } else if (key == "--output-rds") {
      opts$output_rds <- val
    } else if (key == "--output-dir") {
      opts$output_dir <- val
    } else if (key == "--var-features") {
      opts$var_features <- suppressWarnings(as.integer(val))
    } else if (key == "--filter-quantile") {
      opts$filter_quantile <- suppressWarnings(as.numeric(val))
    } else if (key == "--iterations") {
      opts$iterations <- suppressWarnings(as.integer(val))
    } else if (key == "--dims") {
      opts$dims <- suppressWarnings(as.integer(val))
    } else if (key == "--resolution") {
      opts$resolution <- suppressWarnings(as.numeric(val))
    } else if (key == "--n-outlier") {
      opts$n_outlier <- suppressWarnings(as.integer(val))
    } else if (key == "--umap-neighbors") {
      opts$umap_neighbors <- suppressWarnings(as.integer(val))
    } else if (key == "--umap-min-dist") {
      opts$umap_min_dist <- suppressWarnings(as.numeric(val))
    } else if (key == "--threads") {
      opts$threads <- suppressWarnings(as.integer(val))
    } else if (key == "--seed") {
      opts$seed <- suppressWarnings(as.integer(val))
    } else {
      stop("Unknown option: ", key, call. = FALSE)
    }
  }

  if (is.null(opts$input_rds) || !nzchar(opts$input_rds)) {
    stop("Missing required option: --input-rds", call. = FALSE)
  }
  if (is.null(opts$output_rds) || !nzchar(opts$output_rds)) {
    stop("Missing required option: --output-rds", call. = FALSE)
  }
  if (is.na(opts$var_features) || opts$var_features < 1L) {
    stop("Invalid --var-features: must be a positive integer.", call. = FALSE)
  }
  if (is.na(opts$filter_quantile) || opts$filter_quantile <= 0 || opts$filter_quantile > 1) {
    stop("Invalid --filter-quantile: must be in (0, 1].", call. = FALSE)
  }
  if (is.na(opts$iterations) || opts$iterations < 1L) {
    stop("Invalid --iterations: must be a positive integer.", call. = FALSE)
  }
  if (is.na(opts$dims) || opts$dims < 2L) {
    stop("Invalid --dims: must be an integer >= 2.", call. = FALSE)
  }
  if (is.na(opts$resolution) || opts$resolution <= 0) {
    stop("Invalid --resolution: must be a positive number.", call. = FALSE)
  }
  if (is.na(opts$n_outlier) || opts$n_outlier < 0L) {
    stop("Invalid --n-outlier: must be a non-negative integer.", call. = FALSE)
  }
  if (is.na(opts$umap_neighbors) || opts$umap_neighbors < 2L) {
    stop("Invalid --umap-neighbors: must be an integer >= 2.", call. = FALSE)
  }
  if (is.na(opts$umap_min_dist) || opts$umap_min_dist <= 0) {
    stop("Invalid --umap-min-dist: must be a positive number.", call. = FALSE)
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

  suppressPackageStartupMessages({
    library(ArchR)
    library(rhdf5)
  })

  addArchRThreads(threads = opts$threads)
  addArchRGenome("mm10")
  set.seed(opts$seed)

  output_rds <- opts$output_rds
  dir.create(dirname(output_rds), recursive = TRUE, showWarnings = FALSE)
  archr_out_dir <- if (!is.null(opts$output_dir) && nzchar(opts$output_dir)) {
    opts$output_dir
  } else {
    file.path(dirname(output_rds), "Output")
  }
  dir.create(archr_out_dir, recursive = TRUE, showWarnings = FALSE)
  archr_out_dir <- normalizePath(archr_out_dir, mustWork = TRUE)

  log_dir <- file.path(archr_out_dir, "ArchRLogs")
  dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)
  logFile <- createLogFile("addIterativeLSI", logDir = log_dir)

  proj <- readRDS(opts$input_rds)
  input_cells <- proj$cellNames
  input_arrows <- getArrowFiles(proj)
  stopifnot(
    length(input_cells) > 0L,
    !anyDuplicated(input_cells),
    all(file.exists(input_arrows)),
    all(c("Sample", "nFrags") %in% colnames(proj@cellColData))
  )

  proj@projectMetadata$outputDirectory <- archr_out_dir
  dir.create(getOutputDirectory(proj), recursive = TRUE, showWarnings = FALSE)

  dims_to_use <- seq_len(opts$dims)

  message(
    "Step 1/3 - Global IterativeLSI: ", length(input_cells),
    " cells; ", opts$var_features, " features; iterations = ", opts$iterations,
    "; dims = 1:", opts$dims
  )
  proj <- addIterativeLSI(
    ArchRProj = proj,
    filterQuantile = opts$filter_quantile,
    useMatrix = "TileMatrix",
    name = "IterativeLSI",
    saveIterations = FALSE,
    iterations = opts$iterations,
    seed = opts$seed,
    clusterParams = list(
      resolution = opts$resolution,
      sampleCells = NULL,
      maxClusters = NULL,
      n.start = 10
    ),
    force = TRUE,
    varFeatures = opts$var_features,
    dimsToUse = dims_to_use,
    logFile = logFile
  )

  message(
    "Step 2/3 - Seurat clustering: resolution = ", opts$resolution,
    "; nOutlier = ", opts$n_outlier
  )
  proj <- addClusters(
    input = proj,
    maxClusters = NULL,
    reducedDims = "IterativeLSI",
    method = "Seurat",
    nOutlier = opts$n_outlier,
    name = "Clusters_filtered",
    force = TRUE,
    resolution = opts$resolution,
    seed = opts$seed,
    logFile = logFile
  )

  message(
    "Step 3/3 - UMAP embedding: nNeighbors = ", opts$umap_neighbors,
    "; minDist = ", opts$umap_min_dist, "; metric = cosine"
  )
  proj <- addUMAP(
    ArchRProj = proj,
    reducedDims = "IterativeLSI",
    name = "UMAP",
    nNeighbors = opts$umap_neighbors,
    minDist = opts$umap_min_dist,
    metric = "cosine",
    force = TRUE,
    saveModel = FALSE,
    seed = opts$seed
  )

  stopifnot(
    identical(proj$cellNames, input_cells),
    identical(getArrowFiles(proj), input_arrows),
    !anyNA(proj$Clusters_filtered),
    identical(rownames(proj@embeddings$UMAP$df), input_cells),
    all(is.finite(as.matrix(proj@embeddings$UMAP$df)))
  )

  proj@projectMetadata$initialClustering <- list(
    input = normalizePath(opts$input_rds, mustWork = TRUE),
    seed = opts$seed,
    threads = opts$threads,
    varFeatures = opts$var_features,
    filterQuantile = opts$filter_quantile,
    iterations = opts$iterations,
    dimsToUse = dims_to_use,
    resolution = opts$resolution,
    nOutlier = opts$n_outlier,
    clusterColumn = "Clusters_filtered",
    nNeighbors = opts$umap_neighbors,
    minDist = opts$umap_min_dist,
    metric = "cosine",
    cells = length(input_cells),
    clusters = length(unique(proj$Clusters_filtered)),
    ArchR = as.character(packageVersion("ArchR")),
    completed = as.character(Sys.time())
  )

  tmp_rds <- tempfile(".initial_cluster_", tmpdir = dirname(output_rds), fileext = ".rds")
  on.exit(if (file.exists(tmp_rds)) unlink(tmp_rds), add = TRUE)
  saveRDS(proj, file = tmp_rds)
  stopifnot(file.rename(tmp_rds, output_rds))

  message("Saved clustered ArchRProject: ", output_rds)
  print(table(proj$Clusters_filtered))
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
