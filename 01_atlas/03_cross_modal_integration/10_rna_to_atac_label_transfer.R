#!/usr/bin/env Rscript
# Genome-wide RNA -> ATAC main cell-type label transfer using ArchR 1.0.2 and
# Seurat 4.x (addGeneIntegrationMatrix with addToArrow = FALSE).
#
# Configuration may be supplied via a JSON file (--config) and/or overridden via
# CLI flags (--rna-rds, --atac-rds, --mapping-xlsx, --output-dir, --threads,
# --seed, --check-only, --overwrite).
#
# Default mode is global unconstrained integration (groupATAC = NULL,
# groupList = NULL) across shared main cell types with reference quality
# filtering. All eligible RNA cells remain in the candidate pool and ArchR
# subsamples up to sample_cells_rna per integration block independently.
# Source RNA RDS, ATAC RDS, and Arrow files are treated strictly read-only.

suppressPackageStartupMessages(library(optparse))

DEFAULT_CONFIG <- list(
  rna_rds = NULL,
  atac_rds = NULL,
  mapping_xlsx = NULL,
  output_dir = NULL,
  result_name = "proj_UURNA_main_celltype_transfer.rds",
  threads = 8L,
  seed = 42L,
  reduced_dims = "IterativeLSI",
  dims_to_use = 1:30,
  n_genes = 2000L,
  sample_cells_atac = 10000L,
  # Per-block RNA subsampling cap inside ArchR (not a cap on the full RNA pool).
  sample_cells_rna = 100000L,
  # Minimum candidate RNA cells per (scope, main_celltype); evaluated globally in global mode.
  min_rna_per_type_scope = 25L,
  # 'global': single unconstrained pool; 'tissue': match non-immune cells within tissue.
  constraint_mode = "global",
  # Only active when constraint_mode == 'tissue'; pools non-microglia immune cells if TRUE.
  pool_immune = FALSE,
  use_imputation = TRUE,
  # Prediction scores are uncalibrated; NA retains the top label without thresholding.
  min_prediction_score = NA_real_,
  overwrite = FALSE
)

RUN_STATE <- new.env(parent = emptyenv())
RUN_STATE$log_path <- NULL
RUN_STATE$check_only <- FALSE

build_option_parser <- function() {
  OptionParser(
    usage = "%prog [--config label_transfer.json] [options]",
    description = paste(
      "Run read-only RNA -> ATAC main cell-type label transfer via ArchR addGeneIntegrationMatrix.",
      "Provide paths and parameters via --config JSON and/or CLI options."
    ),
    option_list = list(
      make_option("--config", type = "character", default = NULL,
                  help = "Path to JSON configuration file overriding default settings"),
      make_option("--rna-rds", dest = "rna_rds", type = "character", default = NULL,
                  help = "Path to UURNA reference Seurat .rds file"),
      make_option("--atac-rds", dest = "atac_rds", type = "character", default = NULL,
                  help = "Path to UUATAC ArchRProject .rds file"),
      make_option("--mapping-xlsx", dest = "mapping_xlsx", type = "character", default = NULL,
                  help = "Path to Excel mapping workbook (sheets: celltype_mapping, ATAC_subanno_mapping)"),
      make_option("--output-dir", dest = "output_dir", type = "character", default = NULL,
                  help = "Output directory for transferred ArchRProject RDS and log file"),
      make_option("--result-name", dest = "result_name", type = "character", default = NULL,
                  help = "Output RDS filename inside --output-dir [default: proj_UURNA_main_celltype_transfer.rds]"),
      make_option("--threads", type = "integer", default = NULL,
                  help = "Number of ArchR parallel threads [default: 8]"),
      make_option("--seed", type = "integer", default = NULL,
                  help = "Random seed [default: 42]"),
      make_option("--constraint-mode", dest = "constraint_mode", type = "character", default = NULL,
                  help = "Integration pairing mode: 'global' or 'tissue' [default: global]"),
      make_option("--check-only", dest = "check_only", action = "store_true", default = FALSE,
                  help = "Validate objects, Arrow files, RNA counts, and transfer plan without running integration"),
      make_option("--overwrite", action = "store_true", default = FALSE,
                  help = "Overwrite an existing output RDS file")
    )
  )
}

resolve_config <- function(opt) {
  config <- DEFAULT_CONFIG
  if (!is.null(opt$config)) {
    if (!file.exists(opt$config)) {
      stop("Configuration JSON file not found: ", opt$config)
    }
    if (!requireNamespace("jsonlite", quietly = TRUE)) {
      stop("Package 'jsonlite' is required when using --config")
    }
    user_cfg <- jsonlite::fromJSON(opt$config, simplifyVector = TRUE)
    if (!is.list(user_cfg) || is.null(names(user_cfg))) {
      stop("--config must contain a JSON object with named configuration keys")
    }
    unknown_keys <- setdiff(names(user_cfg), names(DEFAULT_CONFIG))
    if (length(unknown_keys)) {
      stop("Unknown key(s) in --config: ", paste(unknown_keys, collapse = ", "))
    }
    for (k in names(user_cfg)) {
      val <- user_cfg[[k]]
      if (k == "min_prediction_score") {
        config[[k]] <- if (is.null(val) || length(val) == 0L || is.na(val)) NA_real_ else as.numeric(val)
      } else if (k == "dims_to_use") {
        if (length(val) == 1L && is.numeric(val) && val >= 2) {
          config[[k]] <- seq_len(as.integer(val))
        } else {
          config[[k]] <- as.integer(val)
        }
      } else if (k %in% c("threads", "seed", "n_genes", "sample_cells_atac",
                          "sample_cells_rna", "min_rna_per_type_scope")) {
        config[[k]] <- as.integer(val)
      } else if (k %in% c("pool_immune", "use_imputation", "overwrite")) {
        config[[k]] <- as.logical(val)
      } else {
        config[[k]] <- val
      }
    }
  }

  cli_scalar_keys <- c(
    "rna_rds", "atac_rds", "mapping_xlsx", "output_dir",
    "result_name", "threads", "seed", "constraint_mode"
  )
  for (k in cli_scalar_keys) {
    if (!is.null(opt[[k]])) {
      config[[k]] <- opt[[k]]
    }
  }
  if (isTRUE(opt$overwrite)) {
    config$overwrite <- TRUE
  }
  config
}

normalize_space <- function(x) {
  trimws(gsub("[[:space:]\u00a0]+", " ", as.character(x), perl = TRUE))
}

normalize_tissue <- function(x) {
  x <- normalize_space(x)
  x[x %in% c("Brain", "BrainStem", "Cerebellum", "Diencephalon", "SpinalCord", "Telencephalon")] <- "CNS"
  x[x == "Pituitary"] <- "PituitaryGland"
  x
}

as_flag <- function(x) {
  if (is.logical(x)) {
    return(!is.na(x) & x)
  }
  !is.na(x) & tolower(as.character(x)) %in% c("true", "t", "1", "yes")
}

require_columns <- function(df, cols, label) {
  missing <- setdiff(cols, names(df))
  if (length(missing)) stop(label, " is missing required column(s): ", paste(missing, collapse = ", "))
}

check_mapping <- function(df, label_col, label) {
  if (anyNA(df[[label_col]]) || anyDuplicated(df[[label_col]]) ||
      anyNA(df$main_celltype) || any(!nzchar(df$main_celltype))) {
    stop(label, " contains duplicate labels or empty main_celltype entries.")
  }
}

make_scope <- function(tissue, main_celltype, config) {
  if (config$constraint_mode == "global") {
    return(rep("Global", length(tissue)))
  }
  scope <- normalize_tissue(tissue)
  if (config$pool_immune) {
    immune <- c("B_cell", "T_cell", "NK_cell", "Macrophage", "Dendritic_cell", "Plasma_cell")
    scope[main_celltype %in% immune] <- "Immune_pool"
  }
  scope
}

# Pure metadata planning step decoupled from ArchR computation to audit
# reference coverage and integration grouping ahead of anchor calculation.
make_transfer_plan <- function(rna_meta, atac_meta, rmap, amap, config) {
  require_columns(rna_meta, c("celltype_V1", "main_celltype", "tissue"), "RNA metadata")
  require_columns(atac_meta, c("subanno", "Tissue"), "ATAC metadata")

  ri <- match(as.character(rna_meta$celltype_V1), rmap$celltype_v1)
  if (anyNA(ri)) stop("RNA metadata contains celltype_V1 labels absent from the mapping table.")
  expected <- as.character(rmap$main_celltype[ri])
  if (!identical(as.character(rna_meta$main_celltype), expected)) {
    stop("RNA main_celltype column does not match the mapping table; harmonize RNA annotations first.")
  }

  aa <- normalize_space(atac_meta$subanno)
  missing_annotation <- is.na(aa) | !nzchar(aa)
  aa[missing_annotation] <- "Unannotated"
  ai <- match(aa, amap$subanno)
  if (anyNA(ai)) {
    stop(
      "ATAC metadata contains subanno labels absent from the mapping table: ",
      paste(unique(aa[is.na(ai)]), collapse = ", ")
    )
  }
  atac_main <- as.character(amap$main_celltype[ai])

  rna_scope <- make_scope(rna_meta$tissue, expected, config)
  atac_scope <- make_scope(atac_meta$Tissue, atac_main, config)
  valid_scope_rna <- !is.na(rna_scope) & nzchar(rna_scope)
  valid_scope_atac <- !is.na(atac_scope) & nzchar(atac_scope)
  rna_ok <- as_flag(rmap$use_for_label_transfer[ri]) & valid_scope_rna

  key <- function(scope, main) paste(scope, main, sep = "\r")
  scope_counts <- as.data.frame(table(rna_scope[rna_ok], expected[rna_ok]), stringsAsFactors = FALSE)
  names(scope_counts) <- c("scope", "main_celltype", "n_cells")
  sparse_reference_groups <- scope_counts[
    scope_counts$n_cells > 0L & scope_counts$n_cells < config$min_rna_per_type_scope,
    ,
    drop = FALSE
  ]
  available <- scope_counts[scope_counts$n_cells >= config$min_rna_per_type_scope, , drop = FALSE]
  rna_ok <- rna_ok & key(rna_scope, expected) %in% key(available$scope, available$main_celltype)

  # Restrict transfer to explicitly shared classes so uncovered ATAC classes are
  # not forcibly reassigned to an unrelated nearest neighbor.
  supported_main <- intersect(unique(expected[rna_ok]), unique(atac_main))
  rna_ok <- rna_ok & expected %in% supported_main

  status <- rep("rna_type_uncovered", nrow(atac_meta))
  status[missing_annotation] <- "subanno_missing"
  query_ok <- !missing_annotation & atac_main %in% supported_main
  status[query_ok] <- "pending"
  status[query_ok & !valid_scope_atac] <- "missing_tissue"
  query_ok <- query_ok & valid_scope_atac

  available_scopes <- unique(rna_scope[rna_ok])
  no_scope <- query_ok & !atac_scope %in% available_scopes
  status[no_scope] <- "no_reference_scope"
  query_ok[no_scope] <- FALSE

  available_keys <- unique(key(rna_scope[rna_ok], expected[rna_ok]))
  no_local_type <- query_ok & !key(atac_scope, atac_main) %in% available_keys
  status[no_local_type] <- "no_reference_type_in_scope"
  query_ok[no_local_type] <- FALSE

  groups <- list()
  selected_rna <- character()
  group_summary <- list()
  for (sc in sort(unique(atac_scope[query_ok]))) {
    ridx <- which(rna_ok & rna_scope == sc)
    aidx <- which(query_ok & atac_scope == sc)
    classes <- sort(unique(expected[ridx]))
    # Keep all eligible RNA cells in the reference pool; ArchR subsamples
    # up to sampleCellsRNA independently for each ATAC integration block.
    rcells <- rownames(rna_meta)[ridx]
    acells <- rownames(atac_meta)[aidx]
    groups[[sc]] <- list(ATAC = acells, RNA = rcells)
    selected_rna <- c(selected_rna, rcells)
    group_summary[[sc]] <- data.frame(
      scope = sc,
      n_atac = length(acells),
      n_rna_available = length(ridx),
      n_rna_reference = length(rcells),
      n_rna_types = length(classes),
      sample_cells_rna_per_block = config$sample_cells_rna
    )
  }
  if (!length(groups)) {
    stop("No ATAC cells satisfy the reference coverage and scope rules.")
  }

  query_cells <- rownames(atac_meta)[query_ok]
  group_cells <- unlist(lapply(groups, `[[`, "ATAC"), use.names = FALSE)
  stopifnot(
    !anyDuplicated(group_cells),
    setequal(group_cells, query_cells),
    !anyDuplicated(selected_rna),
    all(status[query_ok] == "pending")
  )

  ref_meta <- rna_meta[selected_rna, c("celltype_V1", "main_celltype", "tissue"), drop = FALSE]
  ref_meta$transfer_scope <- rna_scope[match(selected_rna, rownames(rna_meta))]
  list(
    groups = groups,
    group_summary = do.call(rbind, group_summary),
    query_cells = query_cells,
    reference_cells = selected_rna,
    reference_metadata = ref_meta,
    atac_main = atac_main,
    atac_scope = atac_scope,
    initial_status = status,
    rna_eligible_cells = rownames(rna_meta)[rna_ok],
    rna_scope = rna_scope,
    sparse_reference_groups = sparse_reference_groups
  )
}

# Quantify how many ATAC cells match each predicted RNA reference barcode.
# Zero matches does not imply a reference cell was never sampled in any block.
summarize_reference_matches <- function(pred_cell, reference_metadata) {
  ref_cells <- rownames(reference_metadata)
  idx <- match(pred_cell, ref_cells)
  if (!length(ref_cells) || anyDuplicated(ref_cells) || anyNA(idx)) {
    stop("Invalid RNA reference barcodes encountered when summarizing match concentration.")
  }
  counts <- tabulate(idx, nbins = length(ref_cells))

  summarize_counts <- function(x) {
    used <- x[x > 0L]
    n_atac <- sum(x)
    q <- if (length(used)) as.numeric(quantile(used, c(.5, .9, .99), names = FALSE)) else rep(NA_real_, 3L)
    top_share <- if (length(used)) {
      sum(head(sort(used, decreasing = TRUE), ceiling(.01 * length(used)))) / n_atac
    } else {
      NA_real_
    }
    data.frame(
      n_atac_transferred = n_atac,
      n_rna_reference = length(x),
      n_rna_matched = length(used),
      n_rna_unmatched = sum(x == 0L),
      reference_match_fraction = length(used) / length(x),
      mean_atac_per_matched_rna = if (length(used)) mean(used) else NA_real_,
      median_atac_per_matched_rna = q[1L],
      p90_atac_per_matched_rna = q[2L],
      p99_atac_per_matched_rna = q[3L],
      max_atac_per_rna = if (length(used)) max(used) else 0L,
      top_1pct_of_matched_rna_atac_fraction = top_share
    )
  }

  by_type <- split(seq_along(ref_cells), reference_metadata$main_celltype, drop = TRUE)
  by_main_celltype <- do.call(rbind, lapply(names(by_type), function(cl) {
    cbind(main_celltype = cl, summarize_counts(counts[by_type[[cl]]]))
  }))
  rownames(by_main_celltype) <- NULL
  list(
    summary = summarize_counts(counts),
    by_main_celltype = by_main_celltype,
    per_rna = data.frame(
      rna_cell = ref_cells,
      main_celltype = reference_metadata$main_celltype,
      transfer_scope = reference_metadata$transfer_scope,
      n_atac = counts
    )
  )
}

preflight_atac <- function(proj, config) {
  if (!inherits(proj, "ArchRProject")) stop("ATAC input is not an ArchRProject.")
  af <- ArchR::getArrowFiles(proj)
  if (!all(file.exists(af))) {
    stop("Arrow file(s) not found:\n", paste(af[!file.exists(af)], collapse = "\n"))
  }
  if (!all(file.access(af, 4) == 0L)) stop("One or more Arrow files are not readable.")
  if (!"GeneScoreMatrix" %in% ArchR::getAvailableMatrices(proj)) {
    stop("Arrow files lack GeneScoreMatrix.")
  }
  if (!config$reduced_dims %in% names(proj@reducedDims)) {
    stop("Requested reducedDims not found in ArchRProject: ", config$reduced_dims)
  }
  rd <- ArchR::getReducedDims(
    proj,
    reducedDims = config$reduced_dims,
    dimsToUse = config$dims_to_use
  )
  if (ncol(rd) < 2L || !all(proj$cellNames %in% rownames(rd))) {
    stop("IterativeLSI dimensions or cell names are incomplete.")
  }
  invisible(af)
}

main <- function() {
  opt <- parse_args(build_option_parser())
  check_only <- isTRUE(opt$check_only)
  RUN_STATE$check_only <- check_only
  config <- resolve_config(opt)

  required_paths <- c("rna_rds", "atac_rds", "mapping_xlsx")
  if (!check_only) required_paths <- c(required_paths, "output_dir")
  missing_paths <- required_paths[vapply(required_paths, function(k) {
    is.null(config[[k]]) || !nzchar(trimws(as.character(config[[k]])))
  }, logical(1))]
  if (length(missing_paths)) {
    stop(
      "Missing required configuration path(s): ",
      paste(missing_paths, collapse = ", "),
      " (provide via --config JSON or CLI flags)"
    )
  }

  if (!config$constraint_mode %in% c("tissue", "global")) {
    stop("constraint_mode must be 'tissue' or 'global'.")
  }
  if (config$threads < 1L || config$sample_cells_rna < 100L ||
      config$sample_cells_atac < 100L || config$min_rna_per_type_scope < 1L ||
      config$n_genes < 200L || length(config$dims_to_use) < 2L) {
    stop("Invalid sampling, gene, dimension, or thread parameters.")
  }
  if (!is.na(config$min_prediction_score) &&
      (config$min_prediction_score < 0 || config$min_prediction_score > 1)) {
    stop("min_prediction_score must be NA or a numeric value in [0, 1].")
  }
  for (p in c(config$rna_rds, config$atac_rds, config$mapping_xlsx)) {
    if (!file.exists(p)) stop("Input file not found: ", p)
  }
  if (!check_only) {
    result <- file.path(config$output_dir, config$result_name)
    if (file.exists(result) && !isTRUE(config$overwrite)) {
      stop("Output already exists; choose a new --output-dir or pass --overwrite: ", result)
    }
  }

  for (pkg in c("ArchR", "Seurat", "openxlsx", "Matrix")) {
    if (!requireNamespace(pkg, quietly = TRUE)) stop("Missing required R package: ", pkg)
  }
  # ArchR 1.0.2 accesses Seurat Assay@data slots directly and requires Seurat 4.x.
  if (packageVersion("Seurat") >= "5.0.0" || packageVersion("SeuratObject") >= "5.0.0") {
    stop("This script targets ArchR 1.0.2 / Seurat 4.x; run in an environment with Seurat and SeuratObject < 5.0.0.")
  }

  suppressPackageStartupMessages({
    library(ArchR)
    library(Seurat)
  })

  work_dir <- tempfile(pattern = "UURNA_label_transfer_")
  dir.create(work_dir, recursive = TRUE)
  old_wd <- getwd()
  on.exit(
    {
      setwd(old_wd)
      unlink(work_dir, recursive = TRUE)
    },
    add = TRUE
  )
  # Isolate temporary ArchR integration blocks, imputation weights, and scratch
  # files inside work_dir rather than polluting the caller's working directory.
  setwd(work_dir)

  log_con <- NULL
  if (!check_only) {
    dir.create(config$output_dir, recursive = TRUE, showWarnings = FALSE)
    config$output_dir <- normalizePath(config$output_dir, mustWork = TRUE)
    result <- file.path(config$output_dir, config$result_name)
    log_path <- file.path(config$output_dir, "label_transfer.log")
    RUN_STATE$log_path <- log_path
    log_con <- file(log_path, open = "at")
    initial_output_sinks <- sink.number()
    initial_message_sink <- sink.number(type = "message")
    sink(log_con, split = TRUE)
    sink(log_con, type = "message")
    on.exit(
      {
        if (sink.number(type = "message") != initial_message_sink) sink(type = "message")
        while (sink.number() > initial_output_sinks) sink()
        close(log_con)
      },
      add = TRUE
    )
  } else {
    log_path <- file.path(work_dir, "preflight.log")
  }

  cat("\n", format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
      " Starting RNA -> ATAC main cell-type label transfer\n", sep = "")
  print(config)
  versions <- vapply(
    c("ArchR", "Seurat", "SeuratObject", "Matrix", "openxlsx"),
    function(p) as.character(packageVersion(p)),
    character(1)
  )
  print(versions)

  set.seed(config$seed)
  ArchR::addArchRThreads(threads = config$threads)

  rmap <- openxlsx::read.xlsx(config$mapping_xlsx, sheet = "celltype_mapping")
  amap <- openxlsx::read.xlsx(config$mapping_xlsx, sheet = "ATAC_subanno_mapping")
  require_columns(rmap, c("celltype_v1", "main_celltype", "use_for_label_transfer"), "RNA mapping")
  require_columns(amap, c("subanno", "main_celltype"), "ATAC mapping")
  amap$subanno <- normalize_space(amap$subanno)
  check_mapping(rmap, "celltype_v1", "RNA mapping")
  check_mapping(amap, "subanno", "ATAC mapping")

  cat(format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"), " Reading ATAC project and verifying Arrow/LSI...\n", sep = "")
  proj <- readRDS(config$atac_rds)
  arrows <- preflight_atac(proj, config)
  # Record Arrow file sizes and mtimes to verify read-only integrity after transfer.
  arrow_state_before <- file.info(arrows)[, c("size", "mtime"), drop = FALSE]
  original_cells <- proj$cellNames
  original_annotation <- as.data.frame(proj@cellColData)[, c("celltype", "subanno"), drop = FALSE]
  atac_meta <- as.data.frame(proj@cellColData)
  stopifnot(identical(rownames(atac_meta), original_cells))

  cat(format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"), " Reading RNA Seurat object...\n", sep = "")
  rna <- readRDS(config$rna_rds)
  if (!inherits(rna, "Seurat") || !"RNA" %in% names(rna@assays)) {
    stop("RNA input must be a Seurat object with an RNA assay.")
  }
  rna_meta <- rna@meta.data
  stopifnot(identical(rownames(rna_meta), colnames(rna)))

  plan <- make_transfer_plan(rna_meta, atac_meta, rmap, amap, config)
  cat("Grouping summary and full RNA reference pool:\n")
  print(plan$group_summary, row.names = FALSE)
  cat("Scope x main_celltype groups excluded below min_rna_per_type_scope:\n")
  print(plan$sparse_reference_groups, row.names = FALSE)
  cat("Pre-transfer ATAC status counts:\n")
  print(table(plan$initial_status))
  cat(
    "Eligible RNA candidates: ", length(plan$rna_eligible_cells),
    "; retained in full reference pool: ", length(plan$reference_cells),
    "; ATAC query cells: ", length(plan$query_cells), "\n",
    sep = ""
  )
  stopifnot(all(plan$group_summary$n_rna_available == plan$group_summary$n_rna_reference))
  cat(
    "ArchR independently samples up to ", config$sample_cells_rna,
    " RNA cells per ATAC block across the full reference pool.\n",
    sep = ""
  )

  raw_counts <- Seurat::GetAssayData(rna, assay = "RNA", slot = "counts")
  if (ncol(raw_counts) != nrow(rna_meta) || nrow(raw_counts) < config$n_genes) {
    stop("Invalid RNA counts matrix dimensions.")
  }
  if (anyDuplicated(rownames(raw_counts))) {
    stop("Duplicate gene identifiers found in RNA counts matrix.")
  }
  atac_genes <- ArchR::getFeatures(proj, useMatrix = "GeneScoreMatrix")
  genes <- intersect(rownames(raw_counts), atac_genes)
  if (length(genes) < 500L) {
    stop("Fewer than 500 shared genes between RNA and ATAC GeneScoreMatrix; verify gene symbol conventions.")
  }
  cat("Shared genes across modalities: ", length(genes), "\n", sep = "")

  if (check_only) {
    cat("Preflight checks passed; skipping integration and file writes (--check-only).\n")
    return(invisible(plan$group_summary))
  }

  # Keep only raw counts and minimal reference metadata to minimize peak RAM.
  selected_counts <- raw_counts[genes, plan$reference_cells, drop = FALSE]
  rm(raw_counts, rna, rna_meta)
  gc()
  reference <- Seurat::CreateSeuratObject(
    counts = selected_counts,
    meta.data = plan$reference_metadata,
    min.cells = 0,
    min.features = 0,
    project = "UURNA_main_celltype_reference"
  )
  rm(selected_counts)
  gc()
  if (!identical(colnames(reference), plan$reference_cells)) {
    stop("Reference cell names changed during Seurat object construction.")
  }

  query <- proj[plan$query_cells, ]
  query@projectMetadata$outputDirectory <- work_dir
  group_list <- NULL
  if (config$constraint_mode == "global") {
    stopifnot(length(plan$groups) == 1L, identical(names(plan$groups), "Global"))
  } else {
    group_list <- S4Vectors::SimpleList(plan$groups)
    if (!identical(names(group_list), names(plan$groups))) {
      stop("Invalid groupList structure.")
    }
  }

  cat(format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
      " Running ArchR addGeneIntegrationMatrix (addToArrow = FALSE)...\n", sep = "")
  integrated <- ArchR::addGeneIntegrationMatrix(
    ArchRProj = query,
    useMatrix = "GeneScoreMatrix",
    matrixName = "UURNA_MainCelltype_LabelTransfer",
    reducedDims = config$reduced_dims,
    dimsToUse = config$dims_to_use,
    seRNA = reference,
    groupRNA = "main_celltype",
    groupATAC = NULL,
    groupList = group_list,
    sampleCellsATAC = config$sample_cells_atac,
    sampleCellsRNA = config$sample_cells_rna,
    nGenes = min(config$n_genes, length(genes)),
    reduction = "cca",
    useImputation = config$use_imputation,
    addToArrow = FALSE,
    plotUMAP = FALSE,
    nameCell = "UURNA_predicted_RNA_cell",
    nameGroup = "UURNA_predicted_main_celltype",
    nameScore = "UURNA_prediction_score",
    threads = config$threads,
    logFile = log_path,
    verbose = TRUE
  )

  arrow_state_after <- file.info(arrows)[, c("size", "mtime"), drop = FALSE]
  if (!identical(arrow_state_before, arrow_state_after)) {
    stop("Source Arrow file size or mtime changed during execution; aborting save.")
  }

  transferred <- as.data.frame(integrated@cellColData)
  pi <- match(plan$query_cells, rownames(transferred))
  if (anyNA(pi)) stop("Transferred output is missing one or more query cells.")
  pred <- as.character(transferred$UURNA_predicted_main_celltype[pi])
  score <- as.numeric(transferred$UURNA_prediction_score[pi])
  pred_cell <- as.character(transferred$UURNA_predicted_RNA_cell[pi])
  if (anyNA(pred) || anyNA(score) || any(!is.finite(score)) ||
      any(score < -1e-8 | score > 1 + 1e-8) || any(!pred %in% reference$main_celltype)) {
    stop("Predicted labels or scores are incomplete or out of range.")
  }
  if (anyNA(pred_cell) || !all(pred_cell %in% colnames(reference))) {
    stop("Predicted RNA barcodes are absent from the reference object.")
  }
  for (sc in names(plan$groups)) {
    qi <- which(plan$atac_scope[match(plan$query_cells, original_cells)] == sc)
    allowed <- unique(reference$main_celltype[match(plan$groups[[sc]]$RNA, colnames(reference))])
    if (any(!pred[qi] %in% allowed) || any(!pred_cell[qi] %in% plan$groups[[sc]]$RNA)) {
      stop("Predictions violate allowed scope reference constraints for scope: ", sc)
    }
  }

  matching_concentration <- summarize_reference_matches(pred_cell, plan$reference_metadata)
  stopifnot(sum(matching_concentration$per_rna$n_atac) == length(plan$query_cells))

  # Back-fill predictions into the full ATAC project while retaining untransferred
  # cells with explicit status reasons.
  qidx <- match(plan$query_cells, original_cells)
  n <- length(original_cells)
  cm <- proj@cellColData
  cm$main_celltype <- plan$atac_main
  cm$UURNA_transfer_scope <- plan$atac_scope
  cm$UURNA_predicted_main_celltype <- rep(NA_character_, n)
  cm$UURNA_prediction_score <- rep(NA_real_, n)
  cm$UURNA_predicted_RNA_cell <- rep(NA_character_, n)
  cm$UURNA_predicted_main_celltype[qidx] <- pred
  cm$UURNA_prediction_score[qidx] <- score
  cm$UURNA_predicted_RNA_cell[qidx] <- pred_cell
  cm$UURNA_label_agreement <- rep(NA, n)
  cm$UURNA_label_agreement[qidx] <- pred == plan$atac_main[qidx]
  cm$UURNA_transfer_status <- plan$initial_status
  cm$UURNA_transfer_status[qidx] <- ifelse(
    cm$UURNA_label_agreement[qidx],
    "transferred",
    "transferred_disagree"
  )
  scope_types <- setNames(plan$group_summary$n_rna_types, plan$group_summary$scope)
  cm$UURNA_reference_n_types <- as.integer(scope_types[plan$atac_scope])
  single <- qidx[cm$UURNA_reference_n_types[qidx] == 1L]
  cm$UURNA_transfer_status[single] <- "review_single_class_reference"
  cm$UURNA_main_celltype <- rep("Unknown", n)
  cm$UURNA_main_celltype[qidx] <- pred
  if (!is.na(config$min_prediction_score)) {
    low <- qidx[score < config$min_prediction_score]
    cm$UURNA_main_celltype[low] <- "Unknown"
    cm$UURNA_transfer_status[low] <- "rejected_score"
  }
  cm$UURNA_transfer_review <- cm$UURNA_transfer_status != "transferred"
  proj@cellColData <- cm
  stopifnot(
    identical(proj$cellNames, original_cells),
    identical(as.data.frame(proj@cellColData)[, c("celltype", "subanno"), drop = FALSE], original_annotation),
    !any(proj$UURNA_transfer_status == "pending")
  )

  status_counts <- as.data.frame(table(proj$UURNA_transfer_status))
  confusion <- table(ATAC_main = plan$atac_main[qidx], RNA_prediction = pred)

  proj@projectMetadata$UURNA_label_transfer <- list(
    timestamp = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
    config = config,
    versions = versions,
    mapping_md5 = unname(tools::md5sum(config$mapping_xlsx)),
    RNA_mapping = rmap,
    ATAC_mapping = amap,
    grouping = plan$group_summary,
    sparse_reference_groups = plan$sparse_reference_groups,
    reference_counts = as.data.frame(
      table(plan$reference_metadata$transfer_scope, plan$reference_metadata$main_celltype)
    ),
    status_counts = status_counts,
    confusion = confusion,
    matching_concentration = matching_concentration,
    overall_agreement = mean(pred == plan$atac_main[qidx]),
    original_arrow_files = arrows,
    original_arrow_state = arrow_state_before,
    arrow_state_unchanged = TRUE,
    notes = c(
      "Direction: RNA -> ATAC; source Arrow files are read-only (addToArrow = FALSE).",
      "main_celltype derives from ATAC subanno; UURNA_predicted_main_celltype is RNA-predicted.",
      "UURNA_main_celltype is set to 'Unknown' for untransferred or score-rejected cells.",
      "Without a score cutoff, the top-scoring class is retained; scores are not calibrated probabilities.",
      "Untransferred ATAC cells are preserved with explicit reasons in UURNA_transfer_status and NA scores.",
      if (config$constraint_mode == "global") {
        "Global unconstrained integration (groupATAC = NULL, groupList = NULL); no tissue or immune-pool restrictions."
      } else {
        "Tissue-constrained integration (with optional immune-cell pooling)."
      },
      "Transfer is restricted to shared main cell types meeting reference size criteria; agreement is descriptive.",
      "All eligible RNA cells remain in the candidate pool; sample_cells_rna caps per-block sampling inside ArchR.",
      "matching_concentration counts predicted RNA barcode hits; unmatched cells may still have been sampled in blocks.",
      "top_1pct_of_matched_rna_atac_fraction measures the ATAC share carried by the top 1% (ceiling) most-matched RNA cells.",
      "High scores in single-class reference scopes are constrained by candidate set size and require review.",
      paste0("Output ArchRProject references ", length(arrows), " original Arrow files that must remain accessible.")
    )
  )
  proj@projectMetadata$outputDirectory <- config$output_dir

  cat("Post-transfer status counts:\n")
  print(status_counts, row.names = FALSE)
  cat("Descriptive main_celltype agreement across transferred cells: ",
      mean(pred == plan$atac_main[qidx]), "\n", sep = "")
  cat("Prediction score quantiles:\n")
  print(quantile(score, c(0, .1, .25, .5, .75, .9, 1)))
  cat("Predicted RNA barcode match concentration (overall):\n")
  print(matching_concentration$summary, row.names = FALSE)
  cat("Predicted RNA barcode match concentration (by RNA main_celltype):\n")
  print(matching_concentration$by_main_celltype, row.names = FALSE)

  # Atomic save with read-back verification to prevent partial RDS artifacts.
  tmp <- tempfile(pattern = ".proj_UURNA_transfer_", tmpdir = config$output_dir, fileext = ".rds.tmp")
  on.exit(if (file.exists(tmp)) unlink(tmp), add = TRUE)
  saveRDS(proj, tmp, compress = "gzip")
  saved <- readRDS(tmp)
  stopifnot(
    identical(saved@cellColData, proj@cellColData),
    identical(saved$cellNames, original_cells),
    identical(saved@projectMetadata$UURNA_label_transfer, proj@projectMetadata$UURNA_label_transfer)
  )
  if (!file.rename(tmp, result)) {
    stop("Verified RDS could not be renamed to final destination: ", result)
  }
  cat(format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"), " Completed: ", result, "\n", sep = "")
  cat("Log: ", log_path, "\n", sep = "")
  invisible(result)
}

if (sys.nframe() == 0L) {
  tryCatch(main(), error = function(e) {
    if (!isTRUE(RUN_STATE$check_only) &&
        !is.null(RUN_STATE$log_path) &&
        file.exists(RUN_STATE$log_path)) {
      cat(
        format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
        " ERROR: ", conditionMessage(e), "\n",
        file = RUN_STATE$log_path, append = TRUE, sep = ""
      )
    }
    stop(e)
  })
}
