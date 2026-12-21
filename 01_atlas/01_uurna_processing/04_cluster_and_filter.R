#!/usr/bin/env Rscript

# =============================================================================
# 04_cluster_and_filter.R
#
# Stage 4: Single-tissue QC filtering, per-library doublet removal (scDblFinder),
# normalization, variable-feature selection, PCA, UMAP, clustering, marker
# discovery, and optional manual cell-type annotation.
# =============================================================================

print_usage <- function() {
  cat(
    paste(
      "Usage: Rscript 04_cluster_and_filter.R [options]",
      "",
      "Required options:",
      "  --tissue=NAME                  Tissue name (used for output subdirectory and file prefixes)",
      "  --input-rds=FILE               Input merged raw Seurat RDS (e.g., <tissue>_raw_merge.rds)",
      "  --analysis-dir=DIR             Root analysis output directory (<analysis-dir>/<tissue>/)",
      "",
      "QC and doublet filtering options:",
      "  --min-umi=INT                  Minimum nCount_RNA (default: 1000)",
      "  --min-genes=INT                Minimum nFeature_RNA (default: 400)",
      "  --max-percent-mt=NUM           Strict upper bound on percent.mt (< threshold; default: 10)",
      "  --mt-pattern=REGEX             Regex for mitochondrial genes (default: ^mt-)",
      "  --doublet-rate=NUM             Expected doublet rate for scDblFinder dbr (default: 0.1)",
      "",
      "Dimensionality reduction and clustering options:",
      "  --seed=INT                     Random seed (default: 20261010)",
      "  --n-variable-features=INT      Number of non-MT HVGs retained for PCA (default: 3000)",
      "  --regress-vars=LIST            Comma-separated variables for ScaleData (default: percent.mt)",
      "  --n-pcs=INT                    Maximum PCs to compute (default: 50)",
      "  --pca-dims=RANGE               PC range label / target dims (e.g. 1:30; default: 1:30)",
      "  --umap-dims=RANGE              PCs used for RunUMAP (default: 1:25)",
      "  --umap-n-neighbors=INT         n.neighbors for RunUMAP (default: 35)",
      "  --umap-min-dist=NUM            min.dist for RunUMAP (default: 0.05)",
      "  --neighbor-dims=RANGE          PCs used for FindNeighbors (default: 1:25)",
      "  --cluster-resolution=NUM       Louvain resolution for FindClusters (default: 0.4)",
      "",
      "Marker discovery and annotation options:",
      "  --marker-min-pct=NUM           min.pct for FindAllMarkers (default: 0.10)",
      "  --marker-logfc-threshold=NUM   logfc.threshold for FindAllMarkers (default: 0.5)",
      "  --marker-genes=LIST            Optional comma-separated genes for UMAP FeaturePlot",
      "  --manual-annotation-csv=FILE   Optional CSV with columns 'cluster' and 'celltype'",
      "                                 (defaults to <tables>/<tissue>_cluster_manual_annotation.csv",
      "                                 if present)",
      "  --skip-markers                 Skip FindAllMarkers and annotation steps",
      "  -h, --help                     Show this help message and exit",
      sep = "\n"
    ),
    "\n",
    sep = ""
  )
}

parse_dim_range <- function(text, flag_name) {
  text <- trimws(as.character(text))
  if (grepl("^[0-9]+:[0-9]+$", text)) {
    bounds <- as.integer(unlist(strsplit(text, ":", fixed = TRUE)))
    if (bounds[1L] < 1L || bounds[2L] < bounds[1L]) {
      stop("Invalid dimension range for ", flag_name, ": ", text)
    }
    return(seq.int(bounds[1L], bounds[2L]))
  }
  if (grepl("^[0-9]+$", text)) {
    n <- as.integer(text)
    if (n < 1L) {
      stop("Invalid dimension count for ", flag_name, ": ", text)
    }
    return(seq_len(n))
  }
  stop("Invalid dimension specification for ", flag_name, " (expected e.g. 1:25): ", text)
}

parse_cli_args <- function(args) {
  opts <- list(
    help = FALSE,
    tissue = NULL,
    input_rds = NULL,
    analysis_dir = NULL,
    seed = 20261010L,
    min_umi = 1000L,
    min_genes = 400L,
    max_percent_mt = 10,
    mt_pattern = "^mt-",
    doublet_rate = 0.1,
    n_variable_features = 3000L,
    regress_vars = "percent.mt",
    n_pcs = 50L,
    pca_dims = "1:30",
    umap_dims = "1:25",
    umap_n_neighbors = 35L,
    umap_min_dist = 0.05,
    neighbor_dims = "1:25",
    cluster_resolution = 0.4,
    marker_min_pct = 0.10,
    marker_logfc_threshold = 0.5,
    marker_genes = NULL,
    manual_annotation_csv = NULL,
    skip_markers = FALSE
  )

  value_keys <- c(
    "--tissue" = "tissue",
    "--input-rds" = "input_rds",
    "--analysis-dir" = "analysis_dir",
    "--seed" = "seed",
    "--min-umi" = "min_umi",
    "--min-genes" = "min_genes",
    "--max-percent-mt" = "max_percent_mt",
    "--mt-pattern" = "mt_pattern",
    "--doublet-rate" = "doublet_rate",
    "--n-variable-features" = "n_variable_features",
    "--regress-vars" = "regress_vars",
    "--n-pcs" = "n_pcs",
    "--pca-dims" = "pca_dims",
    "--umap-dims" = "umap_dims",
    "--umap-n-neighbors" = "umap_n_neighbors",
    "--umap-min-dist" = "umap_min_dist",
    "--neighbor-dims" = "neighbor_dims",
    "--cluster-resolution" = "cluster_resolution",
    "--marker-min-pct" = "marker_min_pct",
    "--marker-logfc-threshold" = "marker_logfc_threshold",
    "--marker-genes" = "marker_genes",
    "--manual-annotation-csv" = "manual_annotation_csv"
  )

  int_targets <- c("seed", "min_umi", "min_genes", "n_variable_features", "n_pcs", "umap_n_neighbors")
  num_targets <- c(
    "max_percent_mt", "doublet_rate", "umap_min_dist",
    "cluster_resolution", "marker_min_pct", "marker_logfc_threshold"
  )

  i <- 1L
  while (i <= length(args)) {
    arg <- args[i]
    if (arg %in% c("-h", "--help")) {
      opts$help <- TRUE
      return(opts)
    }
    if (arg == "--skip-markers") {
      opts$skip_markers <- TRUE
      i <- i + 1L
      next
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
    if (target %in% int_targets) {
      parsed <- suppressWarnings(as.integer(val))
      if (is.na(parsed)) stop("Invalid integer for ", key, ": ", val)
      opts[[target]] <- parsed
    } else if (target %in% num_targets) {
      parsed <- suppressWarnings(as.numeric(val))
      if (is.na(parsed)) stop("Invalid numeric value for ", key, ": ", val)
      opts[[target]] <- parsed
    } else {
      opts[[target]] <- val
    }
    i <- i + 1L
  }

  opts
}

write_tsv <- function(x, path) {
  write.table(
    x,
    file = path,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE,
    na = "NA"
  )
}

save_plot <- function(plot_object, path, width, height) {
  ggsave(
    filename = path,
    plot = plot_object,
    width = width,
    height = height,
    units = "in",
    limitsize = FALSE
  )
}

collapse_top_values <- function(values, number_to_keep = 5L) {
  value_counts <- sort(table(as.character(values)), decreasing = TRUE)
  value_counts <- head(value_counts, number_to_keep)
  paste0(names(value_counts), " (", as.integer(value_counts), ")", collapse = "; ")
}

main <- function() {
  opts <- parse_cli_args(commandArgs(trailingOnly = TRUE))
  if (opts$help) {
    print_usage()
    return(invisible(NULL))
  }

  required_opts <- c("tissue", "input_rds", "analysis_dir")
  missing_opts <- required_opts[vapply(required_opts, function(k) is.null(opts[[k]]) || !nzchar(opts[[k]]), logical(1))]
  if (length(missing_opts) > 0L) {
    stop(
      "Missing required option(s): ",
      paste(paste0("--", gsub("_", "-", missing_opts)), collapse = ", "),
      " (use --help for usage)"
    )
  }
  if (!file.exists(opts$input_rds)) {
    stop("Input RDS file does not exist: ", opts$input_rds)
  }

  pca_dims_target <- parse_dim_range(opts$pca_dims, "--pca-dims")
  umap_dims <- parse_dim_range(opts$umap_dims, "--umap-dims")
  neighbor_dims <- parse_dim_range(opts$neighbor_dims, "--neighbor-dims")

  required_pkgs <- c(
    "Seurat", "dplyr", "ggplot2", "patchwork",
    "scDblFinder", "SingleCellExperiment", "BiocParallel"
  )
  for (pkg in required_pkgs) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
      stop("Required R package not installed: ", pkg)
    }
  }

  suppressPackageStartupMessages({
    library(Seurat)
    library(dplyr)
    library(ggplot2)
    library(patchwork)
    library(scDblFinder)
    library(SingleCellExperiment)
    library(BiocParallel)
  })

  set.seed(opts$seed)
  options(stringsAsFactors = FALSE)

  tissue_name <- opts$tissue
  tissue_label <- tissue_name

  output_root <- file.path(opts$analysis_dir, tissue_name)
  object_dir <- file.path(output_root, "objects")
  table_dir <- file.path(output_root, "tables")
  plot_dir <- file.path(output_root, "plots")
  plot_test_dir <- file.path(plot_dir, "test")
  log_dir <- file.path(output_root, "logs")

  for (d in c(output_root, object_dir, table_dir, plot_dir, plot_test_dir, log_dir)) {
    dir.create(d, recursive = TRUE, showWarnings = FALSE)
  }

  # 1. Load raw Seurat object -------------------------------------------------
  message("Reading Seurat object: ", opts$input_rds)
  seurat_obj <- readRDS(opts$input_rds)
  DefaultAssay(seurat_obj) <- "RNA"

  message("Input cells: ", ncol(seurat_obj))
  message("Input genes: ", nrow(seurat_obj))
  print(head(seurat_obj[[]]))

  # 2. Compute mitochondrial percentage and apply QC filtering ----------------
  filter_summary_tsv <- file.path(table_dir, paste0(tissue_label, "_filter_summary.tsv"))

  seurat_obj[["percent.mt"]] <- PercentageFeatureSet(
    seurat_obj,
    assay = "RNA",
    pattern = opts$mt_pattern
  )

  filter_pass <- (
    seurat_obj$nCount_RNA >= opts$min_umi &
      seurat_obj$nFeature_RNA >= opts$min_genes &
      seurat_obj$percent.mt < opts$max_percent_mt
  )

  median_percent_mt_after_filter <- median(seurat_obj$percent.mt[filter_pass], na.rm = TRUE)

  filter_summary <- data.frame(
    tissue = tissue_name,
    input_rds = opts$input_rds,
    n_cells_before = ncol(seurat_obj),
    n_cells_after = sum(filter_pass),
    n_removed = ncol(seurat_obj) - sum(filter_pass),
    min_umi = opts$min_umi,
    min_genes = opts$min_genes,
    max_percent_mt = opts$max_percent_mt,
    median_percent_mt_after_filter = median_percent_mt_after_filter,
    stringsAsFactors = FALSE
  )

  print(filter_summary)
  write_tsv(filter_summary, filter_summary_tsv)

  seurat_obj <- subset(seurat_obj, cells = colnames(seurat_obj)[filter_pass])

  # 3. Per-library doublet removal with scDblFinder ---------------------------
  doublet_summary_tsv <- file.path(table_dir, paste0(tissue_label, "_doublet_summary.tsv"))
  filtered_rds <- file.path(object_dir, paste0(tissue_label, "_filtered_counts.rds"))

  Idents(seurat_obj) <- seurat_obj$library_id
  library_ids <- as.character(unique(Idents(seurat_obj)))

  seurat_obj_list <- list()
  for (current_library in library_ids) {
    message("Running scDblFinder on library: ", current_library)
    current_obj <- subset(seurat_obj, idents = current_library)
    current_obj <- as.SingleCellExperiment(current_obj)
    current_obj <- scDblFinder(
      current_obj,
      dbr = opts$doublet_rate,
      BPPARAM = MulticoreParam(1L)
    )
    current_obj <- as.Seurat(current_obj)
    seurat_obj_list[[current_library]] <- current_obj
  }

  seurat_obj <- Reduce(function(x, y) merge(x, y), seurat_obj_list)
  DefaultAssay(seurat_obj) <- "RNA"

  doublet_table <- table(
    library_id = factor(as.character(seurat_obj$library_id), levels = library_ids),
    scDblFinder_class = factor(as.character(seurat_obj$scDblFinder.class), levels = c("doublet", "singlet"))
  )
  doublet_summary <- data.frame(
    library_id = rownames(doublet_table),
    raw_number = as.integer(rowSums(doublet_table)),
    doublet_number = as.integer(doublet_table[, "doublet"]),
    singlet_num = as.integer(doublet_table[, "singlet"]),
    stringsAsFactors = FALSE
  )
  print(doublet_summary)
  write_tsv(doublet_summary, doublet_summary_tsv)

  seurat_obj <- subset(seurat_obj, scDblFinder.class == "singlet")
  saveRDS(seurat_obj, file = filtered_rds, compress = FALSE)
  message("Saved QC-filtered singlet object: ", filtered_rds)

  # 4. Normalization, variable feature selection, scaling, and PCA ------------
  variable_features_tsv <- file.path(table_dir, paste0(tissue_label, "_analysis_variable_features.tsv"))

  seurat_obj <- NormalizeData(
    seurat_obj,
    normalization.method = "LogNormalize",
    scale.factor = 10000,
    verbose = TRUE
  )

  seurat_obj <- FindVariableFeatures(
    seurat_obj,
    selection.method = "vst",
    nfeatures = min(10000L, nrow(seurat_obj)),
    verbose = TRUE
  )

  candidate_features <- VariableFeatures(seurat_obj)
  analysis_features <- candidate_features[!grepl(opts$mt_pattern, candidate_features)]
  analysis_features <- head(analysis_features, min(opts$n_variable_features, length(analysis_features)))
  VariableFeatures(seurat_obj) <- analysis_features

  variable_feature_info <- HVFInfo(
    seurat_obj,
    selection.method = "vst",
    status = TRUE
  )
  variable_feature_info$feature <- rownames(variable_feature_info)
  variable_feature_info$hvf_rank <- match(variable_feature_info$feature, candidate_features)
  variable_feature_info$used_for_analysis <- variable_feature_info$feature %in% analysis_features
  variable_feature_info <- variable_feature_info[
    order(
      is.na(variable_feature_info$hvf_rank),
      variable_feature_info$hvf_rank,
      variable_feature_info$feature
    ),
    ,
    drop = FALSE
  ]
  variable_feature_info <- variable_feature_info[
    ,
    c(
      "feature",
      "hvf_rank",
      "used_for_analysis",
      setdiff(colnames(variable_feature_info), c("feature", "hvf_rank", "used_for_analysis"))
    )
  ]
  write_tsv(variable_feature_info, variable_features_tsv)

  regress_vars <- trimws(unlist(strsplit(opts$regress_vars, ",", fixed = TRUE), use.names = FALSE))
  regress_vars <- regress_vars[nzchar(regress_vars)]
  if (length(regress_vars) == 0L) regress_vars <- NULL

  seurat_obj <- ScaleData(
    seurat_obj,
    features = analysis_features,
    vars.to.regress = regress_vars,
    verbose = TRUE
  )

  n_pcs <- min(opts$n_pcs, length(analysis_features), ncol(seurat_obj) - 1L)
  pca_dims <- pca_dims_target[pca_dims_target <= n_pcs]
  umap_dims <- umap_dims[umap_dims <= n_pcs]
  neighbor_dims <- neighbor_dims[neighbor_dims <= n_pcs]

  message("Computing PCs: ", n_pcs)
  message("Target PCA dims: ", min(pca_dims), "-", max(pca_dims))

  seurat_obj <- RunPCA(
    seurat_obj,
    features = analysis_features,
    npcs = n_pcs,
    approx = TRUE,
    seed.use = opts$seed,
    verbose = TRUE
  )

  pca_qc_point_size <- 0.25
  pca_qc_raster <- FALSE

  plot_pca_elbow <- ElbowPlot(seurat_obj, ndims = n_pcs)
  plot_pca_percent_mt <- FeaturePlot(
    seurat_obj,
    reduction = "pca",
    features = "percent.mt",
    pt.size = pca_qc_point_size,
    raster = pca_qc_raster,
    order = TRUE,
    min.cutoff = 0,
    max.cutoff = opts$max_percent_mt,
    cols = c("grey90", "firebrick")
  ) + ggtitle(paste0(tissue_name, ": PCA percent.mt"))

  plot_pca_ncount <- FeaturePlot(
    seurat_obj,
    reduction = "pca",
    features = "nCount_RNA",
    pt.size = pca_qc_point_size,
    raster = pca_qc_raster,
    order = TRUE,
    min.cutoff = "q05",
    max.cutoff = "q95",
    cols = c("grey90", "navy")
  ) + ggtitle(paste0(tissue_name, ": PCA nCount_RNA"))

  plot_pca_library <- DimPlot(
    seurat_obj,
    reduction = "pca",
    group.by = "library_id",
    pt.size = pca_qc_point_size,
    raster = pca_qc_raster,
    shuffle = TRUE
  ) + ggtitle(paste0(tissue_name, ": PCA library_id"))

  save_plot(
    plot_pca_elbow,
    file.path(plot_dir, paste0(tissue_label, "_PCA_elbow.pdf")),
    width = 8,
    height = 5
  )
  save_plot(
    plot_pca_percent_mt + plot_pca_ncount,
    file.path(plot_dir, paste0(tissue_label, "_PCA_QC_features.pdf")),
    width = 12,
    height = 6
  )
  save_plot(
    plot_pca_library,
    file.path(plot_dir, paste0(tissue_label, "_PCA_by_library_id.pdf")),
    width = 8,
    height = 6
  )

  # 5. UMAP embedding, SNN graph, and Louvain clustering ----------------------
  cluster_counts_tsv <- file.path(table_dir, paste0(tissue_label, "_cluster_counts.tsv"))
  cell_qc_summary_tsv <- file.path(table_dir, paste0(tissue_label, "_cell_qc_summary.tsv"))

  seurat_obj <- RunUMAP(
    seurat_obj,
    reduction = "pca",
    dims = umap_dims,
    n.neighbors = opts$umap_n_neighbors,
    min.dist = opts$umap_min_dist,
    reduction.name = "umap",
    reduction.key = "UMAP_",
    seed.use = opts$seed,
    verbose = TRUE
  )

  umap_qc_point_size <- 0.18
  umap_qc_raster <- FALSE

  seurat_obj <- FindNeighbors(
    seurat_obj,
    reduction = "pca",
    dims = neighbor_dims,
    graph.name = c("pca_nn", "pca_snn"),
    verbose = TRUE
  )

  old_cluster_columns <- grep(
    "pca_snn_res.",
    colnames(seurat_obj[[]]),
    value = TRUE,
    fixed = TRUE
  )
  for (old_cluster_column in old_cluster_columns) {
    seurat_obj[[old_cluster_column]] <- NULL
  }

  seurat_obj <- FindClusters(
    seurat_obj,
    graph.name = "pca_snn",
    resolution = opts$cluster_resolution,
    algorithm = 1L,
    random.seed = opts$seed,
    verbose = TRUE
  )

  cluster_resolution_label <- format(opts$cluster_resolution, trim = TRUE)
  cluster_column <- paste0("pca_snn_res.", cluster_resolution_label)
  seurat_obj$annotation_cluster <- as.character(seurat_obj[[cluster_column]][, 1L])
  Idents(seurat_obj) <- "annotation_cluster"

  umap_cluster_point_size <- 0.12
  pca_dims_label <- paste0(min(pca_dims), "-", max(pca_dims))
  neighbor_dims_label <- paste0(min(neighbor_dims), "-", max(neighbor_dims))

  plot_umap_cluster <- DimPlot(
    seurat_obj,
    reduction = "umap",
    group.by = "annotation_cluster",
    label = TRUE,
    label.size = 5,
    repel = TRUE,
    pt.size = umap_cluster_point_size,
    raster = umap_qc_raster,
    shuffle = TRUE
  ) + ggtitle(
    paste0(tissue_name, ": clusters res ", cluster_resolution_label, ", dims ", pca_dims_label)
  )

  cluster_test_plot_path <- file.path(
    plot_test_dir,
    paste0(
      tissue_label,
      "_UMAP_clusters_res",
      cluster_resolution_label,
      "_dims",
      pca_dims_label,
      ".pdf"
    )
  )

  save_plot(plot_umap_cluster, cluster_test_plot_path, width = 10, height = 8)
  message("Saved cluster UMAP: ", cluster_test_plot_path)

  cluster_counts <- as.data.frame(table(seurat_obj$annotation_cluster))
  colnames(cluster_counts) <- c("cluster_id", "n_cells")
  cluster_counts$tissue <- tissue_name
  cluster_counts <- cluster_counts[, c("tissue", "cluster_id", "n_cells")]
  print(cluster_counts)
  write_tsv(cluster_counts, cluster_counts_tsv)

  cell_qc_summary <- data.frame(
    tissue = tissue_name,
    n_cells = ncol(seurat_obj),
    median_genes = median(seurat_obj$nFeature_RNA, na.rm = TRUE),
    median_umi = median(seurat_obj$nCount_RNA, na.rm = TRUE),
    min_umi = opts$min_umi,
    min_genes = opts$min_genes,
    max_percent_mt = opts$max_percent_mt,
    doubletrate = opts$doublet_rate,
    stringsAsFactors = FALSE
  )
  print(cell_qc_summary)
  write_tsv(cell_qc_summary, cell_qc_summary_tsv)

  plot_umap_library <- DimPlot(
    seurat_obj,
    reduction = "umap",
    group.by = "library_id",
    pt.size = umap_qc_point_size,
    raster = umap_qc_raster,
    shuffle = TRUE
  ) + ggtitle(paste0(tissue_name, ": UMAP library_id"))

  save_plot(
    plot_umap_library,
    file.path(plot_dir, paste0(tissue_label, "_UMAP_by_library_id.pdf")),
    width = 8,
    height = 7
  )

  # 6. Cluster marker discovery -----------------------------------------------
  if (!opts$skip_markers) {
    markers_tsv <- file.path(
      table_dir,
      paste0(
        tissue_label,
        "_all_cluster_markers_res",
        cluster_resolution_label,
        "_dims",
        neighbor_dims_label,
        ".tsv"
      )
    )
    clustered_rds <- file.path(object_dir, paste0(tissue_label, "_clustered.rds"))

    cluster_markers <- FindAllMarkers(
      object = seurat_obj,
      assay = "RNA",
      only.pos = TRUE,
      test.use = "wilcox",
      min.pct = opts$marker_min_pct,
      logfc.threshold = opts$marker_logfc_threshold,
      verbose = TRUE
    )

    write_tsv(cluster_markers, markers_tsv)

    saveRDS(seurat_obj, file = clustered_rds, compress = FALSE)
    message("Saved clustered object: ", clustered_rds)

    # 7. Optional marker UMAP projection --------------------------------------
    if (!is.null(opts$marker_genes) && nzchar(opts$marker_genes)) {
      marker_genes <- trimws(unlist(strsplit(opts$marker_genes, ",", fixed = TRUE), use.names = FALSE))
      marker_genes <- marker_genes[nzchar(marker_genes)]
      present_genes <- intersect(marker_genes, rownames(seurat_obj))
      if (length(present_genes) > 0L) {
        plot_features <- FeaturePlot(
          seurat_obj,
          reduction = "umap",
          features = present_genes,
          ncol = 3L,
          order = TRUE,
          raster = umap_qc_raster
        )
        save_plot(
          plot_features,
          file.path(plot_dir, paste0(tissue_label, "_UMAP_marker_features.pdf")),
          width = 12,
          height = 8
        )
      }
    }

    # 8. Optional manual cell-type annotation ---------------------------------
    explicit_anno <- !is.null(opts$manual_annotation_csv) && nzchar(opts$manual_annotation_csv)
    manual_annotation_csv <- if (explicit_anno) {
      opts$manual_annotation_csv
    } else {
      file.path(table_dir, paste0(tissue_label, "_cluster_manual_annotation.csv"))
    }

    if (explicit_anno && !file.exists(manual_annotation_csv)) {
      stop("Manual annotation CSV does not exist: ", manual_annotation_csv)
    }

    if (file.exists(manual_annotation_csv)) {
      annotated_rds <- file.path(object_dir, paste0(tissue_label, "_clustered_anno.rds"))
      manual_annotation <- read.csv(
        manual_annotation_csv,
        stringsAsFactors = FALSE,
        check.names = FALSE
      )
      if (!all(c("cluster", "celltype") %in% colnames(manual_annotation))) {
        stop("Manual annotation CSV must contain columns 'cluster' and 'celltype': ", manual_annotation_csv)
      }

      manual_annotation$cluster <- as.character(manual_annotation$cluster)
      manual_annotation$celltype <- as.character(manual_annotation$celltype)

      cluster_ids <- as.character(seurat_obj$annotation_cluster)
      cluster_to_celltype <- setNames(
        manual_annotation$celltype,
        manual_annotation$cluster
      )
      seurat_obj$celltype <- unname(cluster_to_celltype[cluster_ids])
      Idents(seurat_obj) <- "celltype"

      plot_umap_celltype <- DimPlot(
        seurat_obj,
        reduction = "umap",
        group.by = "celltype",
        label = TRUE,
        repel = TRUE,
        pt.size = umap_cluster_point_size,
        raster = umap_qc_raster,
        shuffle = TRUE
      ) + ggtitle(paste0(tissue_name, ": celltype annotation"))

      save_plot(
        plot_umap_celltype,
        file.path(plot_dir, paste0(tissue_label, "_UMAP_by_celltype_anno.pdf")),
        width = 10,
        height = 8
      )

      saveRDS(seurat_obj, file = annotated_rds, compress = FALSE)
      message("Saved manually annotated object: ", annotated_rds)
    } else {
      message(
        "Manual annotation CSV not yet present (",
        manual_annotation_csv,
        "); skipping annotation step."
      )
    }
  }

  # 9. Record R session info --------------------------------------------------
  writeLines(
    capture.output(sessionInfo()),
    file.path(log_dir, paste0(tissue_label, "_sessionInfo.txt"))
  )

  message("Completed tissue processing: ", tissue_name)
}

main()
