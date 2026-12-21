#!/usr/bin/env Rscript

# =============================================================================
# 05_annotate_celltypes.R
#
# Stage 5: Re-clustering, marker discovery, and manual cell-type / lineage
# annotation starting from an existing QC-filtered singlet Seurat object
# (<tissue>_filtered_counts.rds), or directly applying manual annotations to an
# existing clustered object (--clustered-rds).
#
# Supports optional second-pass per-library scDblFinder removal, per-tissue
# UMAP/clustering parameter tuning, mouseID UMAP diagnostics, and dual
# celltype + lineage metadata annotation.
# =============================================================================

print_usage <- function() {
  cat(
    paste(
      "Usage: Rscript 05_annotate_celltypes.R [options]",
      "",
      "Required options:",
      "  --tissue=NAME                  Tissue name (matches subdirectory under --analysis-dir)",
      "  --analysis-dir=DIR             Root analysis directory (<analysis-dir>/<tissue>/)",
      "",
      "Input options:",
      "  --filtered-rds=FILE            Filtered singlet RDS (default: <objects>/<tissue>_filtered_counts.rds)",
      "  --filter-summary-tsv=FILE      Filter summary TSV (default: <tables>/<tissue>_filter_summary.tsv)",
      "  --clustered-rds=FILE           Optional pre-clustered RDS; if provided, skips",
      "                                 re-clustering and applies --manual-annotation-csv directly",
      "",
      "Optional second-pass doublet filtering:",
      "  --run-doublet-filter           Run an additional per-library scDblFinder pass",
      "  --doublet-rate=NUM             scDblFinder expected doublet rate dbr (default: 0.1)",
      "",
      "Dimensionality reduction and clustering options:",
      "  --seed=INT                     Random seed (default: 20261010)",
      "  --n-variable-features=INT      Number of non-MT HVGs for PCA (default: 3000)",
      "  --mt-pattern=REGEX             Regex for mitochondrial genes (default: ^mt-)",
      "  --regress-vars=LIST            Comma-separated variables for ScaleData (default: percent.mt)",
      "  --n-pcs=INT                    Maximum PCs to compute (default: 50)",
      "  --umap-dims=RANGE              PCs used for RunUMAP (default: 1:40)",
      "  --umap-n-neighbors=INT         n.neighbors for RunUMAP (default: 40)",
      "  --umap-min-dist=NUM            min.dist for RunUMAP (default: 0.15)",
      "  --neighbor-dims=RANGE          PCs used for FindNeighbors (default: 1:40)",
      "  --cluster-resolution=NUM       Louvain resolution for FindClusters (default: 0.7)",
      "",
      "Marker discovery and manual annotation options:",
      "  --marker-min-pct=NUM           min.pct for FindAllMarkers (default: 0.10)",
      "  --marker-logfc-threshold=NUM   logfc.threshold for FindAllMarkers (default: 0.5)",
      "  --marker-genes=LIST            Optional comma-separated genes for UMAP FeaturePlot",
      "  --manual-annotation-csv=FILE   CSV with required columns: cluster, celltype, lineage",
      "  --skip-markers                 Skip FindAllMarkers step (useful while tuning resolution)",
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
  stop("Invalid dimension specification for ", flag_name, " (expected e.g. 1:40): ", text)
}

parse_cli_args <- function(args) {
  opts <- list(
    help = FALSE,
    tissue = NULL,
    analysis_dir = NULL,
    filtered_rds = NULL,
    filter_summary_tsv = NULL,
    clustered_rds = NULL,
    run_doublet_filter = FALSE,
    doublet_rate = 0.1,
    seed = 20261010L,
    n_variable_features = 3000L,
    mt_pattern = "^mt-",
    regress_vars = "percent.mt",
    n_pcs = 50L,
    umap_dims = "1:40",
    umap_n_neighbors = 40L,
    umap_min_dist = 0.15,
    neighbor_dims = "1:40",
    cluster_resolution = 0.7,
    marker_min_pct = 0.10,
    marker_logfc_threshold = 0.5,
    marker_genes = NULL,
    manual_annotation_csv = NULL,
    skip_markers = FALSE
  )

  value_keys <- c(
    "--tissue" = "tissue",
    "--analysis-dir" = "analysis_dir",
    "--filtered-rds" = "filtered_rds",
    "--filter-summary-tsv" = "filter_summary_tsv",
    "--clustered-rds" = "clustered_rds",
    "--doublet-rate" = "doublet_rate",
    "--seed" = "seed",
    "--n-variable-features" = "n_variable_features",
    "--mt-pattern" = "mt_pattern",
    "--regress-vars" = "regress_vars",
    "--n-pcs" = "n_pcs",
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

  int_targets <- c("seed", "n_variable_features", "n_pcs", "umap_n_neighbors")
  num_targets <- c(
    "doublet_rate", "umap_min_dist", "cluster_resolution",
    "marker_min_pct", "marker_logfc_threshold"
  )

  i <- 1L
  while (i <= length(args)) {
    arg <- args[i]
    if (arg %in% c("-h", "--help")) {
      opts$help <- TRUE
      return(opts)
    }
    if (arg == "--run-doublet-filter") {
      opts$run_doublet_filter <- TRUE
      i <- i + 1L
      next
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
  write.table(x, file = path, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
}

save_plot <- function(plot_object, path, width, height) {
  ggsave(filename = path, plot = plot_object, width = width, height = height, units = "in", limitsize = FALSE)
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

  required_opts <- c("tissue", "analysis_dir")
  missing_opts <- required_opts[vapply(required_opts, function(k) is.null(opts[[k]]) || !nzchar(opts[[k]]), logical(1))]
  if (length(missing_opts) > 0L) {
    stop(
      "Missing required option(s): ",
      paste(paste0("--", gsub("_", "-", missing_opts)), collapse = ", "),
      " (use --help for usage)"
    )
  }

  umap_dims <- parse_dim_range(opts$umap_dims, "--umap-dims")
  neighbor_dims <- parse_dim_range(opts$neighbor_dims, "--neighbor-dims")

  required_pkgs <- c("Seurat", "dplyr", "ggplot2", "patchwork")
  if (opts$run_doublet_filter) {
    required_pkgs <- c(required_pkgs, "SingleCellExperiment", "scDblFinder", "BiocParallel")
  }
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
  })
  if (opts$run_doublet_filter) {
    suppressPackageStartupMessages({
      library(SingleCellExperiment)
      library(scDblFinder)
      library(BiocParallel)
    })
  }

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

  umap_qc_point_size <- 0.18
  umap_cluster_point_size <- 0.12
  umap_qc_raster <- FALSE

  # Branch A: Directly annotate an existing clustered Seurat object -----------
  if (!is.null(opts$clustered_rds) && nzchar(opts$clustered_rds)) {
    if (!file.exists(opts$clustered_rds)) {
      stop("Clustered RDS does not exist: ", opts$clustered_rds)
    }
    if (is.null(opts$manual_annotation_csv) || !nzchar(opts$manual_annotation_csv)) {
      stop("--manual-annotation-csv is required when --clustered-rds is provided.")
    }
    message("Reading pre-clustered Seurat object: ", opts$clustered_rds)
    seurat_obj <- readRDS(opts$clustered_rds)
    DefaultAssay(seurat_obj) <- "RNA"
  } else {
    # Branch B: Re-cluster from filtered singlet Seurat object ----------------
    filtered_rds <- if (!is.null(opts$filtered_rds) && nzchar(opts$filtered_rds)) {
      opts$filtered_rds
    } else {
      file.path(object_dir, paste0(tissue_label, "_filtered_counts.rds"))
    }
    filter_summary_tsv <- if (!is.null(opts$filter_summary_tsv) && nzchar(opts$filter_summary_tsv)) {
      opts$filter_summary_tsv
    } else {
      file.path(table_dir, paste0(tissue_label, "_filter_summary.tsv"))
    }

    if (!file.exists(filtered_rds)) stop("Filtered RDS not found: ", filtered_rds)
    if (!file.exists(filter_summary_tsv)) stop("Filter summary TSV not found: ", filter_summary_tsv)

    filter_summary_input <- read.delim(filter_summary_tsv, check.names = FALSE, stringsAsFactors = FALSE)
    required_filter_fields <- c("min_umi", "min_genes", "max_percent_mt")
    if (nrow(filter_summary_input) < 1L || !all(required_filter_fields %in% colnames(filter_summary_input))) {
      stop(
        "Filter summary TSV is missing required column(s): ",
        paste(setdiff(required_filter_fields, colnames(filter_summary_input)), collapse = ", ")
      )
    }
    min_umi <- as.numeric(filter_summary_input$min_umi[1L])
    min_genes <- as.numeric(filter_summary_input$min_genes[1L])
    max_percent_mt <- as.numeric(filter_summary_input$max_percent_mt[1L])

    message("Reading filtered Seurat object: ", filtered_rds)
    seurat_obj <- readRDS(filtered_rds)
    DefaultAssay(seurat_obj) <- "RNA"
    message("Input cells: ", ncol(seurat_obj))
    message("Input genes: ", nrow(seurat_obj))
    message(
      "Inherited QC thresholds: min_umi=", min_umi,
      ", min_genes=", min_genes,
      ", max_percent_mt=", max_percent_mt,
      ", doubletrate=", opts$doublet_rate
    )
    print(head(seurat_obj[[]]))

    # 1. Normalization, HVG selection, and scaling ----------------------------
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

    regress_vars <- trimws(unlist(strsplit(opts$regress_vars, ",", fixed = TRUE), use.names = FALSE))
    regress_vars <- regress_vars[nzchar(regress_vars)]
    if (length(regress_vars) == 0L) regress_vars <- NULL

    seurat_obj <- ScaleData(
      seurat_obj,
      features = analysis_features,
      vars.to.regress = regress_vars,
      verbose = TRUE
    )

    # 2. Optional additional per-library doublet removal ----------------------
    if (opts$run_doublet_filter) {
      Idents(seurat_obj) <- seurat_obj$library_id
      library_ids <- as.character(unique(Idents(seurat_obj)))

      doublet_class <- setNames(
        rep(NA_character_, ncol(seurat_obj)),
        colnames(seurat_obj)
      )

      for (current_library in library_ids) {
        message("Running additional scDblFinder pass on library: ", current_library)
        current_obj <- subset(seurat_obj, idents = current_library)
        current_sce <- as.SingleCellExperiment(current_obj, assay = "RNA")
        current_sce <- scDblFinder(
          current_sce,
          dbr = opts$doublet_rate,
          BPPARAM = MulticoreParam(1L)
        )
        doublet_class[colnames(current_sce)] <- as.character(current_sce$scDblFinder.class)
      }

      seurat_obj$scDblFinder.class <- doublet_class[colnames(seurat_obj)]

      doublet_table <- table(
        library_id = factor(as.character(seurat_obj$library_id), levels = library_ids),
        scDblFinder_class = factor(seurat_obj$scDblFinder.class, levels = c("doublet", "singlet"))
      )

      doublet_summary <- data.frame(
        library_id = rownames(doublet_table),
        raw_number = as.integer(rowSums(doublet_table)),
        doublet_number = as.integer(doublet_table[, "doublet"]),
        singlet_num = as.integer(doublet_table[, "singlet"]),
        stringsAsFactors = FALSE
      )
      print(doublet_summary)

      singlet_cells <- colnames(seurat_obj)[seurat_obj$scDblFinder.class == "singlet"]
      seurat_obj <- subset(seurat_obj, cells = singlet_cells)
      DefaultAssay(seurat_obj) <- "RNA"

      seurat_obj <- NormalizeData(
        seurat_obj,
        normalization.method = "LogNormalize",
        scale.factor = 10000,
        verbose = TRUE
      )

      seurat_obj <- FindVariableFeatures(
        seurat_obj,
        selection.method = "vst",
        nfeatures = min(opts$n_variable_features, nrow(seurat_obj)),
        verbose = TRUE
      )

      candidate_features <- VariableFeatures(seurat_obj)
      analysis_features <- candidate_features[!grepl(opts$mt_pattern, candidate_features)]
      analysis_features <- head(analysis_features, min(opts$n_variable_features, length(analysis_features)))
      VariableFeatures(seurat_obj) <- analysis_features

      seurat_obj <- ScaleData(
        seurat_obj,
        features = analysis_features,
        vars.to.regress = regress_vars,
        verbose = TRUE
      )

      message("Additional doublet removal complete: retained ", ncol(seurat_obj), " singlets.")
    }

    # 3. PCA and diagnostic plots ---------------------------------------------
    n_pcs <- min(opts$n_pcs, length(analysis_features), ncol(seurat_obj) - 1L)
    umap_dims <- umap_dims[umap_dims <= n_pcs]
    neighbor_dims <- neighbor_dims[neighbor_dims <= n_pcs]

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
      max.cutoff = max_percent_mt,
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

    # 4. UMAP, SNN graph, and clustering --------------------------------------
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

    umap_dims_label <- paste0(min(umap_dims), "-", max(umap_dims))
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
      paste0(tissue_name, ": clusters res ", cluster_resolution_label, ", dims ", umap_dims_label)
    )

    cluster_test_plot_path <- file.path(
      plot_test_dir,
      paste0(
        tissue_label,
        "_UMAP_clusters_res",
        cluster_resolution_label,
        "_dims",
        umap_dims_label,
        "_neigh_",
        opts$umap_n_neighbors,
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
      min_umi = min_umi,
      min_genes = min_genes,
      max_percent_mt = max_percent_mt,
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

    plot_umap_mouse <- DimPlot(
      seurat_obj,
      reduction = "umap",
      group.by = "mouseID",
      pt.size = umap_qc_point_size,
      raster = umap_qc_raster,
      shuffle = TRUE
    ) + ggtitle(paste0(tissue_name, ": UMAP mouseID"))

    save_plot(
      plot_umap_mouse,
      file.path(plot_dir, paste0(tissue_label, "_UMAP_by_mouseID.pdf")),
      width = 8,
      height = 7
    )

    # 5. Marker discovery -----------------------------------------------------
    if (!opts$skip_markers) {
      markers_tsv <- file.path(
        table_dir,
        paste0(
          tissue_label,
          "_all_cluster_markers_res",
          cluster_resolution_label,
          "_dims",
          neighbor_dims_label,
          "_neigh",
          opts$umap_n_neighbors,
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
    }

    # 6. Optional marker UMAP feature plot ------------------------------------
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
  }

  # 7. Apply manual celltype and lineage annotations --------------------------
  if (!is.null(opts$manual_annotation_csv) && nzchar(opts$manual_annotation_csv)) {
    if (!file.exists(opts$manual_annotation_csv)) {
      stop("Manual annotation CSV does not exist: ", opts$manual_annotation_csv)
    }

    annotated_rds <- file.path(object_dir, paste0(tissue_label, "_clustered_anno.rds"))
    manual_annotation <- read.csv(
      opts$manual_annotation_csv,
      stringsAsFactors = FALSE,
      check.names = FALSE
    )

    required_annotation_columns <- c("cluster", "celltype", "lineage")
    missing_annotation_columns <- setdiff(required_annotation_columns, colnames(manual_annotation))
    if (length(missing_annotation_columns) > 0L) {
      stop(
        "Manual annotation CSV is missing required column(s): ",
        paste(missing_annotation_columns, collapse = ", ")
      )
    }

    manual_annotation$cluster <- trimws(as.character(manual_annotation$cluster))
    manual_annotation$celltype <- trimws(as.character(manual_annotation$celltype))
    manual_annotation$lineage <- trimws(as.character(manual_annotation$lineage))

    cluster_ids <- as.character(seurat_obj$annotation_cluster)
    missing_cluster_annotations <- setdiff(unique(cluster_ids), manual_annotation$cluster)
    if (length(missing_cluster_annotations) > 0L) {
      stop(
        "Cluster(s) missing from manual annotation CSV: ",
        paste(missing_cluster_annotations, collapse = ", ")
      )
    }

    cluster_to_celltype <- setNames(manual_annotation$celltype, manual_annotation$cluster)
    cluster_to_lineage <- setNames(manual_annotation$lineage, manual_annotation$cluster)

    seurat_obj$celltype <- unname(cluster_to_celltype[cluster_ids])
    seurat_obj$lineage <- unname(cluster_to_lineage[cluster_ids])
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
    ) + ggtitle(paste0(tissue_name, ": celltype annotation, n.neighbors = ", opts$umap_n_neighbors))

    save_plot(
      plot_umap_celltype,
      file.path(plot_dir, paste0(tissue_label, "_UMAP_by_celltype_anno.pdf")),
      width = 10,
      height = 8
    )

    saveRDS(seurat_obj, file = annotated_rds, compress = FALSE)
    message("Saved annotated object (celltype + lineage): ", annotated_rds)
  } else {
    message("No --manual-annotation-csv provided; skipping annotation write-back.")
  }
}

main()
