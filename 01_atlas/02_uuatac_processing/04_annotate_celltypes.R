#!/usr/bin/env Rscript
# First-pass major cell-type annotation of global UUATAC-seq clusters
# (Clusters_filtered -> celltype), with optional concordance verification
# against a reference annotated ArchRProject.

DEFAULT_CLUSTER_MAP <- c(
  "C1"  = "Endothelium",
  "C2"  = "Endothelium",
  "C3"  = "Endothelium",                        # ~16% macrophage admixture; inspect during subclustering
  "C4"  = "T cell",                             # Includes NK cells; resolved into T/NK in lineage subclustering
  "C5"  = "Thymocyte",
  "C6"  = "Immature B cell",
  "C7"  = "B cell",
  "C8"  = "Plasma cell",
  "C9"  = "Erythroid",
  "C10" = "Myeloid cell",                       # Mixed neutrophil/DC/monocyte compartment
  "C11" = "Macrophage",                         # Includes Kupffer cells and microglia
  "C12" = "Alveolar macrophage",
  "C13" = "Uterine epithelium",
  "C14" = "Urothelial cell",
  "C15" = "Basal-like",
  "C16" = "Foveolar cell",
  "C17" = "Enterocyte",
  "C18" = "Enterocyte",
  "C19" = "Enterocyte",                         # Broad class; enriched for goblet/Paneth subtypes
  "C20" = "Proximal tubule",
  "C21" = "Hepatocyte",                         # Minor hepatocyte cluster
  "C22" = "Hepatocyte",
  "C23" = "Endocrine cell",                     # Mixed enteroendocrine and pancreatic beta cells
  "C24" = "Endocrine cell",                     # Broad class; enriched for tuft cells
  "C25" = "Pulmonary epithelium",
  "C26" = "Pancreatic secretory cell",
  "C27" = "Pituitary stem cell",
  "C28" = "Distal tubule and collecting duct",
  "C29" = "Acinar cell",
  "C30" = "Mucous neck cell",                   # Contains ~27% foveolar cells; resolved in subclustering
  "C31" = "Parietal cell",
  "C32" = "Chief cell",
  "C33" = "Endothelium",                        # Reassigned from legacy Cardiac muscle via cardiac capillary endothelium subannotation
  "C34" = "Skeletal muscle",
  "C35" = "Cardiac muscle",
  "C36" = "Smooth muscle cell",                 # Contains ~21% fibroblasts; resolved in subclustering
  "C37" = "Fibroblast",                         # Contains ~27% smooth muscle cells and pericytes
  "C38" = "Fibroblast",
  "C39" = "Fibroblast",                         # Mixed satellite/myofibroblast compartment
  "C40" = "Adipocyte",
  "C41" = "Granulosa cell",                     # Contains ~21% adrenal cortex cells; resolved in subclustering
  "C42" = "Adrenal cortex",
  "C43" = "Oligodendrocyte",
  "C44" = "Schwann cell",                       # Distinguished from OPC using neural lineage subannotation
  "C45" = "Astrocyte",
  "C46" = "Oligodendrocyte precursor cell",     # Distinguished from Schwann cell using neural lineage subannotation
  "C47" = "Granule cell",
  "C48" = "Neuron",
  "C49" = "Chromaffin cell",
  "C50" = "Pituitary endocrine cell"
)

print_usage <- function() {
  cat(
    paste(
      "Usage:",
      "  Rscript 04_annotate_celltypes.R --input-rds <FILE> --output-rds <FILE> [options]",
      "  Rscript 04_annotate_celltypes.R --input-rds <FILE> --check-only [options]",
      "",
      "Required arguments:",
      "  --input-rds FILE          Input clustered ArchRProject RDS containing Clusters_filtered",
      "  --output-rds FILE         Output annotated ArchRProject RDS (required unless --check-only)",
      "",
      "Optional arguments:",
      "  --reference-rds FILE      Optional reference ArchRProject RDS (with celltype, subanno,",
      "                            Sample, Tissue) for barcode-level concordance verification",
      "  --cluster-map-tsv FILE    Optional two-column TSV (cluster, celltype) overriding the",
      "                            built-in C1-C50 mouse atlas cluster annotation map",
      "  --cluster-col NAME        Cluster metadata column to annotate (default: Clusters_filtered)",
      "  --seed INT                Random seed (default: 42)",
      "  --overwrite-column        Allow overwriting an existing 'celltype' column in cellColData",
      "  --check-only              Annotate and validate in memory without writing output RDS",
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
    reference_rds = NULL,
    cluster_map_tsv = NULL,
    cluster_col = "Clusters_filtered",
    seed = 42L,
    overwrite_column = FALSE,
    check_only = FALSE,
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
    } else if (arg == "--overwrite-column") {
      opts$overwrite_column <- TRUE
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
    } else if (key == "--output-rds") {
      opts$output_rds <- val
    } else if (key == "--reference-rds") {
      opts$reference_rds <- val
    } else if (key == "--cluster-map-tsv") {
      opts$cluster_map_tsv <- val
    } else if (key == "--cluster-col") {
      opts$cluster_col <- val
    } else if (key == "--seed") {
      opts$seed <- suppressWarnings(as.integer(val))
    } else {
      stop("Unknown option: ", key, call. = FALSE)
    }
  }

  if (is.null(opts$input_rds) || !nzchar(opts$input_rds)) {
    stop("Missing required option: --input-rds", call. = FALSE)
  }
  if (!opts$check_only && (is.null(opts$output_rds) || !nzchar(opts$output_rds))) {
    stop("Missing required option: --output-rds (required unless --check-only is set)", call. = FALSE)
  }
  if (is.na(opts$seed)) {
    stop("Invalid --seed: must be an integer.", call. = FALSE)
  }

  opts
}

read_cluster_map <- function(path) {
  if (!file.exists(path)) {
    stop("Cluster map TSV not found: ", path, call. = FALSE)
  }
  df <- utils::read.delim(
    path,
    sep = "\t",
    header = TRUE,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
  required <- c("cluster", "celltype")
  missing <- setdiff(required, colnames(df))
  if (length(missing) > 0L) {
    stop("Cluster map TSV missing required column(s): ", paste(missing, collapse = ", "), call. = FALSE)
  }
  df$cluster <- trimws(as.character(df$cluster))
  df$celltype <- trimws(gsub("\u00a0", " ", as.character(df$celltype), fixed = TRUE))
  stopifnot(
    nrow(df) > 0L,
    !anyNA(df$cluster), all(nzchar(df$cluster)), !anyDuplicated(df$cluster),
    !anyNA(df$celltype), all(nzchar(df$celltype))
  )
  stats::setNames(df$celltype, df$cluster)
}

# Normalize merged sample IDs (_948 / _831 -> _948_831) while keeping already-merged
# names and all other sample/barcode strings unchanged.
canonical_sample <- function(x) {
  merged <- grepl("_948_831$", x)
  x[!merged] <- sub("_(948|831)$", "_948_831", x[!merged])
  x
}

canonical_cell <- function(x) {
  stopifnot(!anyNA(x), all(grepl("^[^#]+#[^#]+$", x)))
  paste0(canonical_sample(sub("#.*$", "", x)), "#", sub("^[^#]+#", "", x))
}

clean_label <- function(x) {
  trimws(gsub("\u00a0", " ", as.character(x), fixed = TRUE))
}

top_labels <- function(x) {
  tab <- sort(table(x), decreasing = TRUE)
  if (length(tab) == 0L) return("")
  paste(paste0(names(utils::head(tab, 3L)), ":", as.integer(utils::head(tab, 3L))), collapse = "; ")
}

main <- function(opts) {
  if (!file.exists(opts$input_rds)) {
    stop("Input RDS not found: ", opts$input_rds, call. = FALSE)
  }
  if (!opts$check_only &&
      identical(
        normalizePath(opts$input_rds, mustWork = TRUE),
        normalizePath(opts$output_rds, mustWork = FALSE)
      )) {
    stop("--output-rds must differ from --input-rds to preserve the input project.", call. = FALSE)
  }

  suppressPackageStartupMessages(library(ArchR))
  set.seed(opts$seed)

  cluster_map <- if (!is.null(opts$cluster_map_tsv) && nzchar(opts$cluster_map_tsv)) {
    read_cluster_map(opts$cluster_map_tsv)
  } else {
    DEFAULT_CLUSTER_MAP
  }

  proj <- readRDS(opts$input_rds)
  original_ccd <- proj@cellColData
  cells <- rownames(original_ccd)
  stopifnot(
    inherits(proj, "ArchRProject"),
    length(cells) > 0L,
    !anyDuplicated(cells),
    all(c(opts$cluster_col, "Sample", "tissue") %in% colnames(original_ccd))
  )
  if ("celltype" %in% colnames(original_ccd) && !opts$overwrite_column) {
    stop(
      "Column 'celltype' already exists in cellColData; pass --overwrite-column to replace it.",
      call. = FALSE
    )
  }

  clusters <- as.character(proj@cellColData@listData[[opts$cluster_col]])
  stopifnot(!anyNA(clusters), setequal(unique(clusters), names(cluster_map)))

  # Assign major cell-type labels via explicit cluster-to-celltype lookup.
  proj@cellColData@listData[["celltype"]] <- as.character(unname(cluster_map[clusters]))
  stopifnot(
    !anyNA(proj$celltype),
    all(nzchar(as.character(proj$celltype))),
    identical(rownames(proj@cellColData), cells),
    isTRUE(validObject(proj@cellColData))
  )
  if (!opts$overwrite_column) {
    stopifnot(identical(proj@cellColData[, colnames(original_ccd), drop = FALSE], original_ccd))
  }

  cluster_order <- names(cluster_map)

  if (!is.null(opts$reference_rds) && nzchar(opts$reference_rds)) {
    if (!file.exists(opts$reference_rds)) {
      stop("Reference RDS not found: ", opts$reference_rds, call. = FALSE)
    }
    reference <- readRDS(opts$reference_rds)
    reference_cells <- rownames(reference@cellColData)
    stopifnot(
      inherits(reference, "ArchRProject"),
      !anyDuplicated(reference_cells),
      all(c("celltype", "subanno", "Sample", "Tissue") %in% colnames(reference@cellColData))
    )

    new_key <- canonical_cell(cells)
    reference_key <- canonical_cell(reference_cells)
    stopifnot(!anyDuplicated(new_key))

    # Deduplicate legacy _948 / _831 library pairs before consensus voting.
    dup <- duplicated(reference_key) | duplicated(reference_key, fromLast = TRUE)
    if (any(dup)) {
      stopifnot(
        all(grepl("_(948|831)#", reference_cells[dup])),
        all(table(reference_key[dup]) == 2L)
      )
    }

    reference_index <- match(new_key, reference_key)
    matched <- !is.na(reference_index)

    # Legacy objects labeled Hypothalamus samples as Diencephalon.
    reference_tissue <- as.character(reference$Tissue[reference_index[matched]])
    reference_tissue[reference_tissue == "Diencephalon"] <- "Hypothalamus"
    stopifnot(
      identical(
        canonical_sample(as.character(proj$Sample[matched])),
        canonical_sample(as.character(reference$Sample[reference_index[matched]]))
      ),
      identical(as.character(proj$tissue[matched]), reference_tissue)
    )

    # Consensus per annotation level: blanks and conflicting duplicate keys abstain.
    reference_consensus <- function(labels) {
      labels <- clean_label(labels)
      x <- unique(data.frame(key = reference_key, label = labels, stringsAsFactors = FALSE))
      x <- x[!is.na(x$label) & nzchar(x$label), , drop = FALSE]
      conflict <- unique(x$key[duplicated(x$key) | duplicated(x$key, fromLast = TRUE)])
      x <- x[!x$key %in% conflict, , drop = FALSE]
      list(
        label = x$label[match(new_key, x$key)],
        conflicts = sum(new_key %in% conflict)
      )
    }

    old_celltype <- reference_consensus(reference$celltype)
    old_subanno <- reference_consensus(reference$subanno)
    message(sprintf(
      "Shared cells with reference: %s / %s (%.2f%%); unmatched: %s",
      sum(matched), length(cells), 100 * mean(matched), sum(!matched)
    ))
    message(sprintf(
      "Reference annotation conflicts (excluded from voting): celltype = %d; subanno = %d",
      old_celltype$conflicts, old_subanno$conflicts
    ))

    summary_by_cluster <- do.call(rbind, lapply(cluster_order, function(cl) {
      keep <- clusters == cl
      ct <- old_celltype$label[keep]
      st <- old_subanno$label[keep]
      label <- unique(as.character(proj$celltype[keep]))
      evidence_src <- if (cl %in% c("C33", "C44", "C46")) "subanno" else "celltype"
      support <- if (evidence_src == "subanno") st else ct
      is_support <- if (cl == "C33") {
        grepl("endothelium|endothelial", support, ignore.case = TRUE) & !is.na(support)
      } else {
        !is.na(support) & support == label
      }
      n_valid <- sum(!is.na(support))
      stopifnot(length(label) == 1L, n_valid > 0L)
      fraction <- sum(is_support) / n_valid
      data.frame(
        Cluster = cl,
        Celltype = label,
        Cells = sum(keep),
        Matched = sum(matched[keep]),
        Coverage = mean(matched[keep]),
        Evidence = evidence_src,
        Informative = n_valid,
        Support = sum(is_support),
        SupportFraction = fraction,
        OldCelltypeTop3 = top_labels(ct),
        OldSubannoTop3 = top_labels(st),
        NeedsReview = fraction < 0.8 || mean(matched[keep]) < 0.8 ||
          cl %in% c("C4", "C19", "C24", "C39"),
        stringsAsFactors = FALSE
      )
    }))

    stopifnot(
      sum(summary_by_cluster$Cells) == length(cells),
      sum(summary_by_cluster$Matched) == sum(matched)
    )

    proj@projectMetadata$initialCelltypeAnnotation <- list(
      input = normalizePath(opts$input_rds, mustWork = TRUE),
      reference = normalizePath(opts$reference_rds, mustWork = TRUE),
      clusterColumn = opts$cluster_col,
      method = "Canonical sample matching; deduplicated consensus reference check with explicit cluster recode",
      sampleNormalization = "_948 / _831 -> _948_831; all other cell names unchanged",
      tissueAlias = c(Diencephalon = "Hypothalamus"),
      duplicatePolicy = "Identical labels counted once; conflicting labels excluded from voting",
      cells = length(cells),
      exactMatches = sum(cells %in% reference_cells),
      canonicalMatches = sum(matched),
      unmatched = sum(!matched),
      celltypeConflicts = old_celltype$conflicts,
      subannoConflicts = old_subanno$conflicts,
      subannoOverrides = c("C33", "C44", "C46"),
      clusterSummary = summary_by_cluster,
      seed = opts$seed,
      completed = as.character(Sys.time())
    )

    print(
      summary_by_cluster[, c(
        "Cluster", "Celltype", "Cells", "Matched", "Evidence",
        "SupportFraction", "NeedsReview"
      )],
      row.names = FALSE
    )
  } else {
    summary_by_cluster <- do.call(rbind, lapply(cluster_order, function(cl) {
      keep <- clusters == cl
      data.frame(
        Cluster = cl,
        Celltype = unname(cluster_map[[cl]]),
        Cells = sum(keep),
        stringsAsFactors = FALSE
      )
    }))
    stopifnot(sum(summary_by_cluster$Cells) == length(cells))

    proj@projectMetadata$initialCelltypeAnnotation <- list(
      input = normalizePath(opts$input_rds, mustWork = TRUE),
      reference = NULL,
      clusterColumn = opts$cluster_col,
      method = "Explicit cluster-to-celltype recode table",
      cells = length(cells),
      clusterSummary = summary_by_cluster,
      seed = opts$seed,
      completed = as.character(Sys.time())
    )

    print(summary_by_cluster, row.names = FALSE)
  }

  message("First-pass celltype annotation assigned to all ", length(cells), " nuclei.")

  if (opts$check_only) {
    message("--check-only: validation passed; output RDS not written.")
    return(invisible(proj))
  }

  dir.create(dirname(opts$output_rds), recursive = TRUE, showWarnings = FALSE)
  tmp <- tempfile(".celltype-", tmpdir = dirname(opts$output_rds), fileext = ".rds")
  tryCatch(
    {
      saveRDS(proj, tmp)
      if (!file.rename(tmp, opts$output_rds)) {
        stop("Failed to move temporary file to output path: ", opts$output_rds, call. = FALSE)
      }
    },
    finally = if (file.exists(tmp)) unlink(tmp)
  )
  message("Saved annotated ArchRProject: ", opts$output_rds)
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
