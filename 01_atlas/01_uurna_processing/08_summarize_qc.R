#!/usr/bin/env Rscript

# =============================================================================
# 08_summarize_qc.R
#
# Stage 8: Generate the multi-sheet UURNA reference QC summary Excel workbook
# (UURNA_reference_QC_summary.xlsx) from the standardized merged reference
# Seurat object (UURNA_reference_filtered_counts.rds) and source records.
#
# Performs strict cross-checks on per-source metadata consistency, QC cutoffs,
# doublet statistics, hierarchical cell counts, historical UURNA_W tissue QC
# alignment, and workbook read-back verification before atomic replacement.
# =============================================================================

print_usage <- function() {
  cat(
    paste(
      "Usage: Rscript 08_summarize_qc.R --base-dir=DIR [options]",
      "",
      "Required options:",
      "  --base-dir=DIR              Atlas root directory containing:",
      "                                UURNA_{L,W,Y}/UURNA_{L,W,Y}_filtered_counts.rds",
      "                                UURNA_merge/UURNA_reference_filtered_counts.rds",
      "",
      "Optional options:",
      "  --output-xlsx=FILE          Output workbook path",
      "                              (default: <base-dir>/UURNA_merge/UURNA_reference_QC_summary.xlsx)",
      "  --legacy-xlsx=FILE          Legacy workbook path for cross-check / cleanup",
      "                              (default: <base-dir>/UURNA_merge/UURNA_integration_QC_summary.xlsx)",
      "  --historical-w-qc-tsv=FILE  Optional historical UURNA_W tissue QC summary TSV",
      "                              (if omitted or missing, falls back to prior verified workbook)",
      "  --log-file=FILE             Log file path (default: <output-xlsx with .log extension>)",
      "  --no-log                    Disable writing a companion .log file",
      "  --dt-threads=INT            data.table thread count (default: 4)",
      "  -h, --help                  Show this help message and exit",
      sep = "\n"
    ),
    "\n",
    sep = ""
  )
}

parse_cli_args <- function(args) {
  opts <- list(
    help = FALSE,
    base_dir = NULL,
    output_xlsx = NULL,
    legacy_xlsx = NULL,
    historical_w_qc_tsv = NULL,
    log_file = NULL,
    no_log = FALSE,
    dt_threads = 4L
  )

  value_keys <- c(
    "--base-dir" = "base_dir",
    "--output-xlsx" = "output_xlsx",
    "--legacy-xlsx" = "legacy_xlsx",
    "--historical-w-qc-tsv" = "historical_w_qc_tsv",
    "--log-file" = "log_file",
    "--dt-threads" = "dt_threads"
  )

  i <- 1L
  while (i <= length(args)) {
    arg <- args[i]
    if (arg %in% c("-h", "--help")) {
      opts$help <- TRUE
      return(opts)
    }
    if (arg == "--no-log") {
      opts$no_log <- TRUE
      i <- i + 1L
      next
    }

    if (grepl("^--[^=]+=", arg)) {
      key <- sub("=.*$", "", arg)
      val <- sub("^--[^=]+=", "", arg)
    } else if (arg %in% names(value_keys)) {
      if (i == length(args)) stop("Missing value for option: ", arg)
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
    if (target == "dt_threads") {
      parsed <- suppressWarnings(as.integer(val))
      if (is.na(parsed) || parsed < 1L) stop("Invalid --dt-threads value: ", val)
      opts[[target]] <- parsed
    } else {
      opts[[target]] <- val
    }
    i <- i + 1L
  }

  opts
}

run_summary <- function(base, out, old_out, historical_w_qc_tsv) {
  cat("Started:", as.character(Sys.time()), "\n")
  for (p in c("Seurat", "SeuratObject", "data.table", "openxlsx")) {
    cat(p, as.character(packageVersion(p)), "\n")
  }

  sources <- c("L", "W", "Y")
  paths <- setNames(
    file.path(base, paste0("UURNA_", sources), paste0("UURNA_", sources, "_filtered_counts.rds")),
    sources
  )
  reference <- file.path(base, "UURNA_merge", "UURNA_reference_filtered_counts.rds")
  inputs <- c(paths, reference = reference)
  stopifnot(all(file.exists(inputs)))
  before <- file.info(inputs)[, c("size", "mtime")]

  cat("Reading reference:", reference, "\n")
  x <- readRDS(reference)
  stopifnot(
    inherits(x, "Seurat"),
    identical(rownames(x@meta.data), colnames(x)),
    !anyDuplicated(colnames(x)),
    setequal(unique(as.character(x$source)), sources),
    identical(as.character(x$orig.ident), paste(x$source, x$tissue, sep = "_")),
    all(startsWith(colnames(x), paste0(x$source, "_", x$tissue, "_")))
  )

  z <- setNames(lapply(sources, function(s) {
    md_s <- x@meta.data[as.character(x$source) == s, , drop = FALSE]
    dims <- x@misc$merge$input_dimensions[[s]]
    stopifnot(
      length(dims) == 2L,
      dims[2L] == nrow(md_s),
      !is.null(x@misc$input_misc[[s]])
    )
    list(md = md_s, misc = x@misc$input_misc[[s]], dim = dims)
  }), sources)

  reference_cells <- ncol(x)
  rm(x)
  invisible(gc(FALSE))
  stopifnot(identical(names(z), sources))

  # Historical-table aliases defined in tissue_naming_standard.md.
  aliases <- c(
    Adrenal = "AdrenalGland",
    Large_intestine = "LargeIntestine",
    Hypothalamus = "Diencephalon",
    Pituitary = "PituitaryGland",
    Thyroid = "ThyroidGland",
    Spinal_cord = "SpinalCord",
    Lymph = "LymphNode",
    Lymph_node = "LymphNode"
  )
  standard <- function(v) {
    y <- v
    k <- v %in% names(aliases)
    y[k] <- aliases[v[k]]
    unname(y)
  }

  mds <- lapply(sources, function(s) {
    md <- as.data.table(z[[s]]$md, keep.rownames = "cell_id")
    required <- c("source", "tissue", "mouseID", "nCount_RNA", "nFeature_RNA", "percent.mt")
    stopifnot(
      all(required %in% names(md)),
      nrow(md) == z[[s]]$dim[2L],
      !anyDuplicated(md$cell_id),
      all(as.character(md$source) == s)
    )
    for (key in c("source", "tissue", "mouseID")) {
      set(md, j = key, value = as.character(md[[key]]))
      stopifnot(!anyNA(md[[key]]), all(nzchar(md[[key]])))
    }
    for (key in c("nCount_RNA", "nFeature_RNA", "percent.mt")) {
      stopifnot(all(is.finite(md[[key]])))
    }
    stopifnot(
      all(md$nFeature_RNA > 0),
      all(md$nCount_RNA >= md$nFeature_RNA),
      all(md$percent.mt >= 0 & md$percent.mt <= 100)
    )
    md[, source := paste0("UURNA_", source)]
    md[, tissue_standard := standard(tissue)]
    if (!"scDblFinder.class" %in% names(md)) md[, scDblFinder.class := NA_character_]
    if (!"scDblFinder.score" %in% names(md)) md[, scDblFinder.score := NA_real_]
    md
  })

  md <- rbindlist(mds, fill = TRUE)
  stopifnot(
    !anyDuplicated(md$cell_id),
    nrow(md) == reference_cells,
    identical(md$tissue, md$tissue_standard),
    !any(md$tissue %in% names(aliases))
  )
  cat("Metadata validated:", nrow(md), "cells\n")

  qcfile <- if (!is.null(historical_w_qc_tsv) && nzchar(historical_w_qc_tsv)) {
    historical_w_qc_tsv
  } else {
    file.path(dirname(base), "UURNA_atlas2", "UURNA_2", "collected_tissue_cell_qc_summary_202610.tsv")
  }

  if (file.exists(qcfile)) {
    history <- fread(qcfile)
    wqc <- history[source == "New"]
    wqc[, tissue_standard := standard(tissue)]
    w_evidence <- paste0(
      basename(qcfile),
      "; source=New; current counts and medians matched; 04_cluster_and_filter.R"
    )
    w_validation <- paste(
      "Historical UURNA_W tissue QC TSV available; cell counts and median genes match across all 16",
      "standardized tissues, and median UMIs agree within 0.5 (historical integer rounding tolerance)."
    )
  } else {
    prior <- if (file.exists(old_out)) old_out else out
    stopifnot(file.exists(prior))
    cat("Historical TSV unavailable; recovering previously verified UURNA_W cutoffs from:", prior, "\n")
    previous_cutoffs <- as.data.table(read.xlsx(prior, sheet = "QC_cutoffs", na.strings = "NA"))
    wc <- previous_cutoffs[source == "UURNA_W"]
    stopifnot(
      all(wc$genes_operator == ">="),
      all(wc$umis_operator == ">="),
      all(wc$mt_operator == "<")
    )
    wqc <- unique(wc[, .(
      tissue_standard,
      min_genes = min_genes_cutoff,
      min_umi = min_umis_cutoff,
      max_percent_mt = max_percent_mt_cutoff,
      doubletrate = scDblFinder_dbr
    )])
    stopifnot(!anyDuplicated(wqc$tissue_standard))
    previous_post <- as.data.table(read.xlsx(prior, sheet = "post_QC_by_tissue", na.strings = "NA"))
    wp <- previous_post[source == "UURNA_W", .(
      n_cells = sum(cell_number),
      median_genes = if (.N == 1L) median_genes[1L] else NA_real_,
      median_umi = if (.N == 1L) median_umis[1L] else NA_real_
    ), by = tissue_standard]
    wqc <- merge(wqc, wp, by = "tissue_standard")
    w_evidence <- paste(
      "Previous verified QC workbook (QC_cutoffs); historical source=New TSV unavailable at regeneration;",
      "04_cluster_and_filter.R"
    )
    w_validation <- paste(
      "Historical TSV unavailable; recovered verified UURNA_W cutoffs from prior QC workbook.",
      "Cell counts match across all 16 standardized tissues; unmerged tissue gene/UMI medians match prior records.",
      "Merged LymphNode medians are recomputed directly from current per-cell metadata."
    )
  }

  # Match historical UURNA_W tissue counts and medians, including merged Lymph/Lymph_node.
  current_w <- md[source == "UURNA_W", .(
    cell_number = .N,
    median_genes = median(nFeature_RNA),
    median_umi = median(nCount_RNA)
  ), by = tissue_standard]
  check_w <- merge(current_w, wqc, by = "tissue_standard")
  stopifnot(
    nrow(check_w) == nrow(current_w),
    nrow(check_w) == nrow(wqc),
    all(check_w$cell_number == check_w$n_cells),
    all(check_w$median_genes.x == check_w$median_genes.y, na.rm = TRUE),
    all(abs(check_w$median_umi.x - check_w$median_umi.y) <= 0.5, na.rm = TRUE)
  )
  cat("UURNA_W validation:", w_validation, "\n")

  cutoff <- unique(md[, .(source, tissue, tissue_standard)])
  setorder(cutoff, source, tissue)
  cutoff[, `:=`(
    min_genes_cutoff = NA_real_,
    genes_operator = NA_character_,
    max_genes_cutoff = NA_real_,
    min_umis_cutoff = NA_real_,
    umis_operator = NA_character_,
    max_umis_cutoff = NA_real_,
    max_percent_mt_cutoff = NA_real_,
    mt_operator = NA_character_,
    scDblFinder_dbr = NA_real_,
    retained_class = NA_character_,
    scDblFinder_score_cutoff = NA_real_,
    doublet_grouping = NA_character_,
    cutoff_evidence = NA_character_,
    notes = NA_character_
  )]

  lp <- z$L$misc$processing
  stopifnot(!is.null(lp), lp$scDblFinder$retained_class == "singlet")
  cutoff[source == "UURNA_L", `:=`(
    min_genes_cutoff = lp$genes_min,
    genes_operator = ">=",
    min_umis_cutoff = lp$umi_min,
    umis_operator = ">=",
    max_percent_mt_cutoff = lp$mt_max_percent,
    mt_operator = "<=",
    scDblFinder_dbr = lp$scDblFinder$dbr,
    retained_class = "singlet",
    doublet_grouping = lp$scDblFinder$grouping,
    cutoff_evidence = "Current RDS: misc$processing; UURNA_L filtered-counts build record",
    notes = "No Gene/UMI upper cutoff; adaptive score thresholds not retained. All retained cells are singlets according to processing records."
  )]

  wi <- which(cutoff$source == "UURNA_W")
  wmatch <- match(cutoff$tissue_standard[wi], wqc$tissue_standard)
  cutoff[wi, `:=`(
    min_genes_cutoff = wqc$min_genes[wmatch],
    genes_operator = ">=",
    min_umis_cutoff = wqc$min_umi[wmatch],
    umis_operator = ">=",
    max_percent_mt_cutoff = wqc$max_percent_mt[wmatch],
    mt_operator = "<",
    scDblFinder_dbr = wqc$doubletrate[wmatch],
    retained_class = "singlet",
    doublet_grouping = "tissue + library_id (historical pipeline)",
    cutoff_evidence = w_evidence,
    notes = "No Gene/UMI upper cutoff in historical pipeline. Current RDS has no doublet class/score or pre-removal counts; score threshold and actual removal rate unavailable."
  )]

  cutoff[source == "UURNA_Y", `:=`(
    cutoff_evidence = "Current RDS metadata and misc inspected; UURNA_Y merge performs no additional QC",
    notes = "Original filtering thresholds, scDblFinder parameters, and pre-removal counts are undocumented. Observed ranges in post_QC_by_tissue are not cutoffs."
  )]

  stats <- function(v, label) {
    v <- v[is.finite(v)]
    out_vals <- if (length(v)) {
      c(
        min(v),
        quantile(v, 0.25, names = FALSE),
        median(v),
        mean(v),
        quantile(v, 0.75, names = FALSE),
        max(v)
      )
    } else {
      rep(NA_real_, 6L)
    }
    setNames(as.list(out_vals), paste0(c("min_", "q25_", "median_", "mean_", "q75_", "max_"), label))
  }

  post <- md[, c(
    list(cell_number = .N, mouse_number = uniqueN(mouseID)),
    stats(nFeature_RNA, "genes"),
    stats(nCount_RNA, "umis"),
    stats(percent.mt, "percent_mt"),
    list(
      doublet_class_available_cells = sum(!is.na(scDblFinder.class)),
      annotated_singlet_cells = if (all(is.na(scDblFinder.class))) NA_integer_ else sum(scDblFinder.class == "singlet", na.rm = TRUE),
      annotated_doublet_cells = if (all(is.na(scDblFinder.class))) NA_integer_ else sum(scDblFinder.class == "doublet", na.rm = TRUE),
      doublet_score_available_cells = sum(is.finite(scDblFinder.score))
    ),
    stats(scDblFinder.score, "doublet_score")
  ), by = .(source, tissue, tissue_standard)]
  setorder(post, source, tissue)

  groups <- as.data.table(lp$scDblFinder$groups)
  stopifnot(all(groups$input_cells == groups$singlets + groups$doublets))
  dbl_l <- groups[, .(
    pre_doublet_cells = sum(input_cells),
    removed_doublets = sum(doublets),
    retained_singlets_record = sum(singlets)
  ), by = tissue]
  dbl_l[, source := "UURNA_L"]

  dbl <- merge(
    post[, .(
      source, tissue, tissue_standard,
      post_QC_cells = cell_number,
      doublet_class_available_cells,
      annotated_singlet_cells,
      annotated_doublet_cells,
      doublet_score_available_cells
    )],
    dbl_l,
    by = c("source", "tissue"),
    all.x = TRUE,
    sort = FALSE
  )
  dbl[, doublet_removal_percent := 100 * removed_doublets / pre_doublet_cells]
  dbl[, retained_doublets_record := fifelse(source == "UURNA_L", 0L, NA_integer_)]
  dbl[, evidence := fifelse(
    source == "UURNA_L",
    "Current misc$processing$scDblFinder$groups; class not stored in per-cell metadata",
    "No per-cell class/score or removal counts in current object; unavailable is NA, not zero"
  )]
  setorder(dbl, source, tissue)
  stopifnot(all(dbl[source == "UURNA_L", post_QC_cells == retained_singlets_record]))

  post <- merge(
    post,
    dbl[, .(
      source, tissue, pre_doublet_cells, removed_doublets,
      doublet_removal_percent, retained_singlets_record, retained_doublets_record
    )],
    by = c("source", "tissue"),
    all.x = TRUE,
    sort = FALSE
  )
  post <- merge(
    post,
    cutoff[, .(
      source, tissue, min_genes_cutoff, min_umis_cutoff,
      max_percent_mt_cutoff, mt_operator, scDblFinder_dbr
    )],
    by = c("source", "tissue"),
    all.x = TRUE,
    sort = FALSE
  )
  setorder(post, source, tissue)

  for (i in seq_len(nrow(cutoff))) {
    q <- cutoff[i]
    d <- md[source == q$source & tissue == q$tissue]
    if (!is.na(q$min_genes_cutoff)) stopifnot(all(d$nFeature_RNA >= q$min_genes_cutoff))
    if (!is.na(q$min_umis_cutoff)) stopifnot(all(d$nCount_RNA >= q$min_umis_cutoff))
    if (!is.na(q$max_percent_mt_cutoff)) {
      stopifnot(
        if (q$mt_operator == "<") {
          all(d$percent.mt < q$max_percent_mt_cutoff)
        } else {
          all(d$percent.mt <= q$max_percent_mt_cutoff)
        }
      )
    }
  }

  count_source <- md[, .(
    cell_number = .N,
    mouse_number = uniqueN(mouseID),
    tissue_labels = uniqueN(tissue),
    standard_tissues = uniqueN(tissue_standard)
  ), by = source]

  count_mouse <- md[, .(
    cell_number = .N,
    tissue_number = uniqueN(tissue_standard),
    sex = paste(sort(unique(sex)), collapse = ";")
  ), by = .(source, mouseID)]

  count_tissue <- md[, .(
    cell_number = .N,
    mouse_number = uniqueN(mouseID),
    mouseIDs = paste(sort(unique(mouseID)), collapse = ";")
  ), by = .(source, tissue, tissue_standard)]

  count_detail <- md[, .(cell_number = .N), by = .(source, mouseID, tissue, tissue_standard)]

  standard_counts <- dcast(
    md[, .(cell_number = .N), by = .(tissue_standard, source)],
    tissue_standard ~ source,
    value.var = "cell_number",
    fill = 0L
  )
  standard_counts[, total_cells := rowSums(.SD), .SDcols = paste0("UURNA_", sources)]

  for (d in list(count_mouse, count_tissue, count_detail)) {
    check <- merge(
      count_source[, .(source, expected = cell_number)],
      d[, .(actual = sum(cell_number)), by = source],
      by = "source"
    )
    stopifnot(all(check$actual == check$expected))
  }
  stopifnot(sum(standard_counts$total_cells) == nrow(md))
  setorder(count_source, source)
  setorder(count_mouse, source, mouseID)
  setorder(count_tissue, source, tissue)
  setorder(count_detail, source, mouseID, tissue)

  steps <- as.data.table(lp$qc_by_sample)
  steps[, mouseID := lp$mouse_mapping$mouseID[match(as.integer(sub(".*_rep", "", sample_id)), lp$mouse_mapping$rep)]]
  stopifnot(sum(steps$scDblFinder_singlet) == count_source[source == "UURNA_L", cell_number])
  stage_check <- merge(
    steps[, .(expected = sum(scDblFinder_singlet)), by = .(mouseID, tissue)],
    count_detail[source == "UURNA_L"],
    by = c("mouseID", "tissue")
  )
  stopifnot(nrow(stage_check) == nrow(steps), all(stage_check$expected == stage_check$cell_number))

  notes <- data.table(
    item = c(
      "Scope",
      "Worksheets",
      "Gene / UMI / MT metrics",
      "Summary statistics",
      "Cutoffs vs observed ranges",
      "UURNA_L QC criteria",
      "UURNA_W QC criteria",
      "UURNA_W historical check",
      "UURNA_Y QC provenance",
      "scDblFinder dbr vs score cutoff",
      "Doublet removal metric",
      "UURNA_L doublet provenance",
      "UURNA_W / UURNA_Y doublet fields",
      "Tissue naming",
      "Lymph alias unification",
      "mouseID formatting",
      "Cell count consistency",
      "NA semantics",
      "Validation checks",
      "Input UURNA_L",
      "Input UURNA_W",
      "Input UURNA_Y",
      "Reference template",
      "Software"
    ),
    description = c(
      paste0(
        "Summarizes all retained cells in the standardized merged reference Seurat object, stratified by source. ",
        "No additional filtering or doublet detection is performed. Reference input: ", basename(reference)
      ),
      "QC_cutoffs = per-tissue cutoffs; post_QC_by_tissue = post-QC distributions; cell_counts_* = hierarchical cell counts; standard_tissue_counts = standardized tissue matrix; doublet_by_tissue = doublet records; L_QC_steps = stepwise UURNA_L filtering counts.",
      "Genes = nFeature_RNA; UMIs = nCount_RNA; MT = percent.mt (percentage 0-100), taken directly from Seurat metadata without re-normalization.",
      "Each tissue reports min, Q25, median, mean, Q75, and max (R default quantile type = 7). Overall metrics are never approximated by averaging tissue medians.",
      "Cutoff columns record only traceable filtering parameters; observed min/max values are reported separately and must not be inferred as cutoffs.",
      "Recorded in misc$processing: Genes >= 400, UMIs >= 1000, MT <= 30%, per-tissue+library_id scDblFinder (dbr = 0.1) retaining singlets; no upper Gene/UMI cap.",
      "From historical source=New tissue QC table and 04_cluster_and_filter.R: Genes >= 400, UMIs >= 1000; Heart/Muscle MT < 30%, other tissues MT < 10%; scDblFinder dbr = 0.1 retaining singlets. Per-cell doublet columns were removed in the final RDS.",
      w_validation,
      "Current UURNA_Y RDS objects contain no processing record, original cutoffs, or per-cell doublet class/score; the UURNA_Y merge performs no additional QC. UURNA_Y cutoff fields are therefore NA.",
      "dbr is the expected doublet rate parameter, not a score cutoff or actual removal rate. Filtering selects class = singlet; adaptive per-group numeric score thresholds were not stored.",
      "doublet_removal_percent = removed_doublets / pre_doublet_cells * 100, with denominator equal to cells passing basic QC prior to doublet removal. Retained doublets and removed doublets are reported in separate columns.",
      "UURNA_L input/removed/singlet counts per tissue are reconstructed from misc$processing$scDblFinder$groups; retained_doublets_record = 0 reflects processing records while per-cell class/score columns are absent (available_cells = 0).",
      "UURNA_W and UURNA_Y objects do not retain per-cell doublet class/score or pre-removal counts; unavailable metrics are reported as NA rather than zero.",
      "tissue uses standardized PascalCase names from the merged reference RDS; tissue_standard matches tissue and is retained for workbook schema compatibility. Brain remains distinct; Hypothalamus maps to Diencephalon.",
      "UURNA_W labels Lymph and Lymph_node are unified as LymphNode in both RDS files and all worksheets (4,549 cells total); all tissue-level QC statistics are recomputed from the merged cell set.",
      "Preserved as character strings including leading zeros (e.g., 001, 021); counted per (source, mouseID) without merging identical strings across distinct sources.",
      "source, source+mouseID, source+tissue, and source+mouseID+tissue tables are aggregated directly from the same cell table with verified totals. Zeros in standard_tissue_counts indicate absence of that tissue in that source.",
      "NA indicates unrecorded or unrecoverable provenance, not zero and not absence of QC.",
      "Verified per-source integrity, unique cell_id, non-empty mouseID, finite QC metrics, compliance with recorded cutoffs, UURNA_L stepwise and doublet records, UURNA_W historical counts/medians, and hierarchical count totals.",
      basename(paths[["L"]]),
      basename(paths[["W"]]),
      basename(paths[["Y"]]),
      "UURNA_reference_atlas.xlsx",
      paste("R", getRversion(), "; Seurat", packageVersion("Seurat"), "; generated", Sys.time())
    )
  )

  sheets <- list(
    QC_cutoffs = cutoff,
    post_QC_by_tissue = post,
    cell_counts_source = count_source,
    cell_counts_source_mouse = count_mouse,
    cell_counts_source_tissue = count_tissue,
    source_mouse_tissue = count_detail,
    standard_tissue_counts = standard_counts,
    doublet_by_tissue = dbl,
    L_QC_steps = steps,
    Notes = notes
  )

  wb <- createWorkbook(creator = "UURNA reference QC")
  modifyBaseFont(wb, fontName = "Arial", fontSize = 10)
  header <- createStyle(
    fontName = "Arial",
    fontColour = "#FFFFFF",
    fgFill = "#24476A",
    textDecoration = "bold",
    wrapText = TRUE,
    valign = "center"
  )
  decimal <- createStyle(numFmt = "#,##0.00")
  integer <- createStyle(numFmt = "#,##0")
  wrapped <- createStyle(wrapText = TRUE, valign = "top")

  for (name in names(sheets)) {
    d <- as.data.frame(sheets[[name]])
    addWorksheet(wb, name, gridLines = FALSE)
    writeDataTable(wb, name, d, tableStyle = "TableStyleMedium2", keepNA = TRUE, na.string = "NA")
    addStyle(wb, name, header, rows = 1L, cols = seq_len(ncol(d)), gridExpand = TRUE)
    setRowHeights(wb, name, rows = 1L, heights = 44)
    freezePane(wb, name, firstActiveRow = 2L, firstActiveCol = if ("tissue" %in% names(d)) 3L else 2L)

    for (j in seq_along(d)) {
      width <- if (names(d)[j] %in% c("description", "notes", "cutoff_evidence", "evidence")) {
        80
      } else if (names(d)[j] == "doublet_grouping") {
        48
      } else {
        max(16, min(28, nchar(names(d)[j]) + 2))
      }
      setColWidths(wb, name, j, width)
      if (is.numeric(d[[j]])) {
        addStyle(
          wb,
          name,
          if (all(is.na(d[[j]]) | d[[j]] == floor(d[[j]]))) integer else decimal,
          rows = seq_len(nrow(d)) + 1L,
          cols = j,
          gridExpand = TRUE,
          stack = TRUE
        )
      }
    }

    textcols <- which(names(d) %in% c("description", "notes", "cutoff_evidence", "evidence", "doublet_grouping"))
    if (length(textcols)) {
      addStyle(wb, name, wrapped, rows = seq_len(nrow(d)) + 1L, cols = textcols, gridExpand = TRUE, stack = TRUE)
      setRowHeights(wb, name, rows = seq_len(nrow(d)) + 1L, heights = if (name == "Notes") 66 else 78)
    }
  }

  dir.create(dirname(out), recursive = TRUE, showWarnings = FALSE)
  tmp <- tempfile(".reference_QC_", tmpdir = dirname(out), fileext = ".xlsx")
  on.exit(if (file.exists(tmp)) unlink(tmp), add = TRUE)
  saveWorkbook(wb, tmp, overwrite = TRUE)

  # Read-back check of every sheet's dimensions, tissue labels, counts, and string IDs.
  for (name in names(sheets)) {
    d <- read.xlsx(tmp, sheet = name, na.strings = "NA")
    stopifnot(nrow(d) == nrow(sheets[[name]]), ncol(d) == ncol(sheets[[name]]))
    for (field in intersect(c("tissue", "tissue_standard"), names(d))) {
      stopifnot(identical(as.character(d[[field]]), as.character(sheets[[name]][[field]])))
    }
  }
  back <- read.xlsx(tmp, sheet = "cell_counts_source_mouse")
  stopifnot(
    identical(as.character(back$mouseID), count_mouse$mouseID),
    sum(back$cell_number) == nrow(md),
    identical(before, file.info(inputs)[, c("size", "mtime")])
  )

  if (!is.null(old_out) && nzchar(old_out) && file.exists(old_out) &&
      !identical(normalizePath(old_out, mustWork = FALSE), normalizePath(out, mustWork = FALSE))) {
    old_counts <- read.xlsx(old_out, sheet = "standard_tissue_counts")
    stopifnot(isTRUE(all.equal(old_counts, as.data.frame(standard_counts), check.attributes = FALSE)))
    cat("Standardized tissue totals match the previous workbook.\n")
  }

  if (!file.rename(tmp, out)) stop("Cannot finalize workbook: ", out)
  if (!is.null(old_out) && nzchar(old_out) && file.exists(old_out) &&
      !identical(normalizePath(old_out, mustWork = FALSE), normalizePath(out, mustWork = FALSE))) {
    if (unlink(old_out) != 0L) stop("Cannot remove previous workbook: ", old_out)
  }

  print(count_source)
  print(dbl[, .(source, tissue, post_QC_cells, pre_doublet_cells, removed_doublets, doublet_removal_percent)])
  cat("All checks passed. Total cells:", nrow(md), "\nSaved:", out, "\nCompleted:", as.character(Sys.time()), "\n")
}

main <- function() {
  opts <- parse_cli_args(commandArgs(trailingOnly = TRUE))
  if (opts$help) {
    print_usage()
    return(invisible(NULL))
  }

  if (is.null(opts$base_dir) || !nzchar(opts$base_dir)) {
    stop("--base-dir is required (use --help for usage).")
  }

  Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1")

  for (pkg in c("Seurat", "data.table", "openxlsx")) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
      stop("Required R package not installed: ", pkg)
    }
  }

  suppressPackageStartupMessages({
    library(Seurat)
    library(data.table)
    library(openxlsx)
  })
  setDTthreads(opts$dt_threads)

  base <- normalizePath(opts$base_dir, mustWork = TRUE)
  out <- if (!is.null(opts$output_xlsx) && nzchar(opts$output_xlsx)) {
    opts$output_xlsx
  } else {
    file.path(base, "UURNA_merge", "UURNA_reference_QC_summary.xlsx")
  }
  old_out <- if (!is.null(opts$legacy_xlsx) && nzchar(opts$legacy_xlsx)) {
    opts$legacy_xlsx
  } else {
    file.path(base, "UURNA_merge", "UURNA_integration_QC_summary.xlsx")
  }

  if (opts$no_log) {
    run_summary(base, out, old_out, opts$historical_w_qc_tsv)
  } else {
    log_path <- if (!is.null(opts$log_file) && nzchar(opts$log_file)) {
      opts$log_file
    } else {
      sub("\\.xlsx$", ".log", out, ignore.case = TRUE)
    }
    dir.create(dirname(log_path), recursive = TRUE, showWarnings = FALSE)
    con <- file(log_path, "wt")
    sink(con, split = TRUE)
    sink(con, type = "message")
    tryCatch(
      run_summary(base, out, old_out, opts$historical_w_qc_tsv),
      finally = {
        sink(type = "message")
        sink()
        close(con)
      }
    )
  }
}

main()
