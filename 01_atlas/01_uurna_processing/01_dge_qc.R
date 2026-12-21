#!/usr/bin/env Rscript

# =============================================================================
# 01_dge_qc.R
#
# Stage 1 UURNA-seq DGE quality control:
#   - Maps 10-bp RT barcodes (positions 21-30 of CELL_BARCODE) to tissues using
#     the RT barcode reference list and tissue-to-barcode-index map.
#   - Filters barcodes by unified UMI and detected-gene thresholds.
#   - Outputs cell-level QC tables, tissue/library summary tables, and log10
#     violin plots of UMI and detected-gene distributions.
# =============================================================================

print_usage <- function() {
  cat(
    paste(
      "Usage: Rscript 01_dge_qc.R [options]",
      "",
      "Required options:",
      "  --output-dir=DIR           Output directory (creates tables/ and plots/)",
      "  --rt-barcode-file=FILE     Single-column file listing RT barcodes (1-indexed)",
      "  --tissue-map-file=FILE     TSV with required columns: tissue, bc_index",
      "  --base-dir=DIR             Input base directory containing summary/ and dge/",
      "                             (or specify --summary-dir and --dge-dir explicitly)",
      "",
      "Optional options:",
      "  --summary-dir=DIR          Directory containing <library_id>_dge.summary.txt",
      "                             (default: <base-dir>/summary)",
      "  --dge-dir=DIR              Directory containing <library_id>_out_cell_readcounts.txt",
      "                             (default: <base-dir>/dge)",
      "  --library-ids=LIST         Comma-separated library IDs (default: auto-discover",
      "                             from *_dge.summary.txt in --summary-dir)",
      "  --umi-min=INT              Minimum NUM_TRANSCRIPTS per cell (default: 1000)",
      "  --gene-min=INT             Minimum NUM_GENES per cell (default: 400)",
      "  -h, --help                 Show this help message and exit",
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
    summary_dir = NULL,
    dge_dir = NULL,
    output_dir = NULL,
    rt_barcode_file = NULL,
    tissue_map_file = NULL,
    library_ids = NULL,
    umi_min = 1000L,
    gene_min = 400L
  )

  value_keys <- c(
    "--base-dir" = "base_dir",
    "--summary-dir" = "summary_dir",
    "--dge-dir" = "dge_dir",
    "--output-dir" = "output_dir",
    "--rt-barcode-file" = "rt_barcode_file",
    "--tissue-map-file" = "tissue_map_file",
    "--library-ids" = "library_ids",
    "--umi-min" = "umi_min",
    "--gene-min" = "gene_min"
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
    if (target %in% c("umi_min", "gene_min")) {
      parsed <- suppressWarnings(as.integer(val))
      if (is.na(parsed) || parsed < 0L) {
        stop("Invalid non-negative integer for ", key, ": ", val)
      }
      opts[[target]] <- parsed
    } else {
      opts[[target]] <- val
    }
    i <- i + 1L
  }

  opts
}

parse_bc_index <- function(index_text) {
  if (length(index_text) == 0L) {
    return(integer())
  }

  index_text <- as.character(index_text[1L])
  if (is.na(index_text)) {
    return(integer())
  }

  index_text <- gsub("\\s+", "", index_text)
  tokens <- unlist(strsplit(index_text, ",", fixed = TRUE), use.names = FALSE)
  output <- integer()

  for (token in tokens[nzchar(tokens)]) {
    if (grepl("^[0-9]+$", token)) {
      output <- c(output, as.integer(token))
    }
    if (grepl("^[0-9]+[-_][0-9]+$", token)) {
      bounds <- as.integer(unlist(strsplit(token, "[-_]")))
      output <- c(output, seq.int(bounds[1L], bounds[2L]))
    }
  }

  unique(output)
}

numeric_median <- function(x) {
  as.numeric(median(x, na.rm = TRUE))
}

format_count <- function(x) {
  format(x, big.mark = ",", scientific = FALSE)
}

check_files_exist <- function(paths, label) {
  missing_paths <- paths[!file.exists(paths)]
  if (length(missing_paths) > 0L) {
    stop("Missing ", label, " file(s):\n", paste(missing_paths, collapse = "\n"))
  }
}

main <- function() {
  opts <- parse_cli_args(commandArgs(trailingOnly = TRUE))
  if (opts$help) {
    print_usage()
    return(invisible(NULL))
  }

  if (is.null(opts$summary_dir) && !is.null(opts$base_dir)) {
    opts$summary_dir <- file.path(opts$base_dir, "summary")
  }
  if (is.null(opts$dge_dir) && !is.null(opts$base_dir)) {
    opts$dge_dir <- file.path(opts$base_dir, "dge")
  }

  required_opts <- c("summary_dir", "dge_dir", "output_dir", "rt_barcode_file", "tissue_map_file")
  missing_opts <- required_opts[vapply(required_opts, function(k) is.null(opts[[k]]) || !nzchar(opts[[k]]), logical(1))]
  if (length(missing_opts) > 0L) {
    stop(
      "Missing required option(s): ",
      paste(paste0("--", gsub("_", "-", missing_opts)), collapse = ", "),
      " (use --help for usage)"
    )
  }

  for (pkg in c("data.table", "ggplot2")) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
      stop("Required R package not installed: ", pkg)
    }
  }

  suppressPackageStartupMessages({
    library(data.table)
    library(ggplot2)
  })
  options(stringsAsFactors = FALSE)

  table_dir <- file.path(opts$output_dir, "tables")
  plot_dir <- file.path(opts$output_dir, "plots")
  dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

  if (!is.null(opts$library_ids) && nzchar(opts$library_ids)) {
    library_ids <- trimws(unlist(strsplit(opts$library_ids, ",", fixed = TRUE), use.names = FALSE))
    library_ids <- unique(library_ids[nzchar(library_ids)])
  } else {
    discovered <- list.files(opts$summary_dir, pattern = "_dge\\.summary\\.txt$", full.names = FALSE)
    library_ids <- sort(sub("_dge\\.summary\\.txt$", "", discovered))
  }
  if (length(library_ids) == 0L) {
    stop("No libraries specified or discovered in --summary-dir: ", opts$summary_dir)
  }

  # 1. Load RT barcode reference and tissue mapping ---------------------------
  check_files_exist(c(opts$rt_barcode_file, opts$tissue_map_file), "barcode map")

  rt_bc <- fread(opts$rt_barcode_file, header = FALSE)
  setnames(rt_bc, 1L, "rt_barcode")
  rt_bc[, bc_index := seq_len(.N)]
  rt_bc[, rt_barcode := as.character(rt_barcode)]

  tissue_map <- fread(
    opts$tissue_map_file,
    sep = "\t",
    header = TRUE,
    colClasses = "character"
  )
  if (!all(c("tissue", "bc_index") %in% names(tissue_map))) {
    stop("Tissue map file must contain columns 'tissue' and 'bc_index': ", opts$tissue_map_file)
  }

  tissue_map[, tissue := trimws(tissue)]
  tissue_map[, bc_index := trimws(bc_index)]

  expanded_map <- tissue_map[
    ,
    .(bc_index = parse_bc_index(bc_index)),
    by = .(tissue, bc_index_source = bc_index)
  ]
  expanded_map <- unique(expanded_map[, .(tissue, bc_index_source, bc_index)])
  if (nrow(expanded_map) == 0L) {
    stop("No RT barcode indices could be parsed from: ", opts$tissue_map_file)
  }

  expanded_map <- merge(expanded_map, rt_bc, by = "bc_index", all.x = TRUE)
  missing_rt <- expanded_map[is.na(rt_barcode)]
  if (nrow(missing_rt) > 0L) {
    stop(
      "Barcode indices out of range for RT barcode file:\n",
      paste(missing_rt$bc_index, collapse = ", ")
    )
  }

  expanded_map <- expanded_map[, .(rt_barcode, tissue, bc_index)]
  setorder(expanded_map, tissue, bc_index)

  message("Loaded tissue-to-RT-barcode map:")
  print(expanded_map[, .(n_rt_barcode = .N), by = tissue][order(tissue)])

  # 2. Load per-library DGE summary and raw read count tables -----------------
  summary_files <- file.path(opts$summary_dir, paste0(library_ids, "_dge.summary.txt"))
  reads_files <- file.path(opts$dge_dir, paste0(library_ids, "_out_cell_readcounts.txt"))
  check_files_exist(summary_files, "summary")
  check_files_exist(reads_files, "readcount")

  summary_table <- rbindlist(lapply(seq_along(library_ids), function(i) {
    library_id <- library_ids[i]
    data <- fread(summary_files[i], skip = "CELL_BARCODE")

    needed_cols <- c("CELL_BARCODE", "NUM_GENIC_READS", "NUM_TRANSCRIPTS", "NUM_GENES")
    if (!all(needed_cols %in% names(data))) {
      stop(
        summary_files[i],
        " is missing required column(s): ",
        paste(setdiff(needed_cols, names(data)), collapse = ", ")
      )
    }

    data[, library_id := library_id]
    data[, CELL_BARCODE := as.character(CELL_BARCODE)]
    data[, rt_barcode := substr(CELL_BARCODE, 21L, 30L)]
    data[, cell_id := paste(library_id, CELL_BARCODE, sep = ".")]

    data[, .(
      library_id,
      CELL_BARCODE,
      cell_id,
      rt_barcode,
      NUM_GENIC_READS,
      NUM_TRANSCRIPTS,
      NUM_GENES
    )]
  }))

  reads_table <- rbindlist(lapply(seq_along(library_ids), function(i) {
    library_id <- library_ids[i]
    data <- fread(reads_files[i], header = FALSE)
    setnames(data, 1:2, c("RAW_READS", "CELL_BARCODE"))

    data[, library_id := library_id]
    data[, CELL_BARCODE := as.character(CELL_BARCODE)]
    data[, .(library_id, CELL_BARCODE, RAW_READS)]
  }))

  cell_qc <- merge(
    summary_table,
    reads_table,
    by = c("library_id", "CELL_BARCODE"),
    all.x = TRUE
  )

  cell_qc <- merge(
    cell_qc,
    expanded_map,
    by = "rt_barcode",
    all.x = TRUE
  )
  cell_qc[is.na(tissue) | tissue == "", tissue := "other"]

  setcolorder(
    cell_qc,
    c(
      "library_id",
      "CELL_BARCODE",
      "cell_id",
      "rt_barcode",
      "bc_index",
      "tissue",
      "NUM_GENIC_READS",
      "NUM_TRANSCRIPTS",
      "NUM_GENES",
      "RAW_READS"
    )
  )

  fwrite(
    cell_qc,
    file = file.path(table_dir, "cell_qc_with_tissue.tsv"),
    sep = "\t",
    quote = FALSE,
    na = "NA"
  )

  message("Candidate barcode counts by library:")
  print(cell_qc[, .(n_barcodes = .N), by = library_id][order(library_id)])
  message("Candidate barcode counts by tissue:")
  print(cell_qc[, .(n_barcodes = .N), by = tissue][order(tissue)])

  # 3. Filter cells by unified UMI and gene thresholds ------------------------
  cell_qc_pass <- cell_qc[
    NUM_TRANSCRIPTS >= opts$umi_min & NUM_GENES >= opts$gene_min
  ]
  if (nrow(cell_qc_pass) == 0L) {
    stop("No cells passed thresholds: UMI >= ", opts$umi_min, ", Genes >= ", opts$gene_min)
  }

  fwrite(
    cell_qc_pass,
    file = file.path(table_dir, "cell_qc_pass.tsv"),
    sep = "\t",
    quote = FALSE,
    na = "NA"
  )

  message("Filtering thresholds: UMI >= ", opts$umi_min, ", Genes >= ", opts$gene_min)
  message("Cells passing QC: ", nrow(cell_qc_pass))

  # 4. Write tissue- and library-level QC summary tables ----------------------
  qc_summary <- function(data, by_cols) {
    data[
      ,
      .(
        n_cells = .N,
        mean_UMI = mean(NUM_TRANSCRIPTS, na.rm = TRUE),
        median_UMI = numeric_median(NUM_TRANSCRIPTS),
        mean_genes = mean(NUM_GENES, na.rm = TRUE),
        median_genes = numeric_median(NUM_GENES),
        mean_raw_reads = mean(RAW_READS, na.rm = TRUE),
        median_raw_reads = numeric_median(RAW_READS)
      ),
      by = by_cols
    ]
  }

  tissue_qc_summary <- qc_summary(cell_qc_pass, "tissue")[order(tissue)]
  library_qc_summary <- qc_summary(cell_qc_pass, "library_id")[order(library_id)]

  fwrite(
    tissue_qc_summary,
    file = file.path(table_dir, "tissue_qc_summary.tsv"),
    sep = "\t",
    quote = FALSE,
    na = "NA"
  )
  fwrite(
    library_qc_summary,
    file = file.path(table_dir, "library_qc_summary.tsv"),
    sep = "\t",
    quote = FALSE,
    na = "NA"
  )

  message("Tissue-level QC summary (passing cells):")
  print(tissue_qc_summary)
  message("Library-level QC summary (passing cells):")
  print(library_qc_summary)

  # 5. Plot per-tissue UMI and gene violin distributions ----------------------
  plot_data <- copy(cell_qc_pass)
  plot_data[, tissue := as.character(tissue)]

  plot_tissue_counts <- plot_data[
    ,
    .(plot_n_cells = .N),
    by = tissue
  ][order(tissue)]
  plot_tissue_counts[
    ,
    tissue_label := paste0(tissue, "\nn=", format_count(plot_n_cells))
  ]

  plot_data <- merge(
    plot_data,
    plot_tissue_counts[, .(tissue, tissue_label)],
    by = "tissue",
    all.x = TRUE
  )
  plot_data[, tissue := factor(tissue, levels = plot_tissue_counts$tissue)]
  plot_data[, tissue_label := factor(tissue_label, levels = plot_tissue_counts$tissue_label)]

  format_median_label <- function(x) {
    format_count(round(x))
  }

  make_violin_plot <- function(data, y_col, y_label) {
    median_labels <- data[
      ,
      .(median_value = numeric_median(get(y_col))),
      by = .(tissue, tissue_label)
    ]
    median_labels[
      ,
      `:=`(
        label_y = median_value * 1.15,
        median_label = format_median_label(median_value)
      )
    ]

    ggplot(
      data,
      aes(x = tissue_label, y = get(y_col), fill = tissue)
    ) +
      geom_violin(scale = "width", color = "grey25", linewidth = 0.2) +
      geom_boxplot(width = 0.12, outlier.size = 0.25, color = "grey10") +
      geom_label(
        data = median_labels,
        aes(x = tissue_label, y = label_y, label = median_label),
        inherit.aes = FALSE,
        fill = "white",
        label.size = 0.15,
        size = 3
      ) +
      scale_y_log10() +
      labs(x = "Tissue", y = y_label) +
      theme_bw() +
      theme(
        axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "none"
      )
  }

  umi_violin_plot <- make_violin_plot(
    plot_data[!is.na(NUM_TRANSCRIPTS) & NUM_TRANSCRIPTS > 0],
    "NUM_TRANSCRIPTS",
    "UMI"
  )
  gene_violin_plot <- make_violin_plot(
    plot_data[!is.na(NUM_GENES) & NUM_GENES > 0],
    "NUM_GENES",
    "Genes"
  )

  ggsave(
    filename = file.path(plot_dir, "UMI_violin_by_tissue_pass.pdf"),
    plot = umi_violin_plot,
    width = 10,
    height = 7,
    units = "in",
    limitsize = FALSE
  )
  ggsave(
    filename = file.path(plot_dir, "gene_violin_by_tissue_pass.pdf"),
    plot = gene_violin_plot,
    width = 10,
    height = 7,
    units = "in",
    limitsize = FALSE
  )

  message("Stage 1 DGE QC complete.")
  message("Tables directory: ", table_dir)
  message("Plots directory: ", plot_dir)
}

main()
