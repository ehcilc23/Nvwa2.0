#!/usr/bin/env Rscript
# Export tissue-level UUATAC-seq quality summary table (tissue, nuclei, TSS, UQ, FRiP).
#
# - nuclei: cell count per tissue (no extra filtering applied).
# - TSS: per-nucleus median TSSEnrichment.
# - UQ: per-nucleus median nFrags (unique nuclear fragments).
# - FRiP: per-nucleus median FRiP when available in [0, 1]; explicitly NA when
#   peaks/FRiP are absent (never substituted with 0 or PromoterRatio).
# - Total row: sum of nuclei; TSS/UQ/FRiP medians computed across all nuclei directly.
#
# Strictly read-only with respect to the input ArchRProject and Arrow files.

options(stringsAsFactors = FALSE)

DEFAULT_TISSUE_ALIASES <- list(
  AdrenalGland   = c("AdrenalGland", "Adrenal gland", "adrenal_gland"),
  Bladder        = c("Bladder", "bladder"),
  BoneMarrow     = c("BoneMarrow", "Bone marrow", "bone_marrow"),
  Brain          = c("Brain", "brain"),
  BrainStem      = c("BrainStem", "Brainstem", "brainstem"),
  BrownFat       = c("BrownFat", "BAT", "Brown fat", "brown_fat"),
  Cerebellum     = c("Cerebellum", "cerebellum"),
  Diencephalon   = c("Diencephalon", "diencephalon"),
  Epididymis     = c("Epididymis", "epididymis"),
  Heart          = c("Heart", "heart"),
  Hypothalamus   = c("Hypothalamus", "hypothalamus"),
  Kidney         = c("Kidney", "kidney"),
  LargeIntestine = c("LargeIntestine", "Colon", "colon", "large_intestine"),
  Liver          = c("Liver", "liver"),
  Lung           = c("Lung", "lung"),
  LymphNode      = c("LymphNode", "Lymph node", "lymph_node"),
  Muscle         = c("Muscle", "muscle"),
  Ovary          = c("Ovary", "ovary"),
  Pancreas       = c("Pancreas", "pancreas"),
  PituitaryGland = c("PituitaryGland", "Pituitary", "pituitary", "pituitary_gland"),
  Prostate       = c("Prostate", "prostate"),
  SmallIntestine = c("SmallIntestine", "Small intestine", "small_intestine"),
  SpinalCord     = c("SpinalCord", "Spinal cord", "spinal_cord"),
  Spleen         = c("Spleen", "spleen"),
  Stomach        = c("Stomach", "stomach"),
  Telencephalon  = c("Telencephalon", "telencephalon"),
  Testis         = c("Testis", "testis"),
  Thymus         = c("Thymus", "thymus"),
  ThyroidGland   = c("ThyroidGland", "Thyroid", "thyroid", "thyroid_gland"),
  Uterus         = c("Uterus", "uterus"),
  Vasculature    = c("Vasculature", "Vascular", "vascular", "vasculature"),
  WhiteFat       = c("WhiteFat", "WAT", "White fat", "white_fat")
)

print_usage <- function() {
  cat(
    paste(
      "Usage:",
      "  Rscript 06_summarize_tissue_quality.R --input-rds <FILE> --output-dir <DIR> [options]",
      "  Rscript 06_summarize_tissue_quality.R --input-rds <FILE> --output-xlsx <FILE> [--output-tsv <FILE>] [options]",
      "",
      "Required arguments:",
      "  --input-rds FILE          Input ArchRProject RDS",
      "  And at least one output destination:",
      "  --output-dir DIR          Output directory; writes Tissue_level_summary_of_UUATAC.xlsx",
      "                            and Tissue_level_summary_of_UUATAC.tsv unless individually overridden",
      "  --output-xlsx FILE        Explicit path for formatted Excel workbook output",
      "  --output-tsv FILE         Explicit path for tab-separated table output",
      "",
      "Optional arguments:",
      "  --palette-yaml FILE       Optional palette YAML containing tissue.canonical aliases",
      "                            for tissue name harmonization (defaults to built-in atlas map)",
      "  --no-canonicalize         Keep raw tissue labels from cellColData$tissue unchanged",
      "  --threads INT             data.table threads (default: 2)",
      "  --overwrite               Allow overwriting existing output file(s)",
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
    output_xlsx = NULL,
    output_tsv = NULL,
    palette_yaml = NULL,
    canonicalize = TRUE,
    threads = 2L,
    overwrite = FALSE,
    help = FALSE
  )

  i <- 1L
  n <- length(args)
  while (i <= n) {
    arg <- args[i]
    if (arg %in% c("-h", "--help")) {
      opts$help <- TRUE
      return(opts)
    } else if (arg == "--overwrite") {
      opts$overwrite <- TRUE
      i <- i + 1L
      next
    } else if (arg == "--no-canonicalize") {
      opts$canonicalize <- FALSE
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
    } else if (key == "--output-xlsx") {
      opts$output_xlsx <- val
    } else if (key == "--output-tsv") {
      opts$output_tsv <- val
    } else if (key == "--palette-yaml") {
      opts$palette_yaml <- val
    } else if (key == "--threads") {
      opts$threads <- suppressWarnings(as.integer(val))
    } else {
      stop("Unknown option: ", key, call. = FALSE)
    }
  }

  if (is.null(opts$input_rds) || !nzchar(opts$input_rds)) {
    stop("Missing required option: --input-rds", call. = FALSE)
  }
  if (!is.null(opts$output_dir) && nzchar(opts$output_dir)) {
    if (is.null(opts$output_xlsx) && is.null(opts$output_tsv)) {
      opts$output_xlsx <- file.path(opts$output_dir, "Tissue_level_summary_of_UUATAC.xlsx")
      opts$output_tsv <- file.path(opts$output_dir, "Tissue_level_summary_of_UUATAC.tsv")
    }
  }
  if ((is.null(opts$output_xlsx) || !nzchar(opts$output_xlsx)) &&
      (is.null(opts$output_tsv) || !nzchar(opts$output_tsv))) {
    stop("Specify at least one of --output-dir, --output-xlsx, or --output-tsv.", call. = FALSE)
  }
  if (is.na(opts$threads) || opts$threads < 1L) {
    stop("Invalid --threads: must be a positive integer.", call. = FALSE)
  }

  opts
}

build_alias_table <- function(palette_yaml = NULL) {
  if (!is.null(palette_yaml) && nzchar(palette_yaml)) {
    if (!file.exists(palette_yaml)) {
      stop("Palette YAML file not found: ", palette_yaml, call. = FALSE)
    }
    if (!requireNamespace("yaml", quietly = TRUE)) {
      stop("Package 'yaml' is required to read --palette-yaml.", call. = FALSE)
    }
    canonical <- yaml::read_yaml(palette_yaml)$tissue$canonical
    aliases <- unique(data.table::rbindlist(lapply(names(canonical), function(key) {
      data.table::data.table(
        alias = unique(c(
          key,
          canonical[[key]]$label,
          unlist(canonical[[key]]$aliases, use.names = FALSE)
        )),
        canonical = key
      )
    })))
  } else {
    aliases <- unique(data.table::rbindlist(lapply(names(DEFAULT_TISSUE_ALIASES), function(key) {
      data.table::data.table(
        alias = unique(c(key, DEFAULT_TISSUE_ALIASES[[key]])),
        canonical = key
      )
    })))
  }
  stopifnot(!anyDuplicated(aliases$alias))
  aliases
}

main <- function(opts) {
  if (!file.exists(opts$input_rds)) {
    stop("Input RDS file not found: ", opts$input_rds, call. = FALSE)
  }
  if (!is.null(opts$output_xlsx) && file.exists(opts$output_xlsx) && !opts$overwrite) {
    stop("Output XLSX exists; use --overwrite to regenerate: ", opts$output_xlsx, call. = FALSE)
  }
  if (!is.null(opts$output_tsv) && file.exists(opts$output_tsv) && !opts$overwrite) {
    stop("Output TSV exists; use --overwrite to regenerate: ", opts$output_tsv, call. = FALSE)
  }

  suppressPackageStartupMessages({
    library(ArchR)
    library(data.table)
  })
  data.table::setDTthreads(opts$threads)

  cat("Reading:", opts$input_rds, "\n")
  project <- readRDS(opts$input_rds)
  stopifnot(inherits(project, "ArchRProject"))

  md <- as.data.frame(project@cellColData)
  required <- c("tissue", "TSSEnrichment", "nFrags")
  stopifnot(
    all(required %in% names(md)),
    nrow(md) > 0L,
    !is.null(rownames(md)),
    !anyDuplicated(rownames(md)),
    identical(rownames(md), as.character(project$cellNames)),
    !anyNA(md[, required]),
    all(nzchar(trimws(md$tissue))),
    all(is.finite(md$TSSEnrichment)),
    all(md$TSSEnrichment >= 0),
    all(is.finite(md$nFrags)),
    all(md$nFrags > 0),
    all(md$nFrags == floor(md$nFrags))
  )

  if (opts$canonicalize) {
    aliases <- build_alias_table(opts$palette_yaml)
    tissue <- aliases$canonical[match(trimws(md$tissue), aliases$alias)]
    if (anyNA(tissue)) {
      stop(
        "Unmapped tissue label(s): ",
        paste(unique(md$tissue[is.na(tissue)]), collapse = ", "),
        " (provide --palette-yaml or pass --no-canonicalize)",
        call. = FALSE
      )
    }
  } else {
    tissue <- trimws(as.character(md$tissue))
  }

  mapping <- unique(data.frame(input_tissue = md$tissue, tissue = tissue, stringsAsFactors = FALSE))
  remapped <- mapping[mapping$input_tissue != mapping$tissue, , drop = FALSE]
  if (nrow(remapped) > 0L) {
    cat("Tissue name normalization:\n")
    print(remapped, row.names = FALSE)
  }

  available_matrices <- getAvailableMatrices(project)
  frip_columns <- intersect(c("FRIP", "FRiP", "frip"), names(md))
  if (length(frip_columns) > 1L) {
    stop("Multiple FRiP fields detected; verify intended column: ", paste(frip_columns, collapse = ", "))
  }

  frip <- rep(NA_real_, nrow(md))
  frip_status <- paste0(
    "FRiP/FRIP column absent in cellColData; peakSet is empty and available Arrow matrices (",
    paste(available_matrices, collapse = ", "),
    ") do not define a peak set for FRiP calculation."
  )
  if (length(frip_columns) == 1L) {
    frip <- as.numeric(md[[frip_columns]])
    if (any(!is.finite(frip)) || any(frip < 0 | frip > 1)) {
      stop("FRiP values must be finite and within [0, 1]; check missing values and units.")
    }
    frip_status <- paste0(
      "Computed from cellColData column '", frip_columns,
      "' (stored as 0-1 proportion; displayed as percentage in XLSX)."
    )
  } else if (length(project@peakSet) > 0L || "PeakMatrix" %in% available_matrices) {
    stop("FRiP column is absent although peaks/PeakMatrix exist; verify FRiP calculation before exporting.")
  }

  cat("FRiP status:", frip_status, "\n")
  cat("Available matrices:", paste(available_matrices, collapse = ", "), "\n")

  dt <- data.table::data.table(
    tissue = tissue,
    TSS = as.numeric(md$TSSEnrichment),
    UQ = as.numeric(md$nFrags),
    FRiP = frip
  )
  overview <- dt[, .(
    nuclei = .N,
    TSS = stats::median(TSS),
    UQ = stats::median(UQ),
    FRiP = if (all(is.na(FRiP))) NA_real_ else stats::median(FRiP)
  ), by = tissue]
  data.table::setorder(overview, tissue)

  total <- data.table::data.table(
    tissue = "Total",
    nuclei = nrow(dt),
    TSS = stats::median(dt$TSS),
    UQ = stats::median(dt$UQ),
    FRiP = if (all(is.na(dt$FRiP))) NA_real_ else stats::median(dt$FRiP)
  )
  summary_df <- as.data.frame(rbind(overview, total))

  stopifnot(
    sum(overview$nuclei) == nrow(md),
    nrow(overview) == length(unique(tissue)),
    all(overview$nuclei > 0L)
  )
  expected <- project@projectMetadata$globalV2$expectedCells
  if (length(expected) == 1L && is.finite(expected)) {
    stopifnot(nrow(md) == expected)
  }

  cat("\nTissue-level summary of UUATAC\n")
  print(summary_df, row.names = FALSE)

  if (!is.null(opts$output_tsv) && nzchar(opts$output_tsv)) {
    dir.create(dirname(opts$output_tsv), recursive = TRUE, showWarnings = FALSE)
    utils::write.table(
      summary_df,
      file = opts$output_tsv,
      sep = "\t",
      row.names = FALSE,
      quote = FALSE,
      na = "NA"
    )
    check_tsv <- utils::read.delim(opts$output_tsv, check.names = FALSE, na.strings = "NA")
    stopifnot(
      identical(names(check_tsv), names(summary_df)),
      nrow(check_tsv) == nrow(summary_df),
      identical(as.character(check_tsv$tissue), summary_df$tissue)
    )
    cat("Saved and verified TSV:", opts$output_tsv, "\n")
  }

  if (!is.null(opts$output_xlsx) && nzchar(opts$output_xlsx)) {
    suppressPackageStartupMessages(library(openxlsx))
    dir.create(dirname(opts$output_xlsx), recursive = TRUE, showWarnings = FALSE)

    notes <- data.frame(
      Item = c(
        "Table", "Input", "tissue", "nuclei", "TSS", "UQ", "FRiP", "FRiP status",
        "Total", "Numeric precision", "Tissue mapping", "Validation", "Generated"
      ),
      Description = c(
        "Tissue-level summary of UUATAC",
        basename(opts$input_rds),
        "Canonical PascalCase tissue names sorted alphabetically.",
        "Number of nuclei per tissue in the input ArchRProject without additional filtering.",
        "Per-nucleus median TSSEnrichment score (dimensionless).",
        "Per-nucleus median nFrags (unique nuclear fragments per nucleus).",
        "Per-nucleus median FRiP. Reported as NA when unavailable (never replaced with 0 or PromoterRatio).",
        frip_status,
        "nuclei equals the sum across tissues; TSS, UQ, and FRiP are medians across all nuclei pooled directly.",
        "TSS formatted to 4 decimals (full precision stored); UQ retains half-integers (.5); FRiP stored in [0, 1] and displayed as %.",
        if (nrow(remapped) > 0L) {
          paste0(remapped$input_tissue, " -> ", remapped$tissue, collapse = "; ")
        } else {
          "No remapping required"
        },
        sprintf(
          "%d tissues, %s unique nuclei verified; no missing TSS/UQ; per-tissue counts sum to total; nuclei with FRiP: %s.",
          nrow(overview),
          format(nrow(md), big.mark = ",", scientific = FALSE),
          format(sum(!is.na(frip)), big.mark = ",", scientific = FALSE)
        ),
        format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")
      ),
      check.names = FALSE,
      stringsAsFactors = FALSE
    )

    wb <- openxlsx::createWorkbook(
      creator = "UUATAC",
      title = "Tissue-level summary of UUATAC",
      subject = "Supplementary table: nuclei, TSS, UQ, and FRiP by tissue"
    )
    openxlsx::modifyBaseFont(wb, fontName = "Arial", fontSize = 11, fontColour = "#000000")

    sheet <- "Tissue-level summary"
    openxlsx::addWorksheet(wb, sheet, gridLines = FALSE)
    openxlsx::writeData(wb, sheet, summary_df, keepNA = TRUE, na.string = "NA")

    header_style <- openxlsx::createStyle(
      fontName = "Arial",
      textDecoration = "bold",
      fontColour = "#FFFFFF",
      fgFill = "#24476B",
      halign = "center",
      valign = "center"
    )
    openxlsx::addStyle(wb, sheet, header_style, rows = 1, cols = 1:5, gridExpand = TRUE)

    data_rows <- 2:(nrow(summary_df) + 1L)
    openxlsx::addStyle(
      wb, sheet, openxlsx::createStyle(numFmt = "#,##0", halign = "right"),
      rows = data_rows, cols = c(2, 4), gridExpand = TRUE
    )
    openxlsx::addStyle(
      wb, sheet, openxlsx::createStyle(numFmt = "0.0000", halign = "right"),
      rows = data_rows, cols = 3, gridExpand = TRUE
    )
    openxlsx::addStyle(
      wb, sheet, openxlsx::createStyle(numFmt = "0.00%", halign = "right"),
      rows = data_rows, cols = 5, gridExpand = TRUE
    )
    half_rows <- which(summary_df$UQ != floor(summary_df$UQ)) + 1L
    if (length(half_rows) > 0L) {
      openxlsx::addStyle(
        wb, sheet, openxlsx::createStyle(numFmt = "#,##0.0"),
        rows = half_rows, cols = 4, gridExpand = TRUE, stack = TRUE
      )
    }
    openxlsx::addStyle(
      wb, sheet,
      openxlsx::createStyle(
        textDecoration = "bold",
        fgFill = "#E8EDF2",
        border = "top",
        borderColour = "#A8B3BF"
      ),
      rows = nrow(summary_df) + 1L, cols = 1:5, gridExpand = TRUE, stack = TRUE
    )

    openxlsx::setColWidths(wb, sheet, cols = 1:5, widths = c(25, 16, 16, 18, 16))
    openxlsx::setRowHeights(wb, sheet, rows = 1, heights = 24)
    openxlsx::setRowHeights(wb, sheet, rows = data_rows, heights = 20)
    openxlsx::freezePane(wb, sheet, firstRow = TRUE)
    openxlsx::pageSetup(wb, sheet, orientation = "portrait", paperSize = 9, fitToWidth = 1, fitToHeight = 1)
    openxlsx::writeComment(
      wb, sheet, col = 3, row = 1,
      comment = openxlsx::createComment("Per-nucleus median TSSEnrichment.", author = "UUATAC")
    )
    openxlsx::writeComment(
      wb, sheet, col = 4, row = 1,
      comment = openxlsx::createComment("Per-nucleus median nFrags (UQ).", author = "UUATAC")
    )
    openxlsx::writeComment(
      wb, sheet, col = 5, row = 1,
      comment = openxlsx::createComment(frip_status, author = "UUATAC")
    )

    openxlsx::addWorksheet(wb, "Notes", gridLines = FALSE)
    openxlsx::writeData(wb, "Notes", notes)
    openxlsx::addStyle(wb, "Notes", header_style, rows = 1, cols = 1:2, gridExpand = TRUE)
    openxlsx::addStyle(
      wb, "Notes", openxlsx::createStyle(wrapText = TRUE, valign = "top"),
      rows = 2:(nrow(notes) + 1L), cols = 1:2, gridExpand = TRUE
    )
    openxlsx::setColWidths(wb, "Notes", cols = 1:2, widths = c(22, 105))
    openxlsx::setRowHeights(wb, "Notes", rows = 2:(nrow(notes) + 1L), heights = 48)
    openxlsx::freezePane(wb, "Notes", firstRow = TRUE)

    openxlsx::saveWorkbook(wb, opts$output_xlsx, overwrite = opts$overwrite)

    # Cell-by-cell read-back validation
    check_xlsx <- openxlsx::read.xlsx(
      opts$output_xlsx,
      sheet = sheet,
      check.names = FALSE,
      na.strings = "NA"
    )
    stopifnot(
      identical(names(check_xlsx), names(summary_df)),
      nrow(check_xlsx) == nrow(summary_df),
      identical(as.character(check_xlsx$tissue), summary_df$tissue)
    )
    for (nm in c("nuclei", "TSS", "UQ", "FRiP")) {
      actual <- as.numeric(check_xlsx[[nm]])
      expected_vals <- as.numeric(summary_df[[nm]])
      stopifnot(
        identical(is.na(actual), is.na(expected_vals)),
        isTRUE(all.equal(actual, expected_vals, tolerance = 1e-12))
      )
    }
    stopifnot(nrow(openxlsx::read.xlsx(opts$output_xlsx, sheet = "Notes", check.names = FALSE)) == nrow(notes))
    cat(
      "Saved and verified XLSX:", opts$output_xlsx,
      "(", file.info(opts$output_xlsx)$size, "bytes)\n"
    )
  }

  invisible(summary_df)
}

if (sys.nframe() == 0L) {
  opts <- parse_cli_args(commandArgs(trailingOnly = TRUE))
  if (opts$help) {
    print_usage()
    quit(save = "no", status = 0L)
  }
  main(opts)
}
