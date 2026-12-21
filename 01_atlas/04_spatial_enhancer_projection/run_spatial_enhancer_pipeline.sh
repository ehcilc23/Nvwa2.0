#!/usr/bin/env bash
#
# End-to-end spatial enhancer projection pipeline (Steps 01-04).
#
# Builds a called-peak scATAC enhancer reference (if absent), applies ArchR MAGIC
# imputation in IterativeLSI space, projects enhancer scores onto spatial
# transcriptomics (ST) spots via chunked Seurat CCA TransferData, and renders
# side-by-side UMAP/ST PDF figures.

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

usage() {
  cat <<'EOF'
Usage:
  run_spatial_enhancer_pipeline.sh [--config path/to/spatial_enhancer_projection.env]

Options:
  --config PATH   Source environment variables from PATH before validating inputs.
  -h, --help      Show this help message and exit.

Required configuration variables (via --config or exported environment):
  ARCHR_PROJECT         Path to ArchR project RDS (with PeakMatrix, IterativeLSI, UMAP)
  SEURAT_REF            Path to balanced scATAC GeneScore Seurat reference RDS
  ST_QUERY_DIR          Path to ST query directory (matrix.mtx.gz, barcodes.tsv.gz, features.tsv.gz, obs.csv)
  LINEAGE_PREDICTIONS   Path to scATAC-to-ST lineage predictions CSV (barcode, pred_lineage, score_lineage)
  LINEAGE_PALETTE       Path to lineage color palette CSV (label, color)
  OUT_DIR               Output root directory for references, transfer results, figures, and logs
  ENHANCER_PAIRS        Path to enhancer pairs TSV (required unless RAW_ENHANCER_REF already exists)

Optional variables and defaults:
  RAW_ENHANCER_REF      Path to prebuilt Step 01 called_peak_enhancer_reference.rds
                        [default: $OUT_DIR/raw_reference/called_peak_enhancer_reference.rds]
  SAMPLE                ST section/sample identifier [default: CTRL_2]
  THREADS               ArchR and BLAS/OpenMP threads [default: 8]
  WORKERS               Parallel chunk workers for Step 03 [default: 2]
  CHUNK_SIZE            Maximum ST spots per CCA chunk [default: 150000]
  DIMS                  CCA dimensions for Seurat anchor transfer [default: 30]
  SAMPLE_CELLS          ArchR MAGIC sampleCells parameter [default: 5000]
  N_REP                 ArchR MAGIC nRep parameter [default: 2]
  MAGIC_K               ArchR MAGIC k parameter [default: 15]
  MAGIC_TD              ArchR MAGIC td parameter [default: 3]
  MAGIC_KA              ArchR MAGIC ka parameter [default: 4]
  MAGIC_EPSILON         ArchR MAGIC epsilon parameter [default: 1]
  MAGIC_SEED            ArchR MAGIC random seed [default: 1]
  MAX_ST_POINTS         Maximum ST spots plotted in Step 04 [default: 300000]
  EXCLUDE_TARGET_GENES  Set to true/1 to exclude enhancer target genes from CCA features [default: false]
  FONT_DIR              Optional directory containing Arial TTF/OTF fonts for Step 04
  RSCRIPT_BIN           Rscript executable [default: Rscript]
  PYTHON_BIN            Python 3 executable with numpy/pandas/matplotlib [default: python3]

Example:
  bash run_spatial_enhancer_pipeline.sh --config /path/to/spatial_enhancer_projection.env
EOF
}

CONFIG_FILE=""
while [[ $# -gt 0 ]]; do
  case "$1" in
    -h|--help)
      usage
      exit 0
      ;;
    --config)
      if [[ $# -lt 2 ]]; then
        echo "Error: --config requires a file path." >&2
        exit 1
      fi
      CONFIG_FILE="$2"
      shift 2
      ;;
    --config=*)
      CONFIG_FILE="${1#*=}"
      shift
      ;;
    *)
      echo "Error: Unknown argument: $1" >&2
      echo "Run with --help for usage." >&2
      exit 1
      ;;
  esac
done

if [[ -n "$CONFIG_FILE" ]]; then
  if [[ ! -f "$CONFIG_FILE" ]]; then
    echo "Error: Config file not found: $CONFIG_FILE" >&2
    exit 1
  fi
  # shellcheck disable=SC1090
  source "$CONFIG_FILE"
fi

# Apply defaults for optional parameters.
SAMPLE="${SAMPLE:-CTRL_2}"
THREADS="${THREADS:-8}"
WORKERS="${WORKERS:-2}"
CHUNK_SIZE="${CHUNK_SIZE:-150000}"
DIMS="${DIMS:-30}"
SAMPLE_CELLS="${SAMPLE_CELLS:-5000}"
N_REP="${N_REP:-2}"
MAGIC_K="${MAGIC_K:-15}"
MAGIC_TD="${MAGIC_TD:-3}"
MAGIC_KA="${MAGIC_KA:-4}"
MAGIC_EPSILON="${MAGIC_EPSILON:-1}"
MAGIC_SEED="${MAGIC_SEED:-1}"
MAX_ST_POINTS="${MAX_ST_POINTS:-300000}"
EXCLUDE_TARGET_GENES="${EXCLUDE_TARGET_GENES:-false}"
FONT_DIR="${FONT_DIR:-}"
RSCRIPT_BIN="${RSCRIPT_BIN:-Rscript}"
PYTHON_BIN="${PYTHON_BIN:-python3}"

# Validate required variables.
missing_vars=()
for var_name in ARCHR_PROJECT SEURAT_REF ST_QUERY_DIR LINEAGE_PREDICTIONS LINEAGE_PALETTE OUT_DIR; do
  if [[ -z "${!var_name:-}" ]]; then
    missing_vars+=("$var_name")
  fi
done

if [[ ${#missing_vars[@]} -gt 0 ]]; then
  echo "Error: Missing required configuration variable(s): ${missing_vars[*]}" >&2
  echo "Provide them via --config <file.env> or export them in the environment." >&2
  echo "Run with --help for details." >&2
  exit 1
fi

RAW_REF_OUT="$OUT_DIR/raw_reference"
RAW_ENHANCER_REF="${RAW_ENHANCER_REF:-$RAW_REF_OUT/called_peak_enhancer_reference.rds}"

if [[ ! -f "$RAW_ENHANCER_REF" && -z "${ENHANCER_PAIRS:-}" ]]; then
  echo "Error: RAW_ENHANCER_REF does not exist ($RAW_ENHANCER_REF) and ENHANCER_PAIRS is unset." >&2
  echo "Set ENHANCER_PAIRS to run Step 01, or set RAW_ENHANCER_REF to an existing Step 01 RDS." >&2
  exit 1
fi

# Verify executables and required input paths exist.
for bin_name in "$RSCRIPT_BIN" "$PYTHON_BIN"; do
  if ! command -v "$bin_name" >/dev/null 2>&1; then
    echo "Error: Executable not found on PATH: $bin_name" >&2
    exit 1
  fi
done

for req_file in "$ARCHR_PROJECT" "$SEURAT_REF" "$LINEAGE_PREDICTIONS" "$LINEAGE_PALETTE"; do
  if [[ ! -f "$req_file" ]]; then
    echo "Error: Required input file not found: $req_file" >&2
    exit 1
  fi
done

if [[ ! -d "$ST_QUERY_DIR" ]]; then
  echo "Error: Required ST_QUERY_DIR directory not found: $ST_QUERY_DIR" >&2
  exit 1
fi

if [[ ! -f "$RAW_ENHANCER_REF" && ! -f "$ENHANCER_PAIRS" ]]; then
  echo "Error: ENHANCER_PAIRS file not found: $ENHANCER_PAIRS" >&2
  exit 1
fi

MAGIC_REF_OUT="$OUT_DIR/magic_reference"
RESULT_OUT="$OUT_DIR/results/$SAMPLE"
FIG_OUT="$OUT_DIR/figures/$SAMPLE"
LOG_DIR="$OUT_DIR/logs"
mkdir -p "$RAW_REF_OUT" "$MAGIC_REF_OUT" "$RESULT_OUT" "$FIG_OUT" "$LOG_DIR"

stamp() { date '+[%F %T]'; }

echo "$(stamp) Starting spatial enhancer projection pipeline for sample=$SAMPLE"
echo "$(stamp) threads=$THREADS workers=$WORKERS chunk=$CHUNK_SIZE dims=$DIMS"

# Step 01: Build raw called-peak enhancer reference if absent.
if [[ ! -f "$RAW_ENHANCER_REF" ]]; then
  echo "$(stamp) [Step 01] Building raw called-peak enhancer reference"
  "$RSCRIPT_BIN" "$SCRIPT_DIR/01_build_called_peak_reference.R" \
    --pairs "$ENHANCER_PAIRS" \
    --project "$ARCHR_PROJECT" \
    --seurat_ref "$SEURAT_REF" \
    --outdir "$RAW_REF_OUT" \
    --threads "$THREADS" \
    2>&1 | tee "$LOG_DIR/01_build_called_peak_reference.log"
else
  echo "$(stamp) [Step 01] Raw called-peak reference found ($RAW_ENHANCER_REF); skipping"
fi

# Step 02: Build MAGIC-imputed enhancer reference in IterativeLSI space.
if [[ ! -f "$MAGIC_REF_OUT/RUN_COMPLETE" ]]; then
  echo "$(stamp) [Step 02] Building MAGIC-imputed enhancer reference"
  "$RSCRIPT_BIN" "$SCRIPT_DIR/02_build_magic_reference.R" \
    --raw_reference "$RAW_ENHANCER_REF" \
    --project "$ARCHR_PROJECT" \
    --seurat_ref "$SEURAT_REF" \
    --outdir "$MAGIC_REF_OUT" \
    --threads "$THREADS" \
    --sample_cells "$SAMPLE_CELLS" \
    --n_rep "$N_REP" \
    --k "$MAGIC_K" \
    --td "$MAGIC_TD" \
    --ka "$MAGIC_KA" \
    --epsilon "$MAGIC_EPSILON" \
    --seed "$MAGIC_SEED" \
    2>&1 | tee "$LOG_DIR/02_build_magic_reference.log"
else
  echo "$(stamp) [Step 02] MAGIC reference already complete; skipping"
fi

# Step 03: Transfer MAGIC-imputed enhancers to ST section via chunked Seurat CCA.
if [[ ! -f "$RESULT_OUT/RUN_COMPLETE" ]]; then
  echo "$(stamp) [Step 03] Transferring MAGIC-imputed enhancers to $SAMPLE"
  STEP3_ARGS=(
    --ref "$SEURAT_REF"
    --enhancer_ref "$MAGIC_REF_OUT/called_peak_magic_enhancer_reference.rds"
    --query_dir "$ST_QUERY_DIR"
    --sample "$SAMPLE"
    --outdir "$RESULT_OUT"
    --dims "$DIMS"
    --chunk "$CHUNK_SIZE"
    --workers "$WORKERS"
    --threads "$THREADS"
  )
  if [[ "$EXCLUDE_TARGET_GENES" == "true" || "$EXCLUDE_TARGET_GENES" == "1" ]]; then
    STEP3_ARGS+=(--exclude_target_genes)
  fi
  "$RSCRIPT_BIN" "$SCRIPT_DIR/03_transfer_enhancers_to_st.R" \
    "${STEP3_ARGS[@]}" \
    2>&1 | tee "$LOG_DIR/03_transfer_enhancers_${SAMPLE}.log"
else
  echo "$(stamp) [Step 03] $SAMPLE enhancer transfer already complete; skipping"
fi

# Ensure reference UMAP TSV exists for Step 04 (handles pre-existing Step 02 RDS files).
MAGIC_UMAP_TSV="$MAGIC_REF_OUT/called_peak_magic_reference_umap.tsv.gz"
if [[ ! -f "$MAGIC_UMAP_TSV" ]]; then
  echo "$(stamp) [Step 04] Exporting reference UMAP table from MAGIC reference RDS"
  "$RSCRIPT_BIN" -e 'suppressPackageStartupMessages(library(Matrix)); args <- commandArgs(trailingOnly = TRUE); x <- readRDS(args[1]); u <- x$reference_umap; for (f in rownames(x$matrix)) { u[[paste0("enh__", f)]] <- as.numeric(x$matrix[f, ]) }; con <- gzfile(args[2], open = "wt"); write.table(u, con, sep = "\t", quote = FALSE, row.names = FALSE); close(con)' \
    "$MAGIC_REF_OUT/called_peak_magic_enhancer_reference.rds" \
    "$MAGIC_UMAP_TSV" \
    2>&1 | tee "$LOG_DIR/04_export_magic_reference_umap.log"
fi

# Step 04: Render side-by-side scATAC UMAP and ST spatial maps.
echo "$(stamp) [Step 04] Plotting spatial enhancer projection PDF for $SAMPLE"
STEP4_ARGS=(
  --projection "$RESULT_OUT/${SAMPLE}_called_peak_enhancer_projection.tsv.gz"
  --magic_reference_umap "$MAGIC_UMAP_TSV"
  --reference_qc "$MAGIC_REF_OUT/called_peak_magic_reference_qc.tsv"
  --lineage_predictions "$LINEAGE_PREDICTIONS"
  --lineage_palette "$LINEAGE_PALETTE"
  --outdir "$FIG_OUT"
  --sample "$SAMPLE"
  --max_st_points "$MAX_ST_POINTS"
)
if [[ -n "$FONT_DIR" ]]; then
  STEP4_ARGS+=(--font-dir "$FONT_DIR")
fi

"$PYTHON_BIN" "$SCRIPT_DIR/04_plot_spatial_enhancers.py" \
  "${STEP4_ARGS[@]}" \
  2>&1 | tee "$LOG_DIR/04_plot_spatial_enhancers_${SAMPLE}.log"

date -u '+%Y-%m-%dT%H:%M:%SZ' > "$OUT_DIR/${SAMPLE}_RUN_COMPLETE"
echo "$(stamp) DONE: $FIG_OUT/${SAMPLE}_MAGIC_called_peak_enhancer_ST_projection.pdf"
