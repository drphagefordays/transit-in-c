#!/usr/bin/env bash
set -euo pipefail

# Step 6 & 7: TRANSIT GO Pathway Enrichment (ONT, FET pos/neg, GSEA in parallel)
#             + Comprehensive QC, Control Saturation, Predicted Receptor & Figure Suite.
#
# Usage:
#   bash run_transit_go_and_summary.sh \
#     --outdir results_run1 \
#     --samples samples.tsv \
#     [--ngi-sample-info path/to/sample_info.txt]

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ANACONDA_ENVS="${ANACONDA_ENVS:-${HOME}/miniforge3/envs}"
TRANSIT_BIN="${ANACONDA_ENVS}/transit/bin/transit"
PYTHON_BIN="${ANACONDA_ENVS}/transit/bin/python"

REF_DIR="${SCRIPT_DIR}/ref/ATCC_19977"
GO_ASSOC="${REF_DIR}/ATCC_19977_GO_associations.tsv"
GO_TERMS="${REF_DIR}/ATCC_19977_GO_terms.tsv"
GO_OBO="${REF_DIR}/go-basic.obo"
GENE_FEATURES="${REF_DIR}/ATCC_19977_gene_features.tsv"
HOST_FACTORS="${SCRIPT_DIR}/phage_host_factors.tsv"

OUTDIR=""
SAMPLES=""
NGI_INFO=""

while [[ $# -gt 0 ]]; do
  case "$1" in
    --outdir) OUTDIR="$2"; shift 2 ;;
    --samples) SAMPLES="$2"; shift 2 ;;
    --ngi-sample-info) NGI_INFO="$2"; shift 2 ;;
    -h|--help)
      sed -n '3,12p' "$0"
      exit 0
      ;;
    *) echo "Unknown argument: $1" >&2; exit 1 ;;
  esac
done

if [[ -z "$OUTDIR" || -z "$SAMPLES" ]]; then
  echo "Error: --outdir and --samples are required." >&2
  exit 1
fi

# Optional NGI/sequencing-core sample_info.txt can be passed via --ngi-sample-info

# Build GO reference files if missing
if [[ ! -f "$GO_ASSOC" || ! -f "$GO_TERMS" || ! -f "$GENE_FEATURES" ]]; then
  echo "[BUILD] Generating ATCC 19977 GO reference files..."
  "$PYTHON_BIN" "${SCRIPT_DIR}/build_go_reference.py" \
    --gff "${REF_DIR}/ATCC_19977_chr.gff" \
    --locus-map "${REF_DIR}/ATCC_19977_locus_map.tsv" \
    --outdir "$REF_DIR"
fi

# Pick primary resampling file (BetaGeom+Winsorized if high skew detected)
RESAMP_PRIMARY="${OUTDIR}/04_transit/resampling_TTR.dat"
if [[ -f "${OUTDIR}/03_qc/high_skew_detected.flag" && -f "${OUTDIR}/04_transit/resampling_betageom_winz.dat" ]]; then
  RESAMP_PRIMARY="${OUTDIR}/04_transit/resampling_betageom_winz.dat"
fi
if [[ ! -f "$RESAMP_PRIMARY" ]]; then
  echo "Error: Resampling file not found: $RESAMP_PRIMARY" >&2
  exit 1
fi

GO_DIR="${OUTDIR}/05_go_enrichment"
mkdir -p "$GO_DIR"

echo "=== [6/7] Running TRANSIT GO Pathway Enrichment in parallel (primary: $(basename "$RESAMP_PRIMARY")) ==="

PIDS=()
if [[ -f "$GO_OBO" ]]; then
  ( "$TRANSIT_BIN" pathway_enrichment "$RESAMP_PRIMARY" "$GO_ASSOC" "$GO_OBO" \
      "${GO_DIR}/go_ontologizer.dat" -M ONT > "${GO_DIR}/ont.log" 2>&1 || true ) &
  PIDS+=("$!")
else
  echo "[WARN] go-basic.obo not found at $GO_OBO; skipping -M ONT"
fi

( "$TRANSIT_BIN" pathway_enrichment "$RESAMP_PRIMARY" "$GO_ASSOC" "$GO_TERMS" \
    "${GO_DIR}/go_fet_enriched_pos.dat" -M FET -focusLFC pos -qval 0.05 > "${GO_DIR}/fet_pos.log" 2>&1 || true ) &
PIDS+=("$!")

( "$TRANSIT_BIN" pathway_enrichment "$RESAMP_PRIMARY" "$GO_ASSOC" "$GO_TERMS" \
    "${GO_DIR}/go_fet_depleted_neg.dat" -M FET -focusLFC neg -qval 0.05 > "${GO_DIR}/fet_neg.log" 2>&1 || true ) &
PIDS+=("$!")

( "$TRANSIT_BIN" pathway_enrichment "$RESAMP_PRIMARY" "$GO_ASSOC" "$GO_TERMS" \
    "${GO_DIR}/go_gsea_slpv.dat" -M GSEA -ranking SLPV -Nperm 10000 > "${GO_DIR}/gsea.log" 2>&1 || true ) &
PIDS+=("$!")

for pid in "${PIDS[@]}"; do
  wait "$pid" || true
done
echo "[DONE] GO enrichment outputs in ${GO_DIR}"

echo "=== [7/7] Generating Comprehensive Summary Suite & Figures ==="
SUM_CMD=(
  "$PYTHON_BIN" "${SCRIPT_DIR}/tnseq_summarize_results.py"
  --outdir "$OUTDIR"
  --samples "$SAMPLES"
  --gene-features "$GENE_FEATURES"
  --host-factors "$HOST_FACTORS"
)
if [[ -n "$NGI_INFO" ]]; then
  SUM_CMD+=(--ngi-sample-info "$NGI_INFO")
fi

"${SUM_CMD[@]}"
echo "=== Summary Suite Complete! Open: ${OUTDIR}/06_summary/summary_report.md ==="
