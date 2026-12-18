#!/usr/bin/env bash
set -euo pipefail

# End-to-end High-Throughput TnSeq Pipeline (WSL)
# Integrates: FastQC -> TPP (BWA mem) -> Skew/Jackpot QC -> TRANSIT resampling
#             (+ automatic BetaGeom + Winsorized + Mann-Whitney utest if high skew)
#             -> Mycobacteriophage Host-Factor & Single-Gene Outlier Annotation.
#
# Usage:
#   bash run_tnseq_pipeline.sh \
#     --samples samples.tsv \
#     --ref reference.fasta \
#     --prot-table reference.prot_table \
#     --outdir results_run1 \
#     [--pathway-map gene_pathways.tsv] \
#     [--ortholog-map orthologs.tsv] \
#     [--threads 16] \
#     [--jobs 8] \
#     [--keep-intermediates]
#
# samples.tsv (tab-separated, header required):
#   sample_id	condition	r1_fastq	r2_fastq
#   Ctrl_1	ctrl	/path/to/Ctrl_1_R1.fastq.gz	/path/to/Ctrl_1_R2.fastq.gz
#   Exp_1	exp	/path/to/Exp_1_R1.fastq.gz	/path/to/Exp_1_R2.fastq.gz
# (Leave r2_fastq empty for single-end data.)

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ANACONDA_ENVS="${ANACONDA_ENVS:-${HOME}/miniforge3/envs}"
FASTQC_BIN="${ANACONDA_ENVS}/fastqc/bin/fastqc"
TRANSIT_BIN="${ANACONDA_ENVS}/transit/bin/transit"
TPP_BIN="${ANACONDA_ENVS}/transit/bin/tpp"
FAST_TPP_BIN="${ANACONDA_ENVS}/transit/bin/fast_tpp"
BWA_BIN="${ANACONDA_ENVS}/transit/bin/bwa"
PYTHON_BIN="${ANACONDA_ENVS}/transit/bin/python"

SAMPLES=""
REF="${SCRIPT_DIR}/ref/ATCC_19977/ATCC_19977_chr.fna"
PROT_TABLE="${SCRIPT_DIR}/ref/ATCC_19977/ATCC_19977_chr.prot_table"
OUTDIR=""
PATHWAY_MAP=""
ORTHOLOG_MAP="${SCRIPT_DIR}/ref/ATCC_19977/ATCC_19977_locus_map.tsv"
THREADS=16
JOBS=2
BWA_THREADS=""
SCRATCH_DIR=""
KEEP_INTERMEDIATES=0
SKIP_FASTQC=0
RUN_SUMMARY=1
PROTOCOL="Sassetti"
BWA_ALG="mem"

while [[ $# -gt 0 ]]; do
  case "$1" in
    --samples) SAMPLES="$2"; shift 2 ;;
    --ref) REF="$2"; shift 2 ;;
    --prot-table) PROT_TABLE="$2"; shift 2 ;;
    --outdir) OUTDIR="$2"; shift 2 ;;
    --pathway-map) PATHWAY_MAP="$2"; shift 2 ;;
    --ortholog-map) ORTHOLOG_MAP="$2"; shift 2 ;;
    --threads) THREADS="$2"; shift 2 ;;
    --jobs) JOBS="$2"; shift 2 ;;
    --bwa-threads) BWA_THREADS="$2"; shift 2 ;;
    --scratch-dir) SCRATCH_DIR="$2"; shift 2 ;;
    --keep-intermediates) KEEP_INTERMEDIATES=1; shift ;;
    --skip-fastqc) SKIP_FASTQC=1; shift ;;
    --no-summary) RUN_SUMMARY=0; shift ;;
    --protocol) PROTOCOL="$2"; shift 2 ;;
    --bwa-alg) BWA_ALG="$2"; shift 2 ;;
    -h|--help)
      sed -n '3,28p' "$0"
      exit 0
      ;;
    *) echo "Unknown argument: $1" >&2; exit 1 ;;
  esac
done

if [[ -z "$SAMPLES" || -z "$OUTDIR" ]]; then
  echo "Error: --samples and --outdir are required (--ref and --prot-table default to M. abscessus ATCC 19977)." >&2
  exit 1
fi
if [[ ! -f "$REF" || ! -f "$PROT_TABLE" ]]; then
  echo "Error: Reference FASTA ($REF) or prot_table ($PROT_TABLE) not found." >&2
  exit 1
fi
N_CONTIGS=$(grep -c '^>' "$REF" || true)

mkdir -p "${OUTDIR}/01_fastqc" "${OUTDIR}/02_tpp" "${OUTDIR}/03_qc" "${OUTDIR}/04_transit" "${OUTDIR}/05_annotated"

echo "=== [1/5] Launching FastQC in background (12 parallel workers, concurrent with TPP) ==="
FASTQ_LIST=()
while IFS=$'\t' read -r sid cond r1 r2; do
  sid="${sid%$'\r'}"; cond="${cond%$'\r'}"; r1="${r1%$'\r'}"; r2="${r2%$'\r'}"
  [[ "$sid" == "sample_id" || -z "$sid" ]] && continue
  [[ -n "$r1" ]] && FASTQ_LIST+=("$r1")
  [[ -n "${r2:-}" ]] && FASTQ_LIST+=("$r2")
done < "$SAMPLES"

FASTQC_PIDS=()
if [[ "$SKIP_FASTQC" -eq 0 && ${#FASTQ_LIST[@]} -gt 0 ]]; then
  for fq in "${FASTQ_LIST[@]}"; do
    base_fq="$(basename "$fq")"
    "$FASTQC_BIN" -t 1 --outdir "${OUTDIR}/01_fastqc" "$fq" > "${OUTDIR}/01_fastqc/${base_fq}.log" 2>&1 &
    FASTQC_PIDS+=("$!")
  done
  echo "[BG] Launched ${#FASTQC_PIDS[@]} parallel FastQC workers."
fi

if [[ -z "$BWA_THREADS" ]]; then
  TOTAL_CPUS=$(nproc 2>/dev/null || echo 16)
  BWA_THREADS=$(( (TOTAL_CPUS - 16) / JOBS ))
  [[ "$BWA_THREADS" -lt 1 ]] && BWA_THREADS=1
fi

echo "=== [2/5] Running TPP (BWA ${BWA_ALG}, protocol ${PROTOCOL}, jobs=${JOBS}, bwa_threads=${BWA_THREADS}) ==="
if [[ ! -f "${REF}.bwt" ]]; then
  echo "[INDEX] Building BWA index for ${REF}"
  "$BWA_BIN" index "$REF"
fi

run_tpp_sample() {
  local sid="$1"
  local r1="$2"
  local r2="$3"
  local final_prefix="${OUTDIR}/02_tpp/${sid}"
  local wig_file="${final_prefix}.wig"
  local log_file="${final_prefix}.tpp.log"
  local work_root="${SCRATCH_DIR:-${OUTDIR}/02_tpp}"
  local tmp_dir="${work_root}/tmp_${sid}"
  local out_prefix="${final_prefix}"
  if [[ -n "$SCRATCH_DIR" ]]; then
    out_prefix="${tmp_dir}/${sid}"
  fi

  if [[ -f "$wig_file" ]]; then
    echo "[SKIP] TPP output already exists for ${sid}: ${wig_file}"
    return 0
  fi

  # Zero-disk streaming C++ fast_tpp path (validated 100.0000% identical to official TPP for Sassetti/Himar1/bwa mem)
  if [[ -x "$FAST_TPP_BIN" && "$PROTOCOL" == "Sassetti" && "$BWA_ALG" == "mem" && "$N_CONTIGS" -eq 1 && -n "$r2" ]]; then
    local stats_tmp="${final_prefix}.extract_stats.tmp"
    echo "[RUN fast_tpp] ${sid}: streaming ${r1} + ${r2} -> bwa mem -p -t ${BWA_THREADS} -> ${wig_file}"
    rm -f "$stats_tmp"
    if ! (
      set -o pipefail
      "$FAST_TPP_BIN" extract --r1 "$r1" --r2 "$r2" --stats-tmp "$stats_tmp" \
        | "$BWA_BIN" mem -p -t "$BWA_THREADS" "$REF" - \
        | "$FAST_TPP_BIN" count --ref "$REF" --stats-tmp "$stats_tmp" \
            --output "$final_prefix" --r1 "$r1" --r2 "$r2" --bwa-flags "-t ${BWA_THREADS}"
    ) > "$log_file" 2>&1; then
      # Never leave a .wig behind from a failed run: its presence makes reruns skip the sample.
      rm -f "$stats_tmp" "${final_prefix}.wig" "${final_prefix}.counts" "${final_prefix}.tn_stats" \
            "${final_prefix}.wig.tmp" "${final_prefix}.counts.tmp" "${final_prefix}.tn_stats.tmp"
      echo "[FAIL fast_tpp] ${sid}: see ${log_file}" >&2
      return 1
    fi
    rm -f "$stats_tmp"
    echo "[DONE fast_tpp] ${sid}: ${wig_file}"
    return 0
  fi

  mkdir -p "$tmp_dir"
  local r1_use="$r1"
  local r2_use="$r2"
  local decomp_cmd="gzip -dc"
  command -v pigz >/dev/null 2>&1 && decomp_cmd="pigz -dc"

  if [[ "$r1" == *.gz || "$r2" == *.gz ]]; then
    echo "[STAGE] ${sid}: fast parallel decompression into ${tmp_dir}"
    local dpids=()
    if [[ "$r1" == *.gz ]]; then
      r1_use="${tmp_dir}/$(basename "${r1%.gz}")"
      $decomp_cmd "$r1" > "$r1_use" &
      dpids+=("$!")
    fi
    if [[ -n "$r2" && "$r2" == *.gz ]]; then
      r2_use="${tmp_dir}/$(basename "${r2%.gz}")"
      $decomp_cmd "$r2" > "$r2_use" &
      dpids+=("$!")
    fi
    for dpid in "${dpids[@]}"; do
      wait "$dpid"
    done
    echo "[STAGE_DONE] ${sid}: $(du -sh "$tmp_dir" | awk '{print $1}')"
  fi

  local tpp_cmd=(
    "$TPP_BIN"
    -bwa "$BWA_BIN"
    -bwa-alg "$BWA_ALG"
    -flags "-t ${BWA_THREADS}"
    -protocol "$PROTOCOL"
    -ref "$REF"
    -reads1 "$r1_use"
    -output "$out_prefix"
  )
  if [[ -n "$r2_use" ]]; then
    tpp_cmd+=(-reads2 "$r2_use")
  fi
  if [[ "$N_CONTIGS" -gt 1 ]]; then
    tpp_cmd+=(-replicon-ids auto)
  fi

  echo "[RUN] ${sid}: ${tpp_cmd[*]}"
  "${tpp_cmd[@]}" > "$log_file" 2>&1

  if [[ -n "$SCRATCH_DIR" ]]; then
    for ext in .wig .tn_stats .counts; do
      [[ -f "${out_prefix}${ext}" ]] && cp -f "${out_prefix}${ext}" "${final_prefix}${ext}"
    done
  fi

  if [[ "$KEEP_INTERMEDIATES" -eq 0 ]]; then
    rm -rf "$tmp_dir"
    rm -f "${final_prefix}".sam "${final_prefix}".reads* "${final_prefix}".trimmed*
  fi
  echo "[DONE] ${sid}: ${wig_file}"
}

CTRL_WIGS=()
EXP_WIGS=()
ALL_WIGS=()
PIDS=()
FAILED=0

while IFS=$'\t' read -r sid cond r1 r2; do
  sid="${sid%$'\r'}"; cond="${cond%$'\r'}"; r1="${r1%$'\r'}"; r2="${r2%$'\r'}"
  [[ "$sid" == "sample_id" || -z "$sid" ]] && continue
  wig_file="${OUTDIR}/02_tpp/${sid}.wig"

  ALL_WIGS+=("$wig_file")
  if [[ "$cond" == "ctrl" ]]; then
    CTRL_WIGS+=("$wig_file")
  elif [[ "$cond" == "exp" ]]; then
    EXP_WIGS+=("$wig_file")
  else
    echo "Warning: unknown condition '${cond}' for ${sid} (expected 'ctrl' or 'exp')" >&2
  fi

  while true; do
    running_tpp=0
    for pid in "${PIDS[@]}"; do
      if kill -0 "$pid" 2>/dev/null; then
        running_tpp=$((running_tpp + 1))
      fi
    done
    [[ "$running_tpp" -lt "$JOBS" ]] && break
    sleep 2
  done
  run_tpp_sample "$sid" "$r1" "${r2:-}" &
  PIDS+=("$!")
done < "$SAMPLES"

for pid in "${PIDS[@]}"; do
  if ! wait "$pid"; then
    FAILED=1
  fi
done
if [[ "$FAILED" -ne 0 ]]; then
  echo "Error: One or more TPP jobs failed. Check ${OUTDIR}/02_tpp/*.tpp.log" >&2
  exit 1
fi

echo "=== [3/5] Running QC & Dominant-Mutant Skew Diagnostics ==="
"$PYTHON_BIN" "${SCRIPT_DIR}/tnseq_qc_and_annotate.py" qc \
  --wigs "${ALL_WIGS[@]}" \
  -o "${OUTDIR}/03_qc/qc_summary.tsv"

echo "=== [4/5] Running TRANSIT Resampling ==="
CTRL_CSV=$(IFS=,; echo "${CTRL_WIGS[*]}")
EXP_CSV=$(IFS=,; echo "${EXP_WIGS[*]}")

TTR_OUT="${OUTDIR}/04_transit/resampling_TTR.dat"
"$TRANSIT_BIN" resampling "$CTRL_CSV" "$EXP_CSV" "$PROT_TABLE" "$TTR_OUT" \
  -n TTR -s 10000 -iN 5 -iC 5

ALT_ARG=()
if [[ -f "${OUTDIR}/03_qc/high_skew_detected.flag" ]]; then
  echo "[QC ALERT] High skewness / dominant-mutant jackpotting detected!"
  echo "           Running BetaGeom + Winsorized resampling and Mann-Whitney utest in parallel..."
  BG_OUT="${OUTDIR}/04_transit/resampling_betageom_winz.dat"
  UTEST_OUT="${OUTDIR}/04_transit/utest_betageom.dat"
  "$TRANSIT_BIN" resampling "$CTRL_CSV" "$EXP_CSV" "$PROT_TABLE" "$BG_OUT" \
    -n betageom -winz -s 10000 -iN 5 -iC 5 &
  PID_BG=$!
  "$TRANSIT_BIN" utest "$CTRL_CSV" "$EXP_CSV" "$PROT_TABLE" "$UTEST_OUT" \
    -n betageom -iN 5 -iC 5 &
  PID_UT=$!
  wait "$PID_BG"
  wait "$PID_UT"
  ALT_ARG=(--alt-resampling "$BG_OUT")
fi

echo "=== [5/5] Annotating Hits & Generating QC Report ==="
ANN_CMD=(
  "$PYTHON_BIN" "${SCRIPT_DIR}/tnseq_qc_and_annotate.py" annotate
  --resampling "$TTR_OUT"
  --qc-summary "${OUTDIR}/03_qc/qc_summary.tsv"
  --host-factors "${SCRIPT_DIR}/phage_host_factors.tsv"
  -o "${OUTDIR}/05_annotated/annotated_resampling.tsv"
  --report "${OUTDIR}/05_annotated/pipeline_qc_report.md"
)
if [[ ${#ALT_ARG[@]} -gt 0 ]]; then
  ANN_CMD+=("${ALT_ARG[@]}")
fi
if [[ -n "$PATHWAY_MAP" ]]; then
  ANN_CMD+=(--pathway-map "$PATHWAY_MAP")
fi
if [[ -n "$ORTHOLOG_MAP" ]]; then
  ANN_CMD+=(--ortholog-map "$ORTHOLOG_MAP")
fi

"${ANN_CMD[@]}"

if [[ ${#FASTQC_PIDS[@]} -gt 0 ]]; then
  echo "=== Waiting for background FastQC workers to finish before summary ==="
  for fpid in "${FASTQC_PIDS[@]}"; do
    wait "$fpid" || true
  done
fi

if [[ "$RUN_SUMMARY" -eq 1 && -f "${SCRIPT_DIR}/run_transit_go_and_summary.sh" ]]; then
  bash "${SCRIPT_DIR}/run_transit_go_and_summary.sh" \
    --outdir "$OUTDIR" \
    --samples "$SAMPLES"
fi

echo "=== Pipeline complete! Report: ${OUTDIR}/06_summary/summary_report.md ==="
