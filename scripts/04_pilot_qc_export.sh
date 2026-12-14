#!/usr/bin/env bash
set -Eeuo pipefail
SCRIPT_DIR=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
# shellcheck source=lib/common.sh
source "$SCRIPT_DIR/lib/common.sh"
config="$PROJECT_DIR/config/pipeline.env"
[[ ${1:-} == --config ]] && { config=$2; shift 2; }
(($# == 0)) || die "unexpected arguments: $*"
load_config "$config"
load_samples
require_file "$PYTHON3_BIN"
MAX_JOBS_STEP4=${MAX_JOBS_STEP4:-1}
LOW_COVERAGE_THRESHOLD=${LOW_COVERAGE_THRESHOLD:-200}
LOW_COVERAGE_WINDOW=${LOW_COVERAGE_WINDOW:-10}
require_positive_integer MAX_JOBS_STEP4 "$MAX_JOBS_STEP4"
require_nonnegative_number LOW_COVERAGE_THRESHOLD "$LOW_COVERAGE_THRESHOLD"
require_positive_integer LOW_COVERAGE_WINDOW "$LOW_COVERAGE_WINDOW"
mkdir -p -- "$FINAL_ROOT"

step4_outputs_ok() {
  local results=$1 s=$2 f header
  for f in \
    "$results/$s.mitoclock_variants.csv" \
    "$results/$s.gatk_pass_variants.csv" \
    "$results/$s.step4_pilot_qc.tsv"; do
    [[ -s "$f" ]] || return 1
  done
  IFS= read -r header <"$results/$s.mitoclock_variants.csv"
  [[ "$header" == *sample_id* && "$header" == *gatk_filter* ]] || return 1
  IFS= read -r header <"$results/$s.gatk_pass_variants.csv"
  [[ "$header" == *sample_id* && "$header" == *gatk_filter* ]] || return 1
  grep -q $'^Execution_status\tSucceeded$' "$results/$s.step4_pilot_qc.tsv" || return 1
  grep -q $'^Sample_filter_status\tNOT_EVALUATED$' "$results/$s.step4_pilot_qc.tsv" || return 1
}

run_step4_sample() (
  set -Eeuo pipefail
  local s=$1 step2 step3 step results logs lock final vcf cov hap log_file copied
  step2="$DATA_ROOT/$s/step2_mitoclock/results"
  step3="$DATA_ROOT/$s/step3_mitoclock_annotation/results"
  step="$DATA_ROOT/$s/step4_mitoclock_qc_export"
  results="$step/results"
  logs="$step/logs"
  lock="$step/.lock"
  final="$FINAL_ROOT/$s"
  vcf="$step3/$s.annotated_mutations.vcf.gz"
  cov="$step2/$s.per_base_coverage.tsv"
  hap="$step2/$s.haplocheck.tsv"
  log_file="$logs/step4.$(date +%Y%m%d_%H%M%S).log"
  mkdir -p -- "$results" "$logs" "$final"
  acquire_lock "$lock"
  trap 'release_lock "$lock"' EXIT
  require_file "$vcf"
  require_file "$vcf.tbi"
  require_file "$cov"
  require_file "$hap"
  require_file "$step2/$s.original.vcf"
  require_file "$step2/$s.consensus.vcf"
  require_file "$step2/$s.calling_summary.tsv"
  require_file "$step3/$s.annotation_summary.tsv"

  if [[ -f "$step/SUCCESS" ]] && step4_outputs_ok "$results" "$s"; then
    log "$s Step 4 already complete; skipped"
  else
    rm -f -- "$step/SUCCESS"
    "$PYTHON3_BIN" "$SCRIPT_DIR/python/export_variants.py" \
      --sample "$s" --vcf "$vcf" --coverage "$cov" --haplocheck "$hap" \
      --output-dir "$results" \
      --coverage-threshold "$LOW_COVERAGE_THRESHOLD" --window "$LOW_COVERAGE_WINDOW" \
      >"$log_file" 2>&1
    step4_outputs_ok "$results" "$s" || die "$s Step 4 output validation failed"
  fi

  cp -p -- "$results/$s.mitoclock_variants.csv" "$final/"
  cp -p -- "$results/$s.gatk_pass_variants.csv" "$final/"
  cp -p -- "$results/$s.step4_pilot_qc.tsv" "$final/"
  cp -p -- "$vcf" "$vcf.tbi" "$final/"
  cp -p -- "$step2/$s.original.vcf" "$step2/$s.consensus.vcf" "$cov" "$hap" "$step2/$s.calling_summary.tsv" "$final/"
  cp -p -- "$step3/$s.annotation_summary.tsv" "$final/"
  for copied in \
    "$final/$s.mitoclock_variants.csv" "$final/$s.gatk_pass_variants.csv" \
    "$final/$s.step4_pilot_qc.tsv" "$final/$s.annotated_mutations.vcf.gz" \
    "$final/$s.annotated_mutations.vcf.gz.tbi" "$final/$s.original.vcf" \
    "$final/$s.consensus.vcf" "$final/$s.per_base_coverage.tsv" \
    "$final/$s.haplocheck.tsv" "$final/$s.calling_summary.tsv" \
    "$final/$s.annotation_summary.tsv"; do
    require_file "$copied"
  done
  date -Is >"$step/SUCCESS"
  log "$s Step 4 pilot QC/export complete: $final"
)

if ! run_in_batches run_step4_sample "$MAX_JOBS_STEP4" "${SAMPLES[@]}"; then
  die 'one or more Step 4 samples failed; inspect step4_mitoclock_qc_export/logs'
fi
"$PYTHON3_BIN" "$SCRIPT_DIR/python/summarize_cohort.py" \
  --final-root "$FINAL_ROOT" --output "$FINAL_ROOT/cohort_step4_pilot_qc.csv"
log "Step 4 complete for ${#SAMPLES[@]} samples; final results: $FINAL_ROOT"

