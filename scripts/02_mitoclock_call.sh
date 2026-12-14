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
require_cmd samtools
require_cmd bcftools
require_file "$PYTHON3_BIN"
require_file "$JAVA_BIN"
require_file "$CROMWELL_JAR"

runtime_wdl="$WORK_ROOT/step2/runtime_wdl"
mkdir -p -- "$runtime_wdl" "$WORK_ROOT/step2/runs" "$TMP_ROOT/step2"
"$PYTHON3_BIN" "$SCRIPT_DIR/python/prepare_wdl.py" \
  --source "$WDL_SOURCE_DIR" \
  --output "$runtime_wdl" \
  --picard "$PICARD_JAR" \
  --haplocheck "$HAPLOCHECK_JAR" >/dev/null
wdl="$runtime_wdl/MitochondriaPipeline.wdl"
MAX_JOBS_STEP2=${MAX_JOBS_STEP2:-1}
CROMWELL_HEAP=${CROMWELL_HEAP:-4g}
require_positive_integer MAX_JOBS_STEP2 "$MAX_JOBS_STEP2"
[[ "$CROMWELL_HEAP" =~ ^[1-9][0-9]*[mMgG]$ ]] || die "CROMWELL_HEAP must look like 4096m or 4g"

step2_outputs_ok() {
  local results=$1 s=$2 f
  for f in \
    "$results/$s.original.vcf" "$results/$s.original.vcf.idx" \
    "$results/$s.consensus.vcf" "$results/$s.consensus.vcf.idx" \
    "$results/$s.per_base_coverage.tsv" "$results/$s.haplocheck.tsv" \
    "$results/$s.calling_summary.tsv" \
    "$results/$s.mt.realigned.bam" "$results/$s.mt.realigned.bam.bai"; do
    [[ -s "$f" ]] || return 1
  done
  bcftools view -h "$results/$s.original.vcf" >/dev/null 2>&1 || return 1
  bcftools view -h "$results/$s.consensus.vcf" >/dev/null 2>&1 || return 1
  samtools quickcheck -q "$results/$s.mt.realigned.bam" || return 1
  samtools idxstats "$results/$s.mt.realigned.bam" >/dev/null 2>&1 || return 1
}

run_step2_sample() (
  set -Eeuo pipefail
  local s=$1 bam bai step results logs lock stamp run tmp inputs options metadata log_file
  bam=$(sample_bam "$s")
  bai=$(sample_bai "$s")
  step="$DATA_ROOT/$s/step2_mitoclock"
  results="$step/results"
  logs="$step/logs"
  lock="$step/.lock"
  mkdir -p -- "$results" "$logs"
  acquire_lock "$lock"
  trap 'release_lock "$lock"' EXIT
  require_file "$bam"
  require_file "$bai"
  samtools quickcheck -q "$bam"

  if [[ -f "$step/SUCCESS" ]] && step2_outputs_ok "$results" "$s"; then
    log "$s Step 2 already complete; skipped"
    exit 0
  fi

  rm -f -- "$step/SUCCESS"
  stamp=$(date +%Y%m%d_%H%M%S)
  run="$WORK_ROOT/step2/runs/$s/$stamp"
  tmp="$TMP_ROOT/step2/$s/$stamp"
  mkdir -p -- "$run" "$tmp"
  inputs="$run/inputs.json"
  options="$run/options.json"
  metadata="$run/metadata.json"
  log_file="$logs/cromwell.$stamp.log"
  "$PYTHON3_BIN" "$SCRIPT_DIR/python/make_cromwell_inputs.py" \
    --bam "$bam" --bai "$bai" \
    --hg38-fasta "$HG38_FASTA" --chrm-dir "$CHRM_DIR" \
    --inputs "$inputs" --options "$options" \
    --final-output-dir "$run/final_workflow_outputs" \
    --final-log-dir "$run/final_workflow_logs"
  cp -p -- "$CONFIG_FILE" "$run/config.snapshot.env"
  printf '%s\n' "$run" >"$step/current_run_dir"
  printf '%s\n' "$log_file" >"$step/current_log"

  log "$s Cromwell started"
  (
    cd -- "$run"
    env PATH="$PATH" TMPDIR="$tmp" \
      "$JAVA_BIN" -Xmx"$CROMWELL_HEAP" -Djava.io.tmpdir="$tmp" \
      -jar "$CROMWELL_JAR" run "$wdl" -i "$inputs" -o "$options" -m "$metadata"
  ) >"$log_file" 2>&1

  "$PYTHON3_BIN" "$SCRIPT_DIR/python/collect_cromwell_outputs.py" \
    --metadata "$metadata" --sample "$s" --output "$results"
  step2_outputs_ok "$results" "$s" || die "$s Step 2 output validation failed"
  date -Is >"$step/SUCCESS"
  log "$s Step 2 complete: $results"
)

if ! run_in_batches run_step2_sample "$MAX_JOBS_STEP2" "${SAMPLES[@]}"; then
  die 'one or more Step 2 samples failed; inspect step2_mitoclock/logs'
fi
log "Step 2 complete for ${#SAMPLES[@]} samples"

