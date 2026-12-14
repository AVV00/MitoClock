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
require_cmd bcftools
require_cmd bgzip
require_cmd tabix
require_file "$VEP_BIN"
MAX_JOBS_STEP3=${MAX_JOBS_STEP3:-1}
ENABLE_LOFTEE=${ENABLE_LOFTEE:-0}
require_positive_integer MAX_JOBS_STEP3 "$MAX_JOBS_STEP3"
[[ "$ENABLE_LOFTEE" == 0 || "$ENABLE_LOFTEE" == 1 ]] || die "ENABLE_LOFTEE must be 0 or 1"
mkdir -p -- "$WORK_ROOT/step3/runs" "$TMP_ROOT/step3"

step3_outputs_ok() {
  local results=$1 s=$2 f header
  for f in \
    "$results/$s.annotated_mutations.vcf" \
    "$results/$s.annotated_mutations.vcf.gz" \
    "$results/$s.annotated_mutations.vcf.gz.tbi" \
    "$results/$s.annotation_summary.tsv"; do
    [[ -s "$f" ]] || return 1
  done
  header=$(bcftools view -h "$results/$s.annotated_mutations.vcf.gz") || return 1
  grep -q 'ID=CSQ' <<<"$header" || return 1
  grep -q 'ClinVar' <<<"$header" || return 1
  grep -q 'gnomAD' <<<"$header" || return 1
  grep -q $'^Status\tSucceeded$' "$results/$s.annotation_summary.tsv" || return 1
}

run_step3_sample() (
  set -Eeuo pipefail
  local s=$1 step2 step results logs lock stamp run tmp input in_gz vep_vcf vep_gz log_file input_n annotated_n csq_n header
  local -a vep_args
  step2="$DATA_ROOT/$s/step2_mitoclock/results"
  step="$DATA_ROOT/$s/step3_mitoclock_annotation"
  results="$step/results"
  logs="$step/logs"
  lock="$step/.lock"
  input="$step2/$s.original.vcf"
  mkdir -p -- "$results" "$logs"
  acquire_lock "$lock"
  trap 'release_lock "$lock"' EXIT
  require_file "$input"
  bcftools view -h "$input" >/dev/null

  if [[ -f "$step/SUCCESS" ]] && step3_outputs_ok "$results" "$s"; then
    log "$s Step 3 already complete; skipped"
    exit 0
  fi

  rm -f -- "$step/SUCCESS"
  stamp=$(date +%Y%m%d_%H%M%S)
  run="$WORK_ROOT/step3/runs/$s/$stamp"
  tmp="$TMP_ROOT/step3/$s/$stamp"
  mkdir -p -- "$run" "$tmp"
  in_gz="$run/$s.original.vcf.gz"
  vep_vcf="$run/$s.original.vep_distance0.everything.vcf"
  vep_gz="$run/$s.original.vep_distance0.everything.vcf.gz"
  log_file="$logs/vep.$stamp.log"
  printf '%s\n' "$run" >"$step/current_run_dir"
  printf '%s\n' "$log_file" >"$step/current_log"
  bcftools view -Oz -o "$in_gz" "$input"
  tabix -f -p vcf "$in_gz"

  vep_args=(
    --species homo_sapiens
    --assembly GRCh38
    --input_file "$in_gz"
    --format vcf
    --output_file "$vep_vcf"
    --cache
    --dir_cache "$VEP_CACHE_DIR"
    --fasta "$CHRM_DIR/Homo_sapiens_assembly38.chrM.fasta"
    --cache_version "$VEP_CACHE_VERSION"
    --distance 0
    --allele_number
    --vcf
    --offline
    --force_overwrite
    --everything
    --custom "$CLINVAR_VCF,ClinVar,vcf,exact,0,CLNSIG,CLNREVSTAT,CLNDN"
    --custom "$GNOMAD_CHRM_VCF,gnomAD,vcf,exact,0,AN,AC_hom,AF_hom,AC_het,AF_het,max_hl"
  )
  if [[ "$ENABLE_LOFTEE" == 1 ]]; then
    vep_args+=(
      --dir_plugins "$LOFTEE_DIR"
      --plugin "LoF,loftee_path:$LOFTEE_DIR,gerp_bigwig:$GERP_BIGWIG,human_ancestor_fa:$HUMAN_ANCESTOR_FASTA,conservation_file:$LOFTEE_SQL"
    )
  fi

  log "$s VEP annotation started"
  (
    cd -- "$run"
    env TMPDIR="$tmp" "$VEP_BIN" "${vep_args[@]}"
  ) >"$log_file" 2>&1
  require_file "$vep_vcf"
  header=$(bcftools view -h "$vep_vcf")
  grep -q 'ID=CSQ' <<<"$header" || die "$s VEP output lacks CSQ header"
  grep -q 'ClinVar' <<<"$header" || die "$s VEP output lacks ClinVar header"
  grep -q 'gnomAD' <<<"$header" || die "$s VEP output lacks gnomAD header"
  input_n=$(bcftools view -H "$input" | awk 'END{print NR+0}')
  annotated_n=$(bcftools view -H "$vep_vcf" | awk 'END{print NR+0}')
  csq_n=$(bcftools query -f '%INFO/CSQ\n' "$vep_vcf" | awk '$0!="."{n++} END{print n+0}')
  [[ "$input_n" -eq "$annotated_n" && "$input_n" -eq "$csq_n" ]] || \
    die "$s record mismatch: input=$input_n annotated=$annotated_n CSQ=$csq_n"
  bgzip -c "$vep_vcf" >"$vep_gz"
  tabix -f -p vcf "$vep_gz"
  cp -p -- "$vep_vcf" "$results/$s.annotated_mutations.vcf"
  cp -p -- "$vep_gz" "$results/$s.annotated_mutations.vcf.gz"
  cp -p -- "$vep_gz.tbi" "$results/$s.annotated_mutations.vcf.gz.tbi"
  printf 'Metric\tValue\nInput_records\t%s\nAnnotated_records\t%s\nRecords_with_CSQ\t%s\nLoFTEE_enabled\t%s\nStatus\tSucceeded\n' \
    "$input_n" "$annotated_n" "$csq_n" "$ENABLE_LOFTEE" >"$results/$s.annotation_summary.tsv"
  step3_outputs_ok "$results" "$s" || die "$s Step 3 output validation failed"
  date -Is >"$step/SUCCESS"
  log "$s Step 3 complete: $results"
)

if ! run_in_batches run_step3_sample "$MAX_JOBS_STEP3" "${SAMPLES[@]}"; then
  die 'one or more Step 3 samples failed; inspect step3_mitoclock_annotation/logs'
fi
log "Step 3 complete for ${#SAMPLES[@]} samples"

