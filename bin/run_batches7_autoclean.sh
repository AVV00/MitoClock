#!/usr/bin/env bash
set -Eeuo pipefail

# Dataset-specific controller for the 261207 batch. It processes at most seven
# samples end-to-end, validates/publishes 13 final files, then removes only the
# successfully published batch before selecting the next seven samples.

ROOT=/mnt/data2/linyanlin/rawdata/261207
PROJECT="$ROOT/mitoclock-rna-pipeline"
BASE_CONFIG="$PROJECT/config/pipeline.env"
FINAL_ROOT="$ROOT/final"
AUDIT_ROOT="$FINAL_ROOT/_batch_audit"
LEGACY_WORK_ROOT="$ROOT/.mitoclock_pipeline"
LEGACY_TMP_ROOT="$ROOT/tmp/mitoclock_pipeline"
BATCH_WORK_ROOT="$ROOT/.mitoclock_batch_work"
BATCH_TMP_ROOT="$ROOT/tmp/mitoclock_batch_tmp"
QUARANTINE_ROOT="$ROOT/.batch_cleanup"
ALLOW_DELETE_FILE="$ROOT/.ALLOW_MITOCLOCK_BATCH_DELETE"
REFERENCE=/mnt/data1/linyanlin/scATAC/rawdata/260602/reference/GRCh38.primary_assembly.genome.fa
BATCH_SIZE=7
MIN_FREE_GIB=150
MIN_MEMORY_GIB=96

EXPECTED_ROOT=/mnt/data2/linyanlin/rawdata/261207
DELETE_TOKEN=DELETE_VERIFIED_MITOCLOCK_BATCHES_ONLY

log() { printf '[%s] %s\n' "$(date '+%Y-%m-%dT%H:%M:%S%z')" "$*"; }
die() { log "ERROR: $*" >&2; exit 1; }

safe_realpath_equals() {
  local path=$1 expected=$2
  [[ -e "$path" && "$(readlink -f -- "$path")" == "$expected" ]]
}

validate_csv() {
  local csv=$1 sample=$2
  /mnt/data1/lin_env/linyanlin/bin/python -c '
import csv, sys
path, sample = sys.argv[1:3]
with open(path, newline="", encoding="utf-8-sig") as handle:
    reader = csv.DictReader(handle)
    fields = set(reader.fieldnames or [])
    if not {"sample_id", "gatk_filter"}.issubset(fields):
        raise SystemExit("invalid CSV header: " + path)
    for row in reader:
        if row.get("sample_id") != sample:
            raise SystemExit("wrong sample_id in " + path)
' "$csv" "$sample"
}

write_final_metadata() {
  local sample=$1 dir="$FINAL_ROOT/$1"
  printf 'File\tDescription\n%s\tAll annotated mitochondrial variants\n%s\tGATK PASS mitochondrial variants\n%s\tStep4 QC summary\n%s\tAnnotated compressed VCF\n%s\tTabix index\n%s\tOriginal-reference calls\n%s\tConsensus-reference calls\n%s\tPer-base mitochondrial coverage\n%s\tHaploCheck contamination and haplogroup\n%s\tVariant-calling summary\n%s\tAnnotation summary\n' \
    "$sample.mitoclock_variants.csv" \
    "$sample.gatk_pass_variants.csv" \
    "$sample.step4_pilot_qc.tsv" \
    "$sample.annotated_mutations.vcf.gz" \
    "$sample.annotated_mutations.vcf.gz.tbi" \
    "$sample.original.vcf" \
    "$sample.consensus.vcf" \
    "$sample.per_base_coverage.tsv" \
    "$sample.haplocheck.tsv" \
    "$sample.calling_summary.tsv" \
    "$sample.annotation_summary.tsv" >"$dir/FILE_GUIDE.tsv"

  (
    cd -- "$dir"
    find . -maxdepth 1 -type f \
      ! -name SHA256SUMS.txt ! -name SHA256SUMS.txt.tmp \
      -printf '%f\n' | LC_ALL=C sort | while IFS= read -r file; do
        sha256sum -- "$file"
      done >SHA256SUMS.txt.tmp
    mv -f -- SHA256SUMS.txt.tmp SHA256SUMS.txt
  )
}

validate_final() {
  local sample=$1 dir="$FINAL_ROOT/$1" file count vcf_sample coverage_rows
  local -a required=(
    "$sample.mitoclock_variants.csv"
    "$sample.gatk_pass_variants.csv"
    "$sample.step4_pilot_qc.tsv"
    "$sample.annotated_mutations.vcf.gz"
    "$sample.annotated_mutations.vcf.gz.tbi"
    "$sample.original.vcf"
    "$sample.consensus.vcf"
    "$sample.per_base_coverage.tsv"
    "$sample.haplocheck.tsv"
    "$sample.calling_summary.tsv"
    "$sample.annotation_summary.tsv"
    FILE_GUIDE.tsv
    SHA256SUMS.txt
  )

  [[ -d "$dir" && ! -L "$dir" ]] || return 1
  for file in "${required[@]}"; do
    [[ -f "$dir/$file" && ! -L "$dir/$file" && -s "$dir/$file" ]] || return 1
  done
  [[ -z $(find "$dir" -mindepth 1 -maxdepth 1 -type l -print -quit) ]] || return 1
  count=$(find "$dir" -mindepth 1 -maxdepth 1 -print | wc -l)
  [[ "$count" -eq 13 ]] || return 1
  [[ -z $(find "$dir" -mindepth 1 -maxdepth 1 ! -type f -print -quit) ]] || return 1
  (cd -- "$dir" && sha256sum -c --quiet SHA256SUMS.txt) || return 1
  gzip -t "$dir/$sample.annotated_mutations.vcf.gz" || return 1
  bcftools view -h "$dir/$sample.annotated_mutations.vcf.gz" >/dev/null 2>&1 || return 1
  tabix -l "$dir/$sample.annotated_mutations.vcf.gz" | grep -qx chrM || return 1
  bcftools view -h "$dir/$sample.original.vcf" >/dev/null 2>&1 || return 1
  bcftools view -h "$dir/$sample.consensus.vcf" >/dev/null 2>&1 || return 1
  vcf_sample=$(bcftools query -l "$dir/$sample.annotated_mutations.vcf.gz" | paste -sd, -)
  [[ "$vcf_sample" == "$sample" ]] || return 1
  coverage_rows=$(awk 'NR>1{n++} END{print n+0}' "$dir/$sample.per_base_coverage.tsv")
  [[ "$coverage_rows" -eq 16569 ]] || return 1
  [[ $(awk 'END{print NR+0}' "$dir/$sample.haplocheck.tsv") -ge 2 ]] || return 1
  grep -q Succeeded "$dir/$sample.calling_summary.tsv" || return 1
  grep -q Succeeded "$dir/$sample.annotation_summary.tsv" || return 1
  grep -q $'^Execution_status\tSucceeded$' "$dir/$sample.step4_pilot_qc.tsv" || return 1
  grep -q $'^Sample_filter_status\tNOT_EVALUATED$' "$dir/$sample.step4_pilot_qc.tsv" || return 1
  validate_csv "$dir/$sample.mitoclock_variants.csv" "$sample" || return 1
  validate_csv "$dir/$sample.gatk_pass_variants.csv" "$sample" || return 1
}

check_resources() {
  local free_kib mem_kib min_free_kib min_mem_kib cores
  free_kib=$(df -Pk "$ROOT" | awk 'NR==2{print $4}')
  mem_kib=$(awk '/^MemAvailable:/{print $2}' /proc/meminfo)
  cores=$(getconf _NPROCESSORS_ONLN)
  min_free_kib=$((MIN_FREE_GIB * 1024 * 1024))
  min_mem_kib=$((MIN_MEMORY_GIB * 1024 * 1024))
  log "resources: free_disk=$(awk -v x="$free_kib" 'BEGIN{printf "%.1f",x/1048576}')GiB available_memory=$(awk -v x="$mem_kib" 'BEGIN{printf "%.1f",x/1048576}')GiB cores=$cores"
  ((cores >= BATCH_SIZE)) || die "fewer than $BATCH_SIZE CPU cores are available"
  ((free_kib >= min_free_kib)) || die "less than ${MIN_FREE_GIB}GiB free disk; no batch was started"
  ((mem_kib >= min_mem_kib)) || die "less than ${MIN_MEMORY_GIB}GiB available memory; no batch was started"
}

check_no_sample_processes() {
  local pattern active
  pattern=$(printf '%s|' "$@")
  pattern=${pattern%|}
  active=$(ps -eo pid=,args= | \
    grep -E '[S]TAR |[s]amtools |[b]wa |[g]atk |[j]ava |[v]ep |[e]xport_variants[.]py|[r]un_pipeline[.]sh' | \
    grep -E "$pattern" || true)
  [[ -z "$active" ]] || die "active processes still reference this batch:\n$active"
}

reset_sample_from_step1() {
  local sample=$1 dir="$ROOT/$1" target resolved item
  [[ "$sample" =~ ^SRR[0-9]+$ ]] || die "unsafe sample ID: $sample"
  target="$ROOT/$sample"
  [[ -d "$target" && ! -L "$target" ]] || die "unsafe or missing sample directory: $target"
  resolved=$(readlink -f -- "$target")
  [[ "$resolved" == "$ROOT_REAL/$sample" ]] || die "sample path escaped DATA_ROOT: $target -> $resolved"
  [[ -s "$target/${sample}_1.fastq.gz" && -s "$target/${sample}_2.fastq.gz" ]] || \
    die "paired FASTQ files are missing for $sample"

  rm -f -- \
    "$target/$sample.GRCh38.star.sorted.bam" \
    "$target/$sample.GRCh38.star.sorted.bam.bai"
  for item in \
    "$target/step1_star_grch38" \
    "$target/step2_mitoclock" \
    "$target/step3_mitoclock_annotation" \
    "$target/step4_mitoclock_qc_export" \
    "$LEGACY_WORK_ROOT/step2/runs/$sample" \
    "$LEGACY_WORK_ROOT/step3/runs/$sample" \
    "$LEGACY_TMP_ROOT/step2/$sample" \
    "$LEGACY_TMP_ROOT/step3/$sample"; do
    [[ ! -e "$item" ]] || rm -rf -- "$item"
  done
  if [[ -d "$LEGACY_TMP_ROOT/step1_star" ]]; then
    while IFS= read -r item; do
      case "$item" in
        "$LEGACY_TMP_ROOT/step1_star/$sample."*) rm -rf -- "$item" ;;
        *) die "refusing unexpected Step1 temporary path: $item" ;;
      esac
    done < <(find "$LEGACY_TMP_ROOT/step1_star" -mindepth 1 -maxdepth 1 -type d -name "$sample.*" -print)
  fi
}

cleanup_legacy_for_verified_final() {
  local sample=$1 item
  validate_final "$sample" || return 0
  check_no_sample_processes "$sample"
  for item in \
    "$LEGACY_WORK_ROOT/step2/runs/$sample" \
    "$LEGACY_WORK_ROOT/step3/runs/$sample" \
    "$LEGACY_TMP_ROOT/step2/$sample" \
    "$LEGACY_TMP_ROOT/step3/$sample"; do
    [[ ! -e "$item" ]] || rm -rf -- "$item"
  done
  if [[ -d "$LEGACY_TMP_ROOT/step1_star" ]]; then
    while IFS= read -r item; do
      case "$item" in
        "$LEGACY_TMP_ROOT/step1_star/$sample."*) rm -rf -- "$item" ;;
        *) die "refusing unexpected verified-sample temporary path: $item" ;;
      esac
    done < <(find "$LEGACY_TMP_ROOT/step1_star" -mindepth 1 -maxdepth 1 -type d -name "$sample.*" -print)
  fi
  log "$sample verified-final legacy Step2/Step3/tmp intermediates cleaned"
}

cleanup_verified_batch() {
  local batch_id=$1 batch_work=$2 batch_tmp=$3 audit=$4 sample target resolved
  shift 4
  local -a samples=("$@") moved=()
  local quarantine="$QUARANTINE_ROOT/$batch_id"
  [[ "$batch_id" =~ ^batch_[0-9]{3}_[0-9]{8}_[0-9]{6}$ ]] || die "unsafe batch ID: $batch_id"
  [[ ! -e "$quarantine" ]] || die "quarantine already exists: $quarantine"
  mkdir -p -- "$quarantine/samples" "$quarantine/runtime"

  for sample in "${samples[@]}"; do
    validate_final "$sample" || die "final validation failed immediately before cleanup: $sample"
    target="$ROOT/$sample"
    [[ -d "$target" && ! -L "$target" ]] || die "sample directory is unsafe before cleanup: $target"
    resolved=$(readlink -f -- "$target")
    [[ "$resolved" == "$ROOT_REAL/$sample" ]] || die "cleanup target escaped DATA_ROOT: $target"
    if ! mv -- "$target" "$quarantine/samples/$sample"; then
      for sample in "${moved[@]}"; do
        [[ -d "$quarantine/samples/$sample" && ! -e "$ROOT/$sample" ]] && \
          mv -- "$quarantine/samples/$sample" "$ROOT/$sample" || true
      done
      die "failed to quarantine sample directory: $target"
    fi
    moved+=("$sample")
  done

  if [[ -e "$batch_work" ]] && ! mv -- "$batch_work" "$quarantine/runtime/work"; then
    for sample in "${moved[@]}"; do
      [[ -d "$quarantine/samples/$sample" && ! -e "$ROOT/$sample" ]] && \
        mv -- "$quarantine/samples/$sample" "$ROOT/$sample" || true
    done
    die "failed to quarantine batch work directory; sample directories were restored"
  fi
  if [[ -e "$batch_tmp" ]] && ! mv -- "$batch_tmp" "$quarantine/runtime/tmp"; then
    [[ -d "$quarantine/runtime/work" && ! -e "$batch_work" ]] && \
      mv -- "$quarantine/runtime/work" "$batch_work" || true
    for sample in "${moved[@]}"; do
      [[ -d "$quarantine/samples/$sample" && ! -e "$ROOT/$sample" ]] && \
        mv -- "$quarantine/samples/$sample" "$ROOT/$sample" || true
    done
    die "failed to quarantine batch temporary directory; sample directories were restored"
  fi

  for sample in "${samples[@]}"; do
    if ! validate_final "$sample"; then
      for sample in "${moved[@]}"; do
        [[ -d "$quarantine/samples/$sample" && ! -e "$ROOT/$sample" ]] && \
          mv -- "$quarantine/samples/$sample" "$ROOT/$sample" || true
      done
      die "final validation failed after quarantine; sample directories were restored"
    fi
  done

  [[ -f "$ALLOW_DELETE_FILE" ]] || die "delete authorization file disappeared"
  [[ "$(tr -d '\r\n' <"$ALLOW_DELETE_FILE")" == "$DELETE_TOKEN" ]] || \
    die "delete authorization token changed"
  resolved=$(readlink -f -- "$quarantine")
  [[ "$resolved" == "$ROOT_REAL/.batch_cleanup/$batch_id" ]] || \
    die "quarantine path failed safety check: $resolved"
  if ! rm -rf -- "$quarantine"; then
    printf 'CLEANUP_PARTIAL\n' >"$audit/status"
    die "failed to remove the exact quarantine directory; next batch was not started"
  fi
  for sample in "${samples[@]}"; do
    validate_final "$sample" || die "final validation failed after cleanup: $sample"
  done
  printf 'CLEANED\n' >"$audit/status"
  log "$batch_id cleanup complete; final results retained"
}

ROOT_REAL=$(readlink -f -- "$ROOT")
[[ "$ROOT_REAL" == "$EXPECTED_ROOT" ]] || die "unexpected DATA_ROOT: $ROOT_REAL"
[[ -d "$PROJECT" && ! -L "$PROJECT" ]] || die "pipeline project is missing or unsafe: $PROJECT"
[[ -s "$BASE_CONFIG" ]] || die "base configuration is missing: $BASE_CONFIG"
[[ -s "$REFERENCE" && -s "$REFERENCE.fai" && -s "${REFERENCE%.*}.dict" ]] || \
  die "full GRCh38 FASTA/FAI/DICT is incomplete"
mkdir -p -- "$FINAL_ROOT" "$AUDIT_ROOT" "$BATCH_WORK_ROOT" "$BATCH_TMP_ROOT" "$QUARANTINE_ROOT"
[[ "$(readlink -f -- "$FINAL_ROOT")" == "$ROOT_REAL/final" ]] || die "unsafe FINAL_ROOT"
[[ ! -L "$FINAL_ROOT" && ! -L "$AUDIT_ROOT" && ! -L "$BATCH_WORK_ROOT" && ! -L "$BATCH_TMP_ROOT" && ! -L "$QUARANTINE_ROOT" ]] || \
  die "one or more controller roots are symbolic links"
[[ "$(readlink -f -- "$AUDIT_ROOT")" == "$ROOT_REAL/final/_batch_audit" ]] || die "unsafe AUDIT_ROOT"
[[ "$(readlink -f -- "$BATCH_WORK_ROOT")" == "$ROOT_REAL/.mitoclock_batch_work" ]] || die "unsafe BATCH_WORK_ROOT"
[[ "$(readlink -f -- "$BATCH_TMP_ROOT")" == "$ROOT_REAL/tmp/mitoclock_batch_tmp" ]] || die "unsafe BATCH_TMP_ROOT"
[[ "$(readlink -f -- "$QUARANTINE_ROOT")" == "$ROOT_REAL/.batch_cleanup" ]] || die "unsafe QUARANTINE_ROOT"
if [[ -e "$LEGACY_WORK_ROOT" ]]; then
  [[ ! -L "$LEGACY_WORK_ROOT" && "$(readlink -f -- "$LEGACY_WORK_ROOT")" == "$ROOT_REAL/.mitoclock_pipeline" ]] || die "unsafe legacy WORK_ROOT"
fi
if [[ -e "$LEGACY_TMP_ROOT" ]]; then
  [[ ! -L "$LEGACY_TMP_ROOT" && "$(readlink -f -- "$LEGACY_TMP_ROOT")" == "$ROOT_REAL/tmp/mitoclock_pipeline" ]] || die "unsafe legacy TMP_ROOT"
fi
[[ -z $(find "$QUARANTINE_ROOT" -mindepth 1 -maxdepth 1 -print -quit) ]] || \
  die "unresolved quarantine content exists under $QUARANTINE_ROOT; inspect it before restarting"
[[ -f "$ALLOW_DELETE_FILE" ]] || die "missing delete authorization file: $ALLOW_DELETE_FILE"
[[ "$(tr -d '\r\n' <"$ALLOW_DELETE_FILE")" == "$DELETE_TOKEN" ]] || \
  die "delete authorization file has the wrong content"

# shellcheck disable=SC1091
source /mnt/hdd/yuanq/miniconda3/bin/activate bioinfo >/dev/null 2>&1
export PATH=/mnt/data1/lin_env/linyanlin/bin:$PATH
export R_LIBS_USER=/mnt/data2/linyanlin/rawdata/lin_env/R_step4_library${R_LIBS_USER:+:$R_LIBS_USER}
hash -r
for command in STAR samtools bcftools bgzip tabix java sha256sum gzip flock; do
  command -v "$command" >/dev/null 2>&1 || die "missing command: $command"
done

LOCK_FILE="$AUDIT_ROOT/controller.lock"
exec 9>"$LOCK_FILE"
flock -n 9 || die "another batch controller is already running"
printf '%s\n' "${BASHPID:-$$}" >"$AUDIT_ROOT/controller.pid"
trap 'rm -f -- "$AUDIT_ROOT/controller.pid"' EXIT

# Remove per-sample legacy work left by earlier successful runs. Shared parent
# directories and step2/runtime_wdl are deliberately retained.
while IFS= read -r sample; do
  cleanup_legacy_for_verified_final "$sample"
done < <(
  find "$FINAL_ROOT" -mindepth 1 -maxdepth 1 -type d -name 'SRR[0-9]*' -printf '%f\n' |
    awk '/^SRR[0-9]+$/' | sort -V
)

preferred=(SRR8513112 SRR8513100 SRR8513258 SRR8513239 SRR8513216 SRR8513162 SRR8513200)
pending=()
declare -A queued=()
for sample in "${preferred[@]}"; do
  if [[ -d "$ROOT/$sample" ]] && ! validate_final "$sample"; then
    pending+=("$sample")
    queued["$sample"]=1
  fi
done
while IFS= read -r sample; do
  [[ -z ${queued[$sample]+x} ]] || continue
  if validate_final "$sample"; then
    log "$sample already has a complete 13-file final bundle; skipped"
  else
    pending+=("$sample")
    queued["$sample"]=1
  fi
done < <(
  find "$ROOT" -mindepth 1 -maxdepth 1 -type d -name 'SRR[0-9]*' -printf '%f\n' |
    awk '/^SRR[0-9]+$/' | sort -V
)
((${#pending[@]} > 0)) || { log 'no pending SRR sample directories were found'; exit 0; }
log "pending samples discovered: ${#pending[@]}"

batch_number=0
offset=0
while ((offset < ${#pending[@]})); do
  batch_number=$((batch_number + 1))
  batch=("${pending[@]:offset:BATCH_SIZE}")
  batch_id=$(printf 'batch_%03d_%s' "$batch_number" "$(date +%Y%m%d_%H%M%S)")
  audit="$AUDIT_ROOT/$batch_id"
  batch_work="$BATCH_WORK_ROOT/$batch_id"
  batch_tmp="$BATCH_TMP_ROOT/$batch_id"
  sample_file="$audit/samples.txt"
  batch_config="$audit/pipeline.env"
  pipeline_log="$audit/pipeline.log"
  [[ ! -e "$audit" ]] || die "batch audit path already exists: $audit"
  mkdir -- "$audit"
  mkdir -p -- "$batch_work" "$batch_tmp"
  [[ ! -L "$audit" && ! -L "$batch_work" && ! -L "$batch_tmp" ]] || die "$batch_id contains a symbolic-link directory"
  [[ "$(readlink -f -- "$audit")" == "$ROOT_REAL/final/_batch_audit/$batch_id" ]] || die "unsafe batch audit path"
  [[ "$(readlink -f -- "$batch_work")" == "$ROOT_REAL/.mitoclock_batch_work/$batch_id" ]] || die "unsafe batch work path"
  [[ "$(readlink -f -- "$batch_tmp")" == "$ROOT_REAL/tmp/mitoclock_batch_tmp/$batch_id" ]] || die "unsafe batch tmp path"
  printf '%s\n' "${batch[@]}" >"$sample_file"
  cp -p -- "$BASE_CONFIG" "$batch_config"
  sed -i -E \
    -e "s#^DATA_ROOT=.*#DATA_ROOT=$ROOT#" \
    -e "s#^SAMPLE_FILE=.*#SAMPLE_FILE=$sample_file#" \
    -e "s#^WORK_ROOT=.*#WORK_ROOT=$batch_work#" \
    -e "s#^TMP_ROOT=.*#TMP_ROOT=$batch_tmp#" \
    -e "s#^FINAL_ROOT=.*#FINAL_ROOT=$FINAL_ROOT#" \
    -e "s#^HG38_FASTA=.*#HG38_FASTA=$REFERENCE#" \
    -e 's#^STAR_THREADS=.*#STAR_THREADS=1#' \
    -e 's#^SORT_THREADS=.*#SORT_THREADS=1#' \
    -e 's#^MAX_JOBS_STEP1=.*#MAX_JOBS_STEP1=7#' \
    -e 's#^MAX_JOBS_STEP2=.*#MAX_JOBS_STEP2=7#' \
    -e 's#^MAX_JOBS_STEP3=.*#MAX_JOBS_STEP3=7#' \
    -e 's#^MAX_JOBS_STEP4=.*#MAX_JOBS_STEP4=7#' \
    "$batch_config"
  printf '\n# Batch-controller overrides (last assignment wins).\nDATA_ROOT=%s\nSAMPLE_FILE=%s\nWORK_ROOT=%s\nTMP_ROOT=%s\nFINAL_ROOT=%s\nHG38_FASTA=%s\nSTAR_THREADS=1\nSORT_THREADS=1\nMAX_JOBS_STEP1=7\nMAX_JOBS_STEP2=7\nMAX_JOBS_STEP3=7\nMAX_JOBS_STEP4=7\n' \
    "$ROOT" "$sample_file" "$batch_work" "$batch_tmp" "$FINAL_ROOT" "$REFERENCE" >>"$batch_config"
  (
    set -a
    # shellcheck disable=SC1090
    source "$batch_config"
    set +a
    [[ "$DATA_ROOT" == "$ROOT" && "$SAMPLE_FILE" == "$sample_file" && \
       "$WORK_ROOT" == "$batch_work" && "$TMP_ROOT" == "$batch_tmp" && \
       "$FINAL_ROOT" == "$ROOT/final" && "$HG38_FASTA" == "$REFERENCE" && \
       "$MAX_JOBS_STEP1" == 7 && "$MAX_JOBS_STEP2" == 7 && \
       "$MAX_JOBS_STEP3" == 7 && "$MAX_JOBS_STEP4" == 7 ]]
  ) || die "$batch_id generated configuration failed its self-check"
  printf 'SELECTED\n' >"$audit/status"
  log "$batch_id selected ${#batch[@]} samples: ${batch[*]}"
  check_no_sample_processes "${batch[@]}"
  for sample in "${batch[@]}"; do
    if [[ -e "$FINAL_ROOT/$sample" || -L "$FINAL_ROOT/$sample" ]]; then
      [[ -d "$FINAL_ROOT/$sample" && ! -L "$FINAL_ROOT/$sample" && "$(readlink -f -- "$FINAL_ROOT/$sample")" == "$ROOT_REAL/final/$sample" ]] || \
        die "unsafe pre-existing final path for $sample"
    fi
  done
  bash "$PROJECT/bin/check_pipeline.sh" --config "$batch_config" --step 1-4 \
    >"$audit/preflight.log" 2>&1 || die "$batch_id preflight failed; see $audit/preflight.log"
  check_resources

  for sample in "${batch[@]}"; do
    if [[ -d "$FINAL_ROOT/$sample" ]] && ! validate_final "$sample"; then
      mkdir -p -- "$audit/preexisting_final"
      mv -- "$FINAL_ROOT/$sample" "$audit/preexisting_final/$sample"
      log "$sample incomplete pre-existing final was preserved under $audit/preexisting_final"
    fi
    reset_sample_from_step1 "$sample"
  done
  printf 'RESET_FROM_STEP1\n' >"$audit/status"

  log "$batch_id running Step1 through Step4 with seven-way sample concurrency"
  if ! bash "$PROJECT/bin/run_pipeline.sh" --config "$batch_config" --from 1 --to 4 \
      >"$pipeline_log" 2>&1; then
    printf 'FAILED\n' >"$audit/status"
    die "$batch_id pipeline failed; no sample was deleted; see $pipeline_log"
  fi
  printf 'PIPELINE_OK\n' >"$audit/status"

  for sample in "${batch[@]}"; do
    write_final_metadata "$sample"
    validate_final "$sample" || {
      printf 'FAILED_FINAL_VALIDATION\n' >"$audit/status"
      die "$batch_id final validation failed for $sample; no sample was deleted"
    }
    printf '%s\tPASS\n' "$sample" >>"$audit/final_validation.tsv"
  done
  printf 'PUBLISHED\n' >"$audit/status"
  cp -p -- "$batch_config" "$audit/config.snapshot.env"
  cleanup_verified_batch "$batch_id" "$batch_work" "$batch_tmp" "$audit" "${batch[@]}"
  offset=$((offset + ${#batch[@]}))
done

log "all ${#pending[@]} pending samples completed, validated, and cleaned"
printf 'ALL_DONE\n' >"$AUDIT_ROOT/ALL_DONE"
