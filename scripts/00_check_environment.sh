#!/usr/bin/env bash
set -Eeuo pipefail
SCRIPT_DIR=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
# shellcheck source=lib/common.sh
source "$SCRIPT_DIR/lib/common.sh"

config="$PROJECT_DIR/config/pipeline.env"
range=1-4
while (($#)); do
  case "$1" in
    --config) config=$2; shift 2 ;;
    --step) range=$2; shift 2 ;;
    -h|--help) printf 'Usage: %s [--config FILE] [--step N|N-M]\n' "$0"; exit 0 ;;
    *) die "unknown option: $1" ;;
  esac
done
if [[ "$range" =~ ^([1-4])(-([1-4]))?$ ]]; then
  first=${BASH_REMATCH[1]}
  last=${BASH_REMATCH[3]:-${BASH_REMATCH[1]}}
else
  die "invalid step range: $range"
fi
((first <= last)) || die "invalid step range: $range"

load_config "$config"
load_samples
printf 'Configuration : %s\n' "$CONFIG_FILE"
printf 'Conda env     : %s\n' "${CONDA_DEFAULT_ENV:-unknown}"
printf 'Dataset       : %s\n' "$DATA_ROOT"
printf 'Samples       : %s\n' "${#SAMPLES[@]}"
printf 'Steps checked : %s..%s\n' "$first" "$last"

check_step1() {
  log 'checking Step 1 (STAR alignment)'
  local jobs=${MAX_JOBS_STEP1:-1} star_threads=${STAR_THREADS:-1}
  local sort_threads=${SORT_THREADS:-1} sort_mem=${SORT_MEM:-1G}
  require_positive_integer MAX_JOBS_STEP1 "$jobs"
  require_positive_integer STAR_THREADS "$star_threads"
  require_positive_integer SORT_THREADS "$sort_threads"
  require_memory_value SORT_MEM "$sort_mem"
  [[ ${STAR_TWO_PASS:-1} == 0 || ${STAR_TWO_PASS:-1} == 1 ]] || die 'STAR_TWO_PASS must be 0 or 1'
  require_cmd STAR
  require_cmd samtools
  require_cmd zcat
  require_dir "$STAR_INDEX"
  local f s
  for f in Genome SA SAindex genomeParameters.txt chrNameLength.txt; do require_file "$STAR_INDEX/$f"; done
  awk '$1=="chrM" && $2==16569 {ok=1} END{exit !ok}' "$STAR_INDEX/chrNameLength.txt" || \
    die "STAR index is not hg38 chrM length 16569: $STAR_INDEX"
  for s in "${SAMPLES[@]}"; do
    require_file "$(sample_fastq_1 "$s")"
    require_file "$(sample_fastq_2 "$s")"
  done
  if command -v nproc >/dev/null 2>&1; then
    log "Step 1 requests $((jobs * star_threads)) STAR threads across $jobs concurrent jobs; host reports $(nproc) CPUs"
  fi
  if [[ -r /proc/meminfo ]]; then
    log "host MemAvailable: $(awk '/^MemAvailable:/{printf "%.1f GiB",$2/1048576}' /proc/meminfo)"
  fi
  df -h "$DATA_ROOT" "$TMP_ROOT" 2>/dev/null | awk 'NR==1 || !seen[$1]++ {print}' || true
}

check_step2() {
  log 'checking Step 2 (MitoClock WDL calling)'
  require_positive_integer MAX_JOBS_STEP2 "${MAX_JOBS_STEP2:-1}"
  [[ ${CROMWELL_HEAP:-4g} =~ ^[1-9][0-9]*[mMgG]$ ]] || die 'CROMWELL_HEAP must look like 4096m or 4g'
  require_cmd gatk
  require_cmd bwa
  require_cmd samtools
  require_cmd bcftools
  require_cmd bgzip
  require_cmd tabix
  require_file "$JAVA_BIN"
  require_file "$PYTHON3_BIN"
  require_file "$CROMWELL_JAR"
  require_file "$PICARD_JAR"
  require_file "$HAPLOCHECK_JAR"
  require_file "$WDL_SOURCE_DIR/MitochondriaPipeline.wdl"
  require_file "$HG38_FASTA"
  require_file "$HG38_FASTA.fai"
  require_file "${HG38_FASTA%.*}.dict"
  local f version
  for f in \
    Homo_sapiens_assembly38.chrM.fasta \
    Homo_sapiens_assembly38.chrM.fasta.fai \
    Homo_sapiens_assembly38.chrM.dict \
    Homo_sapiens_assembly38.chrM.fasta.amb \
    Homo_sapiens_assembly38.chrM.fasta.ann \
    Homo_sapiens_assembly38.chrM.fasta.bwt \
    Homo_sapiens_assembly38.chrM.fasta.pac \
    Homo_sapiens_assembly38.chrM.fasta.sa \
    Homo_sapiens_assembly38.chrM.shifted_by_8000_bases.fasta \
    Homo_sapiens_assembly38.chrM.shifted_by_8000_bases.fasta.fai \
    Homo_sapiens_assembly38.chrM.shifted_by_8000_bases.dict \
    Homo_sapiens_assembly38.chrM.shifted_by_8000_bases.fasta.amb \
    Homo_sapiens_assembly38.chrM.shifted_by_8000_bases.fasta.ann \
    Homo_sapiens_assembly38.chrM.shifted_by_8000_bases.fasta.bwt \
    Homo_sapiens_assembly38.chrM.shifted_by_8000_bases.fasta.pac \
    Homo_sapiens_assembly38.chrM.shifted_by_8000_bases.fasta.sa \
    blacklist_sites.hg38.chrM.bed blacklist_sites.hg38.chrM.bed.idx \
    ShiftBack.chain control_region_shifted.chrM.interval_list non_control_region.chrM.interval_list; do
    require_file "$CHRM_DIR/$f"
  done
  version=$(bcftools --version | awk 'NR==1{print $2}')
  [[ "$version" == 1.12 ]] || die "bcftools 1.12 is required for this pinned workflow; found $version"
  if grep -q 'File split_vcf_index = "~{output_vcf}"' "$WDL_SOURCE_DIR/MitochondriaPipeline.wdl"; then
    log 'detected the known upstream split_vcf_index bug; the runtime copy will be patched safely'
  fi
}

check_step3() {
  log 'checking Step 3 (VEP annotation)'
  require_positive_integer MAX_JOBS_STEP3 "${MAX_JOBS_STEP3:-1}"
  [[ ${ENABLE_LOFTEE:-0} == 0 || ${ENABLE_LOFTEE:-0} == 1 ]] || die 'ENABLE_LOFTEE must be 0 or 1'
  require_cmd bcftools
  require_cmd bgzip
  require_cmd tabix
  require_file "$VEP_BIN"
  "$VEP_BIN" --help >/dev/null 2>&1 || die "VEP cannot start: $VEP_BIN"
  require_dir "$VEP_CACHE_DIR"
  [[ -n $(find "$VEP_CACHE_DIR" -type f -path "*/homo_sapiens/${VEP_CACHE_VERSION}_GRCh38/info.txt" -print -quit) ]] || \
    die "VEP ${VEP_CACHE_VERSION} GRCh38 cache not found under $VEP_CACHE_DIR"
  require_file "$CLINVAR_VCF"
  require_file "$CLINVAR_VCF.tbi"
  require_file "$GNOMAD_CHRM_VCF"
  require_file "$GNOMAD_CHRM_VCF.tbi"
  require_file "$CHRM_DIR/Homo_sapiens_assembly38.chrM.fasta"
  if [[ ${ENABLE_LOFTEE:-0} == 1 ]]; then
    require_file "$LOFTEE_DIR/LoF.pm"
    require_file "$LOFTEE_SQL"
    require_file "$GERP_BIGWIG"
    require_file "$HUMAN_ANCESTOR_FASTA"
    log 'LoFTEE enabled; note that the standard human_ancestor file lacks MT and LoF fields may be unavailable for mitochondrial transcripts'
  fi
}

check_step4() {
  log 'checking Step 4 (pilot QC/export)'
  require_positive_integer MAX_JOBS_STEP4 "${MAX_JOBS_STEP4:-1}"
  require_nonnegative_number LOW_COVERAGE_THRESHOLD "${LOW_COVERAGE_THRESHOLD:-200}"
  require_positive_integer LOW_COVERAGE_WINDOW "${LOW_COVERAGE_WINDOW:-10}"
  require_file "$PYTHON3_BIN"
  "$PYTHON3_BIN" -c 'import csv,json,statistics,sys; assert sys.version_info >= (3,7)'
}

for ((step=first; step<=last; step++)); do
  "check_step$step"
done
log 'PASS: static environment and configured resources are ready'

