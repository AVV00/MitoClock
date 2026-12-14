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
require_cmd STAR
require_cmd samtools
require_cmd zcat

MAX_JOBS_STEP1=${MAX_JOBS_STEP1:-1}
STAR_THREADS=${STAR_THREADS:-1}
SORT_THREADS=${SORT_THREADS:-1}
SORT_MEM=${SORT_MEM:-1G}
STAR_TWO_PASS=${STAR_TWO_PASS:-1}
RG_LIBRARY=${RG_LIBRARY:-library}
RG_PLATFORM=${RG_PLATFORM:-ILLUMINA}
require_positive_integer MAX_JOBS_STEP1 "$MAX_JOBS_STEP1"
require_positive_integer STAR_THREADS "$STAR_THREADS"
require_positive_integer SORT_THREADS "$SORT_THREADS"
require_memory_value SORT_MEM "$SORT_MEM"
[[ "$STAR_TWO_PASS" == 0 || "$STAR_TWO_PASS" == 1 ]] || die "STAR_TWO_PASS must be 0 or 1"
require_dir "$STAR_INDEX"
mkdir -p -- "$TMP_ROOT/step1_star"

validate_star_bam() {
  local bam=$1 bai=$2 sample=$3 header
  [[ -s "$bam" && -s "$bai" ]] || return 1
  samtools quickcheck -q "$bam" || return 1
  header=$(samtools view -H "$bam") || return 1
  awk -F '\t' -v sample="$sample" '
    $1=="@HD" {for(i=2;i<=NF;i++) if($i=="SO:coordinate") sorted=1}
    $1=="@SQ" {for(i=2;i<=NF;i++) if($i=="SN:chrM") chrm=1}
    $1=="@RG" {for(i=2;i<=NF;i++) if($i=="SM:" sample) rg=1}
    END {exit !(sorted && chrm && rg)}
  ' <<<"$header" || return 1
  samtools idxstats "$bam" >/dev/null 2>&1 || return 1
}

run_step1_sample() (
  set -Eeuo pipefail
  local s=$1 sample_dir r1 r2 out bai step_dir log_dir lock work prefix unsorted sorted stamp
  sample_dir="$DATA_ROOT/$s"
  r1=$(sample_fastq_1 "$s")
  r2=$(sample_fastq_2 "$s")
  out=$(sample_bam "$s")
  bai=$(sample_bai "$s")
  step_dir="$sample_dir/step1_star_grch38"
  log_dir="$step_dir/logs"
  lock="$step_dir/.lock"
  mkdir -p -- "$log_dir"
  acquire_lock "$lock"
  trap 'release_lock "$lock"' EXIT

  require_file "$r1"
  require_file "$r2"
  if [[ -s "$out" ]] && samtools quickcheck -q "$out"; then
    [[ -s "$bai" ]] || samtools index -@ "$SORT_THREADS" "$out" || true
  fi
  if validate_star_bam "$out" "$bai" "$s"; then
    samtools flagstat "$out" >"$step_dir/$s.flagstat.txt"
    samtools idxstats "$out" >"$step_dir/$s.idxstats.txt"
    date -Is >"$step_dir/SUCCESS"
    log "$s Step 1 already complete; skipped"
    exit 0
  fi

  rm -f -- "$step_dir/SUCCESS"
  if [[ -e "$out" || -e "$bai" ]]; then
    stamp=$(date +%Y%m%d_%H%M%S)
    mkdir -p -- "$step_dir/archive/$stamp"
    [[ -e "$out" ]] && mv -- "$out" "$step_dir/archive/$stamp/"
    [[ -e "$bai" ]] && mv -- "$bai" "$step_dir/archive/$stamp/"
  fi

  work=$(mktemp -d -p "$TMP_ROOT/step1_star" "$s.XXXXXX")
  prefix="$work/$s."
  unsorted="${prefix}Aligned.out.bam"
  sorted="$work/$s.sorted.bam"
  twopass=()
  [[ "$STAR_TWO_PASS" == 1 ]] && twopass=(--twopassMode Basic)

  log "$s STAR started in $work"
  STAR \
    --runThreadN "$STAR_THREADS" \
    --genomeDir "$STAR_INDEX" \
    --genomeLoad NoSharedMemory \
    "${twopass[@]}" \
    --readFilesIn "$r1" "$r2" \
    --readFilesCommand zcat \
    --outFileNamePrefix "$prefix" \
    --outSAMtype BAM Unsorted \
    --outSAMmapqUnique 255 \
    --outFilterType BySJout \
    --outFilterMultimapNmax 20 \
    --alignSJoverhangMin 8 \
    --alignSJDBoverhangMin 1 \
    --outFilterMismatchNmax 999 \
    --outFilterMismatchNoverLmax 0.1 \
    --alignIntronMin 20 \
    --alignIntronMax 1000000 \
    --alignMatesGapMax 1000000 \
    --outFilterScoreMinOverLread 0.33 \
    --outFilterMatchNminOverLread 0.33 \
    --outSAMstrandField intronMotif \
    --alignSoftClipAtReferenceEnds Yes \
    --outSAMunmapped Within KeepPairs \
    --outSAMattributes NH HI AS nM NM MD \
    --outSAMattrRGline "ID:$s" "SM:$s" "LB:$RG_LIBRARY" "PL:$RG_PLATFORM" "PU:$s" \
    >"$log_dir/$s.star.stdout.log" 2>"$log_dir/$s.star.stderr.log"

  require_file "$unsorted"
  samtools quickcheck -q "$unsorted"
  samtools sort -@ "$SORT_THREADS" -m "$SORT_MEM" -T "$work/$s.sorttmp" -o "$sorted" "$unsorted"
  samtools quickcheck -q "$sorted"
  samtools view -H "$sorted" | awk -F '\t' '$1=="@SQ"{for(i=2;i<=NF;i++)if($i=="SN:chrM")ok=1} END{exit !ok}'
  mv -- "$sorted" "$out"
  samtools index -@ "$SORT_THREADS" "$out"
  validate_star_bam "$out" "$bai" "$s" || die "$s final BAM failed validation"
  samtools flagstat "$out" >"$step_dir/$s.flagstat.txt"
  samtools idxstats "$out" >"$step_dir/$s.idxstats.txt"
  for f in Log.out Log.progress.out Log.final.out SJ.out.tab; do
    [[ -f "${prefix}${f}" ]] && cp -p -- "${prefix}${f}" "$log_dir/$s.$f"
  done
  date -Is >"$step_dir/SUCCESS"

  case "$work" in
    "$TMP_ROOT/step1_star/$s."*) rm -rf -- "$work" ;;
    *) die "refusing to remove unexpected temporary directory: $work" ;;
  esac
  log "$s Step 1 complete: $out"
)

if ! run_in_batches run_step1_sample "$MAX_JOBS_STEP1" "${SAMPLES[@]}"; then
  die 'one or more Step 1 samples failed; inspect per-sample logs'
fi
log "Step 1 complete for ${#SAMPLES[@]} samples"

