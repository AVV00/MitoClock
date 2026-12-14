#!/usr/bin/env bash
set -Eeuo pipefail

COMMON_DIR=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
PROJECT_DIR=$(cd -- "$COMMON_DIR/../.." && pwd)

timestamp() { date '+%Y-%m-%dT%H:%M:%S%z'; }
log() { printf '[%s] %s\n' "$(timestamp)" "$*"; }
die() { printf '[%s] ERROR: %s\n' "$(timestamp)" "$*" >&2; exit 1; }

require_cmd() {
  command -v "$1" >/dev/null 2>&1 || die "missing command: $1"
}

require_file() {
  [[ -r "$1" && -s "$1" ]] || die "missing or empty file: $1"
}

require_dir() {
  [[ -d "$1" ]] || die "missing directory: $1"
}

require_positive_integer() {
  local name=$1 value=$2
  [[ "$value" =~ ^[1-9][0-9]*$ ]] || die "$name must be a positive integer; found: $value"
}

require_nonnegative_number() {
  local name=$1 value=$2
  [[ "$value" =~ ^[0-9]+([.][0-9]+)?$ ]] || die "$name must be a non-negative number; found: $value"
}

require_memory_value() {
  local name=$1 value=$2
  [[ "$value" =~ ^[1-9][0-9]*([KkMmGgTtPp])?$ ]] || \
    die "$name must be a positive samtools memory value such as 1G; found: $value"
}

load_config() {
  local config=${1:-$PROJECT_DIR/config/pipeline.env}
  [[ -r "$config" ]] || die "configuration not found: $config (copy config/pipeline.env.example first)"
  CONFIG_FILE=$(cd -- "$(dirname -- "$config")" && pwd)/$(basename -- "$config")
  export CONFIG_FILE PROJECT_DIR

  # shellcheck disable=SC1090
  set -a
  source "$CONFIG_FILE"
  set +a

  : "${DATA_ROOT:?set DATA_ROOT in $CONFIG_FILE}"
  : "${SAMPLE_FILE:?set SAMPLE_FILE in $CONFIG_FILE}"
  : "${WORK_ROOT:?set WORK_ROOT in $CONFIG_FILE}"
  : "${TMP_ROOT:?set TMP_ROOT in $CONFIG_FILE}"
  : "${FINAL_ROOT:?set FINAL_ROOT in $CONFIG_FILE}"
  : "${BIOINFO_ACTIVATE:?set BIOINFO_ACTIVATE in $CONFIG_FILE}"
  : "${BIOINFO_ENV:?set BIOINFO_ENV in $CONFIG_FILE}"
  : "${USER_BIN:?set USER_BIN in $CONFIG_FILE}"

  require_file "$BIOINFO_ACTIVATE"
  PS1=${PS1-}
  # shellcheck disable=SC1090
  source "$BIOINFO_ACTIVATE" "$BIOINFO_ENV"
  export PATH="$USER_BIN:$PATH"
  [[ -n ${R_LIBS_USER:-} ]] && export R_LIBS_USER
  hash -r
}

load_samples() {
  require_file "$SAMPLE_FILE"
  mapfile -t SAMPLES < <(awk 'NF && $1 !~ /^#/ {print $1}' "$SAMPLE_FILE")
  ((${#SAMPLES[@]} > 0)) || die "sample file is empty: $SAMPLE_FILE"

  local s
  declare -A seen=()
  for s in "${SAMPLES[@]}"; do
    [[ "$s" =~ ^[A-Za-z0-9][A-Za-z0-9._-]*$ ]] || die "unsafe sample ID: $s"
    [[ -z ${seen[$s]+x} ]] || die "duplicate sample ID: $s"
    seen[$s]=1
  done
}

sample_fastq_1() { printf '%s/%s/%s_1.fastq.gz\n' "$DATA_ROOT" "$1" "$1"; }
sample_fastq_2() { printf '%s/%s/%s_2.fastq.gz\n' "$DATA_ROOT" "$1" "$1"; }
sample_bam() { printf '%s/%s/%s.GRCh38.star.sorted.bam\n' "$DATA_ROOT" "$1" "$1"; }
sample_bai() { printf '%s/%s/%s.GRCh38.star.sorted.bam.bai\n' "$DATA_ROOT" "$1" "$1"; }

acquire_lock() {
  local lock=$1 owner stamp stale
  mkdir -p -- "$(dirname -- "$lock")"
  while ! mkdir -- "$lock" 2>/dev/null; do
    owner=$(cat "$lock/pid" 2>/dev/null || true)
    if [[ "$owner" =~ ^[0-9]+$ ]] && kill -0 "$owner" 2>/dev/null; then
      die "another process holds lock: $lock (PID=$owner)"
    fi
    stamp=$(date +%Y%m%d_%H%M%S)
    stale="${lock}.stale.${stamp}.${BASHPID:-$$}"
    if mv -- "$lock" "$stale" 2>/dev/null; then
      log "archived stale lock: $stale"
    fi
  done
  printf '%s\n' "${BASHPID:-$$}" >"$lock/pid"
}

release_lock() {
  local lock=$1
  [[ -d "$lock" ]] && rm -f -- "$lock/pid" && rmdir -- "$lock" 2>/dev/null || true
}

run_in_batches() {
  local fn=$1 max_jobs=$2
  shift 2
  require_positive_integer max_jobs "$max_jobs"
  local item failure=0 i
  local -a pids=() names=()
  for item in "$@"; do
    "$fn" "$item" &
    pids+=("$!")
    names+=("$item")
    if ((${#pids[@]} >= max_jobs)); then
      for i in "${!pids[@]}"; do
        wait "${pids[$i]}" || { printf 'FAILED: %s\n' "${names[$i]}" >&2; failure=1; }
      done
      pids=()
      names=()
    fi
  done
  for i in "${!pids[@]}"; do
    wait "${pids[$i]}" || { printf 'FAILED: %s\n' "${names[$i]}" >&2; failure=1; }
  done
  return "$failure"
}

