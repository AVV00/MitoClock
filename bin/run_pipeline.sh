#!/usr/bin/env bash
set -Eeuo pipefail
BIN_DIR=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
PROJECT_DIR=$(cd -- "$BIN_DIR/.." && pwd)

usage() {
  cat <<'EOF'
Usage:
  bash bin/run_pipeline.sh --config config/pipeline.env [--from 1] [--to 4]
  bash bin/run_pipeline.sh --config config/pipeline.env --step 2

The four custom steps are:
  1  FASTQ -> splice-aware STAR BAM
  2  BAM -> MitoClock WDL mtDNA calls
  3  VCF -> VEP/ClinVar/gnomAD annotation
  4  pilot QC + per-sample CSV/final export
EOF
}

config="$PROJECT_DIR/config/pipeline.env"
from=1
to=4
while (($#)); do
  case "$1" in
    --config) config=$2; shift 2 ;;
    --from) from=$2; shift 2 ;;
    --to) to=$2; shift 2 ;;
    --step) from=$2; to=$2; shift 2 ;;
    -h|--help) usage; exit 0 ;;
    *) printf 'Unknown option: %s\n' "$1" >&2; usage >&2; exit 2 ;;
  esac
done
[[ "$from" =~ ^[1-4]$ && "$to" =~ ^[1-4]$ && "$from" -le "$to" ]] || {
  printf 'Invalid step range: %s..%s\n' "$from" "$to" >&2
  exit 2
}

bash "$PROJECT_DIR/scripts/00_check_environment.sh" --config "$config" --step "$from-$to"
for ((step=from; step<=to; step++)); do
  case "$step" in
    1) script=01_star_align.sh ;;
    2) script=02_mitoclock_call.sh ;;
    3) script=03_vep_annotate.sh ;;
    4) script=04_pilot_qc_export.sh ;;
  esac
  printf '\n===== START STEP %s: %s =====\n' "$step" "$script"
  bash "$PROJECT_DIR/scripts/$script" --config "$config"
done
printf '\nAll requested steps completed.\n'

