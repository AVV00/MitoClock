#!/usr/bin/env bash
set -Eeuo pipefail
SCRIPT_DIR=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
PROJECT_DIR=$(cd -- "$SCRIPT_DIR/.." && pwd)
# shellcheck source=../scripts/lib/common.sh
source "$PROJECT_DIR/scripts/lib/common.sh"
config="$PROJECT_DIR/config/pipeline.env"
[[ ${1:-} == --config ]] && { config=$2; shift 2; }
(($# == 0)) || die "unexpected arguments: $*"
load_config "$config"
load_samples
require_cmd samtools
out="$FINAL_ROOT/rna_mt_mapped_read_fraction.tsv"
mkdir -p -- "$FINAL_ROOT"
printf 'SampleID\tchrM_mapped_reads\tother_mapped_reads\tRNA_mt_mapped_read_fraction\n' >"$out"
for s in "${SAMPLES[@]}"; do
  bam=$(sample_bam "$s")
  require_file "$bam"
  samtools idxstats "$bam" | awk -v sample="$s" 'BEGIN{OFS="\t"}
    $1=="chrM"{mt+=$3}
    $1!="chrM" && $1!="*"{other+=$3}
    END{total=mt+other; print sample,mt,other,(total?mt/total:0)}' >>"$out"
done
log "RNA mitochondrial mapped-read fractions written to $out"

