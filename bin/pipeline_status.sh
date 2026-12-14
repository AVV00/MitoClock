#!/usr/bin/env bash
set -Eeuo pipefail
BIN_DIR=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
PROJECT_DIR=$(cd -- "$BIN_DIR/.." && pwd)
# shellcheck source=../scripts/lib/common.sh
source "$PROJECT_DIR/scripts/lib/common.sh"
config="$PROJECT_DIR/config/pipeline.env"
[[ ${1:-} == --config ]] && { config=$2; shift 2; }
load_config "$config"
load_samples
require_cmd samtools
require_cmd bcftools

files_nonempty() {
  local f
  for f in "$@"; do [[ -s "$f" ]] || return 1; done
}

printf '%-18s %-9s %-9s %-9s %-9s\n' SAMPLE STEP1 STEP2 STEP3 STEP4
for s in "${SAMPLES[@]}"; do
  a=WAIT; b=WAIT; c=WAIT; d=WAIT
  bam=$(sample_bam "$s"); bai=$(sample_bai "$s")
  step2="$DATA_ROOT/$s/step2_mitoclock"; r2="$step2/results"
  step3="$DATA_ROOT/$s/step3_mitoclock_annotation"; r3="$step3/results"
  step4="$DATA_ROOT/$s/step4_mitoclock_qc_export"; r4="$step4/results"

  if files_nonempty "$bam" "$bai" && samtools quickcheck -q "$bam" && samtools idxstats "$bam" >/dev/null 2>&1; then
    a=DONE
  elif [[ -f "$DATA_ROOT/$s/step1_star_grch38/SUCCESS" || -e "$bam" || -e "$bai" ]]; then
    a=BROKEN
  fi

  if files_nonempty \
      "$r2/$s.original.vcf" "$r2/$s.original.vcf.idx" \
      "$r2/$s.consensus.vcf" "$r2/$s.consensus.vcf.idx" \
      "$r2/$s.per_base_coverage.tsv" "$r2/$s.haplocheck.tsv" \
      "$r2/$s.calling_summary.tsv" "$r2/$s.mt.realigned.bam" "$r2/$s.mt.realigned.bam.bai" \
      && bcftools view -h "$r2/$s.original.vcf" >/dev/null 2>&1 \
      && bcftools view -h "$r2/$s.consensus.vcf" >/dev/null 2>&1 \
      && samtools quickcheck -q "$r2/$s.mt.realigned.bam"; then
    b=DONE
  elif [[ -f "$step2/SUCCESS" ]]; then b=BROKEN; fi

  if files_nonempty \
      "$r3/$s.annotated_mutations.vcf" "$r3/$s.annotated_mutations.vcf.gz" \
      "$r3/$s.annotated_mutations.vcf.gz.tbi" "$r3/$s.annotation_summary.tsv" \
      && bcftools view -h "$r3/$s.annotated_mutations.vcf.gz" >/dev/null 2>&1; then
    c=DONE
  elif [[ -f "$step3/SUCCESS" ]]; then c=BROKEN; fi

  if files_nonempty \
      "$r4/$s.mitoclock_variants.csv" "$r4/$s.gatk_pass_variants.csv" \
      "$r4/$s.step4_pilot_qc.tsv"; then
    d=DONE
  elif [[ -f "$step4/SUCCESS" ]]; then d=BROKEN; fi

  printf '%-18s %-9s %-9s %-9s %-9s\n' "$s" "$a" "$b" "$c" "$d"
done

