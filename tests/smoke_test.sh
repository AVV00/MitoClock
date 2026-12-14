#!/usr/bin/env bash
set -Eeuo pipefail
TEST_DIR=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
PROJECT_DIR=$(cd -- "$TEST_DIR/.." && pwd)
PYTHON=${PYTHON:-python3}
TEST_TMP=$(mktemp -d)
trap 'rm -rf -- "$TEST_TMP"' EXIT

echo '===== Bash syntax ====='
while IFS= read -r -d '' script; do
  bash -n "$script"
  echo "PASS  ${script#$PROJECT_DIR/}"
done < <(find "$PROJECT_DIR/bin" "$PROJECT_DIR/scripts" "$PROJECT_DIR/extras" -type f -name '*.sh' -print0)

echo '===== Python syntax ====='
while IFS= read -r -d '' script; do
  "$PYTHON" - "$script" <<'PY'
import pathlib
import sys

path = pathlib.Path(sys.argv[1])
compile(path.read_text(encoding="utf-8"), str(path), "exec")
PY
  echo "PASS  ${script#$PROJECT_DIR/}"
done < <(find "$PROJECT_DIR/scripts/python" -type f -name '*.py' -print0)

echo '===== Stale-lock recovery ====='
lock="$TEST_TMP/stale.lock"
mkdir -p "$lock"
printf '%s\n' 99999999 >"$lock/pid"
# shellcheck source=../scripts/lib/common.sh
source "$PROJECT_DIR/scripts/lib/common.sh"
acquire_lock "$lock"
[[ $(cat "$lock/pid") == "${BASHPID:-$$}" ]]
[[ -n $(find "$TEST_TMP" -maxdepth 1 -type d -name 'stale.lock.stale.*' -print -quit) ]]
release_lock "$lock"
echo 'PASS  stale lock archived and replaced'

echo '===== Repository privacy guard ====='
grep -qxF 'config/pipeline.env' "$PROJECT_DIR/.gitignore"
if git -C "$PROJECT_DIR" check-ignore -q config/pipeline.env 2>/dev/null; then
  echo 'PASS  private config is ignored'
else
  echo 'PASS  .gitignore contains private config rule (repository may not be initialized yet)'
fi

echo '===== Optional upstream WDL patch test ====='
if [[ -n ${MITOCLOCK_WDL_SOURCE_FOR_TEST:-} ]]; then
  tmp="$TEST_TMP/wdl-test"
  mkdir -p "$tmp"
  "$PYTHON" "$PROJECT_DIR/scripts/python/prepare_wdl.py" \
    --source "$MITOCLOCK_WDL_SOURCE_FOR_TEST" --output "$tmp/wdl" \
    --picard /test/picard.jar --haplocheck /test/haplocheckCLI.jar >/dev/null
  grep -R '/path_to' "$tmp/wdl"/*.wdl && exit 1 || true
  echo 'PASS  upstream WDL runtime patching'
else
  echo 'SKIP  set MITOCLOCK_WDL_SOURCE_FOR_TEST to test an upstream checkout'
fi

echo '===== Cromwell output collector ====='
collector="$TEST_TMP/collector"
mkdir -p "$collector/source" "$collector/output"
"$PYTHON" - "$collector" <<'PY'
import json
import pathlib
import sys

root = pathlib.Path(sys.argv[1])
keys = [
    "subset_bam", "subset_bai", "mt_aligned_bam", "mt_aligned_bai",
    "out_vcf", "out_vcf_index", "split_vcf", "split_vcf_index",
    "split_vcf_consensus", "split_vcf_consensus_index",
    "base_level_coverage_metrics", "duplicate_metrics",
]
outputs = {}
for key in keys:
    path = root / "source" / key
    path.write_text(f"test {key}\n", encoding="utf-8")
    outputs[f"MitochondriaPipeline.{key}"] = str(path)
haplo = root / "source" / "haplocheck.tsv"
haplo.write_text("SAMPLE\tNO\t1\t2\t100\tH1\t1\tH1\t1\t1\t1\t0\t0\t0\t0\t0\t0\n", encoding="utf-8")
outputs["MitochondriaPipeline.contamination_metrics"] = str(haplo)
outputs["MitochondriaPipeline.major_haplogroup"] = "H1"
outputs["MitochondriaPipeline.contamination"] = "0.0"
(root / "metadata.json").write_text(
    json.dumps({"status": "Succeeded", "outputs": outputs}), encoding="utf-8"
)
PY
"$PYTHON" "$PROJECT_DIR/scripts/python/collect_cromwell_outputs.py" \
  --metadata "$collector/metadata.json" --sample TEST_SAMPLE --output "$collector/output"
for expected in \
  TEST_SAMPLE.original.vcf TEST_SAMPLE.original.vcf.idx \
  TEST_SAMPLE.consensus.vcf TEST_SAMPLE.consensus.vcf.idx \
  TEST_SAMPLE.mt.realigned.bam TEST_SAMPLE.mt.realigned.bam.bai \
  TEST_SAMPLE.per_base_coverage.tsv TEST_SAMPLE.haplocheck.tsv \
  TEST_SAMPLE.calling_summary.tsv; do
  [[ -s "$collector/output/$expected" ]]
done
grep -q '^SampleID' "$collector/output/TEST_SAMPLE.haplocheck.tsv"
grep -q $'^TEST_SAMPLE\tSucceeded\tH1\t0.0$' "$collector/output/TEST_SAMPLE.calling_summary.tsv"
echo 'PASS  declared outputs flattened to stable filenames'

echo '===== PASS: static smoke test complete ====='

