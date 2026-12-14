#!/usr/bin/env python3
"""Flatten declared Cromwell outputs into stable, per-sample filenames."""
from __future__ import annotations

import argparse
import csv
import json
import pathlib
import shutil


OUTPUTS = {
    "subset_bam": "{s}.chrM.subset.bam",
    "subset_bai": "{s}.chrM.subset.bam.bai",
    "mt_aligned_bam": "{s}.mt.realigned.bam",
    "mt_aligned_bai": "{s}.mt.realigned.bam.bai",
    "out_vcf": "{s}.filtered.vcf",
    "out_vcf_index": "{s}.filtered.vcf.idx",
    "split_vcf": "{s}.original.vcf",
    "split_vcf_index": "{s}.original.vcf.idx",
    "split_vcf_consensus": "{s}.consensus.vcf",
    "split_vcf_consensus_index": "{s}.consensus.vcf.idx",
    "base_level_coverage_metrics": "{s}.per_base_coverage.tsv",
    "duplicate_metrics": "{s}.duplicate_metrics.txt",
}
HAPLO_HEADER = (
    "SampleID\tContamination\tSampleHomoplasmies\tSampleHeteroplasmies\t"
    "SampleMeanCoverage\tHgMajor\tHgQualityMajor\tHgMinor\tHgQualityMinor\t"
    "HomoplasmiesMajor\tHomoplasmiesMinor\tHeteroplasmiesMajor\t"
    "HeteroplasmiesMinor\tMeanHetLevelMajor\tMeanHetLevelMinor\tHG_Distance\tClusters"
)


def output_value(outputs: dict, short_name: str):
    exact = f"MitochondriaPipeline.{short_name}"
    if exact in outputs:
        return outputs[exact]
    hits = [v for k, v in outputs.items() if k.endswith("." + short_name)]
    if len(hits) == 1:
        return hits[0]
    return None


def copy_declared(value, dst: pathlib.Path, required: bool = True) -> None:
    if value is None:
        if required:
            raise SystemExit(f"declared output missing in metadata: {dst.name}")
        return
    src = pathlib.Path(value)
    if not src.is_file() or src.stat().st_size == 0:
        raise SystemExit(f"declared output is missing or empty: {src}")
    shutil.copy2(src, dst)


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument("--metadata", required=True, type=pathlib.Path)
    p.add_argument("--sample", required=True)
    p.add_argument("--output", required=True, type=pathlib.Path)
    a = p.parse_args()
    meta = json.loads(a.metadata.read_text(encoding="utf-8"))
    if meta.get("status") != "Succeeded":
        raise SystemExit(f"workflow status is {meta.get('status')!r}, not Succeeded")
    outputs = meta.get("outputs") or {}
    a.output.mkdir(parents=True, exist_ok=True)
    for key, name in OUTPUTS.items():
        copy_declared(output_value(outputs, key), a.output / name.format(s=a.sample))

    contam_path = output_value(outputs, "contamination_metrics")
    if contam_path:
        lines = pathlib.Path(contam_path).read_text(encoding="utf-8").strip().splitlines()
        if lines and not lines[0].startswith("SampleID"):
            lines.insert(0, HAPLO_HEADER)
        (a.output / f"{a.sample}.haplocheck.tsv").write_text("\n".join(lines) + "\n", encoding="utf-8")
    else:
        raise SystemExit("contamination_metrics missing from metadata")

    summary = a.output / f"{a.sample}.calling_summary.tsv"
    with summary.open("w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["SampleID", "Status", "MajorHaplogroup", "Contamination"])
        w.writerow([
            a.sample,
            meta["status"],
            output_value(outputs, "major_haplogroup") or "",
            output_value(outputs, "contamination") if output_value(outputs, "contamination") is not None else "",
        ])


if __name__ == "__main__":
    main()

