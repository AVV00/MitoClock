#!/usr/bin/env python3
"""Create transparent per-sample variant tables and a pilot QC summary."""
from __future__ import annotations

import argparse
import csv
import gzip
import pathlib
import re
import statistics
import urllib.parse


CORE_FIELDS = [
    "sample_id", "variant_id", "annotation_index", "annotation_count",
    "chrom", "position", "ref", "alt", "variant_type", "vcf_id",
    "qual", "gatk_filter", "is_gatk_pass", "allele_filter_status",
    "genotype", "depth", "ref_count", "alt_count", "vaf_mutect2",
    "vaf_from_counts", "ref_forward", "ref_reverse", "alt_forward",
    "alt_reverse", "ref_f1r2", "alt_f1r2", "ref_f2r1", "alt_f2r1",
    "tlod", "mpos", "ref_median_base_quality", "alt_median_base_quality",
    "ref_median_mapping_quality", "alt_median_mapping_quality",
    "ref_median_fragment_length", "alt_median_fragment_length",
    "coverage_at_position",
]


def open_text(path):
    return gzip.open(path, "rt", encoding="utf-8") if str(path).endswith(".gz") else path.open("r", encoding="utf-8")


def clean(value):
    if value is None:
        return ""
    value = str(value).strip()
    return "" if value in {".", "NA"} else urllib.parse.unquote(value)


def parse_info(text):
    out = {}
    for item in text.split(";") if text and text != "." else []:
        if "=" in item:
            key, value = item.split("=", 1)
            out[key] = value
        else:
            out[item] = "TRUE"
    return out


def split_values(value):
    value = clean(value)
    return value.split(",") if value else []


def at(values, index):
    return clean(values[index]) if index < len(values) else ""


def classify_variant(ref, alt):
    if len(ref) == 1 and len(alt) == 1:
        return "SNV"
    if len(ref) < len(alt):
        return "INS"
    if len(ref) > len(alt):
        return "DEL"
    return "MNV"


def read_coverage(path):
    coverage = {}
    values = []
    with path.open("r", encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            chrom = clean(row.get("chrom"))
            pos = clean(row.get("pos"))
            value = float(row.get("coverage", 0))
            coverage[(chrom, pos)] = value
            values.append(value)
    if not values:
        raise SystemExit(f"coverage table is empty: {path}")
    return coverage, values


def read_haplocheck(path):
    with path.open("r", encoding="utf-8", newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    if not rows:
        raise SystemExit(f"HaploCheck table is empty: {path}")
    return {clean(k): clean(v) for k, v in rows[0].items()}


def parse_vcf(path, sample, coverage, haplo):
    csq_fields = []
    sample_name = ""
    rows = []
    record_count = pass_count = snv_count = indel_count = 0
    with open_text(path) as fh:
        for line in fh:
            line = line.rstrip("\r\n")
            if line.startswith("##INFO=<ID=CSQ"):
                match = re.search(r"Format: ([^\">]+)", line)
                if match:
                    csq_fields = match.group(1).split("|")
                continue
            if line.startswith("#CHROM"):
                header = line.split("\t")
                sample_name = header[9] if len(header) > 9 else ""
                continue
            if not line or line.startswith("#"):
                continue
            fields = line.split("\t")
            if len(fields) < 10:
                raise SystemExit(f"malformed VCF record: {line[:120]}")
            chrom, pos, vid, ref, alt, qual, filt, info_text, fmt_text, sample_text = fields[:10]
            if "," in alt:
                raise SystemExit(f"multiallelic record was not split: {chrom}:{pos} {alt}")
            record_count += 1
            pass_count += int(filt == "PASS")
            vtype = classify_variant(ref, alt)
            snv_count += int(vtype == "SNV")
            indel_count += int(vtype in {"INS", "DEL"})
            info = parse_info(info_text)
            fmt = dict(zip(fmt_text.split(":"), sample_text.split(":")))
            ad = split_values(fmt.get("AD"))
            f1r2 = split_values(fmt.get("F1R2"))
            f2r1 = split_values(fmt.get("F2R1"))
            sb = split_values(fmt.get("SB"))
            mbq = split_values(info.get("MBQ"))
            mmq = split_values(info.get("MMQ"))
            mfrl = split_values(info.get("MFRL"))
            ref_count, alt_count = at(ad, 0), at(ad, 1)
            try:
                denom = float(ref_count) + float(alt_count)
                vaf_counts = str(float(alt_count) / denom) if denom else ""
            except ValueError:
                vaf_counts = ""
            base = {
                "sample_id": sample,
                "variant_id": f"{chrom}:{pos}:{ref}>{alt}",
                "chrom": chrom, "position": pos, "ref": ref, "alt": alt,
                "variant_type": vtype, "vcf_id": clean(vid), "qual": clean(qual),
                "gatk_filter": filt, "is_gatk_pass": "TRUE" if filt == "PASS" else "FALSE",
                "allele_filter_status": clean(info.get("AS_FilterStatus")),
                "genotype": clean(fmt.get("GT")), "depth": clean(fmt.get("DP")),
                "ref_count": ref_count, "alt_count": alt_count,
                "vaf_mutect2": clean(fmt.get("AF")), "vaf_from_counts": vaf_counts,
                "ref_forward": at(sb, 0), "ref_reverse": at(sb, 1),
                "alt_forward": at(sb, 2), "alt_reverse": at(sb, 3),
                "ref_f1r2": at(f1r2, 0), "alt_f1r2": at(f1r2, 1),
                "ref_f2r1": at(f2r1, 0), "alt_f2r1": at(f2r1, 1),
                "tlod": clean(info.get("TLOD")), "mpos": clean(info.get("MPOS")),
                "ref_median_base_quality": at(mbq, 0), "alt_median_base_quality": at(mbq, 1),
                "ref_median_mapping_quality": at(mmq, 0), "alt_median_mapping_quality": at(mmq, 1),
                "ref_median_fragment_length": at(mfrl, 0), "alt_median_fragment_length": at(mfrl, 1),
                "coverage_at_position": str(coverage.get((chrom, pos), "")),
            }
            annotations = info.get("CSQ", "").split(",") if info.get("CSQ") else [""]
            base["annotation_count"] = str(len(annotations))
            for index, annotation in enumerate(annotations, 1):
                row = dict(base)
                row["annotation_index"] = str(index)
                values = annotation.split("|") if annotation else []
                for i, name in enumerate(csq_fields):
                    row["vep_" + name] = clean(values[i] if i < len(values) else "")
                for name, value in haplo.items():
                    row["haplocheck_" + name] = value
                rows.append(row)
    if not csq_fields:
        raise SystemExit(f"VCF lacks a parseable CSQ header: {path}")
    if sample_name and sample_name != sample:
        raise SystemExit(f"VCF sample is {sample_name}, expected {sample}")
    stats = {
        "VCF_records": record_count,
        "VCF_PASS_records": pass_count,
        "SNV_records": snv_count,
        "INDEL_records": indel_count,
        "Annotation_rows": len(rows),
    }
    return rows, csq_fields, list(haplo.keys()), stats


def write_csv(path, rows, fields):
    with path.open("w", encoding="utf-8-sig", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fields, extrasaction="ignore", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--sample", required=True)
    p.add_argument("--vcf", required=True, type=pathlib.Path)
    p.add_argument("--coverage", required=True, type=pathlib.Path)
    p.add_argument("--haplocheck", required=True, type=pathlib.Path)
    p.add_argument("--output-dir", required=True, type=pathlib.Path)
    p.add_argument("--coverage-threshold", type=float, default=200)
    p.add_argument("--window", type=int, default=10)
    a = p.parse_args()
    a.output_dir.mkdir(parents=True, exist_ok=True)
    coverage, cov_values = read_coverage(a.coverage)
    haplo = read_haplocheck(a.haplocheck)
    rows, csq_fields, haplo_fields, stats = parse_vcf(a.vcf, a.sample, coverage, haplo)
    fields = CORE_FIELDS + ["vep_" + x for x in csq_fields] + ["haplocheck_" + x for x in haplo_fields]
    all_csv = a.output_dir / f"{a.sample}.mitoclock_variants.csv"
    pass_csv = a.output_dir / f"{a.sample}.gatk_pass_variants.csv"
    write_csv(all_csv, rows, fields)
    write_csv(pass_csv, [row for row in rows if row["is_gatk_pass"] == "TRUE"], fields)

    low = sum(value < a.coverage_threshold for value in cov_values)
    windows = [cov_values[i:i + a.window] for i in range(0, len(cov_values) - a.window + 1)]
    low_windows = sum(statistics.median(x) < a.coverage_threshold for x in windows)
    metrics = {
        "SampleID": a.sample,
        **stats,
        "Coverage_rows": len(cov_values),
        "Mean_coverage": statistics.fmean(cov_values),
        "Median_coverage": statistics.median(cov_values),
        f"Positions_coverage_lt{a.coverage_threshold:g}": low,
        f"Proportion_coverage_lt{a.coverage_threshold:g}": low / len(cov_values),
        f"Rolling_median_{a.window}bp_windows_lt{a.coverage_threshold:g}": low_windows,
        "HaploCheck_contamination": haplo.get("Contamination", ""),
        "HaploCheck_major_haplogroup": haplo.get("HgMajor", ""),
        "Execution_status": "Succeeded",
        "Sample_filter_status": "NOT_EVALUATED",
        "Interpretation": "pilot_qc_only_not_official_cohort_filtering",
    }
    qc = a.output_dir / f"{a.sample}.step4_pilot_qc.tsv"
    with qc.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
        writer.writerow(["Metric", "Value"])
        writer.writerows(metrics.items())


if __name__ == "__main__":
    main()

