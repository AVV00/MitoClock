#!/usr/bin/env python3
"""Copy the upstream WDL to a runtime directory and apply documented local fixes."""
from __future__ import annotations

import argparse
import pathlib
import shutil
import sys


def main() -> int:
    p = argparse.ArgumentParser()
    p.add_argument("--source", required=True, type=pathlib.Path)
    p.add_argument("--output", required=True, type=pathlib.Path)
    p.add_argument("--picard", required=True)
    p.add_argument("--haplocheck", required=True)
    a = p.parse_args()

    if not (a.source / "MitochondriaPipeline.wdl").is_file():
        raise SystemExit(f"missing upstream WDL: {a.source}")
    a.output.mkdir(parents=True, exist_ok=True)
    for src in a.source.glob("*.wdl"):
        shutil.copy2(src, a.output / src.name)

    changes = []
    for wdl in sorted(a.output.glob("*.wdl")):
        text = wdl.read_text(encoding="utf-8")
        original = text
        text = text.replace("/path_to/picard.jar", a.picard)
        text = text.replace("/path_to/haplocheckCLI.jar", a.haplocheck)
        text = text.replace(
            f"java -jar -XX:ActiveProcessorCount=1 -XX:ConcGCThreads=1 {a.picard}",
            f"java -XX:ActiveProcessorCount=1 -XX:ConcGCThreads=1 -jar {a.picard}",
        )
        text = text.replace(
            'File split_vcf_index = "~{output_vcf}"',
            'File split_vcf_index = "~{output_vcf_index}"',
        )
        if text != original:
            wdl.write_text(text, encoding="utf-8")
            changes.append(wdl.name)
        if "/path_to" in text:
            raise SystemExit(f"unconfigured /path_to remains in {wdl}")

    configured_text = "\n".join(
        wdl.read_text(encoding="utf-8") for wdl in sorted(a.output.glob("*.wdl"))
    )
    if a.picard not in configured_text:
        raise SystemExit(
            "runtime WDL does not contain the configured Picard path; "
            "use a clean pinned upstream checkout or restore its placeholders"
        )
    if a.haplocheck not in configured_text:
        raise SystemExit(
            "runtime WDL does not contain the configured HaploCheck path; "
            "use a clean pinned upstream checkout or restore its placeholders"
        )

    main_wdl = (a.output / "MitochondriaPipeline.wdl").read_text(encoding="utf-8")
    if 'File split_vcf_index = "~{output_vcf}"' in main_wdl:
        raise SystemExit("known split_vcf_index bug was not fixed")
    if "java -jar -XX:ActiveProcessorCount" in main_wdl:
        raise SystemExit("known Picard JVM argument-order bug was not fixed")

    notice = a.output / "PATCHES_APPLIED.txt"
    notice.write_text(
        "Runtime copy generated from: " + str(a.source) + "\n"
        "Configured Picard/HaploCheck paths.\n"
        "Fixed Picard JVM argument order.\n"
        "Fixed SplitMultiAllelicSites split_vcf_index output.\n"
        "Changed WDL files: " + ", ".join(changes) + "\n",
        encoding="utf-8",
    )
    print(a.output / "MitochondriaPipeline.wdl")
    return 0


if __name__ == "__main__":
    sys.exit(main())

