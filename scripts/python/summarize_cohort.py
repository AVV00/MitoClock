#!/usr/bin/env python3
from __future__ import annotations
import argparse
import csv
import pathlib

p = argparse.ArgumentParser()
p.add_argument("--final-root", required=True, type=pathlib.Path)
p.add_argument("--output", required=True, type=pathlib.Path)
a = p.parse_args()
rows = []
for qc in sorted(a.final_root.glob("*/*.step4_pilot_qc.tsv")):
    with qc.open("r", encoding="utf-8", newline="") as fh:
        metrics = {row["Metric"]: row["Value"] for row in csv.DictReader(fh, delimiter="\t")}
    rows.append(metrics)
if not rows:
    raise SystemExit(f"no Step4 QC files found under {a.final_root}")
fields = []
for row in rows:
    for key in row:
        if key not in fields:
            fields.append(key)
a.output.parent.mkdir(parents=True, exist_ok=True)
with a.output.open("w", encoding="utf-8-sig", newline="") as fh:
    writer = csv.DictWriter(fh, fieldnames=fields, lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)

