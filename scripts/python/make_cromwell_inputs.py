#!/usr/bin/env python3
"""Create one MitoClock WDL input JSON and Cromwell options JSON."""
from __future__ import annotations

import argparse
import json
import pathlib


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument("--bam", required=True)
    p.add_argument("--bai", required=True)
    p.add_argument("--hg38-fasta", required=True)
    p.add_argument("--chrm-dir", required=True, type=pathlib.Path)
    p.add_argument("--inputs", required=True, type=pathlib.Path)
    p.add_argument("--options", required=True, type=pathlib.Path)
    p.add_argument("--final-output-dir", required=True)
    p.add_argument("--final-log-dir", required=True)
    a = p.parse_args()

    hg38 = pathlib.Path(a.hg38_fasta)
    hg38_dict = hg38.with_suffix(".dict")
    c = a.chrm_dir
    mt = c / "Homo_sapiens_assembly38.chrM.fasta"
    shifted = c / "Homo_sapiens_assembly38.chrM.shifted_by_8000_bases.fasta"
    d = {
        "MitochondriaPipeline.wgs_aligned_input_bam_or_cram": a.bam,
        "MitochondriaPipeline.wgs_aligned_input_bam_or_cram_index": a.bai,
        "MitochondriaPipeline.ref_fasta": str(hg38),
        "MitochondriaPipeline.ref_dict": str(hg38_dict),
        "MitochondriaPipeline.ref_fasta_index": str(hg38) + ".fai",
        "MitochondriaPipeline.mt_dict": str(mt.with_suffix(".dict")),
        "MitochondriaPipeline.mt_fasta": str(mt),
        "MitochondriaPipeline.mt_fasta_index": str(mt) + ".fai",
        "MitochondriaPipeline.mt_amb": str(mt) + ".amb",
        "MitochondriaPipeline.mt_ann": str(mt) + ".ann",
        "MitochondriaPipeline.mt_bwt": str(mt) + ".bwt",
        "MitochondriaPipeline.mt_pac": str(mt) + ".pac",
        "MitochondriaPipeline.mt_sa": str(mt) + ".sa",
        "MitochondriaPipeline.blacklisted_sites": str(c / "blacklist_sites.hg38.chrM.bed"),
        "MitochondriaPipeline.blacklisted_sites_index": str(c / "blacklist_sites.hg38.chrM.bed.idx"),
        "MitochondriaPipeline.mt_shifted_dict": str(shifted.with_suffix(".dict")),
        "MitochondriaPipeline.mt_shifted_fasta": str(shifted),
        "MitochondriaPipeline.mt_shifted_fasta_index": str(shifted) + ".fai",
        "MitochondriaPipeline.mt_shifted_amb": str(shifted) + ".amb",
        "MitochondriaPipeline.mt_shifted_ann": str(shifted) + ".ann",
        "MitochondriaPipeline.mt_shifted_bwt": str(shifted) + ".bwt",
        "MitochondriaPipeline.mt_shifted_pac": str(shifted) + ".pac",
        "MitochondriaPipeline.mt_shifted_sa": str(shifted) + ".sa",
        "MitochondriaPipeline.shift_back_chain": str(c / "ShiftBack.chain"),
        "MitochondriaPipeline.control_region_shifted_reference_interval_list": str(c / "control_region_shifted.chrM.interval_list"),
        "MitochondriaPipeline.non_control_region_interval_list": str(c / "non_control_region.chrM.interval_list"),
    }
    a.inputs.parent.mkdir(parents=True, exist_ok=True)
    a.options.parent.mkdir(parents=True, exist_ok=True)
    a.inputs.write_text(json.dumps(d, indent=2) + "\n", encoding="utf-8")
    opts = {
        "final_workflow_outputs_dir": a.final_output_dir,
        "use_relative_output_paths": False,
        "final_workflow_log_dir": a.final_log_dir,
    }
    a.options.write_text(json.dumps(opts, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()

