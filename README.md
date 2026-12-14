# Portable MitoClock RNA mtDNA Pipeline

A path-configured, per-sample RNA mitochondrial variant workflow built around
the upstream [xlilab/mitoclock](https://github.com/xlilab/mitoclock) WDL.
After installation, normal use requires editing only:

1. `config/pipeline.env` — tools, references, data and output paths;
2. `config/samples.txt` — one sample ID per line.

The scripts never modify the original MitoClock checkout. A configured WDL copy
is created under `WORK_ROOT` at run time.

## What the four steps mean

| This project | Input → output | Relation to upstream MitoClock |
|---|---|---|
| Step 1 | paired FASTQ → coordinate-sorted GRCh38 STAR BAM/BAI | custom splice-aware RNA alignment; upstream starts from an existing BAM |
| Step 2 | BAM/BAI → original/consensus mt VCF, chrM BAM, coverage and HaploCheck | wraps upstream `01_variant_calling` WDL |
| Step 3 | original VCF → VEP 101 + ClinVar + gnomAD annotated VCF | per-sample adaptation of upstream `02_varaint_annotation` |
| Step 4 | annotated VCF + coverage + HaploCheck → QC tables and CSV exports | custom **pilot QC/export**, not upstream cohort-level formal filtering |

`FILTER=PASS` in the exported CSV means the GATK/MitoClock caller passed that
record. It does **not** mean the variant passed the paper's later cohort-level
coverage, contamination, NUMT, strand-bias, beta-binomial and multiple-testing
filters. See [docs/OFFICIAL_MAPPING.md](docs/OFFICIAL_MAPPING.md).

## Required layout

For each ID in `config/samples.txt`, Step 1 expects:

```text
DATA_ROOT/
└── SAMPLE_ID/
    ├── SAMPLE_ID_1.fastq.gz
    └── SAMPLE_ID_2.fastq.gz
```

The upstream MitoClock checkout must already exist, for example:

```text
/path/to/dataset/mitoclock-main
```

The wrappers use the WDL files from that directory but do not call the upstream
GTEx-specific launch scripts.

## Configure once

```bash
cp config/pipeline.env.example config/pipeline.env
nano config/pipeline.env
nano config/samples.txt
```

Set the `bioinfo` activation script, user command directory, VEP resource root
and optional R library in the same config file. `HG38_FASTA` must point to the
**full** GRCh38 FASTA used by the WDL, not the chrM-only FASTA; its `.fai` and
matching Picard `.dict` must be present. `CHRM_DIR` separately points to the
21-file original/shifted chrM resource bundle.

The real `config/pipeline.env` is ignored by Git so private server paths are not
published. `pipeline.env.example` is the public template.

## Preflight

Run the preflight before a large batch:

```bash
bash bin/check_pipeline.sh --config config/pipeline.env --step 1-4
```

It checks the environment, all configured tools, bcftools 1.12, the full and
shifted chrM references, VEP cache/custom databases and all FASTQs. It also
recognizes two known upstream WDL issues and confirms that the runtime copy will
be patched.

## Run

All four steps in the foreground:

```bash
bash bin/run_pipeline.sh --config config/pipeline.env --from 1 --to 4
```

One step only:

```bash
bash bin/run_pipeline.sh --config config/pipeline.env --step 2
```

For an SSH session, start the complete workflow in the background:

```bash
root=/path/to/dataset
project=/path/to/mitoclock-rna-pipeline
cd "$project"
nohup setsid bash bin/run_pipeline.sh --config config/pipeline.env --from 1 --to 4 \
  >"$root/mitoclock_pipeline.master.log" 2>&1 </dev/null &
echo $! >"$root/mitoclock_pipeline.master.pid"
```

Check status:

```bash
bash bin/pipeline_status.sh --config config/pipeline.env
tail -f /path/to/dataset/mitoclock_pipeline.master.log
```

Completed, validated samples are skipped. Each step uses an atomic per-sample
lock so the same sample cannot accidentally start twice.

## Main outputs

Stable outputs remain inside each sample directory. The compact handoff is:

```text
FINAL_ROOT/
├── cohort_step4_pilot_qc.csv
└── SAMPLE_ID/
    ├── SAMPLE_ID.mitoclock_variants.csv
    ├── SAMPLE_ID.gatk_pass_variants.csv
    ├── SAMPLE_ID.annotated_mutations.vcf.gz
    ├── SAMPLE_ID.annotated_mutations.vcf.gz.tbi
    ├── SAMPLE_ID.original.vcf
    ├── SAMPLE_ID.consensus.vcf
    ├── SAMPLE_ID.per_base_coverage.tsv
    ├── SAMPLE_ID.haplocheck.tsv
    └── SAMPLE_ID.step4_pilot_qc.tsv
```

See [docs/OUTPUTS.md](docs/OUTPUTS.md) for interpretation.

## Optional upstream RNA mt read fraction

The upstream repository calls its `samtools idxstats` metric “RNA copy number”.
A safer contig-name implementation is provided but is not part of the default
four-step mutation pipeline:

```bash
bash extras/official_03_rna_mt_fraction.sh --config config/pipeline.env
```

This is a mapped-read fraction, not an absolute mtDNA copy-number measurement.

## Upload this project to GitHub

Large FASTQs, BAMs, VCFs, references, JARs, caches, logs and the private
`config/pipeline.env` are excluded by `.gitignore`.

```bash
cd mitoclock-rna-pipeline
git init
git add .
git commit -m "Add portable MitoClock RNA mtDNA pipeline"
git branch -M main
git remote add origin https://github.com/YOUR_ACCOUNT/YOUR_REPOSITORY.git
git push -u origin main
```

Before pushing, inspect `git status` and confirm `config/pipeline.env` is absent.

## Reproducibility and limitations

- Pin the upstream MitoClock checkout to commit
  `61eab48a13c58d2149ed58dcd5c43ccc4c8353b2` when possible.
- The tested tool set includes GATK 4.2.0.0, Cromwell 52, bcftools 1.12,
  VEP 101, STAR 2.7.10a and samtools 1.15.1. These differ slightly from some
  versions listed in the upstream README; record any changes.
- LoFTEE is optional and off in the public example. Its standard
  `human_ancestor.fa.gz` lacks an MT sequence, so mitochondrial LoF fields can
  be incomplete or unavailable. Core VEP consequence, ClinVar and gnomAD
  annotations remain the primary mt outputs.
- The upstream formal table/filtering stage is GTEx cohort-specific and needs
  age, sex, tissue, haplogroup, ischemic time and cohort metadata that ordinary
  SRR samples do not provide.

## Upstream citation and license

This project does not vendor the MitoClock source; it requires a separate
checkout and wraps its WDL. MitoClock is released under GPLv3. If this workflow
or the study's methods are used, cite Wang et al. (2025), *Nature Aging*,
“Mitochondrial clonal mosaicism encodes a biphasic molecular clock of aging”.
See [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md).
