# Mapping to the upstream MitoClock repository

The numbering in this portable project follows the work actually performed on
paired RNA FASTQs. It is intentionally different from the upstream repository.

| Upstream stage | Upstream function | Portable-project status |
|---|---|---|
| `01_variant_calling` | chrM subset, original/shifted realignment, Mutect2, contamination, consensus, second call and coverage | wrapped by custom Step 2 |
| `02_varaint_annotation` | merge GTEx tissue VCFs and run VEP 101 | adapted to per-sample annotation in custom Step 3 |
| `03_copy_number_calculation` | chrM mapped-read fraction from the original RNA BAM | optional script, not required for mutation calls |
| `04_tables_formation` | cohort matrices, error model and GTEx-specific filtering | not reproduced by custom Step 4 |
| `05_figure_plotting` | paper figures | downstream and out of scope |

## Why the upstream launch scripts are not called directly

They assume GTEx sample IDs, tissue directories and filename patterns. The
upstream result extractor also uses hard links and can delete failed UUID
directories. This project instead creates one JSON per ordinary sample, calls
the upstream WDL directly, and reads declared outputs from `metadata.json`.

## Runtime WDL fixes

`prepare_wdl.py` copies the WDLs into `WORK_ROOT` and applies only these
documented changes:

1. configure Picard and HaploCheck JAR paths;
2. place Picard JVM options before `-jar`;
3. change `SplitMultiAllelicSites.split_vcf_index` from the VCF path to the
   actual index path.

The upstream checkout is left untouched, and `PATCHES_APPLIED.txt` records the
runtime changes.

## Meaning of custom Step 4

Custom Step 4 reports coverage, HaploCheck contamination and caller-PASS counts,
then exports transparent per-annotation CSV files. It does not implement the
paper's cohort-level negative-binomial outlier model or cross-tissue rules.
Therefore its output is exploratory and should not be labelled “official final
high-confidence MitoClock variants”.

