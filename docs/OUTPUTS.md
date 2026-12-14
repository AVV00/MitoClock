# Output guide

## Step 1

- `SAMPLE.GRCh38.star.sorted.bam` / `.bai`: splice-aware whole-genome RNA
  alignment used as the MitoClock WDL input.
- `step1_star_grch38/*.flagstat.txt`, `*.idxstats.txt`, `logs/`: alignment QC.

## Step 2

- `original.vcf`: principal caller output on the standard chrM coordinate system.
- `consensus.vcf`: second-call output after construction of the individual's
  consensus mitochondrial reference.
- `mt.realigned.bam`: reads realigned to chrM inside the WDL.
- `per_base_coverage.tsv`: depth at all 16,569 chrM positions.
- `haplocheck.tsv`: contamination and haplogroup metrics.
- `calling_summary.tsv`: workflow status, major haplogroup and contamination.

## Step 3

- `annotated_mutations.vcf.gz` / `.tbi`: VEP-annotated caller VCF with ClinVar
  and gnomAD chrM custom fields.
- `annotation_summary.tsv`: input, annotation and CSQ record counts.

## Step 4

- `mitoclock_variants.csv`: one row per VEP transcript annotation; variants with
  multiple transcripts have `annotation_index` and `annotation_count`.
- `gatk_pass_variants.csv`: the same table restricted to VCF `FILTER=PASS`.
- `step4_pilot_qc.tsv`: sample-level record counts, coverage and HaploCheck fields.
- `cohort_step4_pilot_qc.csv`: one QC row per completed sample.

Important CSV columns include coordinates/ref/alt, caller filter, DP, AD, AF,
strand counts, TLOD, MPOS, site coverage, all VEP CSQ fields, and all HaploCheck
fields. A caller-PASS row is not equivalent to a formally filtered cohort-level
high-confidence variant.

