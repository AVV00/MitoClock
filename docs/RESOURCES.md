# Configured resources

The workflow expects resources to remain outside Git:

- hg38 STAR index containing `chrM` length 16,569;
- Broad/GATK hg38 full reference and original/shifted chrM resource bundle;
- Cromwell 52, GATK 4.2.0.0, Picard and HaploCheck;
- VEP 101 GRCh38 cache;
- ClinVar GRCh38 archive dated 2023-01-21;
- gnomAD v3.1 chrM VCF;
- optional LoFTEE GRCh38 source, GERP, human ancestor and SQLite database.

All exact paths are centralized in `config/pipeline.env`. Do not commit that
private file, caches, references, databases or JARs to GitHub.

