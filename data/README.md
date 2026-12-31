# Data access

Raw TCGA-LUAD and GEO expression matrices, and large intermediate expression/discovery caches, are **not included** in this repository.

## Public source datasets

- [TCGA-LUAD — NCI Genomic Data Commons](https://portal.gdc.cancer.gov/projects/TCGA-LUAD)
- [GSE72094 — NCBI GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE72094)
- [GSE31210 — NCBI GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE31210)

Use the study's associated manuscript and methodological documents for cohort selection, outcome definitions, and preprocessing details.

## Supplementary audit archives

[Supplementary File S25 and its documentation](supplementary/README.md) provide selected scripts, predictions, model objects, audit results, and integrity manifests from the October M=20 workflow. [Supplementary File S28](supplementary/README.md#supplementary-file-s28--december-targeted-repair) contains the December targeted repairs and revised diagnostic outputs.

**Important:** Selected repair scripts are available in the repository, but execution requires the complete supplementary archives and, for raw-input checks, the original inputs and compatible R environment. Neither archive establishes independent full-pipeline replication.
