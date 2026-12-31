# Exploratory Evaluation of the Incremental Prognostic Value of a Transcriptomic Model in Lung Adenocarcinoma

This repository provides **selected research outputs and reproducibility documentation** associated with the study:

**“Exploratory Evaluation of the Incremental Prognostic Value of a Transcriptomic Model in Lung Adenocarcinoma.”**

## Study overview

The study examines whether transcriptomic information adds prognostic value beyond a clinical comparator in lung adenocarcinoma (LUAD). The modeling workflow includes repeated nested cross-validation, Elastic Net Cox regression, leakage-controlled feature selection, and assessment in external microarray cohorts. The reported improvement is modest, with uncertainty that includes no improvement. The findings are exploratory and should not be interpreted as a clinically validated prediction tool.

## Current analysis revision — 30 December 2026

The current reported estimates use the targeted post hoc repair in [Supplementary File S28](data/supplementary/Supplementary_File_S28_Targeted_Repair.zip), together with the unchanged October S25 archive. Forty-six outer fits were retained, one verified 15-gene cap exception was corrected, and three multiply imputed folds were replayed using matched clinical and combined predictions. This was not a full independent rerun.

| Internal analysis | Clinical C-index | Combined C-index | ΔC | Conditional 95% interval |
| --- | ---: | ---: | ---: | --- |
| October archived S25 | 0.6552 | 0.6754 | +0.0203 | −0.0058 to +0.0449 |
| December targeted repair S28 | 0.6551 | 0.6755 | +0.0204 | −0.0055 to +0.0449 |

The development cohort contains 352 patients and 127 deaths. Frozen external ΔC was +0.0438 (95% interval +0.0188 to +0.0665) in GSE72094 and +0.0236 (−0.0160 to +0.0765) in the protocol-aligned GSE31210 cohort. Internal evidence remains uncertain; absolute-risk calibration remains imperfect. The deeper tuning sensitivity yielded near-zero ΔC (42 of 50 outer fits selected no active genes). Independent RNA-seq confirmation and independent raw-input reproduction remain outstanding.

## Source cohorts

- [TCGA-LUAD (NCI Genomic Data Commons)](https://portal.gdc.cancer.gov/projects/TCGA-LUAD)
- [GSE72094 (NCBI GEO)](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE72094)
- [GSE31210 (NCBI GEO)](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE31210)

The source expression datasets are **not redistributed** here. Obtain them from their original repositories and follow the documentation for study-specific preprocessing and endpoint definitions.

## Repository contents

| Location | Contents |
| --- | --- |
| [data/](data/) | Source-dataset guidance and supplementary archive |
| [data/supplementary/](data/supplementary/) | **Files S25 and S28**, archived and revised audit outputs, scripts and predictions |
| [figures/current_2026-12-30/](figures/current_2026-12-30/) | Four current manuscript figures; older figures remain in place |
| [scripts/targeted_repair_2026-12-30/](scripts/targeted_repair_2026-12-30/) | Selected repair scripts for inspection; use the complete S28 archive for execution |
| [results/targeted_repair_2026-12-30/](results/targeted_repair_2026-12-30/) | Current summary tables copied unchanged from S28 |
| [DATA_DICTIONARY.md](DATA_DICTIONARY.md) | Variable and output definitions |
| [INCREMENTAL_REDESIGN_DESIGN_LOCK.md](INCREMENTAL_REDESIGN_DESIGN_LOCK.md) | Versioned methodological design notes, including later amendments |
| [METHODS_REPRODUCIBILITY_DETAILS.md](METHODS_REPRODUCIBILITY_DETAILS.md) | Historical methodological documentation (dated July 18, 2026; see note below) |
| [EXPERIMENTAL_VALIDATION_PROTOCOL.md](EXPERIMENTAL_VALIDATION_PROTOCOL.md) | Proposed experimental follow-up; **not** completed wet-lab validation |
| [MANIFEST_CURRENT.tsv](MANIFEST_CURRENT.tsv) | Current Git file inventory and blob hashes |
| [MANIFEST.csv](MANIFEST.csv) | Historical project manifest; not a list of current deposited files |
| [renv.lock](renv.lock) | Recorded R dependency lockfile |
| [CITATION.cff](CITATION.cff) | Citation metadata |

### Supplementary File S25

**File:** [Supplementary_File_S25_M20_InnerCrossfit_2026-10-18.zip](data/supplementary/Supplementary_File_S25_M20_InnerCrossfit_2026-10-18.zip)

**SHA-256:**
`de0bead86eff2c5c983904f4432350d50f7b9592c8ffa8163492f97640b78939`

S25 documents the October M=20 inner-crossfit analysis and associated outputs. Its original internal estimates are historical; S28 governs the current targeted-repair estimates. For navigation, contents, integrity checks and limitations, see the [supplementary archive README](data/supplementary/README.md) and `README_S25.md` inside the archive.

### Supplementary File S28

**File:** [Supplementary_File_S28_Targeted_Repair.zip](data/supplementary/Supplementary_File_S28_Targeted_Repair.zip)

**SHA-256:** `37b88c4e1f487fc1b8e1caec749330f5d513d27e67e266d7a17986d79539b319`

S28 contains the targeted replay evidence, corrected out-of-fold predictions and 1,000 conditional bootstrap replicates, revised diagnostic results, and reconstruction scripts. See [S28 navigation and rerun requirements](data/supplementary/README.md#supplementary-file-s28--december-targeted-repair). The original frozen external model weights and patient identities/outcomes are unchanged. Earlier calibration-audit tables in S28 are not the source of the final internal statistics.

## Reproducibility and scope

This repository is **not a complete, stand-alone raw-data-to-results reproduction environment**:

- The original scripts are included inside S25 under `M20_inner_crossfit_2026-10-16/`. Selected December repair scripts are also available separately; their full execution context is inside S28.
- The archive does not contain the full raw count matrices, large expression/discovery caches, or the original package library. An exact rerun requires the corresponding inputs and environment.
- The S25 ZIP was repackaged and checked for integrity, not independently rerun from raw data.
- Historical files in this repository describe different analysis stages. In particular, `METHODS_REPRODUCIBILITY_DETAILS.md` is a July 18, 2026 snapshot and should **not** be treated as a fully updated description of the later corrected M=20 primary analysis. The associated final manuscript, supplementary manuscript and the December S28 handoff govern current targeted-repair result reporting.

## Citation

Repository citation metadata are available in [CITATION.cff](CITATION.cff). The journal article citation and DOI can be added after publication.

## Author

Mahsa Torkamanian-Afshar  
Department of Software Engineering  
Faculty of Engineering and Natural Sciences  
İstanbul Topkapı University  
Istanbul, Türkiye  

ORCID: [0000-0002-8658-4013](https://orcid.org/0000-0002-8658-4013)

## License

See [LICENSE](LICENSE) for the repository's stated license. Third-party source datasets remain subject to their own access and reuse terms.
