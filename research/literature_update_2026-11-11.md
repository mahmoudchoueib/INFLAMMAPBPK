# Tissue evidence update — 11 November 2026

Targeted primary-source search for intestinal anti-TNF assays, supplementary
methods, and data resources. This is not a systematic review or completed novelty audit.
Six attributed aggregate facts are now in `data/benchmarks/tissue_literature_summaries.csv`.
They are descriptive context, excluded from calibration and independent validation counts.

| Primary source | Verified material and usable contribution | Next acquisition / restriction |
|---|---|---|
| [Roblin et al., 2026](https://doi.org/10.1002/ueg2.70207) | Full text; 35 participants; SC/IV serum medians 22/9 µg/mL and colonic medians 25/10 µg/g. A route-aware tissue dataset candidate. | Individual data are available on author request, not public. Exact tissue sampling times are not analysed; no severe endoscopic disease in SC cohort. These aggregates cannot validate the current generic IV-bolus scaffold. |
| [Bar-Yoseph et al., 2022](https://doi.org/10.1093/ecco-jcc/jjab208) | Full text; 49 patients, 95 biopsies. Separates free drug from TNF-drug complexes and normalises to tissue protein. Matched inflamed/noninflamed samples and concurrent serum identify a strong assay-design candidate. | Supplementary DOCX linked by publisher; acquisition logged separately. Recover protein normalisation, detection limits and individual dose/time records before fitting. Two repeat colonoscopies require subject-level grouping. |
| [Choi et al., 2024](https://doi.org/10.1093/ibd/izae097) | Primary methods: concurrent blood and two adjacent sigmoid biopsies; total protein normalisation; tissue and serum dilution differ. Relevant to sampling variability and the observation operator. | Individual records, units and recoveries must be reconciled before quantitative use. Adjacent biopsy replicates are not independent subjects. |
| [Yoshihara et al., 2017](https://pubmed.ncbi.nlm.nih.gov/28945638/) | Abstract confirms 25 patients and tissue sampling two weeks after administration. | Linked supplement B623 is a video abstract, not a patient dataset. Do not count it as numerical observations. |
| [TAURUS, 2024](https://doi.org/10.1038/s41590-024-01994-8) | Article identifies [Zenodo](https://doi.org/10.5281/zenodo.13768607) and [analysis code](https://github.com/DendrouLab/TAURUS_paper). A supplementary PDF was located. | Single-cell expression can inform cell-type context, not directly set FcRn binding or transport rate constants. Review donor annotations and processed-data sizes before bulk acquisition. |

The proposed research question is whether **transport and assay composition together**
explain apparently weak plasma–tissue coupling. Free tissue drug, complexes, protein-normalised
extract and wet-mass tissue measures are different observables. Existing tissue studies
already discuss plasma–tissue discordance; rediscovering it in a simulation is not novel.
The narrower opportunity is a pre-specified, assay-aware comparison of transport versus
binding explanations, evaluated on held-out paired tissue/serum records.

No correspondence was sent. No individual patient values were fabricated or digitised.
The source acquisition manifest records actual retrieval outcomes and checksums.

Acquisition outcome: the TAURUS supplementary PDF was downloaded (724,298 bytes;
SHA-256 `2967a10eabde505cd6c567b8b29ee3e5bc159e929eaaa819c5258ddf1f346028`).
Text inspection identifies supplementary figures and gene-expression programme
context, including references to Supplementary Table 9. This PDF is not the
processed donor expression matrix and supplies no direct PBPK kinetic estimates.
The Bar-Yoseph DOCX endpoint returned HTTP 403; its contents remain unverified.
