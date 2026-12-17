# Phase 2 Report: Resistance Gene Screening, Concordance, and Plasmid Mobility Context

- **Generated (UTC)**: 2026-12-17T18:58:01Z
- **Primary screen**: DIAMOND blastx on circular-padded .fna
- **Sensitivity screen**: DIAMOND blastp on GenBank-annotated CDS .faa
- **Total primary blastx hits**: 1456 (blastp CDS sensitivity: 1458)

## 1. Plasmid-Level Carriage by Ecological Group (Descriptive Counts Only)

| Group | n Plasmids | >=1 MRG | >=1 ARG | >=1 intI1 | Dual (MRG + ARG) | Triple (MRG + ARG + intI1) |
|---|---:|---:|---:|---:|---:|---:|
| Wastewater-associated (Group A) | 250 | 48 (19.2%) | 78 (31.2%) | 26 (10.4%) | 21 (8.4%) | 14 (5.6%) |
| Baseline environmental (Group B) | 250 | 41 (16.4%) | 31 (12.4%) | 12 (4.8%) | 10 (4.0%) | 6 (2.4%) |

## 2. Hit Counts by Gene Class & Locus Flag

| Gene Class | Wastewater-associated Hits | Baseline Hits | Total Hits |
|---|---:|---:|---:|
| ARG | 397 | 157 | 554 |
| INTI1 | 26 | 12 | 38 |
| MRG | 425 | 439 | 864 |

### Locus Annotation Flags

| Locus Flag | Count |
|---|---:|
| annotated_cds | 1395 |
| pseudogene | 29 |
| pseudogene;truncated | 17 |
| truncated | 8 |
| origin_spanning | 6 |
| pseudogene;origin_spanning | 1 |

### Top Resistance Classes (Metal / Drug Class) by Group

| Gene Class | Metal / Drug Class | Wastewater-associated | Baseline | Total |
|---|---|---:|---:|---:|
| MRG | Hg | 116 | 93 | 209 |
| MRG | Ag | 89 | 97 | 186 |
| ARG | AMINOGLYCOSIDE | 105 | 38 | 143 |
| MRG | Cu | 66 | 73 | 139 |
| MRG | Te | 46 | 66 | 112 |
| MRG | As/Sb | 55 | 50 | 105 |
| ARG | BETA-LACTAM | 53 | 15 | 68 |
| ARG | SULFONAMIDE | 43 | 17 | 60 |
| ARG | MACROLIDE | 40 | 13 | 53 |
| ARG | TETRACYCLINE | 30 | 15 | 45 |
| MRG | As | 15 | 25 | 40 |
| ARG | TRIMETHOPRIM | 27 | 12 | 39 |
| INTI1 | CLASS_1_INTEGRON | 26 | 12 | 38 |
| ARG | PHENICOL | 20 | 9 | 29 |
| ARG | QUATERNARY_AMMONIUM | 18 | 9 | 27 |
| MRG | As/Bi/Sb | 14 | 11 | 25 |
| ARG | BLEOMYCIN | 9 | 10 | 19 |
| ARG | QUINOLONE | 12 | 4 | 16 |
| MRG | Ni | 8 | 8 | 16 |
| ARG | MACROLIDE/STREPTOGRAMIN | 14 | 0 | 14 |
| ARG | COLISTIN | 2 | 8 | 10 |
| MRG | Ag/Cu | 3 | 6 | 9 |
| MRG | Co/Ni | 5 | 3 | 8 |
| ARG | RIFAMYCIN | 6 | 1 | 7 |
| ARG | NITROFURAN/PHENICOL/QUINOLONE/TETRACYCLINE | 4 | 3 | 7 |
| ARG | EFFLUX | 6 | 0 | 6 |
| MRG | Fe/Mn | 4 | 1 | 5 |
| ARG | AMINOGLYCOSIDE/QUINOLONE | 3 | 0 | 3 |
| ARG | LINCOSAMIDE | 3 | 0 | 3 |
| MRG | Cr | 2 | 1 | 3 |

### Top 25 Gene Symbols by Group

| Gene Class | Gene Symbol | Wastewater-associated | Baseline | Total |
|---|---|---:|---:|---:|
| INTI1 | intI1 | 26 | 12 | 38 |
| MRG | arsC | 17 | 19 | 36 |
| MRG | arsR | 18 | 17 | 35 |
| MRG | merA | 20 | 15 | 35 |
| MRG | merP | 19 | 16 | 35 |
| MRG | arsB | 16 | 18 | 34 |
| MRG | merT | 18 | 14 | 32 |
| MRG | merR | 18 | 13 | 31 |
| MRG | merD | 16 | 14 | 30 |
| ARG | aph_6_-Id | 21 | 6 | 27 |
| MRG | silB | 13 | 14 | 27 |
| MRG | silS | 13 | 14 | 27 |
| MRG | silF | 13 | 14 | 27 |
| MRG | silC | 13 | 14 | 27 |
| ARG | sul2 | 21 | 6 | 27 |
| MRG | silR | 13 | 14 | 27 |
| ARG | sul1 | 17 | 9 | 26 |
| MRG | silP | 12 | 14 | 26 |
| ARG | tet_A_ | 16 | 9 | 25 |
| MRG | silA | 12 | 13 | 25 |
| ARG | aph_3___-Ib | 18 | 6 | 24 |
| MRG | pcoB | 11 | 12 | 23 |
| MRG | pcoA | 11 | 12 | 23 |
| MRG | arsD | 13 | 10 | 23 |
| MRG | arsA | 13 | 10 | 23 |

## 3. Concordance with PLSDB amr.tsv

- **Note**: ARG: same-catalog (AMRFinderPlus DB 2026-10-29.1 vs PLSDB AMRFinderPlus v3.12.8 / DB 2024-01-31.1, version mismatch); MRG: cross-catalog (BacMet2 vs PLSDB AMRFinderPlus metal DB 2024-01-31.1)
- **PLSDB AMRFinderPlus cutoffs**: identity >= 95%, coverage >= 90%

| Comparison | Class | Concordance Scope | Both+ | Ours Only | PLSDB Only | Both- | Agreement | Cohen's kappa |
|---|---|---|---:|---:|---:|---:|---:|---:|
| Primary (80%/70%) vs PLSDB (95%/90%) | ARG | Same-catalog (DB version mismatch) | 103 | 6 | 2 | 389 | 0.984 | 0.9524 |
| Primary (80%/70%) vs PLSDB (95%/90%) | MRG | Cross-catalog (BacMet2 vs AMRFinderPlus metal) | 68 | 21 | 0 | 411 | 0.958 | 0.8419 |
| Matched cutoff (95%/90%) vs PLSDB (95%/90%) | ARG | Same-catalog (DB version mismatch) | 103 | 3 | 2 | 392 | 0.99 | 0.97 |
| Matched cutoff (95%/90%) vs PLSDB (95%/90%) | MRG | Cross-catalog (BacMet2 vs AMRFinderPlus metal) | 67 | 0 | 1 | 432 | 0.998 | 0.9914 |

### Primary circular blastx vs. Annotated CDS blastp Sensitivity

| Class | Both+ | blastx Only | blastp Only | Both- | Agreement | Cohen's kappa |
|---|---:|---:|---:|---:|---:|---:|
| MRG | 87 | 2 | 0 | 411 | 0.996 | 0.9862 |
| ARG | 109 | 0 | 3 | 388 | 0.994 | 0.9826 |
| INTI1 | 31 | 7 | 0 | 462 | 0.986 | 0.8911 |

## 4. Plasmid Mobility & Class 1 Integron Context

| Predicted Mobility | Wastewater-associated | Baseline |
|---|---:|---:|
| conjugative | 64 | 64 |
| mobilizable | 79 | 89 |
| non-mobilizable | 107 | 97 |

| Class 1 Integron Structure | Wastewater-associated | Baseline |
|---|---:|---:|
| 3cs_only_no_intI1 | 2 | 0 |
| complete_intI1_3cs | 12 | 7 |
| intI1_only | 11 | 3 |
| none | 222 | 238 |
| partial_intI1_sul1_or_qac | 3 | 2 |

- **Tn21/Tn402-like backbones**: 22 / 500 plasmids
- **Plasmids with ISfinder hits (>=80% id, >=50% scov)**: 261 / 500

## 5. Supplementary Pyrodigal Check on Excluded 0-CDS Records (Kept OUT of Main Cohort)

- **Excluded 0-CDS plasmids checked**: 19
- **Pyrodigal predicted ORFs**: 848
- **Resistance hits (`annotation_source='predicted'`)**: 41 across 5 plasmids
