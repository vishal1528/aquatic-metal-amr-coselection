# Changelog

All notable changes to `aquatic-metal-amr-coselection` are documented in this file.

The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [1.0.0] - 2026-12-18 (Complete Reproducible Release Candidate)
### Added
- **Phase 1 Cohort Lock (`src/01_fetch_plasmids.py`)**: Filtered `72,556` PLSDB `2024_05_31_v2` records down to `n = 500` GenBank-verified complete plasmids (`250` Group A wastewater-associated / `250` Group B baseline environmental; exact `|SMD| = 0.000` on host family and size bin).
- **Phase 2 & 2b Screening and Mobility Context (`src/02_screen_genes.py`, `src/02b_mobility_context.py`)**:
  - Circular-padded DIAMOND `blastx` primary screen against BacMet2 experimentally confirmed MRGs, NCBI AMRFinderPlus ARGs/`qac` markers, and curated `intI1` (`>=80%` identity, `>=70%` subject coverage; 1,456 primary hits), plus annotated-CDS `blastp` internal sensitivity screen (`1,458` hits) and PLSDB `amr.tsv` concordance audit.
  - MOB-suite replicon/mobility integration (`plasmid_context.csv`), ISfinder `blastx` mapping, synteny features (`plasmid_synteny_features.csv`), and heuristic `Tn21/Tn402-like` flag breakdown (`tn21_flag_breakdown.csv`, `n = 22`: `5` `mer`-linked [`4` Group A, `1` Group B] vs. `17` complete integron+IS only [`10` Group A, `7` Group B]).
- **Phase 3 & 3b Statistical Suite (`src/03_coselection.py`, `src/03b_exploratory.py`)**:
  - Pre-registered confirmatory Holm--Bonferroni (`m = 4`) evaluation of `H1` (`aOR = 0.971`, raw `p = 0.9365`, Holm `p = 1.0`), `H3b` (`OR = 36.09`, raw `p = 1.70e-15`, Holm `p = 6.81e-15`), `H4` (`n = 31` dual carriers; median `13.44 kb` vs. Null 1 `14.70 kb`, raw `p = 0.350`, Holm `p = 1.0`; `19.39 kb` excluding `Tn21`-like), and exploratory `H2` (`ratio OR = 1.628`, raw `p = 0.512`, Holm `p = 1.0`; `80%` power requires `OR >= 7.73`), with R `logistf` cross-check and `31` sensitivity specifications.
  - Explicitly labelled post-hoc exploratory Phase 3b analyses (Addendum 3): nested H1 size-confounding ladder (`len_doubling OR = 5.82`, `p < 2.2e-16`), H3b component decomposition (`intI1 ~ non-integron ARG alone` `aOR = 64.83`, `p < 2.2e-16` vs. `intI1 ~ MRG alone` `aOR = 1.21`, `p = 0.658`), 3-variant matrix robustness, and multivariable Group A vs. B contrasts (`ARG aOR = 2.81`, `intI1 aOR = 2.79`, `MRG aOR = 1.31`).
- **Phase 4 Resistance Phylogenies (`src/04_phylo_merA.py`)**:
  - MAFFT `--auto` alignments (without `trimAl`) and IQ-TREE2 maximum-likelihood trees (`Q.pfam+R3` for primary `merA`, `n = 35`, `25` MOB clusters, clade permutation `p = 0.484`; `JTT+R2` for secondary `arsC`, `n = 36`, `21` clusters, `p = 0.830`) plus catalytic motif conservation audits.
- **Phase 5 Publication Figures, Offline HTML Report, Technical Note & Workflow (`src/05_make_figures.py`, `src/06_build_report.py`, `src/07_build_paper.py`, `Snakefile`)**:
  - Colorblind-safe PNG/SVG/PDF main (`Fig 1–4`) and supplementary (`Fig S1–S7`) figures plus `results/pipeline_dag.png`.
  - Self-contained offline report (`docs/index.html`) with confirmatory-first overview ordering, 11 base64-embedded SVGs, interactive searchable/sortable CSV tables, light/dark toggle, and GitHub Pages CSV copies under `docs/data/`.
  - Auto-generated 4-page two-column LaTeX Technical Note (`paper/technical_note.tex`, `paper/technical_note.pdf`) using 202 dynamically generated macros (`paper/macros.tex`) and 22 web-verified citations (`paper/refs.bib`).
  - End-to-end `Snakefile` (`snakemake -c4`), atomic `run_metadata.json` file locking, strict `mypy` CI workflow, and automated cross-artifact consistency test suite (`tests/`).

### Fixed
- `02b_mobility_context.py` (Addendum 4): CDS matching both relaxase and transposase regex patterns are now recorded under both synteny feature classes cleanly without dropping out of `TRANSPOSASE`.

## [0.1.0] - 2026-12-17 (Phase 1)
### Added
- Repository scaffold (`Snakefile`, `environment.yml`, `requirements.txt`, `Dockerfile`, `Makefile`, `pyproject.toml`, `.github/workflows/ci.yml`, `CITATION.cff`, `LICENSE`).
- Versioned configuration (`config/config.yaml`) and auditable isolation ontology (`config/isolation_ontology.yaml`).
- `src/amrlib` typed package for environment logging, ontology classification, country normalization, Mash/sourmash dereplication, covariate matching & SMD/power analysis, circular coordinates/GenBank CDS extraction, and Phase 3 statistical primitives.
- `src/01_fetch_plasmids.py` implementing PLSDB v2024_05_31_v2 download, funnel filtering, dereplication, matched sampling, NCBI Entrez `.gbk` fetching with rate limiting and SHA256 verification, and `.faa` extraction.
- Pre-registered analysis plan skeleton (`docs/ANALYSIS_PLAN.md`) and unit/property-based test suite (`tests/`).
