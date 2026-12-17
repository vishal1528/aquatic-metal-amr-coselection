# Changelog

All notable changes to `aquatic-metal-amr-coselection` are documented in this file.

## [0.1.0] - 2026-12-17 (Phase 1)
### Added
- Repository scaffold (`Snakefile`, `environment.yml`, `requirements.txt`, `Dockerfile`, `Makefile`, `pyproject.toml`, `.github/workflows/ci.yml`, `CITATION.cff`, `LICENSE`).
- Versioned configuration (`config/config.yaml`) and auditable isolation ontology (`config/isolation_ontology.yaml`).
- `src/amrlib` typed package for environment logging, ontology classification, country normalization, Mash/sourmash dereplication, covariate matching & SMD/power analysis, circular coordinates/GenBank CDS extraction, and Phase 3 statistical primitives.
- `src/01_fetch_plasmids.py` implementing PLSDB v2024_05_31_v2 download, funnel filtering, dereplication, matched sampling, NCBI Entrez `.gbk` fetching with rate limiting and SHA256 verification, and `.faa` extraction.
- Pre-registered analysis plan skeleton (`docs/ANALYSIS_PLAN.md`) and unit/property-based test suite (`tests/`).
