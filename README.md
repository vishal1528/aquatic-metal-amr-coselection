# aquatic-metal-amr-coselection

[![CI](https://github.com/vishal1528/aquatic-metal-amr-coselection/actions/workflows/ci.yml/badge.svg)](https://github.com/vishal1528/aquatic-metal-amr-coselection/actions/workflows/ci.yml)
<a href="https://doi.org/10.5281/zenodo.25394769"><img src="https://zenodo.org/badge/DOI/10.5281/zenodo.25394769.svg" alt="DOI"></a>
[![License: MIT / CC-BY-4.0](https://img.shields.io/badge/License-MIT%20%2F%20CC--BY--4.0-blue.svg)](LICENSE)

Reproducible computational genomics pipeline investigating whether heavy-metal resistance genes (MRGs), antibiotic resistance genes (ARGs), and the class 1 integron integrase marker (`intI1`) are genetically co-selected and spatially clustered on complete circular bacterial plasmids (`n = 500` from `72,556` PLSDB `2024_05_31_v2` records) from wastewater-associated environments (**Group A**: `250` plasmids; `88.0%` WWTP/sewage/sludge [`220`], `12.0%` river/aquatic sediment [`30`]) relative to matched baseline non-wastewater environmental plasmids (**Group B**: `250` plasmids).

## Key Results Summary

- **H1 (Confirmatory, Holm `m = 4`)**: Crude MRG–ARG co-occurrence (`OR = 2.31`, `p = 0.0016`) attenuates with host family (`aOR = 1.88`, `p = 0.022`) and disappears once plasmid size is controlled (`aOR = 0.971`, `95% CI 0.473–1.975`, raw `p = 0.9365`, Holm `p = 1.000`, `EPV = 7.42`), while each doubling of plasmid length strongly predicts MRG carriage (`OR = 5.82`, `p < 2.2e-16`; observational design cannot separate confounding from structural mediation).
- **H3b (Confirmatory, Holm `m = 4`)**: `intI1` strongly associates with dual MRG + non-integron ARG carriage (`OR = 36.09`, raw `p = 1.70e-15`, Holm `p = 6.81e-15`; Firth `aOR = 13.59`, `EPV = 3.22`; excluding `22` `Tn21/Tn402-like` flagged plasmids: `aOR = 13.41`, `EPV = 2.00`). Post-hoc decomposition shows `intI1` tracks **non-integron ARGs alone** (`aOR = 64.83`, `p < 2.2e-16`) rather than MRGs alone (`aOR = 1.21`, `p = 0.658`).
- **H4, H2 & Phylogenetic Clades (Null)**: Circular proximity (`n = 31` dual carriers; observed median `13.44 kb` vs. Null 1 `14.70 kb`, raw `p = 0.350`, Holm `p = 1.000`; `19.39 kb` excluding `Tn21/Tn402-like`), `ARG × Group A` interaction (`ratio OR = 1.628`, raw `p = 0.512`, Holm `p = 1.000`; `80%` power requires `OR >= 7.73`), and MOB-cluster clade permutations (`merA` `n = 35`, `25` clusters, `p = 0.484`; `arsC` `n = 36`, `21` clusters, `p = 0.830`) were all null.
- **Ecological Group Contrasts (Exploratory / Results-Informed)**: Multivariable models show higher prevalence (exploratory) of primary ARGs (`aOR = 2.81`, `p = 6.35e-05`) and `intI1` (`aOR = 2.79`, `p = 0.012`) in wastewater-associated Group A, with no evidence of difference for MRGs (`aOR = 1.31`, `p = 0.447`; power limited).

## Pre-Registered Hypotheses & Analysis Provenance

1. **H1 (Confirmatory)**: Plasmid-borne MRG carriage is associated with primary ARG presence after controlling for host bacterial family, plasmid size (`log2(length_bp)`), collection-year bin, and geographic region.
2. **H2 (Pre-registered Secondary / Labelled Exploratory Interaction)**: Whether MRG–ARG co-occurrence differs between Group A and Group B via the `ARG * group_is_A` interaction term.
3. **H3 / H3b (Confirmatory)**: `H3` pre-registered `intI1` linkage with dual MRG+ARG carriage; **Addendum 2** locked **H3b** (excluding integron-structural `sul1`/`qac` markers from non-integron ARGs), Firth model specifications, Holm–Bonferroni (`m = 4`), and locus-collapsed circular H4 distance rules prior to any Phase 3 inference.
4. **H4 (Confirmatory)**: Among dual-carrier plasmids, minimum circular MRG–ARG distances are shorter than length-preserving uniform (Null 1) and CDS-start anchored (Null 2) permutation nulls (`10,000` replicates), with enrichment inside `<10 kb`.

**Analysis Provenance (`docs/ANALYSIS_PLAN.md`, Addenda 1–5)**: Pre-screening deviations (`Moraxellaceae`/`Vibrionaceae` fallback with `Aeromonadaceae = 0` and `Vibrionaceae = 0` in the matched cohort, zero-CDS `pyrodigal` rescue, and circular-padded DIAMOND `blastx`) were locked in **Addenda 1a–b** before screening; primary confirmatory definitions and Holm (`m = 4`) adjustments were locked in **Addendum 2** before Phase 3 execution. After observing Phase 3 results, **Addendum 3 (Phase 3b)** added transparently labelled **post-hoc exploratory** analyses to diagnose why crude H1 collapsed upon multivariable adjustment (the 5-step H1 Firth size ladder), whether H3b reflected genuine metal co-selection (the `intI1 ~ non-integron ARG alone` vs. `MRG alone` decomposition), sensitivity to classical `Tn21`-like islands (matrix variants excluding the 22 flagged plasmids and adjusting for length + family), and adjusted ecological Group A vs. B contrasts. **Addendum 4** added non-statistical figure tables (`balance_table.csv`, `counts_by_region_and_group`, `plasmid_synteny_features.csv`, with dual-matching relaxase/transposase CDS recorded under both classes), and **Addendum 5** exported `tn21_flag_breakdown.csv`.

## Quickstart

```bash
# Option A: Full end-to-end Snakemake execution (uses cached data under data/raw/ and data/ref/)
snakemake -c4

# Option B: Reproducible Conda/Bioconda environment
conda env create -f environment.yml
conda activate aquatic-metal-amr-coselection
snakemake -c4

# Option C: Local Python virtual environment, unit/consistency tests, report & Technical Note
python -m venv .venv
source .venv/bin/activate  # Windows: .venv\Scripts\Activate.ps1
pip install -r requirements.txt
pytest -v --cov=src/amrlib --cov-report=term-missing
python src/06_build_report.py --config config/config.yaml
python src/07_build_paper.py --config config/config.yaml
```

## Pipeline DAG

![Snakemake Pipeline DAG](results/pipeline_dag.png)

Workflow rules: `01_fetch_plasmids.py` → `02_screen_genes.py` → `02b_mobility_context.py` → [`03_coselection.py` → `03b_exploratory.py`, `04_phylo_merA.py`] → `05_make_figures.py` → [`06_build_report.py`, `07_build_paper.py`].

### Reproducibility & Determinism Notes

- **Cached raw data verification**: The validated end-to-end `snakemake -c4 --forceall` execution (`10 of 10` rules) ran on cached local raw downloads under `data/raw/` and `data/ref/` with `0` SHA256 mismatches across all raw/reference inputs (see [data/README.md](data/README.md) for upstream re-fetch instructions and full 64-character SHA256 checksums). All `11` CSV exports under `results/` reproduced with bit-for-bit identical SHA256 hashes.
- **Known multi-thread / stochastic tolerances**:
  - **Phylogenetic trees (`results/merA_phylogeny.nwk`, `results/arsC_phylogeny.nwk`)**: Under multithreaded `IQ-TREE2` (`-T 4`), re-runs preserve identical topologies and SH-aLRT/UFBoot support values, differing only in `<1e-8` branch-length floating-point rounding.
  - **Subgroup permutation null (`results/coselection_stats.json`)**: One non-reported stratified subgroup null (`subgroup_group_a_null1` / `subgroup_group_b_null1`) varies by `~0.02 kb` across fresh runs; all primary confirmatory (`H1`, `H3b`, `H4`), exploratory (`H2`, `Phase 3b`, clade permutations), and sensitivity statistics match identically.

### Figure Role Mapping (Technical Note, HTML Report, and Supplement)

- **Main Figures (`results/figures/`)**:
  - **Main Fig 1** (`fig4_cohort_overview`): Cohort curation funnel (`72,556 → 500`) and region × ecological group breakdown.
  - **Main Fig 2** (`fig5_h1_ladder_group_effects`): H1 Firth adjustment ladder (`log2` length confounding), exploratory ecological group effects, and exploratory H3b `intI1` component decomposition.
  - **Main Fig 3** (`fig2_h4_spatial_proximity`): H4 circular MRG–ARG proximity against uniform and CDS-start nulls (`n = 31` dual carriers).
  - **Main Fig 4** (`fig3_phylogeny_motifs`): `merA` primary phylogeny with group/region/host strips, collapsed-tip counts, and catalytic motif summary.
- **Supplementary Figures (`results/figures/`)**:
  - **Fig S1** (`figS1_sensitivity_forest`): Sensitivity analysis forest (`31` specifications).
  - **Fig S2** (`figS2_covariate_balance`): Covariate balance Love plot (`|SMD|`).
  - **Fig S3** (`figS3_per_gene_hits`): Per-gene hit counts by ecological group.
  - **Fig S4** (`figS4_concordance`): PLSDB and `blastx`/`blastp` concordance summary.
  - **Fig S5** (`fig1_metal_arg_matrix`): 3-panel metal × antibiotic matrix (crude, `Tn21/Tn402`-excluded, and length+family adjusted).
  - **Fig S6** (`fig6_plasmid_synteny_maps`): Linear maps of top 6 dual-carrier plasmids.
  - **Fig S7** (`figS7_arsC_phylogeny`): `arsC` secondary phylogeny with group/region/host strips and Grx/GSH motif conservation.

See the interactive offline report at [docs/index.html](docs/index.html) (with downloadable CSVs packaged under `docs/data/` for GitHub Pages) and the compiled 4-page Technical Note at [paper/technical_note.pdf](paper/technical_note.pdf).

## Scientific Integrity & Limitations

All analyses preserve negative/null results alongside positive associations and distinguish homology-based sequence detection from phenotypic resistance or causal selection. **Key limitations**:
1. **Wastewater-dominated Group A (`88.0%` WWTP/sewage/sludge; `12.0%` river/aquatic sediment)**: Group A represents wastewater-associated reservoirs rather than general surface freshwater environments.
2. **Geographic & temporal imbalance (`region` & `year_bin`)**: Matching balanced `(host_family, size_bin)` only (`|SMD| = 0.000`); East Asia (`61.2%` vs. `36.0%`) and `2016–2020` (`74.8%` vs. `36.0%`) remain imbalanced and required multivariable regression control.
3. **South Asia Group A gap (`0` Group A vs. `6` Group B)**: Zero complete wastewater plasmids from South Asia survived eligibility and matching filters.
4. **Post-hoc exploratory scope & low H2 power**: Addendum 3 / Phase 3b analyses were results-informed; H2 interaction had `80%` power only at `OR >= 7.73`.
5. **Plasmid size confounding vs. structural mediation**: Cross-sectional observational data cannot separate confounding from mediation between `log2(length_bp)` and resistance accretion.
6. **Low Events-Per-Variable (EPV)**: Full H1 (`EPV = 7.42`) and H3b (`EPV = 3.22` full; `2.00` `Tn21`-excluded) yield wide profile likelihood CIs.
7. **Heuristic `Tn21/Tn402-like` flag audit (`results/tn21_flag_breakdown.csv`)**: Flags `22` plasmids (`14` Group A, `8` Group B); only `5` are `mer`-linked (`4` Group A [`2` both + `2` `mer`-only], `1` Group B [`0` both + `1` `mer`-only]) whereas `17` qualify via complete integron+IS alone (`10` Group A, `7` Group B).
8. **Phylogenetic trimming**: `trimAl` was unavailable locally; trees reflect untrimmed `MAFFT --auto` alignments.
9. **Sequence homology vs. phenotype**: DIAMOND calls (`>=80%` identity, `>=70%` subject coverage) predict genetic determinants, not expression or phenotypic MICs.
10. **Database catalog & internal sensitivity check**: PLSDB `amr.tsv` comparisons reflect database version differences (same-catalog ARG `κ = 0.952`; cross-catalog MRG `κ = 0.842`), and `blastx` (`1,456` primary hits) vs. `blastp` (`1,458` annotated-CDS hits) compares against the identical reference DB as an internal sensitivity check rather than independent external confirmation.

## NOTICE

This repository does **not** redistribute upstream sequence databases or reference catalogs (`data/raw/` and `data/ref/` are excluded by [`.gitignore`](.gitignore); see [data/README.md](data/README.md) to re-fetch them). Users must obtain upstream datasets directly from their providers and comply with their respective licenses and citation terms:

- **PLSDB (`2024_05_31_v2`)**: Plasmid metadata and links retrieved from Saarland University / Figshare (`10.6084/m9.figshare.27252609.v2`; Figshare dataset under CC-BY-4.0 / PLSDB academic database terms). Cite Galata et al. (2019, *Nucleic Acids Res.*, DOI `10.1093/nar/gky1050`), Schmartz et al. (2022, *Nucleic Acids Res.*, DOI `10.1093/nar/gkab1111`), and Molano et al. (2025, *Nucleic Acids Res.*, DOI `10.1093/nar/gkae1095`).
- **BacMet2 (`BacMet2_EXP`)**: Experimentally confirmed antibacterial biocide and metal resistance database (<http://bacmet.biomedicine.gu.se/>), **free for academic and non-commercial use**; commercial applications require separate licensing from the University of Gothenburg maintainers. Cite Pal et al. (2014, *Nucleic Acids Res.*, DOI `10.1093/nar/gkt1252`).
- **NCBI AMRFinderPlus / Reference Gene Catalog & GenBank (`nuccore`)**: Produced by NCBI/NLM as U.S. Government works in the **Public Domain** (no usage restrictions, provided *as is*). Cite Feldgarden et al. (2019, *Antimicrob. Agents Chemother.*, DOI `10.1128/AAC.00483-19`; 2021, *Sci. Rep.*, DOI `10.1038/s41598-021-91456-0`).
- **ISfinder (`IS.faa` mirror via `thanhleviet/ISfinder-sequences`)**: Insertion sequence nomenclature and curations belong to ISfinder (<https://isfinder.biotoul.fr/>, academic/research use with attribution). Cite Siguier et al. (2006, *Nucleic Acids Res.*, DOI `10.1093/nar/gkj014`).

## Citation & License

See [CITATION.cff](CITATION.cff), [CHANGELOG.md](CHANGELOG.md), and [LICENSE](LICENSE) (dual licensed: code under MIT, documentation/manuscript/results under CC-BY-4.0).
