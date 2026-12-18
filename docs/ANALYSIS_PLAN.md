# Pre-Registered Statistical Analysis Plan

- **Project**: `aquatic-metal-amr-coselection`
- **Status**: Pre-registered prior to screening (`02_screen_genes.py`) and prior to inferential statistics (`03_coselection.py`)
- **Pre-registration date (UTC)**: 2026-12-17
- **Primary configuration**: [config/config.yaml](../config/config.yaml)
- **Isolation ontology**: [config/isolation_ontology.yaml](../config/isolation_ontology.yaml)

---

## 1. Study Objectives & Pre-Registered Hypotheses

1. **H1 (Global MRG–ARG plasmid co-occurrence)**:
   Presence of at least one heavy-metal resistance gene (`MRG >= 1`) is positively associated with presence of at least one antibiotic resistance gene (`ARG >= 1`) on complete circular bacterial plasmids, after controlling for host bacterial family and plasmid length.
2. **H2 (Ecological enrichment in polluted aquatic/wastewater vs. baseline)**:
   The MRG–ARG association in H1 is stronger in Polluted Aquatic/Wastewater plasmids (**Group A**) than in matched non-wastewater environmental baseline plasmids (**Group B**), tested via the `ARG * isolation_group` interaction term.
3. **H3 (Class 1 integron linkage)**:
   Presence of the class 1 integron integrase gene (`intI1 >= 1`) is positively associated with dual carriage (`MRG >= 1 AND ARG >= 1`).
4. **H4 (Circular spatial co-localization)**:
   Among dual-carrier plasmids (`MRG >= 1 AND ARG >= 1`), MRG–ARG gene pairs are physically closer along the circular plasmid backbone than expected under two gene-length-aware null models, with enrichment within a `< 10 kb` co-selection cassette window.

---

## 2. Cohort Eligibility, Exclusions & Dereplication

All thresholds and rules are fixed prior to gene screening:

1. **Source**: PLSDB release `2024_05_31_v2` (primary), validated against NCBI Entrez `nuccore` + `biosample`.
2. **Sequence completeness & status**:
   - Topology = `circular`; completeness = `complete`; non-suppressed / non-withdrawn / non-replaced status.
   - Sequence length between `1,000 bp` and `2,000,000 bp`; at least `1` valid CDS upon GenBank parsing.
   - Integrity verified by SHA256, exact `accession.version` match, and `sequence_length == metadata_length`.
3. **Metadata completeness**:
   - Require explicit BioSample isolation source / ecosystem descriptor AND normalized country (`pycountry`).
4. **Ontology assignment** (`config/isolation_ontology.yaml`):
   - **Precedence**: Exclusion patterns (clinical/human, animal/livestock, food/retail, laboratory/synthetic, ambiguous) are evaluated FIRST.
   - Next, Group A (wastewater, sewage, sludge, effluent, industrial aquatic, urban/polluted river/aquatic sediment).
   - Next, Group B (non-wastewater soil, plant-associated, pristine freshwater, open marine).
   - Unclassified records are excluded and written to `data/metadata/excluded_ambiguous.csv`.
5. **Taxonomic scope**:
   - Primary families: `Enterobacteriaceae`, `Pseudomonadaceae`, `Aeromonadaceae`.
   - Pre-specified fallback families (`Vibrionaceae`, `Moraxellaceae`) included only if primary-family Group A or Group B count falls below `min_group_n_before_fallback = 150`, with explicit documentation in `results/phase1_report.md`.
6. **Dereplication**:
   - Plasmids sharing Mash distance `<= 0.001` (PLSDB `plsdb_mashdb_sim.tsv` / `nucc_identical.csv` + `sourmash` MinHash verification at `k=21`, equivalent ANI `>= 99.9%` / >=99% coverage proxy) are clustered by connected components.
   - One representative per cluster is retained (tie-break: explicit collection year, geographic granularity, RefSeq status, deterministic accession sort).
7. **Covariate-matched sampling** (`random_seed = 20250531`):
   - Target `150–300` plasmids per group (`target_per_group = 250`).
   - Exact/stratified matching of Group B to Group A on `host_family` and `plasmid_size_bin` (`<10kb`, `10-50kb`, `50-100kb`, `100-200kb`, `>=200kb`), prioritizing `collection_year_bin` balance and explicit retention of South Asian isolates.
   - If fewer plasmids exist than target, retain all eligible matched pairs without padding and report minimum detectable OR at 80% power.

---

## 3. Gene Screening & Context Thresholds (Pre-Specified)

- **Homology criteria**: Sequence identity `>= 80.0%`, query coverage `>= 70.0%`, e-value `<= 1e-10`.
- **De-duplication**: One gene call per CDS locus (highest bitscore, tie-breaking by identity, then query coverage, then alphabetical `ref_id`).
- **Metal-resistance reference**: BacMet2 experimentally confirmed proteins filtered to metal-resistance entries only (pure biocide-only entries excluded).
- **AMR reference**: NCBI AMRFinderPlus Reference Gene Catalog proteins + curated verified `intI1` GenBank CDS(es).

---

## 4. Statistical Models & Inference Scheme

Unit of primary analysis: **individual plasmid** (to avoid pair-level pseudo-replication).

1. **Unadjusted & Stratified Contingency Tables**:
   - Two-sided Fisher's exact test + exact conditional odds ratio (OR) with 95% confidence interval (`scipy.stats.fisher_exact` / `statsmodels.stats.contingency_tables.Table2x2`).
   - Haldane–Anscombe `+0.5` continuity correction applied **only for display** when a zero cell occurs (explicitly flagged).
   - Tested on: (a) All plasmids (`MRG vs ARG`), (b) Group A (`MRG vs ARG`), (c) Group B (`MRG vs ARG`), (d) All plasmids (`intI1 vs dual MRG+ARG`).
2. **Pairwise Metal-Class × Antibiotic-Class Matrix**:
   - Two-sided Fisher's exact tests for all observed metal-class × antibiotic-class pairs.
   - Pairs with minimum expected cell count `< 1.0` are **dropped from hypothesis testing / FDR adjustment** (still listed with counts for transparency).
   - Multiple-testing correction: **Benjamini–Hochberg FDR (`fdr_bh`)** across the exact count `m` of tested pairs (`alpha = 0.05`).
3. **Confounder Control & Interaction Model (H1, H2)**:
   - Cochran–Mantel–Haenszel test stratified by `host_family` + Breslow–Day test for homogeneity of odds ratios.
   - Logistic regression: `MRG ~ ARG + group + ARG:group + log(plasmid_length_bp) + host_family + mobility_class`.
   - If quasi-complete or complete separation occurs, use Firth-penalized logistic regression (explicitly logged).
   - Report adjusted ORs, 95% CIs, Wald/likelihood-ratio p-values, and model diagnostics (AIC, McFadden pseudo-R², dispersion/VIF).
4. **Circular Spatial Proximity & Permutation Nulls (H4)**:
   - Circular midpoint distance (kb) on plasmid length `L`:
     `d(a, b) = min(|mid_a - mid_b|, L - |mid_a - mid_b|) / 1000.0`,
     handling origin-spanning CDS intervals via modular circular midpoint arithmetic.
   - Edge-to-edge circular distance reported alongside midpoint distance as sensitivity.
   - Primary plasmid-level test statistics across dual carriers:
     (i) median of per-plasmid minimum MRG–ARG distance (`median_min_d_kb`), and
     (ii) fraction of dual-carrier plasmids having at least one MRG–ARG pair with `d < 10.0 kb`.
   - **Null 1 (Length-preserving non-overlapping circular placement)**: `N >= 10,000` seeded permutations preserving `L` and exact counts/lengths of MRGs and ARGs per plasmid.
   - **Null 2 (Conservative CDS-anchor placement)**: `N >= 10,000` seeded permutations placing MRGs and ARGs only at existing CDS coordinates on each plasmid.
   - Empirical one-sided p-value: `p = (k + 1) / (N + 1)` where `k` is the count of permutations as extreme as or more extreme than observed.

---

## 5. Sensitivity Analyses

Pre-specified grid (`results/sensitivity.csv`):
- Alignment identity thresholds: `70%`, `80%` (primary), `90%`.
- Query coverage thresholds: `50%`, `70%` (primary), `90%`.
- Exclusion of `intI1`-carrying plasmids.
- Exclusion of top-5 largest Mash/MOB clusters (or cluster-weighted sensitivity).
- Leave-one-country-out and leave-one-family-out jackknife checks.
- Nonparametric bootstrap (`2,000` replicates) 95% CIs for primary ORs and median distance differences.

---

## 6. Deviations from Pre-Registered Plan

### Addendum / Deviations — 2026-12-17 (Pre-Screening, Prior to Phase 2 Execution)

The following clarifications and deviations were finalized after Phase 1 cohort curation (`n = 500`, `250` Group A / `250` Group B) and **prior to executing `02_screen_genes.py` or viewing any resistance-gene screening results**:

1. **Taxonomic Fallback & Zero-Count Families (`Aeromonadaceae`, `Vibrionaceae`)**:
   - Primary families (`Enterobacteriaceae`, `Pseudomonadaceae`, `Aeromonadaceae`) yielded `149` achievable post-dereplication matched pairs per group (`< min_group_n_before_fallback = 150`), triggering pre-specified inclusion of fallback families (`Moraxellaceae`, `Vibrionaceae`).
   - *Funnel drop trace*: `Aeromonadaceae` (`492` raw → `488` active plasmid → `475` circular/complete → `180` source+country → `40` Group A / `0` Group B) and `Vibrionaceae` (`637` raw → `637` active plasmid → `605` circular/complete → `282` source+country → `0` Group A / `26` Group B) both dropped to `n = 0` at **Step 7 (covariate-matched sampling)** because neither family had both Group A and Group B representatives in matching `(host_family, size_bin)` strata (`cap = min(n_A, n_B) = 0`). Final matched families are `Enterobacteriaceae` (`n = 226`), `Moraxellaceae` (`n = 214`), and `Pseudomonadaceae` (`n = 60`).
2. **Isolation Ontology Refinement (`v1.0.0 → v1.1.0`)**:
   - Refined solely from manual audit of `data/metadata/isolation_audit.csv` and `data/metadata/excluded_ambiguous.csv` prior to any gene screening:
     - Removed generic `cell_culture` / `^culture$` exclusion patterns because NCBI BioSample `samp_mat_type="culture"` co-occurred on genuine environmental wastewater, river, permafrost, and seawater bacterial isolates (`>700` environmental records rescued while keeping true lab strains excluded via `laboratory`, `lab strain`, `type strain`, `transconjugant`, `ATCC/NCTC/DSMZ`, `EQA test`).
     - Fixed `\briver\b` boundary so `"river/lake"` and `"aquatic,freshwater,river"` tags classify into Group A rather than falling into Group B `freshwater`; removed bare `surface water` from Group A so open marine North Sea samples classify into Group B.
     - Added explicit exclusions for hospital indoor surfaces (`washroom sink`, `bedside rail`, `sink drain`), contaminated terrestrial soil, diseased plants, and transitional `"upstream of wastewater"` water.
3. **Ecological Terminology Update ("Wastewater-associated")**:
   - Because `220/250` (`88.0%`) of Group A plasmids originate from wastewater/WWTP/sewage/sludge sources (`30/250`, `12.0%` river/aquatic sediment), Group A is referred to as **"wastewater-associated"** across all study text, figures, HTML reports, and manuscript sections (rather than implying general polluted freshwater).
4. **Phase 3 Covariates, Per-Country Cap, & Cluster-Robust Sensitivity**:
   - All Phase 3 regression and stratified models adjust for / stratify by **`host_family`, `size_bin`, `year_bin`, and `region`**.
   - Sensitivity analyses will additionally include: (i) a **per-country cap** sensitivity (downsampling over-represented countries such as China/UK to mitigate geographic imbalance), and (ii) **cluster-robust / GEE standard errors** clustering plasmids at Mash distance `~0.05` / MOB-suite `primary_cluster_id` (PTU proxy).
5. **H2 Interaction Test Scope & Power**:
   - The `ARG × group` interaction test for **H2** is designated as **exploratory** (sample sizes powered primarily for main effects: 80% power at `n = 250` vs `250` detects `OR >= 1.66–2.08` for main proportions, whereas interaction OR detection requires substantially larger samples); exact achieved interaction power will be reported in Phase 3.
6. **Primary Screen vs. Annotated-CDS Sensitivity Screen**:
   - **Primary resistance-gene screen**: **DIAMOND `blastx`** against circularized `.fna` plasmid nucleotide sequences (appending a `5,000 bp` origin-overlap tail and mapping hits modulo `L`) so gene detection is annotation-independent and captures unannotated ORFs, pseudogenes, and truncated or origin-spanning loci. Gene coverage threshold (`>= 70%`) is evaluated on aligned reference-protein coverage (`scovhsp >= 70%`) alongside `identity >= 80%` and `e-value <= 1e-10`.
   - **Sensitivity screen**: **DIAMOND `blastp`** on GenBank-annotated CDS proteins (`.faa`) using the identical reference databases and thresholds (`qcov >= 70%` and `scov` logged).
   - **Firth logistic regression note**: `firthlogist` on PyPI is pinned to `Python <3.11`; under `Python 3.13.2` / `Snakemake 9.27.2`, Firth-penalized logistic regression (when separation occurs) uses Jeffreys-prior penalized log-likelihood optimization via `scipy.optimize` validated against `statsmodels`.

### Addendum / Deviations — 2026-12-18 (DIAMOND `blastx` Execution Protocol, Pre-Cohort-Screening)

Prior to executing cohort-wide Phase 2 screening, positive-control benchmarking on `Tn21` (`AF071413.3`) and `Tn1696` (`U12338.3`) plus a 10-plasmid neutral runtime test (`1.52 Mb`) showed that exhaustive unmasked/unlimited `blastx` (`--max-target-seqs 0 --max-hsps 0`) caused severe combinatorial runtime (`242.62 s` for 10 plasmids) due to redundant beta-lactamase/sulfonamide allele expansion across entire plasmid sequences, whereas default `--max-target-seqs 25` without range-culling truncated secondary loci (dropping `qacEdelta1` and `aadA1` on `Tn21` after 25 `sul1`/`intI1`/`merA` allele alignments).

- **Final DIAMOND `blastx` configuration** (logged in `results/run_metadata.json`):
  `diamond blastx --very-sensitive --range-culling -F 15 --max-target-seqs 25` (retaining DIAMOND's default `tantan` low-complexity masking, with pre-registered cutoffs unchanged: `identity >= 80%`, `subject-cover >= 70%` [raw sweep floor `70%`/`50%`], `e-value <= 1e-10`), executed resumably in batches of `25` plasmids (`results/tmp/`).
- **Positive-control verification**: On `AF071413.3` + `U12338.3`, this configuration recovered `22/22` loci and `14/14` unique gene symbols (`intI1`, `qacEdelta1`, `sul1`, `aadA1`, `aadA2`, `aac_3_-Ia`, `cmlA1`, `merA`, `merC`, `merD`, `merE`, `merP`, `merR`, `merT`) matching exhaustive `--max-target-seqs 0` in `1.63 s` (and `7.82 s` vs `242.62 s` on the 10-plasmid runtime benchmark, a 31x speedup).
- **Integrity**: No cohort-level or group-level screening data were inspected when choosing these parameters.

---

### Addendum 2 — 2026-12-18 (Pre-Phase-3 Fixed Definitions, Multiplicity, & Sensitivity Rules)

Finalized **prior to writing or executing `03_coselection.py` or inspecting any Phase 3 inferential test or gene-level group association**:

1. **Outcome & Predictor Definitions (Locked in `config/config.yaml`)**:
   - **Primary ARG definition**: AMRFinderPlus ARG hits **excluding** `qacE`, `qacEdelta1`, `qacL`, and other biocide-only / `QUATERNARY_AMMONIUM` (`qac*`) genes (`excluded_biocide_drug_classes: ["QUATERNARY_AMMONIUM"]`, `excluded_biocide_symbol_prefixes: ["qac"]`). Sensitivity analyses re-evaluate H1–H3 with biocide/QAC genes included.
   - **H3 (`intI1` vs. dual MRG+ARG carriage)**: Two pre-registered endpoints reported side-by-side:
     - **H3a (partly circular — flagged)**: `intI1` presence vs. dual carriage (`MRG >= 1 AND primary_ARG >= 1`). Explicitly flagged as partly circular because class 1 integrons structurally co-carry integron-associated resistance cassettes.
     - **H3b (primary non-integron ARG endpoint)**: `intI1` presence vs. dual carriage restricted strictly to **non-integron ARGs** (`MRG >= 1 AND non_integron_ARG >= 1`), excluding `sul1`, `qacEdelta1`/`qac*`, AND any ARG whose symbol matches `integron_cassette_args` or whose circular midpoint lies along the shorter `intI1`–3'-CS arc on plasmids with `complete_intI1_3cs` or `partial_intI1_sul1_or_qac`.
   - **Collapsed Metal Classes & Matrix Eligibility**:
     - MRG `metal_or_drug_class` values map via `statistics.metal_class_collapse` in `config/config.yaml` to six primary groups: `As` (`As`, `As/Sb`, `As/Bi/Sb`), `Hg` (`Hg`), `Cu/Ag` (`Ag`, `Cu`, `Ag/Cu`), `Te` (`Te`), `Ni/Co` (`Ni`, `Co/Ni`, `Co/Fe/Ni`), and `other` (`Fe/Mn`, `Cr`, `Sn`, `Au`).
     - In the pairwise collapsed metal-class × primary antibiotic-class Fisher matrix, hypothesis testing and BH-FDR adjustment are restricted strictly to pairs where **both classes have `>= 5` carrier plasmids** (and minimum expected cell count `>= 1.0`). All rarer pairs are still output with descriptive 2x2 counts (`tested_for_inference = False`).
2. **Multiplicity Hierarchy (Explicit Family Sizes `m`)**:
   - **Confirmatory / Primary Hypotheses Family (Holm–Bonferroni across `H1–H4`, `m = 4`)**:
     1. **H1**: Adjusted main effect of `primary_ARG` on `MRG` in the Firth/Jeffreys multivariable model (Likelihood-Ratio / Penalized Wald p-value).
     2. **H2** (pre-specified in the H1–H4 Holm family while explicitly labelled exploratory): `primary_ARG × group` interaction term on `MRG` in the Firth/Jeffreys interaction model, with exact post-hoc / achieved interaction power reported.
     3. **H3b**: Two-sided Fisher's exact test of `intI1` vs. non-integron dual carriage (`MRG >= 1 AND non_integron_ARG >= 1`). (`H3a` partly circular Fisher test reported alongside.)
     4. **H4 (median proximity, Null 1)**: Locus-collapsed (`<= 5 kb`), gene-length-preserving non-overlapping circular permutation p-value (`N = 10,000`, `seed = 20250531`) for observed median per-plasmid minimum MRG–ARG distance (`obs_median_min_d_kb`). (We also compute Holm with `m = 3` excluding exploratory H2 in metadata for transparency.)
   - **Exploratory & Sensitivity Families (Benjamini–Hochberg `fdr_bh`, explicitly labelled exploratory, exact `m` stated per family)**:
     - **Pairwise matrix family**: all eligible (`>= 5` carriers in both classes) metal-class × antibiotic-class Fisher tests (`m = number of eligible pairs`).
     - **H4 secondary metrics/nulls family**: `< 10 kb` co-selection cassette fraction under Null 1, plus `median_min_d_kb` and `< 10 kb` fraction under Null 2 (CDS-start placement), and edge-to-edge/Tn21 sensitivity H4 variants (`m` explicitly logged).
     - **Sensitivity family (`results/sensitivity.csv`)**: threshold grid (`id 70/80/90%`, `scov 50/70/90%`), biocide-included ARG variant, `intI1` exclusion, top-5 Mash/MOB cluster exclusion, per-country cap (`max_per_country = 30`), GEE/cluster-robust SEs (`mob_primary_cluster_id`), leave-one-country-out and leave-one-family-out jackknifes (`m` explicitly logged).
3. **Multivariable Regression Covariates, Firth Validation, & EPV**:
   - Geographic region collapsed per config to 3 levels (`East Asia`, `Europe`, `Other`) while retaining all 4 `year_bin` levels (`<=2010`, `2011-2015`, `2016-2020`, `>=2021`), 3 `host_family` levels, 3 `predicted_mobility` levels (`non-mobilizable`, `mobilizable`, `conjugative`), and centered `log10(plasmid_length_bp)`.
   - Both additive (`H1`: `MRG ~ ARG + group + log10_len_c + host_family + year_bin + region + mobility`) and interaction (`H2`: `+ ARG:group`) models are fit with Firth/Jeffreys-penalized logistic regression via R `logistf` (`Rscript`) when available AND/OR a Python Jeffreys-prior Newton-Raphson + profile penalized likelihood CI solver validated directly against R `logistf` on the real dataset (logging maximum coefficient / SE / p-value discrepancy). Events-per-variable (`EPV = events / predictor_df`) is reported for every model.
   - Cluster-robust / GEE sensitivity (`statsmodels` Binomial GEE with exchangeable correlation within `mob_primary_cluster_id`, Mash ~0.05 / PTU proxy) is additionally reported alongside stratified CMH + Breslow–Day tests across `host_family` (and full covariate strata).
4. **H4 Circular Locus Collapsing (`<= 5 kb`) & Permutations**:
   - Prior to computing observed H4 metrics and running permutation nulls (`N = 10,000`, `seed = 20250531`), same-class hits (`MRG` separately; `primary_ARG` separately) within `<= 5.0 kb` circular midpoint distance on a plasmid are collapsed into contiguous genetic loci (single-linkage connected components on the circle, preserving exact circular bounding arc/length/midpoint, including origin-spanning operons). The unit of inference remains the individual plasmid.
   - **Null 1**: Gene/locus-length-preserving uniform non-overlapping circular placement across length `L`.
   - **Null 2**: Conservative placement anchored exclusively at annotated CDS start positions (`cds_starts_bp`) on each plasmid.
   - **Pre-specified H4 sensitivities**: (i) collapsing `Tn21`/`Tn402`-like dual carriers to one representative per `mob_primary_cluster_id` (Mash ~0.05 cluster), (ii) excluding `Tn21`/`Tn402`-like plasmids altogether, and (iii) circular edge-to-edge locus distance (also evaluated against both nulls).
5. **Non-Selective Reporting Commitment**:
   - All results—including null findings, p >= 0.05 outcomes, and any opposite-direction interaction or subgroup patterns—will be reported identically with no post-hoc threshold, covariate, or model changes. Any unforeseen execution adjustments will be appended with UTC timestamp to this section.
6. **Concordance Terminology Clarification (Phase 2 Outputs)**:
   - Concordance vs. PLSDB `amr.tsv` for **ARGs** is **same-catalog concordance** (AMRFinderPlus reference proteins DB `2026-10-29.1` vs. PLSDB AMRFinderPlus `v3.12.8` / DB `2024-01-31.1`, noting the DB version mismatch).
   - Concordance vs. PLSDB `amr.tsv` for **MRGs** is **cross-catalog concordance** (BacMet2 experimentally confirmed metal proteins vs. PLSDB AMRFinderPlus `--plus` metal calls / DB `2024-01-31.1`, noting both catalog and DB version mismatch).

---

### Addendum 3 — 2026-12-18 (Phase 3b: EXPLORATORY / RESULTS-INFORMED Post-Phase-3 Checks)

> [!IMPORTANT]
> All Phase 3b analyses below are **explicitly post-hoc, exploratory, and results-informed**, designed after inspecting Phase 3 confirmatory outputs (`36ff04d`) to dissect the observed confounding of H1 by plasmid length/host family, test H3b (`intI1`) and matrix robustness outside `Tn21`/integrons, and quantify ecological group carriage differences. Hypotheses, models, and thresholds below are fixed prior to running `03b_exploratory.py` and will be reported in full regardless of significance or direction (including null and opposite-direction effects).

1. **H1 Firth Adjustment Ladder (OR per doubling of plasmid length)**:
   - Nested Firth/Jeffreys regression sequence for `has_mrg ~ has_arg_primary`:
     1. `crude` (`has_arg_primary` only)
     2. `+host_family`
     3. `+log2_length_c` (`log2(length_bp) - mean(log2(length_bp))`; reported OR corresponds to **per doubling** of plasmid length)
     4. `+host_family + log2_length_c`
     5. `full_model` (`+ group_is_A + year_bin + region_collapsed + predicted_mobility`)
   - Exact model EPV reported per step; ultra-small p-values formatted as `< 2.2e-16` instead of `0.0`.
2. **H3b (`intI1`) Robustness & Component Decomposition**:
   - (i) **Exclude `Tn21/Tn402`-like backbones** (`tn21_tn402_like_backbone == False`): Fisher exact test + multivariable Firth (`+ log2_length_c + host_family + region_collapsed + year_bin`).
   - (ii) **Full multivariable Firth adjustment on full cohort** (`n = 500`): `has_dual_non_integron ~ has_inti1 + log2_length_c + host_family + region_collapsed + year_bin`.
   - (iii) **`<= 10 kb` proximity exclusion**: remove from `non_integron_ARG` any ARG whose circular midpoint lies within `<= 10.0 kb` of an `intI1` locus on that plasmid (`has_dual_non_integron_gt10kb`), re-testing via Fisher exact and multivariable Firth.
   - (iv) **Component decomposition**: separately evaluate `has_inti1` vs. `has_mrg` alone and `has_inti1` vs. `has_arg_non_integron` alone (both crude Fisher and adjusted Firth).
3. **Metal-Class × Drug-Class Matrix Robustness Variants (BH-adjusted per variant)**:
   - Evaluate pair survival among the **15 originally BH-significant primary pairs** under three variants (retaining the `>= 5` carriers per class eligibility filter and `min_expected >= 1.0`):
     - (i) **Fisher excluding `Tn21/Tn402`-like plasmids** (`n = 478`), BH within variant.
     - (ii) **Per-pair Firth regression adjusted for `log2_length_c + host_family`** (`metal_pos ~ arg_pos + log2_length_c + host_family`, `n = 500`), BH within variant.
     - (iii) **Non-integron ARG only** (`is_non_integron_arg == True`, excluding `sul1`, `qac*`, and ARGs inside called class 1 integrons), evaluated both via crude Fisher and length+family Firth, BH within each sub-variant.
4. **Descriptive Group Effects (Group A Wastewater vs. Group B Baseline, Exploratory)**:
   - Compare `Group_A_Polluted_Aquatic_Wastewater` vs. `Group_B_Baseline` on `has_arg_primary` and `has_inti1` via crude Fisher exact and Firth regression adjusted for `host_family + log2_length_c + region_collapsed + year_bin`.

---

### Addendum 4 — 2026-12-18 (Phase 5 Data Export Additions; No Statistical Changes)

1. **`results/balance_table.csv` & `counts_by_region_and_group` (`01_fetch_plasmids.py`)**:
   - Mirror `balance_table.csv` into `results/balance_table.csv` and serialize explicit `region::group` counts (including `South Asia::Group_A_Polluted_Aquatic_Wastewater = 0`) into `results/phase1_summary.json` so Phase 5 figures and manuscript numbers read strictly from `results/`.
2. **`results/plasmid_synteny_features.csv` (`02b_mobility_context.py`)**:
   - Export deduplicated ISfinder coordinates (`IS`) alongside cached GenBank relaxase (`RELAXASE`) and transposase (`TRANSPOSASE`) CDS coordinates/strands for linear synteny map rendering (`Fig 6`). No thresholds, cohort memberships, or statistical tests are modified.
   - **Non-statistical correction (2026-12-18)**: CDS whose `gene`/`product` annotation matches both `RELAXASE_PRODUCT_RE` and `TRANSPOSASE_PRODUCT_RE` (e.g., 3 `gamma-mobile-trio` integrase/recombinase CDS on `NZ_CP055583.1`) are recorded under **both** `RELAXASE` and `TRANSPOSASE` in `results/plasmid_synteny_features.csv` rather than dropping out of `TRANSPOSASE` via `elif`, ensuring exact parity between exported `TRANSPOSASE` rows and `transposase_cds_count` (`66` for `NZ_CP055583.1`; no statistical values or `plasmid_context.csv` counts changed).

---

### Addendum 5 — 2026-12-18 (Heuristic `Tn21/Tn402-like` Flag Breakdown Export; No Statistical Changes)

1. **`results/tn21_flag_breakdown.csv` (`02b_mobility_context.py`)**:
   - Export an explicit 22-row audit table decomposing every `tn21_tn402_like_backbone == True` plasmid into its qualifying criterion (`mer_linked_only`, `both_mer_linked_and_complete_integron_is`, or `complete_integron_plus_is_only`) alongside `min_dist_inti1_mer_kb` and ecological group (`Group A` vs. `Group B`).
   - Across figures, HTML report, and manuscript text, the indicator is labelled **`Tn21/Tn402-like (heuristic flag)`** to avoid implying that all 22 plasmids carry a `mer`-linked `Tn21` backbone (`5/22` are `mer`-linked within `<= 25 kb` [`4` Group A, `1` Group B], whereas `17/22` qualify solely via `complete_intI1_3cs` + transposase/IS [`10` Group A, `7` Group B]). No cohorts, thresholds, or statistical tests are modified.



