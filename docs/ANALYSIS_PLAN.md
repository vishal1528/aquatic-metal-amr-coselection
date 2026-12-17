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

*(None recorded prior to Phase 3 execution. Any subsequent amendment must be appended here with justification and timestamp.)*
