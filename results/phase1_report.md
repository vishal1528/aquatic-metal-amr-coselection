# Phase 1 Report: Plasmid Selection, Dereplication, and Covariate Balance

- **Generated (UTC)**: 2026-12-17T17:35:36Z
- **PLSDB Release**: 2024_05_31_v2 (DOI: 10.6084/m9.figshare.27252609.v2)
- **Random Seed**: 20250531

## 1. Selection Funnel

| Step | Remaining | Excluded | Reason |
|---|---:|---:|---|
| 0_raw_plsdb_nuccore | 72556 | 0 | Total records in PLSDB 2024_05_31_v2 nuccore.csv |
| 1_active_plasmid_status | 72360 | 196 | Drop suppressed/withdrawn records and non-plasmid records |
| 2_complete_circular_length | 66220 | 6140 | Require topology=circular, completeness=complete, length in [1000, 2000000] bp |
| 3_explicit_source_and_country | 36067 | 30153 | Require explicit BioSample isolation_source/ecosystem and pycountry-normalized country |
| 4_ontology_group_a_or_b | 5024 | 31043 | Keep Group A (Group_A_Polluted_Aquatic_Wastewater) or Group B (Group_B_Baseline); exclude clinical/host/ambiguous |
| 5_target_host_families | 1937 | 3087 | Restrict to target families ['Aeromonadaceae', 'Enterobacteriaceae', 'Moraxellaceae', 'Pseudomonadaceae', 'Vibrionaceae'] (fallback_used=True) |
| 6_dereplicated_mash_sourmash | 1615 | 322 | Dereplicate clonal clusters via PLSDB Mash + sourmash verification (dist <= 0.001); removed 322 duplicates (including 7 sourmash edges) |
| 7_covariate_matched_sampling | 519 | 1096 | Balanced matching on (host_family, size_bin) + year priority (seed=20250531); achievable_per_group=251 |
| 8_genbank_fetched_verified | 500 | 19 | NCBI Entrez .gbk download, SHA256, length match, and >=1 CDS checks passed (excluded 19 integrity failures) |

## 2. Final Cohort Summary

- **Total selected & verified plasmids**: 500
- **Group A (Polluted Aquatic / Wastewater)**: 250
- **Group B (Baseline Environmental)**: 250
- **Dereplicated clonal duplicates removed**: 322 (from 1937 into 1615 clusters; max cluster size = 18)
- **Post-fetch sourmash check**: 0 pairs <= 0.001
- **Total CDS proteins extracted**: 39860 (pseudogenes skipped: 4025; origin-wrapping CDS: 192)

### Plasmid Length & CDS Distributions by Group

| Group | n | Length Median bp (IQR) | CDS Median (IQR) |
|---|---:|---|---|
| Group_A_Polluted_Aquatic_Wastewater | 250 | 46,678 (8,139-113,491) | 49.5 (9.0-110.8) |
| Group_B_Baseline | 250 | 47,129 (9,268-111,891) | 50.0 (10.0-115.0) |

### Counts by Host Family

| Category | Count |
|---|---:|
| Enterobacteriaceae | 226 |
| Moraxellaceae | 214 |
| Pseudomonadaceae | 60 |

### Counts by Macro-Region

| Category | Count |
|---|---:|
| East Asia | 243 |
| Europe | 156 |
| North America | 36 |
| Oceania | 23 |
| Southeast Asia | 21 |
| Antarctica | 7 |
| Latin America & Caribbean | 6 |
| South Asia | 6 |
| Middle East & Central Asia | 2 |

### Counts by Country

| Category | Count |
|---|---:|
| China | 177 |
| United Kingdom | 52 |
| Russian Federation | 47 |
| Hong Kong | 38 |
| United States | 32 |
| Australia | 22 |
| Korea, Republic of | 21 |
| Ireland | 19 |
| Switzerland | 17 |
| Thailand | 16 |
| Germany | 12 |
| Japan | 7 |
| Antarctica | 7 |
| India | 6 |
| Canada | 4 |
| Malaysia | 3 |
| Chile | 3 |
| Spain | 2 |
| France | 2 |
| Brazil | 2 |
| Singapore | 2 |
| Netherlands | 2 |
| Türkiye | 1 |
| New Zealand | 1 |
| Portugal | 1 |
| United Arab Emirates | 1 |
| Colombia | 1 |
| Hungary | 1 |
| Belgium | 1 |

### Counts by Group & Isolation Ontology Category

| Category | Count |
|---|---:|
| Group_A_Polluted_Aquatic_Wastewater :: wastewater_wwtp | 220 |
| Group_B_Baseline :: terrestrial_soil | 178 |
| Group_B_Baseline :: marine_pristine_aquatic | 62 |
| Group_A_Polluted_Aquatic_Wastewater :: surface_river_aquatic_sediment | 30 |
| Group_B_Baseline :: plant_associated | 10 |

### Counts by Collection/Record Year Bin

| Category | Count |
|---|---:|
| 2016-2020 | 277 |
| >=2021 | 145 |
| 2011-2015 | 42 |
| <=2010 | 36 |

## 3. Covariate Balance (SMD After Matching)

| Covariate | Level | Group A | Group B | SMD | |SMD| |
|---|---|---:|---:|---:|---:|
| length_bp | mean | 82154.94 | 76915.904 | 0.0488 | 0.0488 |
| log10_length_bp | mean | 4.5116 | 4.535 | -0.0363 | 0.0363 |
| gc_pct | mean | 45.4437 | 45.2304 | 0.0268 | 0.0268 |
| host_family | Enterobacteriaceae | 0.452 | 0.452 | 0.0 | 0.0 |
| host_family | Moraxellaceae | 0.428 | 0.428 | 0.0 | 0.0 |
| host_family | Pseudomonadaceae | 0.12 | 0.12 | 0.0 | 0.0 |
| size_bin | 10-50kb | 0.244 | 0.244 | 0.0 | 0.0 |
| size_bin | 100-200kb | 0.2 | 0.2 | 0.0 | 0.0 |
| size_bin | 50-100kb | 0.188 | 0.188 | 0.0 | 0.0 |
| size_bin | <10kb | 0.276 | 0.276 | 0.0 | 0.0 |
| size_bin | >=200kb | 0.092 | 0.092 | 0.0 | 0.0 |
| year_bin | 2011-2015 | 0.04 | 0.128 | -0.3213 | 0.3213 |
| year_bin | 2016-2020 | 0.748 | 0.36 | 0.8478 | 0.8478 |
| year_bin | <=2010 | 0.012 | 0.132 | -0.4773 | 0.4773 |
| year_bin | >=2021 | 0.2 | 0.38 | -0.4047 | 0.4047 |
| region | Antarctica | 0.0 | 0.028 | -0.24 | 0.24 |
| region | East Asia | 0.612 | 0.36 | 0.521 | 0.521 |
| region | Europe | 0.308 | 0.316 | -0.0173 | 0.0173 |
| region | Latin America & Caribbean | 0.0 | 0.024 | -0.2218 | 0.2218 |
| region | Middle East & Central Asia | 0.004 | 0.004 | 0.0 | 0.0 |
| region | North America | 0.024 | 0.12 | -0.378 | 0.378 |
| region | Oceania | 0.052 | 0.04 | 0.0573 | 0.0573 |
| region | South Asia | 0.0 | 0.024 | -0.2218 | 0.2218 |
| region | Southeast Asia | 0.0 | 0.084 | -0.4283 | 0.4283 |

## 4. Achievable Statistical Power (80% Power, Two-Sided alpha=0.05)

| Baseline Prevalence (p0) | Detectable Group A Prevalence (p1) | Min Detectable OR |
|---:|---:|---:|
| 0.10 | 0.1877 | 2.08 |
| 0.25 | 0.3654 | 1.727 |
| 0.40 | 0.5246 | 1.656 |

## 5. Warnings & Representativeness Notes

- Primary families (['Aeromonadaceae', 'Enterobacteriaceae', 'Pseudomonadaceae']) yielded achievable post-dereplication matched capacity=149 per group (< min_group_n_before_fallback=150); added pre-specified fallback families ['Moraxellaceae', 'Vibrionaceae'].
- Excluded 19 GenBank record(s) lacking valid CDS or failing length integrity (logged in excluded_integrity.csv) and rematched remaining pool.
- Geographic distribution is uneven across regions {'East Asia': 243, 'Europe': 156, 'North America': 36, 'Oceania': 23, 'Southeast Asia': 21, 'Antarctica': 7, 'Latin America & Caribbean': 6, 'South Asia': 6, 'Middle East & Central Asia': 2} (South Asia n=6); results are not globally representative.
