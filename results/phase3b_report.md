# Phase 3b Report (EXPLORATORY / RESULTS-INFORMED)

- **Generated (UTC)**: 2026-12-17T19:20:33Z
- **Cohort**: `n = 500` (`n_excl_tn21 = 478`)

## 1. H1 Firth Adjustment Ladder (OR per Doubling of Plasmid Length)

| Step | n | EPV | ARG aOR (95% CI) | ARG p | Length Doubling OR (95% CI) | Length p | McFadden R2 |
|---|---:|---:|---|---:|---|---:|---:|
| 1_crude_arg | 500 | 89.0 | 2.3241 (1.4017-3.8106) | 0.00124 | nan (nan-nan) | NA | 0.02187 |
| 2_plus_host_family | 500 | 29.667 | 1.878 (1.0981-3.1778) | 0.02169 | nan (nan-nan) | NA | 0.12398 |
| 3_plus_log2_length_doubling | 500 | 44.5 | 1.5029 (0.8008-2.8075) | 0.2032 | 4.4332 (3.1625-6.5819) | < 2.2e-16 | 0.41035 |
| 4_plus_host_family_and_log2_length | 500 | 22.25 | 1.1289 (0.5803-2.1806) | 0.7189 | 5.6865 (3.777-9.1823) | < 2.2e-16 | 0.47787 |
| 5_full_multivariable | 500 | 7.417 | 0.9715 (0.4733-1.9749) | 0.9365 | 5.8221 (3.7709-9.7987) | < 2.2e-16 | 0.5202 |
