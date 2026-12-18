# Phase 3 Statistical Report: Co-Selection, Multivariable Control, H4 Proximity, & Sensitivities

- **Generated (UTC)**: 2026-12-18T16:06:59Z
- **Cohort size**: `n = 500`

## 1. Primary Confirmatory Family (Holm-Bonferroni, Pre-Registered)

| Hypothesis | Test Description | n | Effect Size | Raw p | Holm p (m=4) |
|---|---|---:|---|---:|---:|
| H1 | Adjusted ARG main effect on MRG (Firth multivariable regression) | 500 | aOR=0.971 (95% CI 0.473-1.975) | 0.9365 | 1 |
| H2_exploratory | ARG x Group A interaction on MRG (Firth model, exploratory) | 500 | ratio_OR=1.628 (95% CI 0.381-7.145) | 0.5119 | 1 |
| H3b | intI1 vs non-integron dual MRG+ARG carriage (Fisher exact) | 500 | OR=36.087 (95% CI 14.096-97.300) | 1.702e-15 | 6.809e-15 |
| H4_median_null1 | H4 locus-collapsed median min distance vs Null 1 (uniform non-overlapping) | 31 | obs=13.442 kb vs null=14.700 kb (z=-0.45) | 0.3504 | 1 |

## 2. Pairwise Collapsed-Metal x Primary-ARG Matrix (BH-FDR, Exploratory)

- Eligible pairs (`>=5` carriers in both classes, expected `>=1`): `m = 42` / `120` total pairs; BH-significant (`q < 0.05`): `15`
