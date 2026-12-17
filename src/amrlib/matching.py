"""Covariate-matched sampling, balance diagnostics (SMD), and statistical power estimation."""

from __future__ import annotations

import math
from collections.abc import Sequence

import numpy as np
import pandas as pd
from scipy import optimize, stats


def assign_bins(
    values: pd.Series,
    edges: Sequence[float],
    labels: Sequence[str],
    missing_label: str = "Unknown",
) -> pd.Series:
    """Assign numeric series into labeled bins while preserving missing values cleanly."""
    numeric = pd.to_numeric(values, errors="coerce")
    binned = pd.cut(
        numeric,
        bins=list(edges),
        labels=list(labels),
        right=False,
        include_lowest=True,
    )
    out = binned.astype("object").fillna(missing_label).astype(str)
    return out


def _allocate_quota(
    capacities: dict[tuple[str, str], int], target: int
) -> dict[tuple[str, str], int]:
    """Allocate `target` slots proportionally to stratum capacities using Hamilton rounding."""
    total_cap = sum(capacities.values())
    if total_cap <= target:
        return dict(capacities)

    exact = {k: (v / total_cap) * target for k, v in capacities.items()}
    alloc = {k: min(capacities[k], math.floor(val)) for k, val in exact.items()}
    remainder = target - sum(alloc.values())
    if remainder > 0:
        ranked = sorted(
            capacities.keys(),
            key=lambda k: (-(exact[k] - alloc[k]), -capacities[k], k),
        )
        for k in ranked:
            if remainder == 0:
                break
            if alloc[k] < capacities[k]:
                alloc[k] += 1
                remainder -= 1
    return alloc


def matched_sample_groups(
    df: pd.DataFrame,
    group_col: str,
    group_a_label: str,
    group_b_label: str,
    family_col: str = "host_family",
    size_bin_col: str = "size_bin",
    year_bin_col: str = "year_bin",
    country_col: str = "country",
    south_asia_countries: Sequence[str] = ("India", "Bangladesh", "Pakistan", "Nepal", "Sri Lanka"),
    include_south_asia_priority: bool = True,
    target_per_group: int = 250,
    seed: int = 20250531,
) -> tuple[pd.DataFrame, dict[str, object]]:
    """Match Group B plasmids to Group A on (host_family, size_bin) and year distribution.

    Never pads when fewer matched strata exist than `target_per_group`.
    """
    if df.empty:
        return df.copy(), {"achievable_matched_per_group": 0, "unmatched_strata": []}

    rng = np.random.default_rng(np.random.PCG64(seed))
    df_a = df[df[group_col] == group_a_label].copy()
    df_b = df[df[group_col] == group_b_label].copy()

    strata_a = set(zip(df_a[family_col], df_a[size_bin_col], strict=True))
    strata_b = set(zip(df_b[family_col], df_b[size_bin_col], strict=True))
    common_strata = sorted(strata_a & strata_b)
    unmatched_strata = sorted(strata_a ^ strata_b)

    capacities: dict[tuple[str, str], int] = {}
    for fam, sbin in common_strata:
        na = int(((df_a[family_col] == fam) & (df_a[size_bin_col] == sbin)).sum())
        nb = int(((df_b[family_col] == fam) & (df_b[size_bin_col] == sbin)).sum())
        capacities[(fam, sbin)] = min(na, nb)

    achievable_total = sum(capacities.values())
    alloc = _allocate_quota(capacities, target=target_per_group)

    south_asia_set = set(south_asia_countries)
    selected_indices: list[object] = []

    for fam, sbin in common_strata:
        k = alloc[(fam, sbin)]
        if k <= 0:
            continue
        sub_a = df_a[(df_a[family_col] == fam) & (df_a[size_bin_col] == sbin)].copy()
        sub_b = df_b[(df_b[family_col] == fam) & (df_b[size_bin_col] == sbin)].copy()

        # Deterministic shuffle before priority sort so ties within South Asia / non-SA are random-seeded
        sub_a["_rand"] = rng.random(len(sub_a))
        sub_b["_rand"] = rng.random(len(sub_b))
        sub_a["_sa"] = (
            sub_a[country_col].isin(south_asia_set).astype(int)
            if include_south_asia_priority
            else 0
        )
        sub_b["_sa"] = (
            sub_b[country_col].isin(south_asia_set).astype(int)
            if include_south_asia_priority
            else 0
        )

        # Select k from Group A (prioritizing South Asia if enabled, then seeded order)
        chosen_a = sub_a.sort_values(by=["_sa", "_rand"], ascending=[False, True]).head(k)
        selected_indices.extend(chosen_a.index.tolist())

        # Match Group B to selected Group A year_bin counts within this stratum
        target_years = chosen_a[year_bin_col].value_counts().to_dict()
        remaining_b = sub_b.sort_values(by=["_sa", "_rand"], ascending=[False, True]).copy()
        picked_b_idx: list[object] = []

        for ybin, needed in sorted(target_years.items()):
            avail_y = remaining_b[remaining_b[year_bin_col] == ybin].head(needed)
            picked_b_idx.extend(avail_y.index.tolist())
            remaining_b = remaining_b.drop(index=avail_y.index)

        still_needed = k - len(picked_b_idx)
        if still_needed > 0:
            extra_b = remaining_b.head(still_needed)
            picked_b_idx.extend(extra_b.index.tolist())
        selected_indices.extend(picked_b_idx)

    selected = (
        df.loc[selected_indices]
        .copy()
        .sort_values(by=[group_col, family_col, size_bin_col, "plasmid_accession"])
    )
    info = {
        "achievable_matched_per_group": achievable_total,
        "selected_per_group": len(selected) // 2,
        "common_strata_count": len(common_strata),
        "unmatched_strata": [f"{f}|{s}" for f, s in unmatched_strata],
        "stratum_allocations": {f"{f}|{s}": v for (f, s), v in alloc.items()},
    }
    return selected.reset_index(drop=True), info


def compute_smd_continuous(x_a: pd.Series, x_b: pd.Series) -> float:
    """Compute standardized mean difference (SMD) for a continuous covariate."""
    a = pd.to_numeric(x_a, errors="coerce").dropna().to_numpy(dtype=float)
    b = pd.to_numeric(x_b, errors="coerce").dropna().to_numpy(dtype=float)
    if len(a) < 2 or len(b) < 2:
        return 0.0
    var_a = float(np.var(a, ddof=1))
    var_b = float(np.var(b, ddof=1))
    pooled_sd = math.sqrt((var_a + var_b) / 2.0)
    if pooled_sd == 0.0:
        return 0.0
    return float((float(np.mean(a)) - float(np.mean(b))) / pooled_sd)


def compute_smd_binary(p_a: float, p_b: float) -> float:
    """Compute standardized mean difference (SMD) for a binary proportion."""
    denom = math.sqrt((p_a * (1.0 - p_a) + p_b * (1.0 - p_b)) / 2.0)
    if denom == 0.0:
        return 0.0
    return float((p_a - p_b) / denom)


def build_balance_table(
    df_selected: pd.DataFrame,
    group_col: str,
    group_a_label: str,
    group_b_label: str,
) -> pd.DataFrame:
    """Build covariate balance table (means/proportions and SMD) between matched groups."""
    cols = [
        "covariate",
        "level",
        "type",
        "group_a_value",
        "group_b_value",
        "smd",
        "abs_smd",
    ]
    if df_selected.empty:
        return pd.DataFrame(columns=cols)

    a = df_selected[df_selected[group_col] == group_a_label]
    b = df_selected[df_selected[group_col] == group_b_label]
    if a.empty or b.empty:
        return pd.DataFrame(columns=cols)

    rows: list[dict[str, object]] = []
    for cont_col in ("length_bp", "log10_length_bp", "gc_pct"):
        if cont_col in df_selected.columns:
            smd = compute_smd_continuous(a[cont_col], b[cont_col])
            rows.append(
                {
                    "covariate": cont_col,
                    "level": "mean",
                    "type": "continuous",
                    "group_a_value": round(
                        float(pd.to_numeric(a[cont_col], errors="coerce").mean()), 4
                    ),
                    "group_b_value": round(
                        float(pd.to_numeric(b[cont_col], errors="coerce").mean()), 4
                    ),
                    "smd": round(smd, 4),
                    "abs_smd": round(abs(smd), 4),
                }
            )

    for cat_col in ("host_family", "size_bin", "year_bin", "region"):
        if cat_col not in df_selected.columns:
            continue
        levels = sorted(df_selected[cat_col].dropna().astype(str).unique().tolist())
        for lvl in levels:
            pa = float((a[cat_col].astype(str) == lvl).mean())
            pb = float((b[cat_col].astype(str) == lvl).mean())
            smd = compute_smd_binary(pa, pb)
            rows.append(
                {
                    "covariate": cat_col,
                    "level": lvl,
                    "type": "categorical_prop",
                    "group_a_value": round(pa, 4),
                    "group_b_value": round(pb, 4),
                    "smd": round(smd, 4),
                    "abs_smd": round(abs(smd), 4),
                }
            )
    return pd.DataFrame(rows, columns=cols)


def compute_min_detectable_or(
    n_a: int,
    n_b: int,
    baseline_prevalences: Sequence[float] = (0.10, 0.25, 0.40),
    power: float = 0.80,
    alpha: float = 0.05,
) -> list[dict[str, float | int]]:
    """Compute minimum detectable odds ratio (>1) at target power for two-sided comparison."""
    if n_a <= 1 or n_b <= 1:
        return []
    z_alpha = float(stats.norm.ppf(1.0 - alpha / 2.0))
    z_beta = float(stats.norm.ppf(power))
    results: list[dict[str, float | int]] = []

    for p0 in baseline_prevalences:
        if not (0.0 < p0 < 1.0):
            continue

        def _power_diff(p1: float, base_p0: float = p0) -> float:
            p_bar = (n_a * p1 + n_b * base_p0) / (n_a + n_b)
            se0 = math.sqrt(p_bar * (1.0 - p_bar) * (1.0 / n_a + 1.0 / n_b))
            se1 = math.sqrt((p1 * (1.0 - p1)) / n_a + (base_p0 * (1.0 - base_p0)) / n_b)
            if se1 <= 0.0 or se0 <= 0.0:
                return -1.0
            z_stat = (abs(p1 - base_p0) - z_alpha * se0) / se1
            return z_stat - z_beta

        try:
            if _power_diff(0.9999) < 0:
                min_or = float("inf")
                p1_star = 1.0
            else:
                p1_star = float(optimize.brentq(_power_diff, p0 + 1e-6, 0.9999))
                min_or = (p1_star / (1.0 - p1_star)) / (p0 / (1.0 - p0))
        except ValueError:
            min_or = float("nan")
            p1_star = float("nan")

        results.append(
            {
                "n_a": int(n_a),
                "n_b": int(n_b),
                "baseline_prevalence": float(p0),
                "detectable_prevalence_group_a": (
                    round(p1_star, 4) if math.isfinite(p1_star) else p1_star
                ),
                "min_detectable_or": round(min_or, 3) if math.isfinite(min_or) else min_or,
                "power": float(power),
                "alpha": float(alpha),
            }
        )
    return results
