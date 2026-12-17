"""Statistical and circular-coordinate primitives for plasmid co-selection analysis."""

from __future__ import annotations

import csv
import math
import subprocess
import tempfile
from collections.abc import Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np
from numpy.typing import NDArray
from scipy import optimize, stats
from statsmodels.stats.contingency_tables import StratifiedTable, Table2x2
from statsmodels.stats.multitest import multipletests


@dataclass(frozen=True)
class FisherResult:
    """Result of a 2x2 two-sided Fisher's exact test with exact and display ORs."""

    a: int
    b: int
    c: int
    d: int
    odds_ratio_exact: float
    ci_low_exact: float
    ci_high_exact: float
    pvalue: float
    haldane_anscombe_applied: bool
    odds_ratio_display: float
    ci_low_display: float
    ci_high_display: float


def circular_interval_midpoint(
    start_bp: int,
    end_bp: int,
    plasmid_length: int,
    spans_origin: bool = False,
) -> float:
    """Compute the circular midpoint (in bp, 0-based [0, L)) of a genomic feature.

    For standard intervals (not spanning the origin), `0 <= start_bp <= end_bp <= L`.
    For origin-spanning intervals (`spans_origin=True` or `end_bp < start_bp`),
    the feature wraps from `start_bp` through `L -> 0` to `end_bp`.
    """
    if plasmid_length <= 0:
        raise ValueError(f"plasmid_length must be > 0, got {plasmid_length}")
    if start_bp < 0 or end_bp < 0:
        raise ValueError(f"Coordinates must be non-negative: start={start_bp}, end={end_bp}")
    if start_bp >= plasmid_length:
        raise ValueError(f"start_bp ({start_bp}) must be < plasmid_length ({plasmid_length})")
    if end_bp > plasmid_length:
        raise ValueError(f"end_bp ({end_bp}) must be <= plasmid_length ({plasmid_length})")

    wrapping = spans_origin or (end_bp < start_bp)
    length = (plasmid_length - start_bp) + end_bp if wrapping else end_bp - start_bp
    if length < 0 or length > plasmid_length:
        raise ValueError(f"Invalid feature length {length} for plasmid length {plasmid_length}")

    midpoint = (start_bp + length / 2.0) % float(plasmid_length)
    return float(midpoint)


def circular_midpoint_distance_kb(
    pos_a_bp: float,
    pos_b_bp: float,
    plasmid_length: int,
) -> float:
    """Compute shortest circular distance (in kb) between two points on a circle of length L."""
    if plasmid_length <= 0:
        raise ValueError(f"plasmid_length must be > 0, got {plasmid_length}")
    if not (math.isfinite(pos_a_bp) and math.isfinite(pos_b_bp)):
        raise ValueError("Positions must be finite numbers")

    a = pos_a_bp % float(plasmid_length)
    b = pos_b_bp % float(plasmid_length)
    raw = abs(a - b)
    dist_bp = min(raw, float(plasmid_length) - raw)
    return float(dist_bp / 1000.0)


def _interval_to_arcs(
    start_bp: int,
    end_bp: int,
    plasmid_length: int,
    spans_origin: bool = False,
) -> list[tuple[int, int]]:
    """Decompose a circular interval [start, end) into 1 or 2 non-wrapping arcs."""
    if plasmid_length <= 0:
        raise ValueError(f"plasmid_length must be > 0, got {plasmid_length}")
    if start_bp < 0 or end_bp < 0 or start_bp >= plasmid_length or end_bp > plasmid_length:
        raise ValueError(
            f"Interval [{start_bp}, {end_bp}) invalid for plasmid_length={plasmid_length}"
        )
    if spans_origin or end_bp < start_bp:
        arcs: list[tuple[int, int]] = []
        if start_bp < plasmid_length:
            arcs.append((start_bp, plasmid_length))
        if end_bp > 0:
            arcs.append((0, end_bp))
        return arcs if arcs else [(0, 0)]
    return [(start_bp, end_bp)]


def circular_edge_distance_kb(
    start_a: int,
    end_a: int,
    start_b: int,
    end_b: int,
    plasmid_length: int,
    spans_a: bool = False,
    spans_b: bool = False,
) -> float:
    """Compute shortest circular edge-to-edge distance (in kb) between two intervals.

    Returns 0.0 if the intervals overlap anywhere on the circle.
    """
    arcs_a = _interval_to_arcs(start_a, end_a, plasmid_length, spans_origin=spans_a)
    arcs_b = _interval_to_arcs(start_b, end_b, plasmid_length, spans_origin=spans_b)

    min_dist_bp = float(plasmid_length)
    for sa, ea in arcs_a:
        for sb, eb in arcs_b:
            # Check overlap of half-open linear intervals [sa, ea) and [sb, eb)
            if sa < eb and sb < ea:
                return 0.0
            # Shortest circular gap between disjoint linear arcs
            # Candidates: from ea to sb (forward) or from eb to sa (forward)
            gap_ab = (sb - ea) % plasmid_length
            gap_ba = (sa - eb) % plasmid_length
            min_dist_bp = min(min_dist_bp, float(gap_ab), float(gap_ba))
    return float(min_dist_bp / 1000.0)


def fisher_exact_with_ci(a: int, b: int, c: int, d: int) -> FisherResult:
    """Run two-sided Fisher's exact test with exact conditional CI and Haldane display fallback."""
    counts = [a, b, c, d]
    if any(x < 0 for x in counts):
        raise ValueError(f"Contingency cell counts must be >= 0, got {counts}")
    if sum(counts) == 0:
        raise ValueError("Contingency table cannot have zero total count")

    table = np.array([[a, b], [c, d]], dtype=float)
    res_fisher = stats.fisher_exact(table, alternative="two-sided")
    pvalue = float(res_fisher.pvalue)

    has_zero = any(x == 0 for x in counts)
    cond_res = stats.contingency.odds_ratio(table.astype(int), kind="conditional")
    ci_exact = cond_res.confidence_interval(confidence_level=0.95)
    or_exact = float(cond_res.statistic)
    ci_low_exact = float(ci_exact.low)
    ci_high_exact = float(ci_exact.high)

    if has_zero:
        adj_table = table + 0.5
        t2 = Table2x2(adj_table, shift_zeros=False)
        or_disp = float(t2.oddsratio)
        ci_low_disp, ci_high_disp = t2.oddsratio_confint(alpha=0.05)
        ci_low_disp = float(ci_low_disp)
        ci_high_disp = float(ci_high_disp)
    else:
        or_disp = or_exact
        ci_low_disp = ci_low_exact
        ci_high_disp = ci_high_exact

    return FisherResult(
        a=int(a),
        b=int(b),
        c=int(c),
        d=int(d),
        odds_ratio_exact=or_exact,
        ci_low_exact=ci_low_exact,
        ci_high_exact=ci_high_exact,
        pvalue=pvalue,
        haldane_anscombe_applied=has_zero,
        odds_ratio_display=or_disp,
        ci_low_display=ci_low_disp,
        ci_high_display=ci_high_disp,
    )


def _apply_multipletests(
    pvalues: Sequence[float] | NDArray[np.float64],
    alpha: float,
    method: str,
) -> tuple[NDArray[np.float64], NDArray[np.bool_]]:
    """Run statsmodels.multipletests preserving NaNs and handling empty arrays."""
    arr = np.asarray(pvalues, dtype=np.float64)
    if arr.size == 0:
        return np.empty(0, dtype=np.float64), np.empty(0, dtype=np.bool_)

    valid_mask = np.isfinite(arr)
    adj = np.full(arr.shape, np.nan, dtype=np.float64)
    reject = np.zeros(arr.shape, dtype=np.bool_)

    if np.any(valid_mask):
        valid_p = arr[valid_mask]
        if np.any((valid_p < 0.0) | (valid_p > 1.0)):
            raise ValueError("All finite p-values must lie in [0, 1]")
        rej_valid, q_valid, _, _ = multipletests(valid_p, alpha=alpha, method=method)
        adj[valid_mask] = q_valid
        reject[valid_mask] = rej_valid

    return adj, reject


def apply_bh_fdr(
    pvalues: Sequence[float] | NDArray[np.float64],
    alpha: float = 0.05,
) -> tuple[NDArray[np.float64], NDArray[np.bool_]]:
    """Apply Benjamini-Hochberg FDR adjustment preserving NaNs and handling empty arrays."""
    return _apply_multipletests(pvalues, alpha=alpha, method="fdr_bh")


def apply_holm(
    pvalues: Sequence[float] | NDArray[np.float64],
    alpha: float = 0.05,
) -> tuple[NDArray[np.float64], NDArray[np.bool_]]:
    """Apply Holm-Bonferroni step-down adjustment preserving NaNs and handling empty arrays."""
    return _apply_multipletests(pvalues, alpha=alpha, method="holm")


@dataclass(frozen=True)
class DualPlasmidSpec:
    """Per-plasmid gene/locus geometry specification for circular proximity permutation nulls."""

    plasmid_id: str
    length_bp: int
    mrg_lengths_bp: tuple[int, ...]
    arg_lengths_bp: tuple[int, ...]
    obs_min_dist_kb: float
    cds_midpoints_bp: tuple[float, ...] = ()
    cds_starts_bp: tuple[float, ...] = ()


@dataclass(frozen=True)
class PermutationNullSummary:
    """Summary of observed vs. permutation null circular distances."""

    status: str
    n_plasmids: int
    n_permutations: int
    null_model: str
    window_kb: float
    obs_median_min_d_kb: float | None
    null_mean_median_d_kb: float | None
    null_ci95_low_d_kb: float | None
    null_ci95_high_d_kb: float | None
    p_median_closer: float | None
    obs_frac_lt_window: float | None
    null_mean_frac_lt_window: float | None
    null_ci95_low_frac: float | None
    null_ci95_high_frac: float | None
    p_frac_enriched: float | None
    null_sd_median_d_kb: float | None = None
    z_score_median_d_kb: float | None = None
    null_sd_frac_lt_window: float | None = None
    z_score_frac_lt_window: float | None = None
    distance_mode: str = "midpoint"


def place_nonoverlapping_circular_genes(
    plasmid_length: int,
    gene_lengths: Sequence[int],
    rng: np.random.Generator,
) -> list[tuple[int, int, float]]:
    """Place genes uniformly at random non-overlapping positions on a circular plasmid.

    Returns list of `(start_bp, end_bp_mod_L, midpoint_bp)` in the same order as `gene_lengths`.
    """
    if plasmid_length <= 0:
        raise ValueError(f"plasmid_length must be > 0, got {plasmid_length}")
    n_genes = len(gene_lengths)
    if n_genes == 0:
        return []
    lengths = [int(g) for g in gene_lengths]
    if any(g <= 0 for g in lengths):
        raise ValueError("All gene lengths must be > 0")
    total_gene_bp = sum(lengths)
    if total_gene_bp > plasmid_length:
        raise ValueError(
            f"Total gene length ({total_gene_bp}) exceeds plasmid_length ({plasmid_length})"
        )

    free_bp = plasmid_length - total_gene_bp
    # Partition free_bp into n_genes non-negative integer gaps using sorted cutpoints
    if free_bp > 0:
        cuts = np.sort(rng.integers(0, free_bp + 1, size=n_genes - 1))
        boundaries = np.concatenate(([0], cuts, [free_bp]))
        gaps = np.diff(boundaries)
    else:
        gaps = np.zeros(n_genes, dtype=np.int64)

    order = rng.permutation(n_genes)
    offset = int(rng.integers(0, plasmid_length))

    placed: list[tuple[int, int, float]] = [(0, 0, 0.0)] * n_genes
    cursor = offset
    for pos_idx, gene_idx in enumerate(order):
        g_len = lengths[int(gene_idx)]
        start_bp = cursor % plasmid_length
        end_bp = (start_bp + g_len) % plasmid_length
        mid_bp = (start_bp + g_len / 2.0) % float(plasmid_length)
        placed[int(gene_idx)] = (start_bp, end_bp, mid_bp)
        cursor = cursor + g_len + int(gaps[pos_idx])
    return placed


def run_circular_proximity_permutations(
    plasmids: Sequence[DualPlasmidSpec],
    n_permutations: int,
    seed: int,
    window_kb: float = 10.0,
    null_model: str = "uniform_nonoverlapping",
    distance_mode: str = "midpoint",
) -> PermutationNullSummary:
    """Evaluate H4 spatial clustering against a circular gene-length-aware or CDS-anchor null."""
    if distance_mode not in {"midpoint", "edge"}:
        raise ValueError(f"Unknown distance_mode: {distance_mode}")
    if len(plasmids) == 0:
        return PermutationNullSummary(
            status="no_dual_carriers",
            n_plasmids=0,
            n_permutations=n_permutations,
            null_model=null_model,
            window_kb=window_kb,
            obs_median_min_d_kb=None,
            null_mean_median_d_kb=None,
            null_ci95_low_d_kb=None,
            null_ci95_high_d_kb=None,
            p_median_closer=None,
            obs_frac_lt_window=None,
            null_mean_frac_lt_window=None,
            null_ci95_low_frac=None,
            null_ci95_high_frac=None,
            p_frac_enriched=None,
            distance_mode=distance_mode,
        )

    valid_nulls = {"uniform_nonoverlapping", "cds_anchors", "cds_start_placement"}
    if null_model not in valid_nulls:
        raise ValueError(f"Unknown null_model: {null_model}")
    if n_permutations <= 0:
        raise ValueError("n_permutations must be > 0")

    obs_mins = np.array([p.obs_min_dist_kb for p in plasmids], dtype=np.float64)
    obs_median = float(np.median(obs_mins))
    obs_frac = float(np.mean(obs_mins < window_kb))

    rng = np.random.default_rng(np.random.PCG64(seed))
    perm_medians = np.empty(n_permutations, dtype=np.float64)
    perm_fracs = np.empty(n_permutations, dtype=np.float64)

    for perm_i in range(n_permutations):
        per_plasmid_min = np.empty(len(plasmids), dtype=np.float64)
        for p_idx, spec in enumerate(plasmids):
            n_mrg = len(spec.mrg_lengths_bp)
            n_arg = len(spec.arg_lengths_bp)
            if n_mrg == 0 or n_arg == 0:
                raise ValueError(f"Plasmid {spec.plasmid_id} must carry >=1 MRG and >=1 ARG")

            if null_model == "uniform_nonoverlapping":
                all_lens = list(spec.mrg_lengths_bp) + list(spec.arg_lengths_bp)
                placed = place_nonoverlapping_circular_genes(spec.length_bp, all_lens, rng)
                mrg_placed = placed[:n_mrg]
                arg_placed = placed[n_mrg:]
            elif null_model == "cds_start_placement":
                anchors = spec.cds_starts_bp if spec.cds_starts_bp else spec.cds_midpoints_bp
                n_cds = len(anchors)
                if n_cds < n_mrg + n_arg:
                    raise ValueError(
                        f"Plasmid {spec.plasmid_id} has fewer CDS start anchors ({n_cds}) "
                        f"than MRG+ARG loci ({n_mrg + n_arg})"
                    )
                chosen = rng.choice(n_cds, size=n_mrg + n_arg, replace=False)
                all_lens = list(spec.mrg_lengths_bp) + list(spec.arg_lengths_bp)
                placed = []
                for idx_c, g_len in zip(chosen, all_lens, strict=True):
                    s_bp = round(anchors[int(idx_c)]) % spec.length_bp
                    e_bp = (s_bp + min(int(g_len), spec.length_bp)) % spec.length_bp
                    m_bp = (s_bp + min(int(g_len), spec.length_bp) / 2.0) % float(spec.length_bp)
                    placed.append((s_bp, e_bp, m_bp))
                mrg_placed = placed[:n_mrg]
                arg_placed = placed[n_mrg:]
            else:
                n_cds = len(spec.cds_midpoints_bp)
                if n_cds < n_mrg + n_arg:
                    raise ValueError(
                        f"Plasmid {spec.plasmid_id} has fewer CDS anchors ({n_cds}) "
                        f"than MRG+ARG genes ({n_mrg + n_arg})"
                    )
                chosen = rng.choice(n_cds, size=n_mrg + n_arg, replace=False)
                mrg_placed = [
                    (
                        int(spec.cds_midpoints_bp[int(i)]) % spec.length_bp,
                        (int(spec.cds_midpoints_bp[int(i)]) + 1) % spec.length_bp,
                        spec.cds_midpoints_bp[int(i)],
                    )
                    for i in chosen[:n_mrg]
                ]
                arg_placed = [
                    (
                        int(spec.cds_midpoints_bp[int(i)]) % spec.length_bp,
                        (int(spec.cds_midpoints_bp[int(i)]) + 1) % spec.length_bp,
                        spec.cds_midpoints_bp[int(i)],
                    )
                    for i in chosen[n_mrg:]
                ]

            min_d = float("inf")
            for sm, em, mm in mrg_placed:
                for sa, ea, ma in arg_placed:
                    if distance_mode == "midpoint":
                        d_kb = circular_midpoint_distance_kb(mm, ma, spec.length_bp)
                    else:
                        d_kb = circular_edge_distance_kb(
                            sm,
                            em if em > 0 else spec.length_bp,
                            sa,
                            ea if ea > 0 else spec.length_bp,
                            spec.length_bp,
                            spans_a=(em < sm),
                            spans_b=(ea < sa),
                        )
                    if d_kb < min_d:
                        min_d = d_kb
            per_plasmid_min[p_idx] = min_d

        perm_medians[perm_i] = float(np.median(per_plasmid_min))
        perm_fracs[perm_i] = float(np.mean(per_plasmid_min < window_kb))

    k_closer = int(np.sum(perm_medians <= obs_median))
    k_enriched = int(np.sum(perm_fracs >= obs_frac))
    p_closer = float((k_closer + 1) / (n_permutations + 1))
    p_enriched = float((k_enriched + 1) / (n_permutations + 1))

    mean_med = float(np.mean(perm_medians))
    sd_med = float(np.std(perm_medians, ddof=1)) if n_permutations > 1 else 0.0
    z_med = float((obs_median - mean_med) / sd_med) if sd_med > 0.0 else 0.0

    mean_frac = float(np.mean(perm_fracs))
    sd_frac = float(np.std(perm_fracs, ddof=1)) if n_permutations > 1 else 0.0
    z_frac = float((obs_frac - mean_frac) / sd_frac) if sd_frac > 0.0 else 0.0

    return PermutationNullSummary(
        status="ok",
        n_plasmids=len(plasmids),
        n_permutations=n_permutations,
        null_model=null_model,
        window_kb=window_kb,
        obs_median_min_d_kb=obs_median,
        null_mean_median_d_kb=mean_med,
        null_ci95_low_d_kb=float(np.percentile(perm_medians, 2.5)),
        null_ci95_high_d_kb=float(np.percentile(perm_medians, 97.5)),
        p_median_closer=p_closer,
        obs_frac_lt_window=obs_frac,
        null_mean_frac_lt_window=mean_frac,
        null_ci95_low_frac=float(np.percentile(perm_fracs, 2.5)),
        null_ci95_high_frac=float(np.percentile(perm_fracs, 97.5)),
        p_frac_enriched=p_enriched,
        null_sd_median_d_kb=sd_med,
        z_score_median_d_kb=z_med,
        null_sd_frac_lt_window=sd_frac,
        z_score_frac_lt_window=z_frac,
        distance_mode=distance_mode,
    )


@dataclass(frozen=True)
class CircularInterval:
    """Genomic interval or collapsed locus on a circular replicon."""

    start_bp: int
    end_bp: int
    spans_origin: bool
    length_bp: int
    midpoint_bp: float
    member_labels: tuple[str, ...] = ()


@dataclass(frozen=True)
class CmhResult:
    """Summary of Cochran-Mantel-Haenszel stratified odds ratio and Breslow-Day test."""

    status: str
    n_strata_total: int
    n_strata_informative: int
    n_obs_total: int
    oddsratio_pooled: float | None
    ci_low: float | None
    ci_high: float | None
    cmh_pvalue: float | None
    breslow_day_stat: float | None
    breslow_day_pvalue: float | None


@dataclass(frozen=True)
class FirthTermResult:
    """Per-predictor inference from Firth/Jeffreys-penalized logistic regression."""

    term: str
    coef: float
    se: float
    odds_ratio: float
    ci_low_or: float
    ci_high_or: float
    pvalue_plr: float
    pvalue_wald: float


@dataclass(frozen=True)
class FirthRegressionResult:
    """Full model summary and diagnostics from Firth/Jeffreys-penalized logistic regression."""

    status: str
    method: str
    n: int
    n_events: int
    df_predictors: int
    epv: float
    converged: bool
    penalized_loglik_full: float
    penalized_loglik_null: float
    unpenalized_loglik_full: float
    unpenalized_loglik_null: float
    mcfadden_pseudo_r2: float
    aic: float
    max_vif: float | None
    dispersion_pearson: float | None
    separation_detected: bool
    terms: dict[str, FirthTermResult]


def collapse_circular_loci(
    intervals: Sequence[CircularInterval],
    plasmid_length: int,
    collapse_window_kb: float = 5.0,
) -> list[CircularInterval]:
    """Collapse same-class circular intervals within `collapse_window_kb` midpoint distance into loci."""
    if plasmid_length <= 0:
        raise ValueError(f"plasmid_length must be > 0, got {plasmid_length}")
    n = len(intervals)
    if n == 0:
        return []

    mids = [
        circular_interval_midpoint(iv.start_bp, iv.end_bp, plasmid_length, iv.spans_origin)
        for iv in intervals
    ]
    adj: list[list[int]] = [[] for _ in range(n)]
    for i in range(n):
        for j in range(i + 1, n):
            if (
                circular_midpoint_distance_kb(mids[i], mids[j], plasmid_length)
                <= collapse_window_kb
            ):
                adj[i].append(j)
                adj[j].append(i)

    visited = [False] * n
    collapsed: list[CircularInterval] = []
    for root in range(n):
        if visited[root]:
            continue
        stack = [root]
        visited[root] = True
        comp: list[int] = []
        while stack:
            cur = stack.pop()
            comp.append(cur)
            for nb in adj[cur]:
                if not visited[nb]:
                    visited[nb] = True
                    stack.append(nb)

        if len(comp) == 1:
            collapsed.append(intervals[comp[0]])
            continue

        # Decompose every member interval into linear [a, b) arcs in [0, L] and merge overlapping arcs
        raw_arcs: list[tuple[int, int]] = []
        labels: list[str] = []
        for idx in comp:
            iv = intervals[idx]
            labels.extend(iv.member_labels)
            raw_arcs.extend(
                _interval_to_arcs(
                    iv.start_bp, iv.end_bp, plasmid_length, spans_origin=iv.spans_origin
                )
            )
        raw_arcs.sort()
        merged: list[tuple[int, int]] = []
        for a, b in raw_arcs:
            if not merged or a > merged[-1][1]:
                merged.append((a, b))
            else:
                merged[-1] = (merged[-1][0], max(merged[-1][1], b))

        # Merge across the 0/L seam if both endpoints touch seam
        if len(merged) == 1:
            s_bp, e_bp = merged[0]
            spans = False
            loc_len = max(1, e_bp - s_bp)
            e_norm = e_bp if e_bp <= plasmid_length else plasmid_length
            s_norm = s_bp if s_bp < plasmid_length else 0
            mid_bp = circular_interval_midpoint(s_norm, e_norm, plasmid_length, spans_origin=False)
            collapsed.append(
                CircularInterval(
                    start_bp=s_norm,
                    end_bp=e_norm,
                    spans_origin=spans,
                    length_bp=loc_len,
                    midpoint_bp=mid_bp,
                    member_labels=tuple(sorted(set(labels))),
                )
            )
            continue

        best_gap = -1
        best_idx = 0
        m_cnt = len(merged)
        for g_idx in range(m_cnt):
            nxt_idx = (g_idx + 1) % m_cnt
            gap = (merged[nxt_idx][0] - merged[g_idx][1]) % plasmid_length
            if gap > best_gap:
                best_gap = gap
                best_idx = g_idx

        start_bp = merged[(best_idx + 1) % m_cnt][0] % plasmid_length
        end_raw = merged[best_idx][1] % plasmid_length
        if best_gap <= 0:
            start_bp = 0
            end_bp = plasmid_length
            spans = False
            loc_len = plasmid_length
        else:
            end_bp = plasmid_length if end_raw == 0 else end_raw
            spans = end_bp < start_bp
            loc_len = (plasmid_length - start_bp) + end_bp if spans else max(1, end_bp - start_bp)
        mid_bp = circular_interval_midpoint(start_bp, end_bp, plasmid_length, spans_origin=spans)
        collapsed.append(
            CircularInterval(
                start_bp=start_bp,
                end_bp=end_bp,
                spans_origin=spans,
                length_bp=max(1, min(loc_len, plasmid_length)),
                midpoint_bp=mid_bp,
                member_labels=tuple(sorted(set(labels))),
            )
        )

    collapsed.sort(key=lambda iv: iv.midpoint_bp)
    return collapsed


def cmh_stratified_test(
    y: Sequence[int] | NDArray[np.int64],
    x: Sequence[int] | NDArray[np.int64],
    strata: Sequence[str],
) -> CmhResult:
    """Run Cochran-Mantel-Haenszel pooled OR test and Breslow-Day homogeneity test."""
    y_arr = np.asarray(y, dtype=int)
    x_arr = np.asarray(x, dtype=int)
    s_arr = np.asarray([str(s) for s in strata])
    if not (len(y_arr) == len(x_arr) == len(s_arr)):
        raise ValueError("y, x, and strata must have identical lengths")
    if len(y_arr) == 0:
        return CmhResult(
            status="empty_input",
            n_strata_total=0,
            n_strata_informative=0,
            n_obs_total=0,
            oddsratio_pooled=None,
            ci_low=None,
            ci_high=None,
            cmh_pvalue=None,
            breslow_day_stat=None,
            breslow_day_pvalue=None,
        )

    tables: list[NDArray[np.float64]] = []
    unique_strata = list(dict.fromkeys(s_arr.tolist()))
    for st_val in unique_strata:
        mask = s_arr == st_val
        ys = y_arr[mask]
        xs = x_arr[mask]
        a = int(np.sum((xs == 1) & (ys == 1)))
        b = int(np.sum((xs == 1) & (ys == 0)))
        c = int(np.sum((xs == 0) & (ys == 1)))
        d = int(np.sum((xs == 0) & (ys == 0)))
        row1, row2 = a + b, c + d
        col1, col2 = a + c, b + d
        if min(row1, row2, col1, col2) > 0:
            tables.append(np.array([[a, b], [c, d]], dtype=np.float64))

    if not tables:
        return CmhResult(
            status="insufficient_informative_strata",
            n_strata_total=len(unique_strata),
            n_strata_informative=0,
            n_obs_total=len(y_arr),
            oddsratio_pooled=None,
            ci_low=None,
            ci_high=None,
            cmh_pvalue=None,
            breslow_day_stat=None,
            breslow_day_pvalue=None,
        )

    st_obj = StratifiedTable(tables)
    or_pooled = float(st_obj.oddsratio_pooled)
    ci_l, ci_h = st_obj.oddsratio_pooled_confint()
    cmh_p = float(st_obj.test_null_odds().pvalue)

    bd_stat: float | None = None
    bd_p: float | None = None
    if len(tables) >= 2:
        bd = st_obj.test_equal_odds()
        if np.isfinite(bd.statistic) and np.isfinite(bd.pvalue):
            bd_stat = float(bd.statistic)
            bd_p = float(bd.pvalue)

    return CmhResult(
        status="ok",
        n_strata_total=len(unique_strata),
        n_strata_informative=len(tables),
        n_obs_total=len(y_arr),
        oddsratio_pooled=or_pooled if math.isfinite(or_pooled) else None,
        ci_low=float(ci_l) if math.isfinite(float(ci_l)) else None,
        ci_high=float(ci_h) if math.isfinite(float(ci_h)) else None,
        cmh_pvalue=cmh_p if math.isfinite(cmh_p) else None,
        breslow_day_stat=bd_stat,
        breslow_day_pvalue=bd_p,
    )


def _firth_eval(
    beta: NDArray[np.float64],
    x_mat: NDArray[np.float64],
    y_vec: NDArray[np.float64],
) -> tuple[float, float, NDArray[np.float64], NDArray[np.float64]]:
    """Evaluate Firth penalized log-likelihood, std log-likelihood, score U*, and Fisher info."""
    eta = np.clip(x_mat @ beta, -30.0, 30.0)
    p = 1.0 / (1.0 + np.exp(-eta))
    w = np.maximum(p * (1.0 - p), 1e-12)
    fisher = (x_mat.T * w) @ x_mat
    sign, logdet = np.linalg.slogdet(fisher)
    if sign <= 0 or not math.isfinite(logdet):
        fisher = fisher + np.eye(fisher.shape[0]) * 1e-8
        _, logdet = np.linalg.slogdet(fisher)
    inv_f = np.linalg.inv(fisher)
    hats = w * np.sum((x_mat @ inv_f) * x_mat, axis=1)
    u_star = x_mat.T @ ((y_vec - p) + hats * (0.5 - p))
    p_clip = np.clip(p, 1e-15, 1.0 - 1e-15)
    std_ll = float(np.sum(y_vec * np.log(p_clip) + (1.0 - y_vec) * np.log(1.0 - p_clip)))
    pen_ll = float(std_ll + 0.5 * logdet)
    return pen_ll, std_ll, u_star, fisher


def _maximize_firth_subproblem(
    x_mat: NDArray[np.float64],
    y_vec: NDArray[np.float64],
    init_beta: NDArray[np.float64],
    fixed_idx: int | None = None,
    fixed_val: float = 0.0,
    max_iter: int = 150,
    tol: float = 1e-8,
    max_step: float = 5.0,
) -> tuple[NDArray[np.float64], float, float, NDArray[np.float64], bool]:
    """Optimize Firth penalized log-likelihood over all parameters or holding one coordinate fixed."""
    p_dim = x_mat.shape[1]
    beta = init_beta.astype(np.float64).copy()
    if fixed_idx is not None:
        beta[fixed_idx] = fixed_val
    free_idx = [i for i in range(p_dim) if i != fixed_idx]

    pen_ll, std_ll, u_star, fisher = _firth_eval(beta, x_mat, y_vec)
    converged = False
    for _ in range(max_iter):
        u_sub = u_star[free_idx]
        if np.max(np.abs(u_sub)) < tol:
            converged = True
            break
        f_sub = fisher[np.ix_(free_idx, free_idx)]
        try:
            delta_sub = np.linalg.solve(f_sub, u_sub)
        except np.linalg.LinAlgError:
            delta_sub = np.linalg.lstsq(f_sub + np.eye(len(free_idx)) * 1e-8, u_sub, rcond=None)[0]
        max_abs = float(np.max(np.abs(delta_sub))) if delta_sub.size > 0 else 0.0
        if max_abs > max_step:
            delta_sub = delta_sub * (max_step / max_abs)

        step = 1.0
        accepted = False
        while step >= 1e-6:
            cand = beta.copy()
            for pos, col_i in enumerate(free_idx):
                cand[col_i] += step * float(delta_sub[pos])
            cand_pen, cand_std, cand_u, cand_f = _firth_eval(cand, x_mat, y_vec)
            if cand_pen >= pen_ll - 1e-12:
                beta, pen_ll, std_ll, u_star, fisher = cand, cand_pen, cand_std, cand_u, cand_f
                accepted = True
                break
            step *= 0.5
        if not accepted or (float(np.max(np.abs(step * delta_sub))) < tol):
            converged = bool(np.max(np.abs(u_star[free_idx])) < 1e-5)
            break
    return beta, pen_ll, std_ll, fisher, converged


def _compute_regression_diagnostics(
    x_mat: NDArray[np.float64],
    y_vec: NDArray[np.float64],
    beta: NDArray[np.float64],
) -> tuple[float | None, float | None, bool]:
    """Compute max VIF across non-intercept predictors, Pearson dispersion, and separation flag."""
    n, p_dim = x_mat.shape
    max_vif: float | None = None
    if p_dim >= 2:
        x_no_int = x_mat[:, 1:]
        k = x_no_int.shape[1]
        if k == 1:
            max_vif = 1.0
        else:
            vifs: list[float] = []
            for j in range(k):
                yj = x_no_int[:, j]
                xj = np.column_stack([np.ones(n), np.delete(x_no_int, j, axis=1)])
                coef_j, _, _, _ = np.linalg.lstsq(xj, yj, rcond=None)
                pred_j = xj @ coef_j
                ss_res = float(np.sum((yj - pred_j) ** 2))
                ss_tot = float(np.sum((yj - np.mean(yj)) ** 2))
                if ss_tot <= 0.0:
                    continue
                r2 = min(1.0 - 1e-12, max(0.0, 1.0 - ss_res / ss_tot))
                vifs.append(1.0 / (1.0 - r2))
            if vifs:
                max_vif = float(max(vifs))

    eta = np.clip(x_mat @ beta, -30.0, 30.0)
    mu = 1.0 / (1.0 + np.exp(-eta))
    mu = np.clip(mu, 1e-9, 1.0 - 1e-9)
    resid_p2 = float(np.sum(((y_vec - mu) ** 2) / (mu * (1.0 - mu))))
    df_resid = max(1, n - p_dim)
    dispersion = float(resid_p2 / df_resid)

    # Check separation by verifying if any predictor has zero counts in y==0 or y==1 for binary cols
    sep = False
    for j in range(1, p_dim):
        col = x_mat[:, j]
        uniq = np.unique(col)
        if len(uniq) == 2 and set(uniq.tolist()).issubset({0.0, 1.0}):
            for val in uniq:
                ys = y_vec[col == val]
                if len(ys) > 0 and (np.all(ys == 0) or np.all(ys == 1)):
                    sep = True
                    break
    return max_vif, dispersion, sep


def fit_firth_logistic(
    x_mat: NDArray[np.float64],
    y_vec: NDArray[np.int64] | NDArray[np.float64],
    col_names: Sequence[str],
    alpha: float = 0.05,
    compute_profile_ci: bool = True,
) -> FirthRegressionResult:
    """Fit Firth (1993) / Jeffreys-prior penalized logistic regression with profile likelihood CIs."""
    x_arr = np.asarray(x_mat, dtype=np.float64)
    y_arr = np.asarray(y_vec, dtype=np.float64)
    n, p_dim = x_arr.shape
    if n == 0 or p_dim != len(col_names):
        raise ValueError("Design matrix shape mismatch or empty input")
    n_events = int(np.sum(y_arr == 1.0))
    if n_events == 0 or n_events == n:
        return FirthRegressionResult(
            status="constant_outcome",
            method="python_jeffreys_firth",
            n=n,
            n_events=n_events,
            df_predictors=max(1, p_dim - 1),
            epv=float(min(n_events, n - n_events) / max(1, p_dim - 1)),
            converged=False,
            penalized_loglik_full=float("nan"),
            penalized_loglik_null=float("nan"),
            unpenalized_loglik_full=float("nan"),
            unpenalized_loglik_null=float("nan"),
            mcfadden_pseudo_r2=float("nan"),
            aic=float("nan"),
            max_vif=None,
            dispersion_pearson=None,
            separation_detected=True,
            terms={},
        )

    beta_full, pen_ll_full, std_ll_full, fisher_full, converged = _maximize_firth_subproblem(
        x_arr, y_arr, np.zeros(p_dim, dtype=np.float64)
    )
    _, pen_ll_null, std_ll_null, _, _ = _maximize_firth_subproblem(
        np.ones((n, 1), dtype=np.float64), y_arr, np.zeros(1, dtype=np.float64)
    )

    try:
        cov_mat = np.linalg.inv(fisher_full)
    except np.linalg.LinAlgError:
        cov_mat = np.linalg.pinv(fisher_full)
    ses = np.sqrt(np.maximum(np.diag(cov_mat), 1e-15))
    z_crit = float(stats.norm.ppf(1.0 - alpha / 2.0))
    chi2_crit = float(stats.chi2.ppf(1.0 - alpha, df=1))
    ll_target = pen_ll_full - 0.5 * chi2_crit

    terms: dict[str, FirthTermResult] = {}
    for j, name in enumerate(col_names):
        b_j = float(beta_full[j])
        se_j = float(ses[j])
        p_wald = float(2.0 * stats.norm.sf(abs(b_j) / se_j)) if se_j > 0 else 1.0

        # Profile penalized LR p-value for H0: beta_j = 0
        _, ll_zero, _, _, _ = _maximize_firth_subproblem(
            x_arr, y_arr, beta_full, fixed_idx=j, fixed_val=0.0
        )
        lr_stat = max(0.0, 2.0 * (pen_ll_full - ll_zero))
        p_plr = float(stats.chi2.sf(lr_stat, df=1))

        if compute_profile_ci:

            def _prof_obj(val: float, j_idx: int = j) -> float:
                _, ll_v, _, _, _ = _maximize_firth_subproblem(
                    x_arr, y_arr, beta_full, fixed_idx=j_idx, fixed_val=val
                )
                return float(ll_v - ll_target)

            ci_l_beta = b_j - z_crit * se_j
            hi = b_j
            lo = b_j - max(se_j, 0.2)
            for _ in range(12):
                if _prof_obj(lo) < 0.0:
                    ci_l_beta = float(optimize.brentq(_prof_obj, lo, hi, xtol=1e-6))
                    break
                hi = lo
                lo = b_j - (b_j - lo) * 2.0

            ci_h_beta = b_j + z_crit * se_j
            lo = b_j
            hi = b_j + max(se_j, 0.2)
            for _ in range(12):
                if _prof_obj(hi) < 0.0:
                    ci_h_beta = float(optimize.brentq(_prof_obj, lo, hi, xtol=1e-6))
                    break
                lo = hi
                hi = b_j + (hi - b_j) * 2.0
        else:
            ci_l_beta = b_j - z_crit * se_j
            ci_h_beta = b_j + z_crit * se_j

        terms[name] = FirthTermResult(
            term=name,
            coef=b_j,
            se=se_j,
            odds_ratio=float(math.exp(min(30.0, max(-30.0, b_j)))),
            ci_low_or=float(math.exp(min(30.0, max(-30.0, ci_l_beta)))),
            ci_high_or=float(math.exp(min(30.0, max(-30.0, ci_h_beta)))),
            pvalue_plr=p_plr,
            pvalue_wald=p_wald,
        )

    df_pred = max(1, p_dim - 1)
    minor_events = min(n_events, n - n_events)
    max_vif, dispersion, sep = _compute_regression_diagnostics(x_arr, y_arr, beta_full)
    mcfadden = float(1.0 - (std_ll_full / std_ll_null)) if std_ll_null < 0 else 0.0
    aic = float(-2.0 * std_ll_full + 2.0 * p_dim)

    return FirthRegressionResult(
        status="ok",
        method="python_jeffreys_firth",
        n=n,
        n_events=n_events,
        df_predictors=df_pred,
        epv=float(minor_events / df_pred),
        converged=converged,
        penalized_loglik_full=pen_ll_full,
        penalized_loglik_null=pen_ll_null,
        unpenalized_loglik_full=std_ll_full,
        unpenalized_loglik_null=std_ll_null,
        mcfadden_pseudo_r2=mcfadden,
        aic=aic,
        max_vif=max_vif,
        dispersion_pearson=dispersion,
        separation_detected=sep,
        terms=terms,
    )


def fit_r_logistf(
    x_mat: NDArray[np.float64],
    y_vec: NDArray[np.int64] | NDArray[np.float64],
    col_names: Sequence[str],
    rscript_exe: Path,
    alpha: float = 0.05,
) -> dict[str, Any]:
    """Run R `logistf::logistf` on exact numeric design matrix `x_mat` and return parsed results."""
    x_arr = np.asarray(x_mat, dtype=np.float64)
    y_arr = np.asarray(y_vec, dtype=int)
    safe_cols = [f"v_{i}" for i in range(x_arr.shape[1])]

    with tempfile.TemporaryDirectory() as tmpdir:
        tmp = Path(tmpdir)
        data_csv = tmp / "design.csv"
        out_terms_csv = tmp / "terms.csv"
        out_meta_csv = tmp / "meta.csv"
        r_file = tmp / "run_logistf.R"

        with data_csv.open("w", encoding="utf-8", newline="") as fh:
            writer = csv.writer(fh)
            writer.writerow(["y_outcome", *safe_cols])
            for row_x, y_val in zip(x_arr, y_arr, strict=True):
                writer.writerow([int(y_val), *[f"{float(v):.12g}" for v in row_x]])

        rhs = " + ".join(safe_cols)
        r_code = f"""
.libPaths(c(Sys.getenv("R_LIBS_USER"), .libPaths()))
library(logistf)
df <- read.csv("{data_csv.as_posix()}")
fit <- logistf(
  y_outcome ~ 0 + {rhs},
  data = df,
  alpha = {alpha},
  pl = TRUE,
  control = logistf.control(maxit = 200, maxstep = 5),
  plcontrol = logistpl.control(maxit = 200, maxstep = 5)
)
ses <- sqrt(diag(fit$var))
out <- data.frame(
  safe_col = names(fit$coefficients),
  coef = as.numeric(fit$coefficients),
  se = as.numeric(ses),
  ci_low = as.numeric(fit$ci.lower),
  ci_high = as.numeric(fit$ci.upper),
  pvalue_plr = as.numeric(fit$prob),
  stringsAsFactors = FALSE
)
write.csv(out, "{out_terms_csv.as_posix()}", row.names = FALSE)
meta <- data.frame(
  logistf_version = as.character(packageVersion("logistf")),
  loglik_full = as.numeric(fit$loglik["full"]),
  loglik_null = as.numeric(fit$loglik["null"]),
  n = as.integer(fit$n)
)
write.csv(meta, "{out_meta_csv.as_posix()}", row.names = FALSE)
"""
        r_file.write_text(r_code, encoding="utf-8")
        proc = subprocess.run(
            [str(rscript_exe), str(r_file)],
            stdin=subprocess.DEVNULL,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
            encoding="utf-8",
            errors="replace",
            check=False,
        )
        if proc.returncode != 0 or not out_terms_csv.exists():
            raise RuntimeError(f"R logistf failed ({proc.returncode}): {proc.stdout}")

        terms: dict[str, dict[str, float]] = {}
        with out_terms_csv.open("r", encoding="utf-8", newline="") as fh:
            reader = csv.DictReader(fh)
            for idx, rrow in enumerate(reader):
                orig_name = col_names[idx]
                b = float(rrow["coef"])
                terms[orig_name] = {
                    "coef": b,
                    "se": float(rrow["se"]),
                    "odds_ratio": float(math.exp(min(30.0, max(-30.0, b)))),
                    "ci_low_or": float(math.exp(min(30.0, max(-30.0, float(rrow["ci_low"]))))),
                    "ci_high_or": float(math.exp(min(30.0, max(-30.0, float(rrow["ci_high"]))))),
                    "pvalue_plr": float(rrow["pvalue_plr"]),
                }
        with out_meta_csv.open("r", encoding="utf-8", newline="") as fh:
            mrow = next(csv.DictReader(fh))
        return {
            "logistf_version": mrow["logistf_version"],
            "penalized_loglik_full": float(mrow["loglik_full"]),
            "penalized_loglik_null": float(mrow["loglik_null"]),
            "n": int(mrow["n"]),
            "terms": terms,
        }


def estimate_interaction_power(
    se_interaction: float,
    alpha: float = 0.05,
    target_power: float = 0.80,
    candidate_ors: Sequence[float] = (1.5, 2.0, 2.5, 3.0, 4.0),
) -> dict[str, Any]:
    """Estimate achieved two-sided Wald power for H2 interaction given SE(beta_int)."""
    if not math.isfinite(se_interaction) or se_interaction <= 0.0:
        return {"status": "invalid_se", "min_detectable_interaction_or": None, "grid": {}}
    z_crit = float(stats.norm.ppf(1.0 - alpha / 2.0))
    z_pow = float(stats.norm.ppf(target_power))
    grid: dict[str, float] = {}
    for or_val in candidate_ors:
        delta = abs(math.log(or_val)) / se_interaction
        pwr = float(stats.norm.sf(z_crit - delta) + stats.norm.cdf(-z_crit - delta))
        grid[f"OR_{or_val:g}"] = round(pwr, 4)
    min_beta = (z_crit + z_pow) * se_interaction
    return {
        "status": "ok",
        "se_interaction": round(se_interaction, 6),
        "alpha": alpha,
        "target_power": target_power,
        "min_detectable_interaction_or_gt1": round(float(math.exp(min_beta)), 3),
        "min_detectable_interaction_or_lt1": round(float(math.exp(-min_beta)), 3),
        "power_at_candidate_ors": grid,
    }


def format_pvalue(p: float | None, floor: float = 2.2e-16) -> str:
    """Format ultra-small p-values safely as `< 2.2e-16` instead of `0.0`."""
    if p is None or not math.isfinite(p):
        return "NA"
    if p < floor:
        return "< 2.2e-16"
    return f"{p:.4g}"


def build_numeric_design_matrix(
    y_values: Sequence[int] | NDArray[np.int64],
    numeric_predictors: Sequence[tuple[str, Sequence[float] | NDArray[np.float64]]],
    categorical_predictors: Sequence[tuple[str, Sequence[str], str]] = (),
    interaction_pairs: Sequence[tuple[str, str]] = (),
) -> tuple[NDArray[np.float64], NDArray[np.int64], list[str]]:
    """Build deterministic numeric design matrix X (with intercept) and outcome y."""
    y_vec = np.asarray(y_values, dtype=np.int64)
    n = len(y_vec)
    cols: list[NDArray[np.float64]] = [np.ones(n, dtype=np.float64)]
    names: list[str] = ["(Intercept)"]
    by_name: dict[str, NDArray[np.float64]] = {}

    for col_name, vals in numeric_predictors:
        arr = np.asarray(vals, dtype=np.float64)
        if len(arr) != n:
            raise ValueError(f"Predictor {col_name} length mismatch ({len(arr)} vs {n})")
        cols.append(arr)
        names.append(col_name)
        by_name[col_name] = arr

    for col_name, raw_cats, preferred_ref in categorical_predictors:
        if len(raw_cats) != n:
            raise ValueError(f"Categorical {col_name} length mismatch ({len(raw_cats)} vs {n})")
        str_vals = [str(v) if str(v).strip() else "Unknown" for v in raw_cats]
        levels = sorted(set(str_vals))
        if len(levels) <= 1:
            continue
        if preferred_ref in levels:
            ref = preferred_ref
        else:
            counts: dict[str, int] = {}
            for s in str_vals:
                counts[s] = counts.get(s, 0) + 1
            ref = max(counts, key=lambda k: (counts[k], k))
        for lvl in levels:
            if lvl == ref:
                continue
            ind = np.array([1.0 if s == lvl else 0.0 for s in str_vals], dtype=np.float64)
            if float(np.std(ind)) == 0.0:
                continue
            cols.append(ind)
            names.append(f"{col_name}[{lvl}]")

    for left, right in interaction_pairs:
        if left in by_name and right in by_name:
            cols.append(by_name[left] * by_name[right])
            names.append(f"{left}:{right}")

    return np.column_stack(cols).astype(np.float64), y_vec, names
