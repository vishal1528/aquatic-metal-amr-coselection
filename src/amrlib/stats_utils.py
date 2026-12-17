"""Statistical and circular-coordinate primitives for plasmid co-selection analysis."""

from __future__ import annotations

import math
from collections.abc import Sequence
from dataclasses import dataclass

import numpy as np
from numpy.typing import NDArray
from scipy import stats
from statsmodels.stats.contingency_tables import Table2x2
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


def apply_bh_fdr(
    pvalues: Sequence[float] | NDArray[np.float64],
    alpha: float = 0.05,
) -> tuple[NDArray[np.float64], NDArray[np.bool_]]:
    """Apply Benjamini-Hochberg FDR adjustment preserving NaNs and handling empty arrays."""
    arr = np.asarray(pvalues, dtype=np.float64)
    if arr.size == 0:
        return np.empty(0, dtype=np.float64), np.empty(0, dtype=np.bool_)

    valid_mask = np.isfinite(arr)
    qvals = np.full(arr.shape, np.nan, dtype=np.float64)
    reject = np.zeros(arr.shape, dtype=np.bool_)

    if np.any(valid_mask):
        valid_p = arr[valid_mask]
        if np.any((valid_p < 0.0) | (valid_p > 1.0)):
            raise ValueError("All finite p-values must lie in [0, 1]")
        rej_valid, q_valid, _, _ = multipletests(valid_p, alpha=alpha, method="fdr_bh")
        qvals[valid_mask] = q_valid
        reject[valid_mask] = rej_valid

    return qvals, reject


@dataclass(frozen=True)
class DualPlasmidSpec:
    """Per-plasmid gene geometry specification for circular proximity permutation nulls."""

    plasmid_id: str
    length_bp: int
    mrg_lengths_bp: tuple[int, ...]
    arg_lengths_bp: tuple[int, ...]
    obs_min_dist_kb: float
    cds_midpoints_bp: tuple[float, ...] = ()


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
) -> PermutationNullSummary:
    """Evaluate H4 spatial clustering against a circular gene-length-aware or CDS-anchor null."""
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
        )

    if null_model not in {"uniform_nonoverlapping", "cds_anchors"}:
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
                mrg_mids = [placed[i][2] for i in range(n_mrg)]
                arg_mids = [placed[i][2] for i in range(n_mrg, n_mrg + n_arg)]
            else:
                n_cds = len(spec.cds_midpoints_bp)
                if n_cds < n_mrg + n_arg:
                    raise ValueError(
                        f"Plasmid {spec.plasmid_id} has fewer CDS anchors ({n_cds}) "
                        f"than MRG+ARG genes ({n_mrg + n_arg})"
                    )
                chosen = rng.choice(n_cds, size=n_mrg + n_arg, replace=False)
                mrg_mids = [spec.cds_midpoints_bp[int(i)] for i in chosen[:n_mrg]]
                arg_mids = [spec.cds_midpoints_bp[int(i)] for i in chosen[n_mrg:]]

            min_d = float("inf")
            for mm in mrg_mids:
                for am in arg_mids:
                    d_kb = circular_midpoint_distance_kb(mm, am, spec.length_bp)
                    if d_kb < min_d:
                        min_d = d_kb
            per_plasmid_min[p_idx] = min_d

        perm_medians[perm_i] = float(np.median(per_plasmid_min))
        perm_fracs[perm_i] = float(np.mean(per_plasmid_min < window_kb))

    k_closer = int(np.sum(perm_medians <= obs_median))
    k_enriched = int(np.sum(perm_fracs >= obs_frac))
    p_closer = float((k_closer + 1) / (n_permutations + 1))
    p_enriched = float((k_enriched + 1) / (n_permutations + 1))

    return PermutationNullSummary(
        status="ok",
        n_plasmids=len(plasmids),
        n_permutations=n_permutations,
        null_model=null_model,
        window_kb=window_kb,
        obs_median_min_d_kb=obs_median,
        null_mean_median_d_kb=float(np.mean(perm_medians)),
        null_ci95_low_d_kb=float(np.percentile(perm_medians, 2.5)),
        null_ci95_high_d_kb=float(np.percentile(perm_medians, 97.5)),
        p_median_closer=p_closer,
        obs_frac_lt_window=obs_frac,
        null_mean_frac_lt_window=float(np.mean(perm_fracs)),
        null_ci95_low_frac=float(np.percentile(perm_fracs, 2.5)),
        null_ci95_high_frac=float(np.percentile(perm_fracs, 97.5)),
        p_frac_enriched=p_enriched,
    )
