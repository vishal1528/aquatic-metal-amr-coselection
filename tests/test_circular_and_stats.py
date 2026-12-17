"""Unit and property-based tests for circular coordinates, Fisher/BH-FDR, and permutation nulls."""

from __future__ import annotations

import math

import numpy as np
import pytest
from hypothesis import given, settings
from hypothesis import strategies as st
from scipy import stats
from statsmodels.stats.multitest import multipletests

from amrlib.stats_utils import (
    DualPlasmidSpec,
    apply_bh_fdr,
    circular_edge_distance_kb,
    circular_interval_midpoint,
    circular_midpoint_distance_kb,
    fisher_exact_with_ci,
    place_nonoverlapping_circular_genes,
    run_circular_proximity_permutations,
)


def test_circular_distance_wrap_around_and_origin() -> None:
    """Positions near 0 and L wrap cleanly around the origin."""
    length_bp = 100000
    assert circular_midpoint_distance_kb(500.0, 99500.0, length_bp) == pytest.approx(1.0)
    assert circular_midpoint_distance_kb(0.0, 100000.0, length_bp) == pytest.approx(0.0)
    assert circular_midpoint_distance_kb(10.0, 10.0, length_bp) == pytest.approx(0.0)
    assert circular_midpoint_distance_kb(0.0, 50000.0, length_bp) == pytest.approx(50.0)


def test_circular_interval_midpoint_origin_spanning() -> None:
    """Origin-spanning CDS [9850, 10000) + [0, 150) has midpoint at 0.0 mod 10000."""
    mid = circular_interval_midpoint(9850, 150, 10000, spans_origin=True)
    assert mid == pytest.approx(0.0)
    mid_shifted = circular_interval_midpoint(9900, 300, 10000, spans_origin=True)
    # length = 100 + 300 = 400 -> 9900 + 200 = 10100 mod 10000 = 100.0
    assert mid_shifted == pytest.approx(100.0)


def test_circular_edge_distance_overlap_and_wrap() -> None:
    """Edge distance handles overlapping, disjoint, and origin-wrapping intervals."""
    length_bp = 10000
    assert circular_edge_distance_kb(100, 500, 400, 800, length_bp) == pytest.approx(0.0)
    assert circular_edge_distance_kb(9800, 200, 100, 400, length_bp, spans_a=True) == pytest.approx(
        0.0
    )
    assert circular_edge_distance_kb(9500, 9900, 100, 500, length_bp) == pytest.approx(0.2)


def test_circular_tiny_and_invalid_inputs() -> None:
    """Tiny plasmid lengths work while invalid lengths/coordinates raise ValueError."""
    assert circular_midpoint_distance_kb(1.0, 9.0, 10) == pytest.approx(0.002)
    with pytest.raises(ValueError):
        circular_midpoint_distance_kb(1.0, 2.0, 0)
    with pytest.raises(ValueError):
        circular_midpoint_distance_kb(1.0, float("nan"), 1000)
    with pytest.raises(ValueError):
        circular_interval_midpoint(-1, 50, 1000)
    with pytest.raises(ValueError):
        circular_interval_midpoint(1000, 1050, 1000)


@given(
    length_bp=st.integers(min_value=2, max_value=500000),
    a=st.floats(min_value=0.0, max_value=1e6, allow_nan=False, allow_infinity=False),
    b=st.floats(min_value=0.0, max_value=1e6, allow_nan=False, allow_infinity=False),
)
@settings(max_examples=100)
def test_circular_distance_properties(length_bp: int, a: float, b: float) -> None:
    """Property check: symmetry, non-negativity, and d <= L / 2000 kb."""
    d_ab = circular_midpoint_distance_kb(a, b, length_bp)
    d_ba = circular_midpoint_distance_kb(b, a, length_bp)
    assert d_ab == pytest.approx(d_ba, abs=1e-12)
    assert 0.0 <= d_ab <= (length_bp / 2000.0) + 1e-12


def test_fisher_exact_matches_scipy_and_zero_cell_flag() -> None:
    """Fisher exact OR/CI matches scipy; zero-cell triggers Haldane display flag."""
    res = fisher_exact_with_ci(30, 10, 12, 48)
    expected_p = float(stats.fisher_exact([[30, 10], [12, 48]], alternative="two-sided").pvalue)
    assert res.pvalue == pytest.approx(expected_p)
    assert not res.haldane_anscombe_applied
    assert res.ci_low_exact < res.odds_ratio_exact < res.ci_high_exact

    zero_res = fisher_exact_with_ci(10, 0, 5, 25)
    assert zero_res.haldane_anscombe_applied
    assert math.isfinite(zero_res.odds_ratio_display)
    assert zero_res.ci_low_display < zero_res.odds_ratio_display < zero_res.ci_high_display

    with pytest.raises(ValueError):
        fisher_exact_with_ci(-1, 5, 5, 5)
    with pytest.raises(ValueError):
        fisher_exact_with_ci(0, 0, 0, 0)


def test_bh_fdr_edge_cases() -> None:
    """BH-FDR handles empty arrays, single values, ties, all-significant, and NaNs."""
    q_empty, r_empty = apply_bh_fdr([])
    assert len(q_empty) == 0 and len(r_empty) == 0

    q_single, r_single = apply_bh_fdr([0.01])
    assert q_single[0] == pytest.approx(0.01)
    assert bool(r_single[0]) is True

    p_with_nan = [0.001, float("nan"), 0.02, 0.02, 0.5]
    q_nan, r_nan = apply_bh_fdr(p_with_nan, alpha=0.05)
    assert math.isnan(q_nan[1])
    assert not bool(r_nan[1])
    _, exp_q, _, _ = multipletests([0.001, 0.02, 0.02, 0.5], alpha=0.05, method="fdr_bh")
    assert q_nan[[0, 2, 3, 4]] == pytest.approx(exp_q)

    q_all, r_all = apply_bh_fdr([1e-6, 1e-5, 1e-4])
    assert bool(np.all(r_all))
    assert np.all(q_all <= 0.05)


@given(
    pvals=st.lists(
        st.floats(min_value=0.0, max_value=1.0, allow_nan=False, allow_infinity=False),
        min_size=1,
        max_size=40,
    )
)
@settings(max_examples=50)
def test_bh_fdr_matches_statsmodels_property(pvals: list[float]) -> None:
    """BH-FDR matches statsmodels multipletests across arbitrary valid p-value vectors."""
    q_ours, rej_ours = apply_bh_fdr(pvals, alpha=0.05)
    rej_ref, q_ref, _, _ = multipletests(pvals, alpha=0.05, method="fdr_bh")
    assert q_ours == pytest.approx(q_ref)
    assert np.array_equal(rej_ours, rej_ref)


def test_nonoverlapping_circular_gene_placement_invariants() -> None:
    """Random placement preserves gene counts/lengths and guarantees zero overlap on circle."""
    rng = np.random.default_rng(12345)
    length_bp = 20000
    gene_lens = [900, 1200, 1500, 600, 800]
    for _ in range(30):
        placed = place_nonoverlapping_circular_genes(length_bp, gene_lens, rng)
        assert len(placed) == len(gene_lens)
        for i in range(len(placed)):
            for j in range(i + 1, len(placed)):
                s_i, e_i, _ = placed[i]
                s_j, e_j, _ = placed[j]
                spans_i = e_i < s_i
                spans_j = e_j < s_j
                d_edge = circular_edge_distance_kb(s_i, e_i, s_j, e_j, length_bp, spans_i, spans_j)
                assert d_edge >= 0.0
        # Exact sum of occupied bases via interval coverage
        occupied = np.zeros(length_bp, dtype=int)
        for (s, _e, _), gl in zip(placed, gene_lens, strict=True):
            idxs = np.arange(s, s + gl) % length_bp
            occupied[idxs] += 1
        assert int(occupied.max()) == 1
        assert int(occupied.sum()) == sum(gene_lens)


def test_permutation_null_reproducibility_and_empty_input() -> None:
    """Same seed produces identical permutation summary; empty input exits cleanly."""
    empty_res = run_circular_proximity_permutations([], n_permutations=100, seed=42)
    assert empty_res.status == "no_dual_carriers"
    assert empty_res.n_plasmids == 0
    assert empty_res.p_median_closer is None

    specs = [
        DualPlasmidSpec(
            plasmid_id="P1",
            length_bp=80000,
            mrg_lengths_bp=(1200, 900),
            arg_lengths_bp=(850,),
            obs_min_dist_kb=1.5,
            cds_midpoints_bp=(1000.0, 2500.0, 12000.0, 35000.0, 65000.0),
        ),
        DualPlasmidSpec(
            plasmid_id="P2",
            length_bp=120000,
            mrg_lengths_bp=(1000,),
            arg_lengths_bp=(1100, 900),
            obs_min_dist_kb=2.0,
            cds_midpoints_bp=(2000.0, 4000.0, 30000.0, 75000.0, 100000.0),
        ),
    ]
    r1 = run_circular_proximity_permutations(
        specs, n_permutations=200, seed=20250531, null_model="uniform_nonoverlapping"
    )
    r2 = run_circular_proximity_permutations(
        specs, n_permutations=200, seed=20250531, null_model="uniform_nonoverlapping"
    )
    assert r1 == r2
    assert r1.status == "ok"
    assert 0.0 < (r1.p_median_closer or 0.0) <= 1.0

    r_cds = run_circular_proximity_permutations(
        specs, n_permutations=200, seed=20250531, null_model="cds_anchors"
    )
    assert r_cds.status == "ok"
    assert r_cds.null_model == "cds_anchors"
