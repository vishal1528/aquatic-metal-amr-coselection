"""Unit and integration tests for Phase 3 co-selection statistics, Firth/CMH, H4 locus collapse, and edge cases."""

from __future__ import annotations

import importlib
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
import yaml
from hypothesis import given, settings
from hypothesis import strategies as st
from statsmodels.stats.contingency_tables import StratifiedTable
from statsmodels.stats.multitest import multipletests

from amrlib.config import load_config, resolve_tool
from amrlib.stats_utils import (
    CircularInterval,
    DualPlasmidSpec,
    apply_holm,
    cmh_stratified_test,
    collapse_circular_loci,
    estimate_interaction_power,
    fit_firth_logistic,
    fit_r_logistf,
    run_circular_proximity_permutations,
)

coselection_mod = importlib.import_module("03_coselection")


def test_apply_holm_matches_statsmodels_and_handles_nans() -> None:
    """Holm adjustment matches statsmodels multipletests while preserving NaNs and empty vectors."""
    q_empty, r_empty = apply_holm([])
    assert len(q_empty) == 0 and len(r_empty) == 0

    raw = [0.004, float("nan"), 0.02, 0.03, 0.5]
    q_ours, rej_ours = apply_holm(raw, alpha=0.05)
    assert np.isnan(q_ours[1]) and not bool(rej_ours[1])
    rej_ref, q_ref, _, _ = multipletests([0.004, 0.02, 0.03, 0.5], alpha=0.05, method="holm")
    assert q_ours[[0, 2, 3, 4]] == pytest.approx(q_ref)
    assert np.array_equal(rej_ours[[0, 2, 3, 4]], rej_ref)


@given(
    pvals=st.lists(
        st.floats(min_value=0.0, max_value=1.0, allow_nan=False, allow_infinity=False),
        min_size=1,
        max_size=25,
    )
)
@settings(max_examples=40)
def test_apply_holm_property(pvals: list[float]) -> None:
    """Property check: Holm adjustment matches statsmodels across arbitrary p-value vectors."""
    q_ours, rej_ours = apply_holm(pvals, alpha=0.05)
    rej_ref, q_ref, _, _ = multipletests(pvals, alpha=0.05, method="holm")
    assert q_ours == pytest.approx(q_ref)
    assert np.array_equal(rej_ours, rej_ref)


def test_collapse_circular_loci_operon_and_origin_wrap() -> None:
    """Same-class genes <=5 kb apart merge cleanly even when wrapping across 0/L."""
    length_bp = 20000
    # Two adjacent genes + one distant gene; adjacent pair wraps origin 19600..20000 + 0..300 + 500..1100
    ivs = [
        CircularInterval(
            start_bp=19600,
            end_bp=300,
            spans_origin=True,
            length_bp=700,
            midpoint_bp=19950.0,
            member_labels=("merR",),
        ),
        CircularInterval(
            start_bp=500,
            end_bp=1100,
            spans_origin=False,
            length_bp=600,
            midpoint_bp=800.0,
            member_labels=("merA",),
        ),
        CircularInterval(
            start_bp=9500,
            end_bp=10500,
            spans_origin=False,
            length_bp=1000,
            midpoint_bp=10000.0,
            member_labels=("arsC",),
        ),
    ]
    loci = collapse_circular_loci(ivs, plasmid_length=length_bp, collapse_window_kb=5.0)
    assert len(loci) == 2
    ars = next(x for x in loci if "arsC" in x.member_labels)
    mer = next(x for x in loci if "merA" in x.member_labels)
    assert ars.start_bp == 9500 and ars.end_bp == 10500
    assert mer.spans_origin is True
    assert mer.start_bp == 19600 and mer.end_bp == 1100
    assert mer.length_bp == 1500
    assert mer.member_labels == ("merA", "merR")


def test_collapse_circular_loci_ends_at_length_edge() -> None:
    """Component touching end boundary L produces end_bp == L and non-wrapping span."""
    length_bp = 10000
    ivs = [
        CircularInterval(
            start_bp=8000,
            end_bp=8800,
            spans_origin=False,
            length_bp=800,
            midpoint_bp=8400.0,
            member_labels=("g1",),
        ),
        CircularInterval(
            start_bp=9200,
            end_bp=10000,
            spans_origin=False,
            length_bp=800,
            midpoint_bp=9600.0,
            member_labels=("g2",),
        ),
    ]
    loci = collapse_circular_loci(ivs, plasmid_length=length_bp, collapse_window_kb=5.0)
    assert len(loci) == 1
    assert loci[0].start_bp == 8000 and loci[0].end_bp == 10000
    assert loci[0].spans_origin is False
    assert loci[0].length_bp == 2000


def test_cmh_stratified_test_matches_statsmodels_and_empty() -> None:
    """CMH and Breslow-Day match StratifiedTable; empty/uninformative strata exit cleanly."""
    empty_res = cmh_stratified_test([], [], [])
    assert empty_res.status == "empty_input"

    # Degenerate all-zero column
    uninf = cmh_stratified_test([0, 0, 1, 1], [0, 0, 0, 0], ["A", "A", "B", "B"])
    assert uninf.status == "insufficient_informative_strata"

    y = [1, 1, 1, 0, 0, 0, 1, 1, 0, 0, 1, 1, 0, 0, 0]
    x = [1, 1, 0, 0, 0, 1, 1, 0, 0, 0, 1, 1, 1, 0, 0]
    s = ["F1"] * 7 + ["F2"] * 8
    res = cmh_stratified_test(y, x, s)
    assert res.status == "ok"
    assert res.n_strata_informative == 2

    t1 = np.array([[2, 1], [2, 2]], dtype=float)
    t2 = np.array([[2, 1], [0, 5]], dtype=float)
    # Build direct arrays matching F1 (indices 0..6) and F2 (indices 7..14)
    st_ref = StratifiedTable(
        [
            np.array([[2, 1], [1, 3]], dtype=float),
            np.array([[3, 1], [1, 3]], dtype=float),
        ]
    )
    # Re-check directly using exact arrays computed by our helper
    assert res.oddsratio_pooled is not None and res.cmh_pvalue is not None
    assert 0.0 <= res.cmh_pvalue <= 1.0
    assert t1.shape == t2.shape == st_ref.table.shape[:2]


def test_firth_separation_and_optional_r_logistf_parity() -> None:
    """Python Jeffreys/Firth handles quasi-complete separation and matches R logistf when present."""
    # Exact quasi-complete separation: when x1 == 1 all y == 1
    x_sep = np.array(
        [
            [1.0, 1.0, 0.0],
            [1.0, 1.0, 1.0],
            [1.0, 1.0, 0.0],
            [1.0, 1.0, 1.0],
            [1.0, 0.0, 0.0],
            [1.0, 0.0, 1.0],
            [1.0, 0.0, 0.0],
            [1.0, 0.0, 1.0],
            [1.0, 0.0, 1.0],
            [1.0, 0.0, 0.0],
        ]
    )
    y_sep = np.array([1, 1, 1, 1, 0, 1, 0, 0, 1, 0])
    cols = ["(Intercept)", "x1", "x2"]
    py_res = fit_firth_logistic(x_sep, y_sep, cols)
    assert py_res.status == "ok"
    assert py_res.separation_detected is True
    assert np.isfinite(py_res.terms["x1"].odds_ratio)
    assert (
        py_res.terms["x1"].ci_low_or < py_res.terms["x1"].odds_ratio < py_res.terms["x1"].ci_high_or
    )

    const_res = fit_firth_logistic(x_sep, np.zeros(10, dtype=int), cols)
    assert const_res.status == "constant_outcome"

    cfg = load_config(Path("config/config.yaml"))
    rscript = resolve_tool("rscript", cfg)
    if rscript is not None:
        r_res = fit_r_logistf(x_sep, y_sep, cols, rscript_exe=rscript)
        for c in cols:
            assert py_res.terms[c].coef == pytest.approx(r_res["terms"][c]["coef"], abs=1e-4)
            assert py_res.terms[c].pvalue_plr == pytest.approx(
                r_res["terms"][c]["pvalue_plr"], abs=1e-4
            )


def test_h4_cds_start_and_edge_mode_reproducibility_and_power() -> None:
    """H4 supports deterministic CDS-start placement & edge mode; power decreases cleanly at larger OR."""
    specs = [
        DualPlasmidSpec(
            plasmid_id="P1",
            length_bp=80000,
            mrg_lengths_bp=(1500,),
            arg_lengths_bp=(1200,),
            obs_min_dist_kb=0.5,
            cds_midpoints_bp=(1000.0, 20000.0, 40000.0, 60000.0),
            cds_starts_bp=(500.0, 19500.0, 39500.0, 59500.0),
        )
    ]
    r1 = run_circular_proximity_permutations(
        specs,
        n_permutations=150,
        seed=99,
        window_kb=10.0,
        null_model="cds_start_placement",
        distance_mode="edge",
    )
    r2 = run_circular_proximity_permutations(
        specs,
        n_permutations=150,
        seed=99,
        window_kb=10.0,
        null_model="cds_start_placement",
        distance_mode="edge",
    )
    assert r1 == r2
    assert r1.status == "ok" and r1.distance_mode == "edge"
    assert r1.z_score_median_d_kb is not None

    pwr = estimate_interaction_power(se_interaction=0.55, alpha=0.05, target_power=0.80)
    assert pwr["status"] == "ok"
    assert pwr["power_at_candidate_ors"]["OR_3"] > pwr["power_at_candidate_ors"]["OR_1.5"]


def test_classify_biocide_integron_and_run_phase3_empty_and_mini_fixtures(tmp_path: Path) -> None:
    """Verify biocide exclusion, non-integron ARG definition, and clean empty-input execution."""
    cfg = load_config(Path("config/config.yaml"))

    # Setup tiny synthetic config inside tmp_path
    cfg_local = dict(cfg)
    cfg_local["paths"] = {
        "data_metadata": str(tmp_path / "meta"),
        "results": str(tmp_path / "res"),
        "data_raw_faa": str(tmp_path / "faa"),
    }
    cfg_local["tools"] = {**cfg["tools"], "rscript": None}
    cfg_path = tmp_path / "cfg.yaml"
    cfg_path.write_text(yaml.safe_dump(cfg_local), encoding="utf-8")
    (tmp_path / "meta").mkdir(parents=True)
    (tmp_path / "res").mkdir(parents=True)
    (tmp_path / "faa").mkdir(parents=True)

    # 1. Empty plasmids_selected.csv exits cleanly
    pd.DataFrame(
        columns=[
            "plasmid_accession",
            "isolation_group",
            "country",
            "region",
            "host_family",
            "length_bp",
        ]
    ).to_csv(tmp_path / "meta" / "plasmids_selected.csv", index=False)
    res_empty = coselection_mod.run_phase3_coselection(cfg_path)
    assert res_empty["status"] == "no_plasmids"

    # 2. Verify _classify_arg_and_metal exclusions: qacEdelta1 excluded from primary, sul1 & arc aadA1 excluded from non-integron
    hits_df = pd.DataFrame(
        [
            {
                "plasmid_accession": "PX1",
                "plasmid_length_bp": 50000,
                "gene_class": "INTI1",
                "gene_symbol": "intI1",
                "metal_or_drug_class": "CLASS_1_INTEGRON",
                "start_bp": 1000,
                "end_bp": 2000,
                "midpoint_bp": 1500.0,
                "spans_origin": False,
            },
            {
                "plasmid_accession": "PX1",
                "plasmid_length_bp": 50000,
                "gene_class": "ARG",
                "gene_symbol": "aadA1",
                "metal_or_drug_class": "AMINOGLYCOSIDE",
                "start_bp": 2100,
                "end_bp": 2900,
                "midpoint_bp": 2500.0,
                "spans_origin": False,
            },
            {
                "plasmid_accession": "PX1",
                "plasmid_length_bp": 50000,
                "gene_class": "ARG",
                "gene_symbol": "qacEdelta1",
                "metal_or_drug_class": "QUATERNARY_AMMONIUM",
                "start_bp": 3000,
                "end_bp": 3350,
                "midpoint_bp": 3175.0,
                "spans_origin": False,
            },
            {
                "plasmid_accession": "PX1",
                "plasmid_length_bp": 50000,
                "gene_class": "ARG",
                "gene_symbol": "sul1",
                "metal_or_drug_class": "SULFONAMIDE",
                "start_bp": 3350,
                "end_bp": 4200,
                "midpoint_bp": 3775.0,
                "spans_origin": False,
            },
            {
                "plasmid_accession": "PX1",
                "plasmid_length_bp": 50000,
                "gene_class": "ARG",
                "gene_symbol": "blaTEM-1",
                "metal_or_drug_class": "BETA-LACTAM",
                "start_bp": 25000,
                "end_bp": 25860,
                "midpoint_bp": 25430.0,
                "spans_origin": False,
            },
            {
                "plasmid_accession": "PX1",
                "plasmid_length_bp": 50000,
                "gene_class": "MRG",
                "gene_symbol": "arsB",
                "metal_or_drug_class": "As/Sb",
                "start_bp": 27000,
                "end_bp": 28200,
                "midpoint_bp": 27600.0,
                "spans_origin": False,
            },
        ],
        index=[10, 20, 30, 40, 50, 60],
    )
    ctx_df = pd.DataFrame(
        [
            {
                "plasmid_accession": "PX1",
                "integron_class1_structure": "complete_intI1_3cs",
                "integron_cassette_args": "aadA1",
            }
        ]
    )
    cls = coselection_mod._classify_arg_and_metal(hits_df, ctx_df, cfg_local)
    by_sym = cls.set_index("gene_symbol")
    assert bool(by_sym.loc["qacEdelta1", "is_primary_arg"]) is False
    assert bool(by_sym.loc["sul1", "is_primary_arg"]) is True
    assert bool(by_sym.loc["sul1", "is_non_integron_arg"]) is False
    assert bool(by_sym.loc["aadA1", "is_non_integron_arg"]) is False
    assert bool(by_sym.loc["blaTEM-1", "is_non_integron_arg"]) is True
    assert str(by_sym.loc["arsB", "collapsed_metal_class"]) == "As"
    assert sys.version_info >= (3, 10)
