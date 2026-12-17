"""Unit tests for Phase 3b exploratory pipeline, formatting, <=10kb exclusion, and matrix variants."""

from __future__ import annotations

import importlib
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
import yaml

from amrlib.config import load_config
from amrlib.stats_utils import build_numeric_design_matrix, format_pvalue

phase3b_mod = importlib.import_module("03b_exploratory")


def test_format_pvalue_and_build_numeric_design_matrix() -> None:
    """format_pvalue guards ultra-small / NaN p-values and design matrix encodes refs cleanly."""
    assert format_pvalue(0.0) == "< 2.2e-16"
    assert format_pvalue(1e-20) == "< 2.2e-16"
    assert format_pvalue(None) == "NA"
    assert format_pvalue(float("nan")) == "NA"
    assert format_pvalue(0.034567) == "0.03457"

    x_mat, y_vec, names = build_numeric_design_matrix(
        [1, 0, 1, 0],
        numeric_predictors=[("arg", [1.0, 0.0, 1.0, 0.0]), ("len2", [0.5, -0.5, 1.0, -1.0])],
        categorical_predictors=[("fam", ["A", "B", "A", "C"], "A")],
        interaction_pairs=[("arg", "len2")],
    )
    assert y_vec.tolist() == [1, 0, 1, 0]
    assert names == ["(Intercept)", "arg", "len2", "fam[B]", "fam[C]", "arg:len2"]
    assert x_mat.shape == (4, 6)

    with pytest.raises(ValueError):
        build_numeric_design_matrix([1, 0], numeric_predictors=[("bad", [1.0])])


def test_gt10kb_non_integron_exclusion_and_empty_phase3b(tmp_path: Path) -> None:
    """ARGs <=10 kb from intI1 are excluded under strict H3b check; empty input exits cleanly."""
    hits = pd.DataFrame(
        [
            {
                "plasmid_accession": "P1",
                "plasmid_length_bp": 50000,
                "gene_class": "INTI1",
                "midpoint_bp": 1000.0,
                "is_non_integron_arg": False,
            },
            {
                "plasmid_accession": "P1",
                "plasmid_length_bp": 50000,
                "gene_class": "ARG",
                "midpoint_bp": 6000.0,
                "is_non_integron_arg": True,
            },
            {
                "plasmid_accession": "P2",
                "plasmid_length_bp": 50000,
                "gene_class": "INTI1",
                "midpoint_bp": 1000.0,
                "is_non_integron_arg": False,
            },
            {
                "plasmid_accession": "P2",
                "plasmid_length_bp": 50000,
                "gene_class": "ARG",
                "midpoint_bp": 25000.0,
                "is_non_integron_arg": True,
            },
            {
                "plasmid_accession": "P3",
                "plasmid_length_bp": 50000,
                "gene_class": "ARG",
                "midpoint_bp": 49500.0,
                "is_non_integron_arg": True,
            },
            {
                "plasmid_accession": "P3",
                "plasmid_length_bp": 50000,
                "gene_class": "INTI1",
                "midpoint_bp": 500.0,
                "is_non_integron_arg": False,
            },
        ]
    )
    # P1: 5 kb <= 10 kb (excluded); P2: 24 kb > 10 kb (kept); P3: circular wrap 1 kb <= 10 kb (excluded)
    kept = phase3b_mod._compute_gt10kb_non_integron_arg_plasmids(hits, proximity_kb=10.0)
    assert kept == {"P2"}

    cfg = load_config(Path("config/config.yaml"))
    cfg_loc = dict(cfg)
    cfg_loc["paths"] = {
        "data_metadata": str(tmp_path / "meta"),
        "results": str(tmp_path / "res"),
        "data_raw_faa": str(tmp_path / "faa"),
    }
    cfg_loc["tools"] = {**cfg["tools"], "rscript": None}
    cfg_p = tmp_path / "cfg.yaml"
    cfg_p.write_text(yaml.safe_dump(cfg_loc), encoding="utf-8")
    (tmp_path / "meta").mkdir()
    (tmp_path / "res").mkdir()
    pd.DataFrame(columns=["plasmid_accession", "length_bp"]).to_csv(
        tmp_path / "meta" / "plasmids_selected.csv", index=False
    )
    pd.DataFrame(
        columns=[
            "plasmid_accession",
            "gene_class",
            "gene_symbol",
            "metal_or_drug_class",
            "midpoint_bp",
            "plasmid_length_bp",
        ]
    ).to_csv(tmp_path / "res" / "gene_hits.csv", index=False)
    pd.DataFrame(columns=["plasmid_accession"]).to_csv(
        tmp_path / "res" / "plasmid_context.csv", index=False
    )
    empty_out = phase3b_mod.run_phase3b_exploratory(cfg_p)
    assert empty_out["status"] == "no_plasmids"


def test_matrix_variant_survival_tracking() -> None:
    """Matrix robustness tracks original 15 pairs and separates Fisher vs Firth variants."""
    rng = np.random.default_rng(11)
    n = 40
    df_sub = pd.DataFrame(
        {
            "plasmid_accession": [f"P{i}" for i in range(n)],
            "host_family": ["Enterobacteriaceae"] * 20 + ["Moraxellaceae"] * 20,
            "log2_length_c": np.concatenate([np.ones(20) * 1.5, np.ones(20) * -1.5]),
        }
    )
    # Hg & AMINOGLYCOSIDE co-occur cleanly on large Enterobacteriaceae plasmids (all in first 10)
    rows_h = []
    for i in range(10):
        rows_h.append(
            {
                "plasmid_accession": f"P{i}",
                "gene_class": "MRG",
                "collapsed_metal_class": "Hg",
                "is_primary_arg": False,
                "is_non_integron_arg": False,
                "metal_or_drug_class": "Hg",
            }
        )
        rows_h.append(
            {
                "plasmid_accession": f"P{i}",
                "gene_class": "ARG",
                "collapsed_metal_class": "",
                "is_primary_arg": True,
                "is_non_integron_arg": True,
                "metal_or_drug_class": "AMINOGLYCOSIDE",
            }
        )
    # Make extra non-overlapping carriers
    for i in range(10, 14):
        rows_h.append(
            {
                "plasmid_accession": f"P{i}",
                "gene_class": "MRG",
                "collapsed_metal_class": "Hg",
                "is_primary_arg": False,
                "is_non_integron_arg": False,
                "metal_or_drug_class": "Hg",
            }
        )
    for i in range(14, 18):
        rows_h.append(
            {
                "plasmid_accession": f"P{i}",
                "gene_class": "ARG",
                "collapsed_metal_class": "",
                "is_primary_arg": True,
                "is_non_integron_arg": True,
                "metal_or_drug_class": "AMINOGLYCOSIDE",
            }
        )

    hits_sub = pd.DataFrame(rows_h)
    orig = {("Hg", "AMINOGLYCOSIDE"), ("Hg", "RARE_MISSING")}
    r_fish, s_fish = phase3b_mod._evaluate_matrix_variant(
        "v_fish", df_sub, hits_sub, False, False, orig, min_carriers=5, min_expected=1.0, alpha=0.05
    )
    r_firth, s_firth = phase3b_mod._evaluate_matrix_variant(
        "v_firth", df_sub, hits_sub, False, True, orig, min_carriers=5, min_expected=1.0, alpha=0.05
    )
    assert len(r_fish) == 2 and s_fish["orig_15_surviving_bh"] == ["Hg::AMINOGLYCOSIDE"]
    assert "Hg::RARE_MISSING" in s_fish["orig_15_lost_or_ineligible"]
    assert len(r_firth) == 2 and s_firth["m_eligible"] == 1
    assert np.isfinite(rng.random())
