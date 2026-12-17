"""Tests for covariate matching, SMD balance, power, config, and empty-input resilience."""

from __future__ import annotations

import importlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from amrlib.config import load_config, sha256_file, update_run_metadata
from amrlib.derep import cluster_redundant_plasmids
from amrlib.matching import (
    _allocate_quota,
    assign_bins,
    build_balance_table,
    compute_min_detectable_or,
    compute_smd_continuous,
    matched_sample_groups,
)


def test_matching_stratified_balance_and_no_padding() -> None:
    """Matching aligns Group B to Group A strata without padding when pool is smaller."""
    rows = []
    for i in range(10):
        rows.append(
            {
                "plasmid_accession": f"A_ENT_{i}",
                "isolation_group": "Group_A",
                "host_family": "Enterobacteriaceae",
                "size_bin": "50-100kb",
                "year_bin": "2016-2020",
                "country": "India" if i == 0 else "Germany",
                "region": "South Asia" if i == 0 else "Europe",
                "length_bp": 70000 + i * 100,
                "log10_length_bp": np.log10(70000 + i * 100),
                "gc_pct": 51.0,
            }
        )
    for i in range(6):
        rows.append(
            {
                "plasmid_accession": f"B_ENT_{i}",
                "isolation_group": "Group_B",
                "host_family": "Enterobacteriaceae",
                "size_bin": "50-100kb",
                "year_bin": "2016-2020",
                "country": "India" if i == 0 else "France",
                "region": "South Asia" if i == 0 else "Europe",
                "length_bp": 70200 + i * 100,
                "log10_length_bp": np.log10(70200 + i * 100),
                "gc_pct": 51.2,
            }
        )
    # Unmatched Group A only stratum should not be padded
    rows.append(
        {
            "plasmid_accession": "A_PSE_ONLY",
            "isolation_group": "Group_A",
            "host_family": "Pseudomonadaceae",
            "size_bin": ">=200kb",
            "year_bin": ">=2021",
            "country": "China",
            "region": "East Asia",
            "length_bp": 250000,
            "log10_length_bp": np.log10(250000),
            "gc_pct": 58.0,
        }
    )

    df = pd.DataFrame(rows)
    sel1, info1 = matched_sample_groups(
        df,
        group_col="isolation_group",
        group_a_label="Group_A",
        group_b_label="Group_B",
        target_per_group=50,
        seed=20250531,
    )
    sel2, _ = matched_sample_groups(
        df,
        group_col="isolation_group",
        group_a_label="Group_A",
        group_b_label="Group_B",
        target_per_group=50,
        seed=20250531,
    )
    assert sel1["plasmid_accession"].tolist() == sel2["plasmid_accession"].tolist()
    assert len(sel1) == 12
    assert "A_ENT_0" in sel1["plasmid_accession"].tolist()
    assert "B_ENT_0" in sel1["plasmid_accession"].tolist()
    assert info1["achievable_matched_per_group"] == 6

    bal = build_balance_table(sel1, "isolation_group", "Group_A", "Group_B")
    fam_smd = bal.loc[bal["covariate"] == "host_family", "abs_smd"].max()
    size_smd = bal.loc[bal["covariate"] == "size_bin", "abs_smd"].max()
    assert fam_smd == pytest.approx(0.0)
    assert size_smd == pytest.approx(0.0)

    # Also test downsampling when pool > target_per_group
    sel_small, info_small = matched_sample_groups(
        df,
        group_col="isolation_group",
        group_a_label="Group_A",
        group_b_label="Group_B",
        target_per_group=4,
        seed=20250531,
    )
    assert len(sel_small) == 8
    assert info_small["selected_per_group"] == 4


def test_quota_allocation_and_smd_edge_cases() -> None:
    """Hamilton quota allocation hits exact target; SMD handles constant series safely."""
    caps = {("Ent", "10-50kb"): 30, ("Pse", "50-100kb"): 20, ("Aer", ">=200kb"): 15}
    alloc = _allocate_quota(caps, target=25)
    assert sum(alloc.values()) == 25
    assert all(alloc[k] <= caps[k] for k in caps)

    assert compute_smd_continuous(pd.Series([1.0, 1.0]), pd.Series([1.0, 1.0])) == 0.0
    assert compute_smd_continuous(pd.Series([1.0]), pd.Series([2.0, 3.0])) == 0.0


def test_genbank_batch_splitting_helpers() -> None:
    """Multi-record GenBank text splits cleanly into per-accession records."""
    mod = importlib.import_module("01_fetch_plasmids")
    fixture_txt = (Path(__file__).parent / "fixtures" / "sample_plasmid.gbk").read_text(
        encoding="utf-8"
    )
    combined = fixture_txt + "\n" + fixture_txt.replace("TEST_PLASMID_1", "TEST_PLASMID_2")
    recs = mod._split_genbank_records(combined)
    assert len(recs) == 2
    ver, loc = mod._extract_locus_version_from_gbk_text(recs[1])
    assert ver == "TEST_PLASMID_2.1"
    assert loc == "TEST_PLASMID_2"


def test_empty_inputs_across_helpers() -> None:
    """Empty inputs return clean empty structures instead of crashing."""
    empty_df = pd.DataFrame(
        columns=[
            "plasmid_accession",
            "isolation_group",
            "host_family",
            "size_bin",
            "year_bin",
            "country",
        ]
    )
    sel, info = matched_sample_groups(
        empty_df,
        group_col="isolation_group",
        group_a_label="Group_A",
        group_b_label="Group_B",
    )
    assert sel.empty
    assert info["achievable_matched_per_group"] == 0
    bal = build_balance_table(empty_df, "isolation_group", "Group_A", "Group_B")
    assert bal.empty

    derep_empty = cluster_redundant_plasmids(empty_df, "plasmid_accession", [], 0.001)
    assert derep_empty.n_input == 0 and derep_empty.kept_ids == []

    mod = importlib.import_module("01_fetch_plasmids")
    rep = mod.build_phase1_report(
        summary={
            "generated_utc": "2026-12-17T00:00:00Z",
            "plsdb_release_version": "2024_05_31_v2",
            "plsdb_figshare_doi": "10.6084/m9.figshare.27252609.v2",
            "random_seed": 1,
            "funnel": [],
            "final_total": 0,
            "final_n_group_a": 0,
            "final_n_group_b": 0,
            "dereplication": {"n_removed": 0, "n_input": 0, "n_clusters": 0, "max_cluster_size": 0},
            "sourmash_postfetch_pairs_le_threshold": 0,
            "sourmash_threshold": 0.001,
            "cds_total_extracted": 0,
            "pseudogenes_skipped": 0,
            "origin_wrapping_cds": 0,
            "group_distributions": {},
            "power_analysis": [],
        },
        df_selected=pd.DataFrame(),
        balance_df=pd.DataFrame(),
        warnings_list=["No eligible plasmids matched criteria."],
    )
    assert "No eligible plasmids matched criteria." in rep


def test_power_monotonic_and_binning() -> None:
    """Larger sample sizes yield smaller minimum detectable odds ratios."""
    p_small = compute_min_detectable_or(50, 50, baseline_prevalences=(0.25,))
    p_large = compute_min_detectable_or(250, 250, baseline_prevalences=(0.25,))
    assert p_large[0]["min_detectable_or"] < p_small[0]["min_detectable_or"]

    s = pd.Series([5000, 75000, None])
    binned = assign_bins(s, [0, 10000, 100000], ["<10kb", "10-100kb"])
    assert binned.tolist() == ["<10kb", "10-100kb", "Unknown"]


def test_config_sha256_and_run_metadata(tmp_path: Path) -> None:
    """Config loads validly and run_metadata merges sections atomically."""
    cfg = load_config()
    assert cfg["project"]["random_seed"] == 20250531
    assert cfg["screening"]["identity_min_pct"] == 80.0

    f = tmp_path / "sample.txt"
    f.write_text("hello", encoding="utf-8")
    assert len(sha256_file(f)) == 64

    meta_path = tmp_path / "run_metadata.json"
    update_run_metadata(meta_path, "phase1", {"n": 10})
    update_run_metadata(meta_path, "phase2", {"hits": 25})
    loaded = json.loads(meta_path.read_text(encoding="utf-8"))
    assert loaded["phase1"]["n"] == 10
    assert loaded["phase2"]["hits"] == 25
