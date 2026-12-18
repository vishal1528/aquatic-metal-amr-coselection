"""End-to-end consistency tests across results/, docs/, paper/, README.md, and workflow metadata."""

from __future__ import annotations

import importlib
import json
import re
from pathlib import Path

import pandas as pd
import pytest
import yaml

from amrlib.paper import compute_paper_macros, parse_macros_tex
from amrlib.report import build_report_context


def test_render_pipeline_dag_helper(tmp_path: Path) -> None:
    """Verify render_pipeline_dag produces a non-empty PNG image."""
    mod = importlib.import_module("05_make_figures")
    out_png = tmp_path / "dag.png"
    res = mod.render_pipeline_dag(out_png)
    assert res == out_png
    assert out_png.exists() and out_png.stat().st_size > 10_000


def test_cross_artifact_end_to_end_consistency() -> None:
    """Verify every published metric across results/, docs/, paper/, README.md, and CITATION.cff matches."""
    repo_root = Path(__file__).resolve().parents[1]
    res_dir = repo_root / "results"
    if not (res_dir / "coselection_stats.json").exists():
        pytest.skip("Real results/ artifacts not present in environment")

    p1 = json.loads((res_dir / "phase1_summary.json").read_text(encoding="utf-8"))
    p2 = json.loads((res_dir / "phase2_screen_summary.json").read_text(encoding="utf-8"))
    cs = json.loads((res_dir / "coselection_stats.json").read_text(encoding="utf-8"))
    p3b = json.loads((res_dir / "phase3b_exploratory.json").read_text(encoding="utf-8"))
    p4 = json.loads((res_dir / "phase4_phylo_summary.json").read_text(encoding="utf-8"))
    lad = pd.read_csv(res_dir / "phase3b_h1_ladder.csv")
    tn21 = pd.read_csv(res_dir / "tn21_flag_breakdown.csv")

    readme = (repo_root / "README.md").read_text(encoding="utf-8")
    html_txt = (repo_root / "docs" / "index.html").read_text(encoding="utf-8")
    tex_txt = (repo_root / "paper" / "technical_note.tex").read_text(encoding="utf-8")
    changelog = (repo_root / "CHANGELOG.md").read_text(encoding="utf-8")
    snake_txt = (repo_root / "Snakefile").read_text(encoding="utf-8")
    cit_data = yaml.safe_load((repo_root / "CITATION.cff").read_text(encoding="utf-8"))
    macros = parse_macros_tex(repo_root / "paper" / "macros.tex")
    ctx = build_report_context(res_dir)

    # 1. Pipeline DAG exists & README links it
    dag_path = res_dir / "pipeline_dag.png"
    assert dag_path.exists() and dag_path.stat().st_size > 20_000
    assert "results/pipeline_dag.png" in readme

    # 2. CITATION.cff v1.0.0 & metadata consistency
    assert cit_data["cff-version"] == "1.2.0"
    assert cit_data["version"] == "1.0.0"
    assert "abstract" in cit_data and len(cit_data["abstract"]) > 100
    assert "references" in cit_data and len(cit_data["references"]) >= 3

    # 3. Snakefile covers all 9 scripts and all final artifacts
    for script in [
        "01_fetch_plasmids.py",
        "02_screen_genes.py",
        "02b_mobility_context.py",
        "03_coselection.py",
        "03b_exploratory.py",
        "04_phylo_merA.py",
        "05_make_figures.py",
        "06_build_report.py",
        "07_build_paper.py",
    ]:
        assert script in snake_txt, f"Missing script in Snakefile: {script}"
    assert "results/pipeline_dag.png" in snake_txt
    assert "docs/index.html" in snake_txt
    assert "paper/technical_note.pdf" in snake_txt

    # 4. Paper macros and report context match raw results/ identically
    assert macros == compute_paper_macros(res_dir, config_path=repo_root / "config" / "config.yaml")
    n_total = str(int(p1["final_total"]))
    n_a = str(int(p1["final_n_group_a"]))
    n_b = str(int(p1["final_n_group_b"]))
    funnel_raw = f"{int(p1['funnel'][0]['remaining']):,}"
    h1_aor = (
        f"{float(cs['regression_models']['h1_additive_firth']['terms']['ARG']['odds_ratio']):.3f}"
    )
    len_or = f"{float(lad[lad['step'] == '5_full_multivariable']['len_doubling_aor'].iloc[0]):.2f}"
    h3b_or = f"{float(cs['fisher_tests']['h3b_inti1_vs_dual_non_integron_all']['odds_ratio_display']):.2f}"
    h3b_arg_or = f"{float(p3b['h3b_robustness_and_decomposition']['b_iv_decomp_inti1_vs_non_integron_arg_alone']['firth_adjusted']['terms']['has_inti1']['odds_ratio']):.2f}"
    h3b_mrg_or = f"{float(p3b['h3b_robustness_and_decomposition']['b_iv_decomp_inti1_vs_mrg_alone']['firth_adjusted']['terms']['has_inti1']['odds_ratio']):.2f}"
    h4_obs = f"{float(cs['h4_circular_proximity']['primary_midpoint_null1_uniform']['obs_median_min_d_kb']):.2f}"
    h2_or = f"{float(cs['regression_models']['h2_interaction_firth_exploratory']['terms']['ARG:group_is_A']['odds_ratio']):.3f}"
    grp_arg = f"{float(p3b['descriptive_group_effects_exploratory']['has_arg_primary']['firth_adjusted']['terms']['group_is_A']['odds_ratio']):.2f}"
    grp_int = f"{float(p3b['descriptive_group_effects_exploratory']['has_inti1']['firth_adjusted']['terms']['group_is_A']['odds_ratio']):.2f}"
    grp_mrg = f"{float(p3b['descriptive_group_effects_exploratory']['has_mrg']['firth_adjusted']['terms']['group_is_A']['odds_ratio']):.2f}"

    for doc_name, txt in [
        ("README.md", readme),
        ("CHANGELOG.md", changelog),
        ("docs/index.html", html_txt),
    ]:
        for token in [
            n_total,
            n_a,
            n_b,
            funnel_raw,
            h1_aor,
            len_or,
            h3b_or,
            h3b_arg_or,
            h3b_mrg_or,
            h4_obs,
            h2_or,
            grp_arg,
            grp_int,
            grp_mrg,
            str(len(tn21)),
            f"{int(p2['total_hits_blastx']):,}",
            str(int(p4["merA_primary"]["n_cohort_sequences"])),
            str(int(p4["arsC_secondary"]["n_cohort_sequences"])),
        ]:
            assert token in txt, f"Token {token!r} missing from {doc_name}"

    assert ctx.metrics["n_total"] == n_total
    assert ctx.metrics["h1_adj_or"] == h1_aor
    assert ctx.metrics["len_doubling_or"] == len_or
    assert macros["ValNTotal"] == n_total
    assert macros["ValHOneAdjOR"] == h1_aor
    assert macros["ValLadFiveLenOR"] == len_or
    assert macros["ValHThreeBFisherOR"] == h3b_or
    assert macros["ValHFourObsMed"] == h4_obs
    assert macros["ValHTwoRatioOR"] == h2_or
    assert macros["ValTnTotal"] == str(len(tn21))

    # 5. Global terminology & p=0.0 hygiene across published docs
    for doc_name, txt in [
        ("README.md", readme),
        ("CITATION.cff", (repo_root / "CITATION.cff").read_text(encoding="utf-8")),
        ("CHANGELOG.md", changelog),
        ("LICENSE", (repo_root / "LICENSE").read_text(encoding="utf-8")),
        ("docs/index.html", html_txt),
        ("paper/technical_note.tex", tex_txt),
    ]:
        cleaned = txt.lower().replace("group_a_polluted_aquatic_wastewater", "")
        assert "polluted" not in cleaned, f"'polluted' found in {doc_name}"
        assert "no co-selection" not in cleaned, f"'no co-selection' found in {doc_name}"
        assert re.search(r"p\s*=\s*0\.0+(?!\d)", txt) is None, f"literal p=0.0 in {doc_name}"
