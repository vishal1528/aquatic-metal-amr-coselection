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

    # 2. CITATION.cff v1.0.0 & real author metadata consistency
    cfg_data = yaml.safe_load((repo_root / "config" / "config.yaml").read_text(encoding="utf-8"))
    paper_cfg = cfg_data["paper"]
    assert cit_data["cff-version"] == "1.2.0"
    assert cit_data["version"] == "1.0.0"
    assert (
        cit_data["repository-code"] == "https://github.com/vishal1528/aquatic-metal-amr-coselection"
    )
    author_entry = cit_data["authors"][0]
    assert author_entry["given-names"] == "Vishal"
    assert author_entry["family-names"] == "Prasad"
    assert author_entry["alias"] == str(paper_cfg["github_handle"]) == "vishal1528"
    assert author_entry["email"] == paper_cfg["author_email"] == "vp6345980@gmail.com"
    assert author_entry["affiliation"] == paper_cfg["author_affiliation"]
    assert "orcid" not in author_entry
    assert "abstract" in cit_data and len(cit_data["abstract"]) > 100
    assert "references" in cit_data and len(cit_data["references"]) >= 3

    bad_placeholders = ("set " + "affiliation", "see " + "config", "vish" + "aanc")
    for check_path in [
        repo_root / "config" / "config.yaml",
        repo_root / "CITATION.cff",
        repo_root / "README.md",
        repo_root / "paper" / "macros.tex",
        repo_root / "paper" / "technical_note.tex",
        repo_root / "docs" / "index.html",
        repo_root / "src" / "amrlib" / "paper.py",
    ]:
        low = check_path.read_text(encoding="utf-8").lower()
        for ph in bad_placeholders:
            assert ph not in low, f"Placeholder {ph!r} found in {check_path}"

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

    # 6. README reproducibility & NOTICE checks + data/README.md existence
    assert "cached raw" in readme.lower()
    assert "<1e-8" in readme
    assert "0.02" in readme
    assert "## NOTICE" in readme
    for upstream in ("PLSDB", "BacMet2", "AMRFinderPlus", "ISfinder"):
        assert upstream in readme, f"NOTICE missing {upstream}"
    data_readme = (repo_root / "data" / "README.md").read_text(encoding="utf-8")
    assert "does not redistribute" in data_readme.lower()


def _collect_sha256_fields(obj: object, prefix: str = "") -> list[tuple[str, str]]:
    """Recursively return `(dotted_path, value)` for every string SHA256 field in JSON."""
    out: list[tuple[str, str]] = []
    if isinstance(obj, dict):
        for key, val in obj.items():
            path = f"{prefix}.{key}" if prefix else str(key)
            if "sha256" in str(key).lower() and isinstance(val, str):
                out.append((path, val))
            else:
                out.extend(_collect_sha256_fields(val, path))
    elif isinstance(obj, list):
        for idx, item in enumerate(obj):
            out.extend(_collect_sha256_fields(item, f"{prefix}[{idx}]"))
    return out


def test_collect_sha256_fields_helper() -> None:
    """Verify SHA256 collector finds nested dicts and lists."""
    sample = {
        "a": {"sha256": "a" * 64, "other": "ignore"},
        "b": [{"gbk_sha256": "b" * 64}],
    }
    found = _collect_sha256_fields(sample)
    assert found == [("a.sha256", "a" * 64), ("b[0].gbk_sha256", "b" * 64)]


def test_run_metadata_sha256_exact_64_hex_and_data_readme_sync() -> None:
    """Verify every SHA256 in run_metadata.json is 64 lowercase hex chars and matches data/README.md."""
    repo_root = Path(__file__).resolve().parents[1]
    meta_path = repo_root / "results" / "run_metadata.json"
    if not meta_path.exists():
        pytest.skip("Real results/run_metadata.json not present in environment")

    meta = json.loads(meta_path.read_text(encoding="utf-8"))
    found = _collect_sha256_fields(meta)
    assert len(found) >= 50
    bad = [(path, len(val), val) for path, val in found if not re.fullmatch(r"[0-9a-f]{64}", val)]
    assert not bad, f"Malformed SHA256 entries in run_metadata.json: {bad}"

    nuccore_sha = meta["phase1"]["plsdb"]["files"]["nuccore"]["sha256"]
    amrprot_sha = meta["phase2_screening"]["references"]["downloads"]["amrfinder_amrprot"]["sha256"]
    assert len(nuccore_sha) == 64
    assert len(amrprot_sha) == 64

    data_readme = (repo_root / "data" / "README.md").read_text(encoding="utf-8")
    assert nuccore_sha in data_readme
    assert amrprot_sha in data_readme
    for key in meta["phase1"]["plsdb"]["files"]:
        assert meta["phase1"]["plsdb"]["files"][key]["sha256"] in data_readme
    for key in meta["phase2_screening"]["references"]["downloads"]:
        assert meta["phase2_screening"]["references"]["downloads"][key]["sha256"] in data_readme
    refs = meta["phase2_screening"]["references"]
    assert refs["bacmet2_metal_only"]["sha256"] in data_readme
    assert refs["amrfinder_arg_only"]["sha256"] in data_readme
    assert refs["inti1_curated"]["sha256"] in data_readme
    for src_item in refs["inti1_curated"]["sources"]:
        assert src_item["gbk_sha256"] in data_readme
    assert refs["combined_fasta_sha256"] in data_readme
    assert refs["combined_dmnd_sha256"] in data_readme
    assert refs["isfinder_dmnd_sha256"] in data_readme
    assert meta["phase1"]["outputs"]["plasmids_selected_sha256"] in data_readme
    assert meta["phase4_phylogeny"]["merA_uniprot"]["fasta_sha256"] in data_readme
    assert meta["phase4_phylogeny"]["arsC_uniprot"]["fasta_sha256"] in data_readme
