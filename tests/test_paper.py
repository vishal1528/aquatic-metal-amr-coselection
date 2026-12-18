"""Tests for Phase 5c LaTeX macros, verified bibliography, and Technical Note consistency."""

from __future__ import annotations

import importlib
import json
import re
import subprocess
from pathlib import Path

import pandas as pd
import pytest

from amrlib.figures import GROUP_A_KEY, GROUP_B_KEY
from amrlib.paper import (
    compile_technical_note,
    compute_paper_macros,
    format_tex_ci,
    format_tex_p,
    parse_latex_log,
    parse_macros_tex,
    tex_escape,
    write_macros_tex,
)


def _write_synthetic_paper_inputs(res_dir: Path, *, include_year_bin: bool = True) -> None:
    """Create minimal synthetic results/ files needed by compute_paper_macros."""
    res_dir.mkdir(parents=True, exist_ok=True)
    p1 = {
        "plsdb_release_version": "2024_05_31_v2",
        "final_total": 20,
        "final_n_group_a": 10,
        "final_n_group_b": 10,
        "cds_total_extracted": 500,
        "origin_wrapping_cds": 4,
        "dereplication": {"n_removed": 3},
        "counts_by_ontology_category": {
            f"{GROUP_A_KEY}::wastewater_wwtp": 8,
            f"{GROUP_A_KEY}::surface_river_aquatic_sediment": 2,
        },
        "counts_by_family": {
            "Enterobacteriaceae": 10,
            "Moraxellaceae": 6,
            "Pseudomonadaceae": 4,
        },
        "counts_by_region_and_group": {
            f"East Asia::{GROUP_A_KEY}": 6,
            f"East Asia::{GROUP_B_KEY}": 4,
            f"South Asia::{GROUP_A_KEY}": 0,
            f"South Asia::{GROUP_B_KEY}": 1,
        },
        "funnel": [
            {"step": "0_raw_plsdb_nuccore", "remaining": 1000},
            {"step": "1_active_plasmid_status", "remaining": 990},
            {"step": "2_complete_circular_length", "remaining": 900},
            {"step": "3_explicit_source_and_country", "remaining": 500},
            {"step": "4_ontology_group_a_or_b", "remaining": 100},
            {"step": "5_target_host_families", "remaining": 40},
            {"step": "6_dereplicated_mash_sourmash", "remaining": 37},
            {"step": "7_covariate_matched_sampling", "remaining": 22},
        ],
    }
    (res_dir / "phase1_summary.json").write_text(json.dumps(p1), encoding="utf-8")

    p2 = {
        "total_hits_blastx": 50,
        "total_hits_blastp_cds": 49,
        "concordance_vs_plsdb_amrfinder": {
            "per_class_primary_80_70": {
                "ARG": {"kappa": 0.95, "agreement": 0.98},
                "MRG": {"kappa": 0.85, "agreement": 0.95},
            }
        },
        "concordance_blastx_vs_blastp": {
            "ARG": {"kappa": 0.98},
            "MRG": {"kappa": 0.97},
        },
    }
    (res_dir / "phase2_screen_summary.json").write_text(json.dumps(p2), encoding="utf-8")

    p2b = {
        "plasmids_with_isfinder_hits": 11,
        "mobility_counts_by_group": {
            f"{GROUP_A_KEY}::conjugative": 3,
            f"{GROUP_B_KEY}::conjugative": 3,
            f"{GROUP_A_KEY}::mobilizable": 4,
            f"{GROUP_B_KEY}::mobilizable": 4,
        },
    }
    (res_dir / "phase2b_context_summary.json").write_text(json.dumps(p2b), encoding="utf-8")

    cs = {
        "fisher_tests": {
            "h1_mrg_vs_primary_arg_all": {"odds_ratio_display": 2.3, "pvalue": 0.002},
            "h3b_inti1_vs_dual_non_integron_all": {
                "odds_ratio_display": 30.0,
                "ci_low_display": 10.0,
                "ci_high_display": 80.0,
                "pvalue": 1.5e-12,
            },
        },
        "regression_models": {
            "h1_additive_firth": {
                "epv": 7.5,
                "terms": {
                    "ARG": {
                        "odds_ratio": 0.98,
                        "ci_low_or": 0.45,
                        "ci_high_or": 2.01,
                        "pvalue_plr": 0.92,
                    }
                },
            },
            "h2_interaction_firth_exploratory": {
                "terms": {
                    "ARG:group_is_A": {
                        "odds_ratio": 1.5,
                        "ci_low_or": 0.4,
                        "ci_high_or": 6.2,
                        "pvalue_plr": 0.55,
                    }
                }
            },
            "h2_interaction_power": {"min_detectable_interaction_or_gt1": 7.7},
        },
        "multiplicity": {
            "primary_holm_m4": {
                "tests": [
                    {"id": "H1", "raw_pvalue": 0.92, "holm_pvalue": 1.0},
                    {"id": "H3b", "raw_pvalue": 1.5e-12, "holm_pvalue": 6e-12},
                    {"id": "H4_median_null1", "raw_pvalue": 0.35, "holm_pvalue": 1.0},
                    {"id": "H2_exploratory", "raw_pvalue": 0.55, "holm_pvalue": 1.0},
                ]
            }
        },
        "h4_circular_proximity": {
            "n_dual_carriers": 6,
            "primary_midpoint_null1_uniform": {
                "obs_median_min_d_kb": 13.4,
                "null_mean_median_d_kb": 14.7,
                "p_median_closer": 0.35,
                "obs_frac_lt_window": 0.33,
            },
            "primary_midpoint_null2_cds_start": {
                "null_mean_median_d_kb": 12.4,
                "p_median_closer": 0.66,
            },
            "sensitivity_edge_to_edge_null1": {
                "obs_median_min_d_kb": 11.0,
                "null_mean_median_d_kb": 10.8,
                "p_median_closer": 0.57,
            },
            "sensitivity_tn21_excluded_null1": {
                "n_plasmids": 4,
                "obs_median_min_d_kb": 19.4,
            },
        },
        "metal_arg_matrix": {"m_tested": 10, "significant_bh_count": 3},
    }
    (res_dir / "coselection_stats.json").write_text(json.dumps(cs), encoding="utf-8")

    def _fa(aor: float, lo: float, hi: float, p: float, epv: float = 5.0) -> dict[str, object]:
        return {
            "epv": epv,
            "terms": {
                "has_inti1": {
                    "odds_ratio": aor,
                    "ci_low_or": lo,
                    "ci_high_or": hi,
                    "pvalue_plr": p,
                },
                "group_is_A": {
                    "odds_ratio": aor,
                    "ci_low_or": lo,
                    "ci_high_or": hi,
                    "pvalue_plr": p,
                },
            },
        }

    p3b = {
        "h3b_robustness_and_decomposition": {
            "b_i_excl_tn21": {
                "fisher": {"odds_ratio_display": 25.0},
                "firth_adjusted": _fa(12.0, 3.0, 40.0, 0.001, 2.0),
            },
            "b_ii_full_firth_adjusted": {
                "firth_adjusted": _fa(13.5, 4.5, 42.0, 3.5e-7, 3.2),
            },
            "gt10kb_non_integron_arg_plasmid_count": 8,
            "gt10kb_dual_plasmid_count": 5,
            "b_iv_decomp_inti1_vs_mrg_alone": {
                "fisher": {"odds_ratio_display": 6.1},
                "firth_adjusted": _fa(1.2, 0.5, 2.8, 0.65, 9.9),
            },
            "b_iv_decomp_inti1_vs_non_integron_arg_alone": {
                "fisher": {"odds_ratio_display": 60.0},
                "firth_adjusted": _fa(64.8, 18.0, 300.0, 0.0, 11.7),
            },
        },
        "matrix_robustness": {
            "variants": {
                "v1_fisher_excl_tn21": {"m_eligible": 6, "n_bh_significant_total": 0},
                "v2_firth_adj_length_family": {"m_eligible": 8, "n_bh_significant_total": 2},
            }
        },
        "descriptive_group_effects_exploratory": {
            "has_arg_primary": {
                "fisher_crude": {"a": 8, "c": 2, "odds_ratio_display": 3.1},
                "firth_adjusted": _fa(2.8, 1.5, 5.1, 6e-5),
            },
            "has_inti1": {
                "fisher_crude": {"a": 6, "c": 1, "odds_ratio_display": 2.3},
                "firth_adjusted": _fa(2.7, 1.2, 6.6, 0.012),
            },
            "has_mrg": {
                "fisher_crude": {"a": 5, "c": 4, "odds_ratio_display": 1.2},
                "firth_adjusted": _fa(1.3, 0.6, 2.6, 0.44),
            },
        },
    }
    (res_dir / "phase3b_exploratory.json").write_text(json.dumps(p3b), encoding="utf-8")

    p4 = {
        "merA_primary": {
            "n_cohort_sequences": 10,
            "motif_summary": {"all_catalytic_cys_intact": 9},
            "clade_permutation_exploratory": {
                "n_clusters_in_permutation_test": 6,
                "permutation_pvalue": 0.48,
            },
        },
        "arsC_secondary": {
            "n_cohort_sequences": 11,
            "motif_summary": {"intact_grx_catalytic_cys12_and_arg_triad": 11},
            "clade_permutation_exploratory": {
                "n_clusters_in_permutation_test": 7,
                "permutation_pvalue": 0.83,
            },
        },
    }
    (res_dir / "phase4_phylo_summary.json").write_text(json.dumps(p4), encoding="utf-8")

    pd.DataFrame(
        [
            {
                "step": "1_crude_arg",
                "epv": 10.0,
                "arg_aor": 2.3,
                "arg_ci_low": 1.1,
                "arg_ci_high": 4.9,
                "arg_pvalue": 0.01,
                "len_doubling_aor": float("nan"),
                "len_doubling_ci_low": float("nan"),
                "len_doubling_ci_high": float("nan"),
                "len_doubling_pvalue": float("nan"),
                "mcfadden_pseudo_r2": 0.02,
            },
            {
                "step": "2_plus_host_family",
                "epv": 8.0,
                "arg_aor": 1.9,
                "arg_ci_low": 1.0,
                "arg_ci_high": 3.8,
                "arg_pvalue": 0.03,
                "len_doubling_aor": float("nan"),
                "len_doubling_ci_low": float("nan"),
                "len_doubling_ci_high": float("nan"),
                "len_doubling_pvalue": float("nan"),
                "mcfadden_pseudo_r2": 0.12,
            },
            {
                "step": "3_plus_log2_length_doubling",
                "epv": 9.0,
                "arg_aor": 1.5,
                "arg_ci_low": 0.8,
                "arg_ci_high": 2.8,
                "arg_pvalue": 0.20,
                "len_doubling_aor": 4.4,
                "len_doubling_ci_low": 3.1,
                "len_doubling_ci_high": 6.6,
                "len_doubling_pvalue": 0.0,
                "mcfadden_pseudo_r2": 0.41,
            },
            {
                "step": "4_plus_host_family_and_log2_length",
                "epv": 7.8,
                "arg_aor": 1.1,
                "arg_ci_low": 0.5,
                "arg_ci_high": 2.2,
                "arg_pvalue": 0.71,
                "len_doubling_aor": 5.6,
                "len_doubling_ci_low": 3.7,
                "len_doubling_ci_high": 9.2,
                "len_doubling_pvalue": 0.0,
                "mcfadden_pseudo_r2": 0.48,
            },
            {
                "step": "5_full_multivariable",
                "epv": 7.4,
                "arg_aor": 0.97,
                "arg_ci_low": 0.47,
                "arg_ci_high": 1.98,
                "arg_pvalue": 0.93,
                "len_doubling_aor": 5.8,
                "len_doubling_ci_low": 3.7,
                "len_doubling_ci_high": 9.8,
                "len_doubling_pvalue": 0.0,
                "mcfadden_pseudo_r2": 0.52,
            },
        ]
    ).to_csv(res_dir / "phase3b_h1_ladder.csv", index=False)

    pd.DataFrame(
        [
            {"variant": "v2_firth_adj_length_family", "odds_ratio": 3.5, "significant_bh": True},
            {"variant": "v2_firth_adj_length_family", "odds_ratio": 0.12, "significant_bh": True},
        ]
    ).to_csv(res_dir / "phase3b_matrix_robustness.csv", index=False)

    pd.DataFrame([{"significant_bh": False}, {"significant_bh": True}]).to_csv(
        res_dir / "sensitivity.csv", index=False
    )

    bal_rows = (
        [
            {
                "covariate": "year_bin",
                "level": "2016-2020",
                "group_a_value": 0.7,
                "group_b_value": 0.3,
            }
        ]
        if include_year_bin
        else [
            {
                "covariate": "host_family",
                "level": "Enterobacteriaceae",
                "group_a_value": 0.5,
                "group_b_value": 0.5,
            }
        ]
    )
    pd.DataFrame(bal_rows).to_csv(res_dir / "balance_table.csv", index=False)

    pd.DataFrame(
        [
            {
                "isolation_group": GROUP_A_KEY,
                "mer_linked_le25kb": True,
                "flag_category": "both_mer_linked_and_complete_integron_is",
            },
            {
                "isolation_group": GROUP_B_KEY,
                "mer_linked_le25kb": False,
                "flag_category": "complete_integron_plus_is_only",
            },
        ]
    ).to_csv(res_dir / "tn21_flag_breakdown.csv", index=False)


def test_paper_helpers_and_error_branches(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """Cover formatting, error checks, log parsing, and CLI options."""
    assert tex_escape("a_b%c&d\\e") == "a\\_b\\%c\\&d\\textbackslash{}e"
    assert format_tex_ci(1.234, 5.678) == "1.23--5.68"
    assert format_tex_p(0.0) == "$p < 2.2\\times 10^{-16}$"
    assert format_tex_p(0.0, with_prefix=False) == "$< 2.2\\times 10^{-16}$"
    assert format_tex_p(1.7e-15) == "$p = 1.70\\times 10^{-15}$"
    assert format_tex_p(0.00123) == "$p = 0.0012$"
    assert format_tex_p(0.4567) == "$p = 0.457$"

    with pytest.raises(FileNotFoundError, match="Required results JSON"):
        compute_paper_macros(tmp_path)
    (tmp_path / "phase1_summary.json").write_text("[1]", encoding="utf-8")
    with pytest.raises(ValueError, match="Expected JSON object"):
        compute_paper_macros(tmp_path)

    res_dir = tmp_path / "res"
    _write_synthetic_paper_inputs(res_dir, include_year_bin=False)
    (res_dir / "sensitivity.csv").unlink()
    with pytest.raises(FileNotFoundError, match="Required results CSV"):
        compute_paper_macros(res_dir)

    _write_synthetic_paper_inputs(res_dir, include_year_bin=False)
    cfg = tmp_path / "config.yaml"
    cfg.write_text(
        f"paths:\n  results: {res_dir.as_posix()}\n  paper: {(tmp_path / 'paper').as_posix()}\n"
        "paper:\n  author_name: Vishal Prasad\n",
        encoding="utf-8",
    )
    macros = compute_paper_macros(res_dir, config_path=cfg)
    assert macros["ValAuthorName"] == "Vishal Prasad"
    assert macros["ValYbSixteenA"] == "0.0\\%"
    assert macros["ValLadFiveLenP"] == "$p < 2.2\\times 10^{-16}$"
    assert macros["ValLadFiveLenPRaw"] == "$< 2.2\\times 10^{-16}$"

    macros_path = write_macros_tex(macros, tmp_path / "paper" / "macros.tex")
    assert parse_macros_tex(macros_path) == macros

    log_file = tmp_path / "paper" / "technical_note.log"
    log_file.write_text(
        "Overfull \\hbox (2pt too wide)\nLaTeX Warning: Sample\n"
        "Output written on technical_note.pdf (4 pages, 100 bytes).\n",
        encoding="utf-8",
    )
    pages, boxes, warns = parse_latex_log(log_file)
    assert pages == 4
    assert len(boxes) == 1
    assert len(warns) == 1

    # Test 07_build_paper CLI with --skip-compile and mocked compile error/success paths
    mod = importlib.import_module("07_build_paper")
    assert mod.main(["--config", str(cfg), "--skip-compile"]) == 0
    assert (tmp_path / "paper" / "macros.tex").exists()

    def _fake_fail(*args: object, **kwargs: object) -> subprocess.CompletedProcess[str]:
        return subprocess.CompletedProcess(args=["pdflatex"], returncode=1, stdout="err", stderr="")

    monkeypatch.setattr(subprocess, "run", _fake_fail)
    with pytest.raises(RuntimeError, match="failed \\(exit 1\\)"):
        compile_technical_note(tmp_path / "paper")

    (tmp_path / "paper" / "technical_note.pdf").write_bytes(b"%PDF-1.4\n")

    def _fake_ok(*args: object, **kwargs: object) -> subprocess.CompletedProcess[str]:
        return subprocess.CompletedProcess(args=["pdflatex"], returncode=0, stdout="", stderr="")

    monkeypatch.setattr(subprocess, "run", _fake_ok)
    assert (
        mod.main(
            [
                "--config",
                str(cfg),
                "--results-dir",
                str(res_dir),
                "--paper-dir",
                str(tmp_path / "paper"),
            ]
        )
        == 0
    )


def test_real_paper_macros_bib_and_pdf_consistency() -> None:
    """Assert paper/macros.tex, technical_note.tex, refs.bib, and PDF match results/."""
    repo_root = Path(__file__).resolve().parents[1]
    results_dir = repo_root / "results"
    paper_dir = repo_root / "paper"
    if not (results_dir / "coselection_stats.json").exists():
        pytest.skip("Real results/ artifacts not present in environment")

    macros_path = paper_dir / "macros.tex"
    tex_path = paper_dir / "technical_note.tex"
    bib_path = paper_dir / "refs.bib"
    pdf_path = paper_dir / "technical_note.pdf"
    log_path = paper_dir / "technical_note.log"

    assert macros_path.exists()
    assert tex_path.exists()
    assert bib_path.exists()
    assert pdf_path.exists() and pdf_path.stat().st_size > 100_000
    assert pdf_path.read_bytes().startswith(b"%PDF-")

    # Every macro in macros.tex equals freshly computed results/ values
    expected_macros = compute_paper_macros(
        results_dir, config_path=repo_root / "config" / "config.yaml"
    )
    actual_macros = parse_macros_tex(macros_path)
    assert actual_macros == expected_macros

    tex_src = tex_path.read_text(encoding="utf-8")
    bib_src = bib_path.read_text(encoding="utf-8")

    # Every Val* macro invoked in technical_note.tex is defined in macros.tex
    used_macros = set(re.findall(r"\\(Val[A-Za-z0-9]+)\b", tex_src))
    assert used_macros.issubset(actual_macros.keys())
    assert len(used_macros) >= 140
    assert "\\ValAuthorName" in tex_src
    assert "\\ValAuthorAffiliation" in tex_src
    assert "\\ValSourmashAni" in tex_src
    assert "\\ValFamAero" in tex_src
    assert "\\ValFamVibrio" in tex_src
    assert "Jaccard" not in tex_src
    assert "Addendum~2" in tex_src
    assert "did not change the dual-carrier set" in tex_src
    assert "descriptive, sparse cells" in tex_src
    assert "did not differ from" in tex_src
    assert "no evidence of difference (power limited)" in tex_src
    assert "explains most of the crude MRG--ARG co-occurrence" in tex_src
    assert "First, plasmid size explains most of the crude MRG--ARG co-occurrence" in tex_src
    assert "higher prevalence (exploratory)" in tex_src
    assert "may be partly explained by" in tex_src

    # Zero literal "p = 0.0" anywhere
    for content in (macros_path.read_text(encoding="utf-8"), tex_src):
        assert re.search(r"p\s*=\s*0\.0+(?!\d)", content) is None

    # Every \cite{...} key resolves cleanly and every refs.bib entry is cited
    bib_keys = set(re.findall(r"@article\{([^,]+),", bib_src))
    cited_keys = {
        k.strip() for grp in re.findall(r"\\cite\{([^}]+)\}", tex_src) for k in grp.split(",")
    }
    assert cited_keys
    assert (
        cited_keys == bib_keys
    ), f"BibTeX mismatch: undefined={cited_keys - bib_keys}, unused={bib_keys - cited_keys}"
    for key in bib_keys:
        if key != "holm1979simple":
            # Every modern reference includes a verified DOI
            entry_m = re.search(rf"@article\{{{re.escape(key)},.*?\n\}}", bib_src, re.S)
            assert entry_m is not None
            assert "doi" in entry_m.group(0).lower()

    # Required section & results ordering
    order_markers = [
        r"\begin{abstract}",
        r"\section{Introduction}",
        r"\section{Methods}",
        r"\section{Results}",
        r"\subsection{Confirmatory H1 Ladder",
        r"\subsection{H3b Integron Linkage",
        r"\subsection{H4 Physical Proximity, H2 Interaction, and Clade Nulls}",
        r"\subsection{Exploratory Ecological Group Effects}",
        r"\section{Discussion}",
        r"\section{Limitations}",
        r"\section{Data and Code Availability}",
        r"\bibliography{refs}",
    ]
    positions = [tex_src.index(tok) for tok in order_markers]
    assert positions == sorted(positions)

    # Unified main figures 1-4 match README & docs/index.html mapping and exist on disk
    fig_pdfs = re.findall(r"\\includegraphics(?:\[[^\]]*\])?\{([^}]+)\}", tex_src)
    assert fig_pdfs == [
        "../results/figures/fig4_cohort_overview.pdf",
        "../results/figures/fig5_h1_ladder_group_effects.pdf",
        "../results/figures/fig2_h4_spatial_proximity.pdf",
        "../results/figures/fig3_phylogeny_motifs.pdf",
    ]
    for rel_pdf in fig_pdfs:
        assert (paper_dir / rel_pdf).exists(), f"Missing included figure PDF: {rel_pdf}"

    # Terminology guardrails in technical_note.tex
    tex_lower = tex_src.lower()
    assert "polluted" not in tex_lower
    assert "validated" not in tex_lower
    assert "no co-selection" not in tex_lower
    assert "wastewater-associated" in tex_lower
    assert "consistent with" in tex_lower
    assert "cannot separate confounding from mediation" in tex_lower

    # When local LaTeX build log exists (gitignored in CI), assert 3-4 pages and 0 warnings
    if log_path.exists():
        page_count, overfull, warnings = parse_latex_log(log_path)
        assert 3 <= page_count <= 4, f"Expected 3-4 pages, got {page_count}"
        assert overfull == [], f"Overfull boxes detected: {overfull}"
        assert warnings == [], f"LaTeX warnings detected: {warnings}"
