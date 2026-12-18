"""Tests for Phase 5b self-contained HTML report generation and results consistency."""

from __future__ import annotations

import base64
import html as html_lib
import importlib
import json
import re
from html.parser import HTMLParser
from pathlib import Path

import pandas as pd
import pytest

from amrlib.figures import GROUP_A_KEY, GROUP_B_KEY, format_p_display, format_p_eq
from amrlib.report import (
    _fmt_num,
    build_report_context,
    encode_svg_data_uri,
    generate_html_report,
    render_html_report,
)


class _DomAndTargetValidator(HTMLParser):
    """Parse HTML structure, collect IDs, and verify every <a> and <img> target."""

    def __init__(self) -> None:
        super().__init__()
        self.ids: list[str] = []
        self.links: list[str] = []
        self.images: list[str] = []

    def handle_starttag(self, tag: str, attrs: list[tuple[str, str | None]]) -> None:
        attr_map = dict(attrs)
        elem_id = attr_map.get("id")
        if elem_id is not None:
            self.ids.append(elem_id)
        if tag == "a":
            href = attr_map.get("href")
            if href is not None:
                self.links.append(href)
        elif tag == "img":
            src = attr_map.get("src")
            if src is not None:
                self.images.append(src)


def _write_synthetic_report_inputs(
    res_dir: Path,
    fig_dir: Path,
    *,
    include_year_bin: bool = True,
    n_group_a: int = 10,
) -> None:
    """Create minimal synthetic results/ and figures/ artifacts for testing."""
    res_dir.mkdir(parents=True, exist_ok=True)
    fig_dir.mkdir(parents=True, exist_ok=True)

    p1 = {
        "generated_utc": "2026-12-01T00:00:00Z",
        "plsdb_release_version": "2024_05_31_v2",
        "final_total": n_group_a + 10,
        "final_n_group_a": n_group_a,
        "final_n_group_b": 10,
        "counts_by_ontology_category": {
            f"{GROUP_A_KEY}::wastewater_wwtp": max(n_group_a - 2, 0),
            f"{GROUP_A_KEY}::surface_river_aquatic_sediment": min(2, n_group_a),
        },
        "counts_by_region_and_group": {
            f"South Asia::{GROUP_A_KEY}": 0,
            f"South Asia::{GROUP_B_KEY}": 1,
            f"East Asia::{GROUP_A_KEY}": min(6, n_group_a),
            f"East Asia::{GROUP_B_KEY}": 4,
        },
        "funnel": [{"step": "0_raw", "remaining": 1000}],
    }
    (res_dir / "phase1_summary.json").write_text(json.dumps(p1), encoding="utf-8")

    p2 = {
        "total_hits_blastx": 42,
        "total_hits_blastp_cds": 40,
        "concordance_vs_plsdb_amrfinder": {
            "label": "synthetic DB catalog mismatch note",
            "per_class_primary_80_70": {
                "ARG": {"kappa": 0.912},
                "MRG": {"kappa": 0.885},
            },
        },
        "concordance_blastx_vs_blastp": {
            "ARG": {"kappa": 0.981},
            "MRG": {"kappa": 0.964},
        },
    }
    (res_dir / "phase2_screen_summary.json").write_text(json.dumps(p2), encoding="utf-8")
    (res_dir / "phase2b_context_summary.json").write_text(
        json.dumps({"plasmids_with_isfinder_hits": 12}), encoding="utf-8"
    )

    cs = {
        "fisher_tests": {
            "h1_mrg_vs_primary_arg_all": {
                "a": 4,
                "c": 1,
                "odds_ratio_display": 2.45,
                "pvalue": 0.041,
            },
            "h3b_inti1_vs_dual_non_integron_all": {
                "odds_ratio_display": 18.2,
                "ci_low_display": 3.1,
                "ci_high_display": 98.4,
                "pvalue": 1.2e-5,
            },
        },
        "regression_models": {
            "h1_additive_firth": {
                "epv": 7.5,
                "terms": {
                    "ARG": {
                        "odds_ratio": 1.025,
                        "ci_low_or": 0.450,
                        "ci_high_or": 2.110,
                        "pvalue_plr": 0.910,
                    }
                },
            },
            "h2_interaction_firth_exploratory": {
                "terms": {
                    "ARG:group_is_A": {
                        "odds_ratio": 1.420,
                        "ci_low_or": 0.300,
                        "ci_high_or": 6.800,
                        "pvalue_plr": 0.610,
                    }
                }
            },
            "h2_interaction_power": {"min_detectable_interaction_or_gt1": 7.8},
        },
        "multiplicity": {
            "primary_holm_m4": {
                "tests": [
                    {
                        "id": "H1",
                        "description": "MRG ~ ARG",
                        "n": 20,
                        "effect": "aOR=1.025",
                        "raw_pvalue": 0.91,
                        "holm_pvalue": 1.0,
                        "significant_holm": False,
                    },
                    {
                        "id": "H2_exploratory",
                        "description": "ARG x Group A",
                        "n": 20,
                        "effect": "ratioOR=1.42",
                        "raw_pvalue": 0.61,
                        "holm_pvalue": 1.0,
                        "significant_holm": False,
                    },
                    {
                        "id": "H3b",
                        "description": "intI1 ~ dual",
                        "n": 20,
                        "effect": "OR=18.2",
                        "raw_pvalue": 1.2e-5,
                        "holm_pvalue": 4.8e-5,
                        "significant_holm": True,
                    },
                    {
                        "id": "H4_median_null1",
                        "description": "Proximity",
                        "n": 4,
                        "effect": "12.5 kb",
                        "raw_pvalue": 0.42,
                        "holm_pvalue": 1.0,
                        "significant_holm": False,
                    },
                ]
            }
        },
        "h4_circular_proximity": {
            "n_dual_carriers": 4,
            "primary_midpoint_null1_uniform": {
                "obs_median_min_d_kb": 12.5,
                "null_mean_median_d_kb": 15.1,
                "p_median_closer": 0.42,
                "obs_frac_lt_window": 0.5,
            },
            "primary_midpoint_null2_cds_start": {
                "null_mean_median_d_kb": 13.8,
                "p_median_closer": 0.58,
            },
            "sensitivity_tn21_excluded_null1": {
                "n_plasmids": 3,
                "obs_median_min_d_kb": 18.4,
            },
        },
        "metal_arg_matrix": {"m_tested": 2, "significant_bh_count": 1},
    }
    (res_dir / "coselection_stats.json").write_text(json.dumps(cs), encoding="utf-8")

    p3b = {
        "generated_utc": "2026-12-02T12:00:00Z",
        "descriptive_group_effects_exploratory": {
            "has_arg_primary": {
                "fisher_crude": {"a": 8, "c": 3, "odds_ratio_display": 3.5, "pvalue": 0.02},
                "firth_adjusted": {
                    "terms": {
                        "group_is_A": {
                            "odds_ratio": 3.1,
                            "ci_low_or": 1.2,
                            "ci_high_or": 8.4,
                            "pvalue_plr": 0.015,
                        }
                    }
                },
            },
            "has_inti1": {
                "fisher_crude": {"a": 5, "c": 1, "odds_ratio_display": 4.0, "pvalue": 0.04},
                "firth_adjusted": {
                    "terms": {
                        "group_is_A": {
                            "odds_ratio": 2.9,
                            "ci_low_or": 1.1,
                            "ci_high_or": 7.2,
                            "pvalue_plr": 0.025,
                        }
                    }
                },
            },
            "has_mrg": {
                "fisher_crude": {"a": 4, "c": 4, "odds_ratio_display": 1.1, "pvalue": 0.8},
                "firth_adjusted": {
                    "terms": {
                        "group_is_A": {
                            "odds_ratio": 1.2,
                            "ci_low_or": 0.5,
                            "ci_high_or": 2.8,
                            "pvalue_plr": 0.65,
                        }
                    }
                },
            },
        },
        "h3b_robustness_and_decomposition": {
            "b_iv_decomp_inti1_vs_mrg_alone": {
                "fisher": {"odds_ratio_display": 1.3},
                "firth_adjusted": {
                    "terms": {"has_inti1": {"odds_ratio": 1.15, "pvalue_plr": 0.72}}
                },
            },
            "b_iv_decomp_inti1_vs_non_integron_arg_alone": {
                "firth_adjusted": {"terms": {"has_inti1": {"odds_ratio": 45.2, "pvalue_plr": 0.0}}}
            },
            "b_ii_full_firth_adjusted": {
                "firth_adjusted": {
                    "epv": 3.2,
                    "terms": {"has_inti1": {"odds_ratio": 12.4, "pvalue_plr": 0.002}},
                }
            },
            "b_i_excl_tn21": {
                "firth_adjusted": {
                    "epv": 2.1,
                    "terms": {"has_inti1": {"odds_ratio": 11.8}},
                }
            },
        },
        "matrix_robustness": {
            "variants": {
                "v1_fisher_excl_tn21": {"m_eligible": 2, "n_bh_significant_total": 1},
                "v2_firth_adj_length_family": {"n_bh_significant_total": 2},
            }
        },
    }
    (res_dir / "phase3b_exploratory.json").write_text(json.dumps(p3b), encoding="utf-8")

    p4 = {
        "merA_primary": {
            "n_cohort_sequences": 6,
            "clade_permutation_exploratory": {
                "n_clusters_in_permutation_test": 4,
                "permutation_pvalue": 0.51,
            },
        },
        "arsC_secondary": {
            "n_cohort_sequences": 5,
            "clade_permutation_exploratory": {
                "n_clusters_in_permutation_test": 3,
                "permutation_pvalue": 0.84,
            },
        },
        "tools": {"alignment_trimming_note": "" if not include_year_bin else "No trimAl note"},
    }
    (res_dir / "phase4_phylo_summary.json").write_text(json.dumps(p4), encoding="utf-8")

    pd.DataFrame(
        [
            {
                "step": "1_crude_arg",
                "n": 20,
                "epv": 10.0,
                "arg_aor": 2.35,
                "arg_ci_low": 1.10,
                "arg_ci_high": 4.90,
                "arg_pvalue": 0.03,
                "len_doubling_aor": float("nan"),
                "len_doubling_ci_low": float("nan"),
                "len_doubling_ci_high": float("nan"),
                "len_doubling_pvalue": float("nan"),
                "mcfadden_pseudo_r2": 0.02,
            },
            {
                "step": "2_plus_host_family",
                "n": 20,
                "epv": 8.0,
                "arg_aor": 1.88,
                "arg_ci_low": 0.90,
                "arg_ci_high": 3.80,
                "arg_pvalue": 0.08,
                "len_doubling_aor": float("nan"),
                "len_doubling_ci_low": float("nan"),
                "len_doubling_ci_high": float("nan"),
                "len_doubling_pvalue": float("nan"),
                "mcfadden_pseudo_r2": 0.12,
            },
            {
                "step": "5_full_multivariable",
                "n": 20,
                "epv": 7.5,
                "arg_aor": 1.025,
                "arg_ci_low": 0.45,
                "arg_ci_high": 2.11,
                "arg_pvalue": 0.91,
                "len_doubling_aor": 5.4,
                "len_doubling_ci_low": 2.9,
                "len_doubling_ci_high": 10.1,
                "len_doubling_pvalue": 0.0,
                "mcfadden_pseudo_r2": 0.51,
            },
        ]
    ).to_csv(res_dir / "phase3b_h1_ladder.csv", index=False)

    pd.DataFrame(
        [
            {
                "metal_class": "Hg",
                "arg_class": "AMINOGLYCOSIDE",
                "a_both_pos": 4,
                "metal_carriers": 5,
                "arg_carriers": 8,
                "odds_ratio_display": 5.2,
                "raw_pvalue": 0.002,
                "qvalue_bh": 0.004,
                "significant_bh": True,
                "eligible_for_inference": True,
            },
            {
                "metal_class": "As",
                "arg_class": "BETA-LACTAM",
                "a_both_pos": 1,
                "metal_carriers": 6,
                "arg_carriers": 9,
                "odds_ratio_display": 0.15,
                "raw_pvalue": 0.03,
                "qvalue_bh": 0.08,
                "significant_bh": False,
                "eligible_for_inference": True,
            },
        ]
    ).to_csv(res_dir / "metal_arg_matrix.csv", index=False)

    pd.DataFrame(
        [
            {
                "variant": "v2_firth_adj_length_family",
                "metal_class": "Hg",
                "arg_class": "AMINOGLYCOSIDE",
                "odds_ratio": 3.7,
                "qvalue_bh": 0.02,
                "significant_bh": True,
            },
            {
                "variant": "v2_firth_adj_length_family",
                "metal_class": "As",
                "arg_class": "BETA-LACTAM",
                "odds_ratio": 0.14,
                "qvalue_bh": 0.01,
                "significant_bh": True,
            },
        ]
    ).to_csv(res_dir / "phase3b_matrix_robustness.csv", index=False)

    pd.DataFrame(
        [
            {
                "plasmid_accession": "NZ_TEST1.1",
                "isolation_group": GROUP_A_KEY,
                "host_family": "Enterobacteriaceae",
                "length_bp": 80000,
                "tn21_tn402_like_backbone": True,
                "has_inti1": True,
                "n_mrg_genes": 2,
                "n_arg_genes": 3,
                "min_midpoint_dist_kb": 4.2,
                "min_edge_dist_kb": 3.4,
            }
        ]
    ).to_csv(res_dir / "h4_dual_carrier_distances.csv", index=False)

    pd.DataFrame(
        [
            {
                "category": "threshold_grid",
                "analysis": "primary_80_70",
                "n_plasmids": 20,
                "fisher_or_display": 2.45,
                "firth_adj_or": 1.03,
                "firth_adj_ci_low": 0.45,
                "firth_adj_ci_high": 2.11,
                "significant_bh": False,
            },
            {
                "category": "cds_quality",
                "analysis": "zero_cds_dropped_fisher_only",
                "n_plasmids": 19,
                "fisher_or_display": 2.10,
                "firth_adj_or": float("nan"),
                "firth_adj_ci_low": float("nan"),
                "firth_adj_ci_high": float("nan"),
                "significant_bh": False,
            },
        ]
    ).to_csv(res_dir / "sensitivity.csv", index=False)

    bal_rows = [
        {
            "covariate": "host_family",
            "level": "Enterobacteriaceae",
            "group_a_value": 0.6,
            "group_b_value": 0.6,
            "smd": 0.0,
            "abs_smd": 0.0,
        }
    ]
    if include_year_bin:
        bal_rows.append(
            {
                "covariate": "year_bin",
                "level": "2016-2020",
                "group_a_value": 0.4,
                "group_b_value": 0.5,
                "smd": -0.2,
                "abs_smd": 0.2,
            }
        )
    pd.DataFrame(bal_rows).to_csv(res_dir / "balance_table.csv", index=False)

    pd.DataFrame(
        [
            {
                "plasmid_accession": "NZ_TEST1.1",
                "isolation_group": GROUP_A_KEY,
                "host_family": "Enterobacteriaceae",
                "integron_class1_structure": "complete_intI1_3cs",
                "min_dist_inti1_mer_kb": 12.1,
                "mer_linked_le25kb": True,
                "complete_integron_plus_is": True,
                "flag_category": "both_mer_linked_and_complete_integron_is",
            },
            {
                "plasmid_accession": "NZ_TEST2.1",
                "isolation_group": GROUP_B_KEY,
                "host_family": "Pseudomonadaceae",
                "integron_class1_structure": "complete_intI1_3cs",
                "min_dist_inti1_mer_kb": float("nan"),
                "mer_linked_le25kb": False,
                "complete_integron_plus_is": True,
                "flag_category": "complete_integron_plus_is_only",
            },
        ]
    ).to_csv(res_dir / "tn21_flag_breakdown.csv", index=False)

    # Extra downloadable CSV present on disk
    (res_dir / "plasmid_context.csv").write_text(
        "plasmid_accession\nNZ_TEST1.1\n", encoding="utf-8"
    )

    svg_names = [
        "fig1_metal_arg_matrix.svg",
        "fig2_h4_spatial_proximity.svg",
        "fig3_phylogeny_motifs.svg",
        "fig4_cohort_overview.svg",
        "fig5_h1_ladder_group_effects.svg",
        "fig6_plasmid_synteny_maps.svg",
        "figS1_sensitivity_forest.svg",
        "figS2_covariate_balance.svg",
        "figS3_per_gene_hits.svg",
        "figS4_concordance.svg",
        "figS7_arsC_phylogeny.svg",
    ]
    for name in svg_names:
        (fig_dir / name).write_text(
            '<svg xmlns="http://www.w3.org/2000/svg" width="10" height="10"></svg>',
            encoding="utf-8",
        )


def test_fmt_num_and_error_branches(tmp_path: Path) -> None:
    """Cover _fmt_num(nan) and missing/malformed input exceptions."""
    assert _fmt_num(float("nan")) == "NA"
    assert _fmt_num(float("inf")) == "NA"

    with pytest.raises(FileNotFoundError, match="Required results JSON"):
        build_report_context(tmp_path)

    (tmp_path / "phase1_summary.json").write_text("[1, 2, 3]", encoding="utf-8")
    with pytest.raises(ValueError, match="Expected JSON object"):
        build_report_context(tmp_path)

    res_dir = tmp_path / "res"
    fig_dir = tmp_path / "figs"
    _write_synthetic_report_inputs(res_dir, fig_dir)
    (res_dir / "tn21_flag_breakdown.csv").unlink()
    with pytest.raises(FileNotFoundError, match="Required results CSV"):
        build_report_context(res_dir)

    with pytest.raises(FileNotFoundError, match="Required figure SVG"):
        encode_svg_data_uri(fig_dir / "missing.svg")


def test_synthetic_report_edge_cases_and_cli(tmp_path: Path) -> None:
    """Verify report context/HTML on edge-case inputs and 06_build_report.py CLI."""
    res_dir = tmp_path / "results"
    fig_dir = res_dir / "figures"
    docs_dir = tmp_path / "docs"
    _write_synthetic_report_inputs(res_dir, fig_dir, include_year_bin=False, n_group_a=0)

    ctx = build_report_context(res_dir)
    assert ctx.metrics["pct_wwtp"] == "0.0%"
    assert ctx.metrics["yb16_a"] == "0.0%"
    assert ctx.metrics["h3b_arg_alone_p"] == "p < 2.2e-16"
    assert ctx.metrics["len_doubling_p"] == "p < 2.2e-16"

    html_out = generate_html_report(res_dir, fig_dir, docs_dir / "index.html")
    text = html_out.read_text(encoding="utf-8")
    assert "data:image/svg+xml;base64," in text
    assert 'href="data/plasmid_context.csv"' in text
    assert (docs_dir / "data" / "plasmid_context.csv").exists()
    assert "trimAl was not installed" in text
    assert "Crude only" in text
    assert "No mer" in text
    assert re.search(r"p\s*=\s*0\.0+(?!\d)", text) is None

    # Stale CSV in docs/data/ must be pruned on rebuild
    stale_csv = docs_dir / "data" / "stale_removed.csv"
    stale_csv.write_text("x\n1\n", encoding="utf-8")
    generate_html_report(res_dir, fig_dir, docs_dir / "index.html")
    assert not stale_csv.exists()

    # Exercise CLI via config defaults and explicit overrides
    cfg_path = tmp_path / "config.yaml"
    cfg_path.write_text(
        f"paths:\n  results: {res_dir.as_posix()}\n  docs: {docs_dir.as_posix()}\n",
        encoding="utf-8",
    )
    mod = importlib.import_module("06_build_report")
    rc = mod.main(["--config", str(cfg_path)])
    assert rc == 0
    assert (docs_dir / "index.html").exists()

    custom_out = tmp_path / "custom" / "report.html"
    rc2 = mod.main(
        [
            "--config",
            str(cfg_path),
            "--results-dir",
            str(res_dir),
            "--figures-dir",
            str(fig_dir),
            "--out-html",
            str(custom_out),
        ]
    )
    assert rc2 == 0
    assert custom_out.exists()


def test_real_index_html_consistency_with_results() -> None:
    """Assert docs/index.html matches results/ numbers and meets self-containment constraints."""
    repo_root = Path(__file__).resolve().parents[1]
    results_dir = repo_root / "results"
    html_path = repo_root / "docs" / "index.html"
    if not (results_dir / "coselection_stats.json").exists():
        pytest.skip("Real results/ artifacts not present in environment")

    assert html_path.exists(), "docs/index.html has not been generated"
    raw_html = html_path.read_text(encoding="utf-8")
    size_bytes = html_path.stat().st_size
    assert size_bytes < 3 * 1024 * 1024, f"Report exceeds 3 MB limit: {size_bytes}"

    # Self-containment: no external CDN URLs in asset tags
    assert not re.search(r"<(?:script|link|img)[^>]+(?:src|href)=[\"']https?://", raw_html, re.I)

    # Zero literal "p = 0.0" anywhere
    assert re.search(r"p\s*=\s*0\.0+(?!\d)", raw_html) is None

    # Light/dark awareness
    assert "prefers-color-scheme: dark" in raw_html
    assert 'id="theme-toggle"' in raw_html

    # Key-metric cards match results/ context verbatim
    ctx = build_report_context(results_dir)
    fresh_html = render_html_report(ctx, results_dir / "figures")
    assert len(fresh_html) > 100_000

    card_values = {
        k: html_lib.unescape(v)
        for k, v in re.findall(
            r'<div class="kpi-val" data-metric="([^"]+)">([^<]+)</div>', raw_html
        )
    }
    assert set(card_values.keys()) == {
        "arg_adj_or",
        "int_adj_or",
        "mrg_adj_or",
        "h1_adj_or",
        "len_doubling_or",
        "h3b_fisher_or",
        "h4_obs_med_kb",
        "h2_ratio_or",
    }
    assert ctx.metrics["arg_adj_or"] in card_values["arg_adj_or"]
    assert ctx.metrics["int_adj_or"] in card_values["int_adj_or"]
    assert ctx.metrics["mrg_adj_or"] in card_values["mrg_adj_or"]
    assert ctx.metrics["h1_adj_or"] in card_values["h1_adj_or"]
    assert ctx.metrics["len_doubling_or"] in card_values["len_doubling_or"]
    assert ctx.metrics["h3b_fisher_or"] in card_values["h3b_fisher_or"]
    assert ctx.metrics["h4_obs_med_kb"] in card_values["h4_obs_med_kb"]
    assert ctx.metrics["h2_ratio_or"] in card_values["h2_ratio_or"]

    # Cross-check raw JSON/CSV ground truth directly in HTML text
    p1 = json.loads((results_dir / "phase1_summary.json").read_text(encoding="utf-8"))
    cs = json.loads((results_dir / "coselection_stats.json").read_text(encoding="utf-8"))
    p3b = json.loads((results_dir / "phase3b_exploratory.json").read_text(encoding="utf-8"))
    p4 = json.loads((results_dir / "phase4_phylo_summary.json").read_text(encoding="utf-8"))
    lad = pd.read_csv(results_dir / "phase3b_h1_ladder.csv")
    tn21 = pd.read_csv(results_dir / "tn21_flag_breakdown.csv")

    assert f"n = {int(p1['final_total'])}" in raw_html
    assert f"{int(p1['funnel'][0]['remaining']):,}" in raw_html
    h1_aor = float(cs["regression_models"]["h1_additive_firth"]["terms"]["ARG"]["odds_ratio"])
    assert f"{h1_aor:.3f}" in raw_html
    len_doub = float(lad[lad["step"] == "5_full_multivariable"]["len_doubling_aor"].iloc[0])
    assert f"{len_doub:.2f}" in raw_html
    h4_med = float(
        cs["h4_circular_proximity"]["primary_midpoint_null1_uniform"]["obs_median_min_d_kb"]
    )
    assert f"{h4_med:.2f}" in raw_html
    h3b_arg_aor = float(
        p3b["h3b_robustness_and_decomposition"]["b_iv_decomp_inti1_vs_non_integron_arg_alone"][
            "firth_adjusted"
        ]["terms"]["has_inti1"]["odds_ratio"]
    )
    assert f"{h3b_arg_aor:.2f}" in raw_html
    assert (
        format_p_eq(
            float(p4["merA_primary"]["clade_permutation_exploratory"]["permutation_pvalue"])
        )
        in raw_html
    )
    assert (
        format_p_eq(
            float(p4["arsC_secondary"]["clade_permutation_exploratory"]["permutation_pvalue"])
        )
        in raw_html
    )
    assert str(len(tn21)) in raw_html
    assert format_p_display(float(lad["arg_pvalue"].iloc[-1])) in raw_html

    # Confirmatory results appear BEFORE exploratory group effects in #overview
    pos_conf = raw_html.index("Pre-Registered Confirmatory Summary")
    pos_exp = raw_html.index("Ecological Group Contrasts")
    assert pos_conf < pos_exp
    kpi_order = re.findall(r'data-metric="([^"]+)"', raw_html)
    assert kpi_order == [
        "h1_adj_or",
        "len_doubling_or",
        "h3b_fisher_or",
        "h4_obs_med_kb",
        "h2_ratio_or",
        "arg_adj_or",
        "int_adj_or",
        "mrg_adj_or",
    ]

    # Required interactive tables & relative GitHub Pages CSV download links
    for tbl_id in [
        "tbl-holm",
        "tbl-ladder",
        "tbl-matrix",
        "tbl-h4",
        "tbl-sens",
        "tbl-balance",
        "tbl-tn21",
    ]:
        assert f'id="{tbl_id}"' in raw_html

    dl_hrefs = re.findall(r'href="data/([^"]+)" download', raw_html)
    assert len(dl_hrefs) >= 10
    assert "../results/" not in raw_html
    docs_dir = html_path.parent
    for fname in dl_hrefs:
        assert (docs_dir / "data" / fname).exists(), f"Missing docs/data target: {fname}"
        assert (results_dir / fname).exists(), f"Missing results target: {fname}"

    # HTML DOM validation: every #anchor, data/*.csv link, and base64 SVG <img> resolves
    parser = _DomAndTargetValidator()
    parser.feed(raw_html)
    assert len(parser.ids) == len(set(parser.ids)), "Duplicate HTML IDs found"
    id_set = set(parser.ids)
    assert len(parser.images) == 11
    for src in parser.images:
        assert src.startswith("data:image/svg+xml;base64,")
        decoded = base64.b64decode(src.split(",", 1)[1]).decode("utf-8", errors="replace")
        assert "<svg" in decoded
    assert len(parser.links) > 0
    for href in parser.links:
        if href.startswith("#"):
            assert href[1:] in id_set, f"Broken internal anchor: {href}"
        else:
            assert (docs_dir / href).exists(), f"Broken relative link: {href}"

    # Unified figure numbering matches README.md (Main Fig 1-4; Supp Fig S1-S6)
    readme_text = (repo_root / "README.md").read_text(encoding="utf-8")
    for fig_tok in ["Main Fig 1", "Main Fig 2", "Main Fig 3", "Main Fig 4"]:
        assert fig_tok in readme_text
    for fig_tok in ["Fig S1", "Fig S2", "Fig S3", "Fig S4", "Fig S5", "Fig S6", "Fig S7"]:
        assert fig_tok in readme_text
    for caption_prefix in [
        "Figure 1 (",
        "Figure 2 (",
        "Figure 3 (",
        "Figure 4 (",
        "Figure S1 (",
        "Figure S2 (",
        "Figure S3 (",
        "Figure S4 (",
        "Figure S5 (",
        "Figure S6 (",
        "Figure S7 (",
    ]:
        assert caption_prefix in raw_html, f"Missing aligned figure label: {caption_prefix}"

    # Terminology guardrails (excluding internal dataset enum Group_A_Polluted_Aquatic_Wastewater)
    lower_html = raw_html.lower().replace("group_a_polluted_aquatic_wastewater", "")
    assert "no co-selection" not in lower_html
    assert "polluted" not in lower_html
    assert "validated" not in lower_html
    assert "cannot separate confounding from mediation" in lower_html

    # Required sections, 10 embedded SVGs, and 10 limitation topics incl. Tn21 per-group split
    for sec_id in [
        "overview",
        "cohort",
        "h1-ladder",
        "h3b-integrons",
        "null-findings",
        "screening-qc",
        "limitations",
        "downloads",
    ]:
        assert f'id="{sec_id}"' in raw_html

    assert raw_html.count("data:image/svg+xml;base64,") == 11
    assert (
        f"{ctx.metrics['tn21_mer']} are <code>mer</code>-linked "
        f"({ctx.metrics['tn21_mer_a']} Group A"
    ) in raw_html
    assert (
        f"{ctx.metrics['tn21_int_only']} qualify solely via complete integron+IS without proximal "
        f"<code>mer</code> ({ctx.metrics['tn21_int_only_a']} Group A, "
        f"{ctx.metrics['tn21_int_only_b']} Group B"
    ) in raw_html
    for phrase in [
        "88.0% WWTP",
        "Geographic and temporal imbalance",
        "South Asia Group A geographic gap",
        "Post-hoc / exploratory status",
        "confounder vs. structural mediator",
        "Low Events-Per-Variable",
        "Heuristic <code>Tn21/Tn402-like</code> flag",
        "trimAl",
        "Homology-based sequence prediction",
        "Database catalog &amp; version mismatch",
    ]:
        assert phrase in raw_html, f"Missing limitation topic: {phrase}"
