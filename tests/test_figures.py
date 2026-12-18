"""Tests for Phase 5a plotting data loaders and figure generation."""

from __future__ import annotations

import importlib
import json
import math
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from Bio import Phylo

from amrlib.figures import (
    GROUP_A_KEY,
    GROUP_B_KEY,
    bh_stars,
    clean_arg_class_label,
    clean_sensitivity_label,
    compute_tree_axis_break,
    format_p_display,
    format_p_eq,
    load_fig1_matrix_data,
    load_fig2_h4_data,
    load_fig3_phylo_data,
    load_fig4_cohort_data,
    load_fig5_ladder_and_group_data,
    load_fig6_synteny_data,
    load_supplement_balance,
    load_supplement_concordance,
    load_supplement_per_gene_hits,
    load_supplement_sensitivity,
    restore_amrfinder_symbol,
    sensitivity_group_block,
)


def _write_synthetic_results(res_dir: Path) -> None:
    """Create a minimal complete synthetic results/ tree with zero real data dependencies."""
    res_dir.mkdir(parents=True, exist_ok=True)

    # 1. phase1_summary.json & balance_table.csv
    p1 = {
        "plsdb_release_version": "2024_05_31_v2",
        "used_fallback_families": True,
        "counts_by_family": {"Enterobacteriaceae": 4},
        "final_total": 4,
        "final_n_group_a": 2,
        "final_n_group_b": 2,
        "funnel": [
            {"step": "0_raw_plsdb_nuccore", "remaining": 100, "excluded": 0, "reason": "raw"},
            {
                "step": "8_genbank_fetched_verified",
                "remaining": 4,
                "excluded": 96,
                "reason": "done",
            },
        ],
        "counts_by_region": {"East Asia": 3, "South Asia": 1},
        "counts_by_region_and_group": {
            f"East Asia::{GROUP_A_KEY}": 2,
            f"East Asia::{GROUP_B_KEY}": 1,
            f"South Asia::{GROUP_A_KEY}": 0,
            f"South Asia::{GROUP_B_KEY}": 1,
        },
    }
    (res_dir / "phase1_summary.json").write_text(json.dumps(p1), encoding="utf-8")
    pd.DataFrame(
        [
            {
                "covariate": "host_family",
                "level": "Enterobacteriaceae",
                "type": "categorical_prop",
                "group_a_value": 1.0,
                "group_b_value": 1.0,
                "smd": 0.0,
                "abs_smd": 0.0,
            },
            {
                "covariate": "length_bp",
                "level": "mean",
                "type": "continuous",
                "group_a_value": 50000.0,
                "group_b_value": 48000.0,
                "smd": 0.04,
                "abs_smd": 0.04,
            },
            {
                "covariate": "region",
                "level": "East Asia",
                "type": "categorical_prop",
                "group_a_value": 1.0,
                "group_b_value": 0.5,
                "smd": 0.7,
                "abs_smd": 0.7,
            },
        ]
    ).to_csv(res_dir / "balance_table.csv", index=False)
    pd.DataFrame(
        [
            {
                "plasmid_accession": "ACC1",
                "isolation_group": GROUP_A_KEY,
                "host_family": "Enterobacteriaceae",
                "length_bp": 50000,
                "integron_class1_structure": "complete_intI1_3cs",
                "min_dist_inti1_mer_kb": 2.7,
                "mer_linked_le25kb": True,
                "complete_integron_plus_is": True,
                "flag_category": "both_mer_linked_and_complete_integron_is",
            }
        ]
    ).to_csv(res_dir / "tn21_flag_breakdown.csv", index=False)

    # 2. phase2_screen_summary.json & gene_hits.csv & plasmid_synteny_features.csv
    p2 = {
        "concordance_vs_plsdb_amrfinder": {
            "per_class_primary_80_70": {
                "ARG": {
                    "n": 4,
                    "both_pos": 1,
                    "a_only": 0,
                    "b_only": 1,
                    "both_neg": 2,
                    "agreement": 0.75,
                    "kappa": 0.5,
                },
                "MRG": {
                    "n": 4,
                    "both_pos": 1,
                    "a_only": 1,
                    "b_only": 0,
                    "both_neg": 2,
                    "agreement": 0.75,
                    "kappa": 0.5,
                },
            },
            "per_class_matched_cutoff_95_90": {
                "ARG": {
                    "n": 4,
                    "both_pos": 1,
                    "a_only": 0,
                    "b_only": 0,
                    "both_neg": 3,
                    "agreement": 1.0,
                    "kappa": 1.0,
                },
                "MRG": {
                    "n": 4,
                    "both_pos": 1,
                    "a_only": 0,
                    "b_only": 0,
                    "both_neg": 3,
                    "agreement": 1.0,
                    "kappa": 1.0,
                },
            },
        },
        "concordance_blastx_vs_blastp": {
            "MRG": {
                "n": 4,
                "both_pos": 1,
                "a_only": 0,
                "b_only": 0,
                "both_neg": 3,
                "agreement": 1.0,
                "kappa": 1.0,
            },
            "ARG": {
                "n": 4,
                "both_pos": 1,
                "a_only": 0,
                "b_only": 0,
                "both_neg": 3,
                "agreement": 1.0,
                "kappa": 1.0,
            },
            "INTI1": {
                "n": 4,
                "both_pos": 1,
                "a_only": 0,
                "b_only": 0,
                "both_neg": 3,
                "agreement": 1.0,
                "kappa": 1.0,
            },
        },
    }
    (res_dir / "phase2_screen_summary.json").write_text(json.dumps(p2), encoding="utf-8")
    pd.DataFrame(
        [
            {
                "plasmid_accession": "ACC1",
                "plasmid_length_bp": 50000,
                "isolation_group": GROUP_A_KEY,
                "gene_class": "MRG",
                "gene_symbol": "merA",
                "metal_or_drug_class": "Hg",
                "start_bp": 1000,
                "end_bp": 2500,
                "midpoint_bp": 1750.0,
                "is_truncated": False,
                "is_pseudogene": False,
            },
            {
                "plasmid_accession": "ACC1",
                "plasmid_length_bp": 50000,
                "isolation_group": GROUP_A_KEY,
                "gene_class": "ARG",
                "gene_symbol": "sul1",
                "metal_or_drug_class": "SULFONAMIDE",
                "start_bp": 5000,
                "end_bp": 5800,
                "midpoint_bp": 5400.0,
                "is_truncated": True,
                "is_pseudogene": False,
            },
            {
                "plasmid_accession": "ACC1",
                "plasmid_length_bp": 50000,
                "isolation_group": GROUP_A_KEY,
                "gene_class": "INTI1",
                "gene_symbol": "intI1",
                "metal_or_drug_class": "CLASS_1_INTEGRON",
                "start_bp": 4000,
                "end_bp": 4900,
                "midpoint_bp": 4450.0,
                "is_truncated": False,
                "is_pseudogene": False,
            },
            {
                "plasmid_accession": "ACC2",
                "plasmid_length_bp": 40000,
                "isolation_group": GROUP_B_KEY,
                "gene_class": "ARG",
                "gene_symbol": "qacEdelta1",
                "metal_or_drug_class": "QUATERNARY_AMMONIUM",
                "start_bp": 6000,
                "end_bp": 6400,
                "midpoint_bp": 6200.0,
                "is_truncated": False,
                "is_pseudogene": False,
            },
        ]
    ).to_csv(res_dir / "gene_hits.csv", index=False)
    pd.DataFrame(
        [
            {
                "plasmid_accession": "ACC1",
                "plasmid_length_bp": 50000,
                "feature_class": "IS",
                "feature_label": "IS26",
                "start_bp": 3000,
                "end_bp": 3700,
                "midpoint_bp": 3350.0,
                "strand": "+",
                "spans_origin": False,
                "source": "isfinder_blastx",
            },
            {
                "plasmid_accession": "ACC1",
                "plasmid_length_bp": 50000,
                "feature_class": "RELAXASE",
                "feature_label": "traI",
                "start_bp": 20000,
                "end_bp": 22000,
                "midpoint_bp": 21000.0,
                "strand": "+",
                "spans_origin": False,
                "source": "genbank_cds",
            },
        ]
    ).to_csv(res_dir / "plasmid_synteny_features.csv", index=False)

    # 3. matrix, h4, sensitivity, and phase3b
    pd.DataFrame(
        [
            {
                "metal_class": "Hg",
                "arg_class": "SULFONAMIDE",
                "n_plasmids": 4,
                "a_both_pos": 2,
                "eligible_for_inference": True,
                "odds_ratio_display": 4.0,
                "qvalue_bh": 0.005,
                "significant_bh": True,
            },
            {
                "metal_class": "As",
                "arg_class": "MY_CUSTOM_CLASS",
                "n_plasmids": 4,
                "a_both_pos": 0,
                "eligible_for_inference": False,
                "odds_ratio_display": 1.0,
                "qvalue_bh": 1.0,
                "significant_bh": False,
            },
        ]
    ).to_csv(res_dir / "metal_arg_matrix.csv", index=False)
    pd.DataFrame(
        [
            {
                "variant": "v1_fisher_excl_tn21",
                "metal_class": "Hg",
                "arg_class": "SULFONAMIDE",
                "n_plasmids": 3,
                "a_both_pos": 1,
                "eligible": True,
                "odds_ratio": 1.5,
                "qvalue_bh": 0.4,
                "significant_bh": False,
            },
            {
                "variant": "v2_firth_adj_length_family",
                "metal_class": "Hg",
                "arg_class": "SULFONAMIDE",
                "n_plasmids": 4,
                "a_both_pos": 2,
                "eligible": True,
                "odds_ratio": 3.5,
                "qvalue_bh": 0.02,
                "significant_bh": True,
            },
        ]
    ).to_csv(res_dir / "phase3b_matrix_robustness.csv", index=False)
    pd.DataFrame(
        [
            {
                "plasmid_accession": "ACC1",
                "isolation_group": GROUP_A_KEY,
                "host_family": "Enterobacteriaceae",
                "country": "China",
                "length_bp": 50000,
                "tn21_tn402_like_backbone": True,
                "has_inti1": True,
                "n_mrg_genes": 1,
                "n_arg_genes": 1,
                "min_midpoint_dist_kb": 3.65,
                "min_edge_dist_kb": 2.5,
                "within_10kb_midpoint": True,
                "within_10kb_edge": True,
            }
        ]
    ).to_csv(res_dir / "h4_dual_carrier_distances.csv", index=False)
    cs = {
        "n_plasmids": 4,
        "metal_arg_matrix": {"m_tested": 1, "significant_bh_count": 1},
        "h4_circular_proximity": {
            "n_dual_carriers": 1,
            "primary_midpoint_null1_uniform": {
                "window_kb": 10.0,
                "n_permutations": 100,
                "obs_median_min_d_kb": 3.65,
                "null_mean_median_d_kb": 10.0,
                "null_ci95_low_d_kb": 2.0,
                "null_ci95_high_d_kb": 20.0,
                "p_median_closer": 0.25,
                "obs_frac_lt_window": 1.0,
                "null_mean_frac_lt_window": 0.5,
                "null_ci95_low_frac": 0.0,
                "null_ci95_high_frac": 1.0,
                "p_frac_enriched": 0.5,
            },
            "primary_midpoint_null2_cds_start": {
                "window_kb": 10.0,
                "n_permutations": 100,
                "obs_median_min_d_kb": 3.65,
                "null_mean_median_d_kb": 8.0,
                "null_ci95_low_d_kb": 1.5,
                "null_ci95_high_d_kb": 18.0,
                "p_median_closer": 0.35,
                "obs_frac_lt_window": 1.0,
                "null_mean_frac_lt_window": 0.6,
                "null_ci95_low_frac": 0.1,
                "null_ci95_high_frac": 1.0,
                "p_frac_enriched": 0.6,
            },
            "sensitivity_edge_to_edge_null1": {"obs_median_min_d_kb": 2.5},
            "sensitivity_edge_to_edge_null2": {"obs_median_min_d_kb": 2.5},
            "sensitivity_tn21_excluded_null1": {"n_plasmids": 1, "obs_median_min_d_kb": 19.4},
        },
    }
    (res_dir / "coselection_stats.json").write_text(json.dumps(cs), encoding="utf-8")

    pd.DataFrame(
        [
            {
                "step": "1_crude_arg",
                "n": 4,
                "n_events": 2,
                "df_predictors": 1,
                "epv": 2.0,
                "arg_aor": 2.5,
                "arg_ci_low": 0.8,
                "arg_ci_high": 8.0,
                "arg_pvalue": 0.1,
                "arg_pvalue_display": "0.1",
                "len_doubling_aor": float("nan"),
                "len_doubling_ci_low": float("nan"),
                "len_doubling_ci_high": float("nan"),
                "len_doubling_pvalue": float("nan"),
            },
            {
                "step": "3_plus_log2_length_doubling",
                "n": 4,
                "n_events": 2,
                "df_predictors": 2,
                "epv": 1.0,
                "arg_aor": 1.1,
                "arg_ci_low": 0.3,
                "arg_ci_high": 4.0,
                "arg_pvalue": 0.8,
                "arg_pvalue_display": "0.8",
                "len_doubling_aor": 3.2,
                "len_doubling_ci_low": 1.1,
                "len_doubling_ci_high": 9.5,
                "len_doubling_pvalue": 0.0,
            },
        ]
    ).to_csv(res_dir / "phase3b_h1_ladder.csv", index=False)

    ge_entry = {
        "fisher_crude": {
            "a": 2,
            "c": 1,
            "n": 4,
            "odds_ratio_display": 2.0,
            "ci_low_display": 0.5,
            "ci_high_display": 8.0,
            "pvalue": 0.5,
            "pvalue_display": "0.5",
        },
        "firth_adjusted": {
            "terms": {
                "group_is_A": {
                    "odds_ratio": 1.8,
                    "ci_low_or": 0.4,
                    "ci_high_or": 7.5,
                    "pvalue_plr": 0.6,
                    "pvalue_display": "0.6",
                }
            }
        },
    }
    h3b_entry = {
        "fisher": {
            "n": 4,
            "odds_ratio_display": 4.0,
            "ci_low_display": 1.1,
            "ci_high_display": 14.0,
            "pvalue": 0.04,
        },
        "firth_adjusted": {
            "epv": 2.5,
            "terms": {
                "has_inti1": {
                    "odds_ratio": 3.1,
                    "ci_low_or": 0.9,
                    "ci_high_or": 12.0,
                    "pvalue_plr": 0.08,
                }
            },
        },
    }
    p3b = {
        "n_plasmids": 4,
        "label": "EXPLORATORY / RESULTS-INFORMED",
        "matrix_robustness": {
            "variants": {
                "v1_fisher_excl_tn21": {"m_eligible": 1, "n_bh_significant_total": 0},
                "v2_firth_adj_length_family": {"m_eligible": 1, "n_bh_significant_total": 1},
            }
        },
        "descriptive_group_effects_exploratory": {
            "has_mrg": ge_entry,
            "has_arg_primary": ge_entry,
            "has_inti1": ge_entry,
        },
        "h3b_robustness_and_decomposition": {
            "b_iv_decomp_inti1_vs_mrg_alone": h3b_entry,
            "b_iv_decomp_inti1_vs_non_integron_arg_alone": h3b_entry,
            "b_ii_full_firth_adjusted": h3b_entry,
            "b_i_excl_tn21": h3b_entry,
        },
    }
    (res_dir / "phase3b_exploratory.json").write_text(json.dumps(p3b), encoding="utf-8")

    pd.DataFrame(
        [
            {
                "category": "reference",
                "analysis": "primary",
                "n_plasmids": 4,
                "fisher_or_display": 2.0,
                "firth_adj_or": 1.1,
                "firth_adj_ci_low": 0.4,
                "firth_adj_ci_high": 3.0,
                "significant_bh": False,
            }
        ]
    ).to_csv(res_dir / "sensitivity.csv", index=False)

    # 4. phase4 trees, annotations, collapsed maps, motifs
    for gene in ("merA", "arsC"):
        (res_dir / f"{gene}_phylogeny.nwk").write_text(
            "(REF_OUT:0.5,(TIP_1:0.2,TIP_2:0.3)85/90:0.4);\n", encoding="utf-8"
        )
        pd.DataFrame(
            [
                {
                    "tip_id": "REF_OUT",
                    "tip_type": "Outgroup",
                    "display_label": "REF_OUT|ctx",
                    "isolation_group": "Outgroup",
                    "n_sequences": 1,
                    "n_group_a": 0,
                    "n_group_b": 0,
                    "clade": "Outgroup",
                    "plasmid_accession": float("nan"),
                    "host_family": float("nan"),
                },
                {
                    "tip_id": "TIP_1",
                    "tip_type": "Cohort_Representative",
                    "display_label": "ACC1",
                    "isolation_group": "Mixed_A_and_B",
                    "n_sequences": 2,
                    "n_group_a": 1,
                    "n_group_b": 1,
                    "clade": "Clade_1",
                    "plasmid_accession": "ACC1",
                    "host_family": "Enterobacteriaceae",
                },
                {
                    "tip_id": "TIP_2",
                    "tip_type": "Cohort_Representative",
                    "display_label": "ACC2",
                    "isolation_group": "Group_B",
                    "n_sequences": 1,
                    "n_group_a": 0,
                    "n_group_b": 1,
                    "clade": "Clade_1",
                    "plasmid_accession": "ACC2",
                    "host_family": "Moraxellaceae",
                },
            ]
        ).to_csv(res_dir / f"{gene}_tree_annotations.csv", index=False)
        pd.DataFrame([{"rep_seq_id": "TIP_1", "member_seq_ids": "TIP_1;SEQ_2"}]).to_csv(
            res_dir / f"{gene}_collapsed_map.csv", index=False
        )
        pd.DataFrame(
            [
                {
                    "seq_id": "TIP_1",
                    "plasmid_accession": "ACC1",
                    "matched_locus_tag": "LT_001",
                    "region": "East Asia",
                    "is_truncated": False,
                    "is_pseudogene": False,
                },
                {
                    "seq_id": "SEQ_2",
                    "plasmid_accession": "ACC_TRUNC",
                    "matched_locus_tag": "LT_002",
                    "region": "Europe",
                    "is_truncated": gene == "merA",
                    "is_pseudogene": False,
                },
                {
                    "seq_id": "TIP_2",
                    "plasmid_accession": "ACC2",
                    "matched_locus_tag": "LT_003",
                    "region": "Europe",
                    "is_truncated": False,
                    "is_pseudogene": False,
                },
            ]
        ).to_csv(res_dir / f"{gene}_sequences_motifs.csv", index=False)

    p4 = {
        "merA_primary": {
            "n_cohort_sequences": 2,
            "n_representative_tips": 2,
            "n_collapsed_near_identical": 1,
            "n_truncated_or_pseudogene": 1,
            "tree": {"best_fit_model": "Q.pfam"},
            "motif_summary": {
                "intact_hma_cys11_cys14": 2,
                "intact_core_redox_cys136_cys141": 2,
                "intact_cterm_vicinal_cys558_cys559": 1,
            },
            "clade_permutation_exploratory": {
                "n_clusters_in_permutation_test": 2,
                "permutation_pvalue": 0.5,
            },
        },
        "arsC_secondary": {
            "n_cohort_sequences": 2,
            "n_representative_tips": 2,
            "n_collapsed_near_identical": 0,
            "n_truncated_or_pseudogene": 0,
            "tree": {"best_fit_model": "JTT"},
            "motif_summary": {"intact_grx_catalytic_cys12_and_arg_triad": 2},
            "clade_permutation_exploratory": {
                "n_clusters_in_permutation_test": 2,
                "permutation_pvalue": 0.8,
            },
        },
    }
    (res_dir / "phase4_phylo_summary.json").write_text(json.dumps(p4), encoding="utf-8")


def test_formatting_and_error_helpers(tmp_path: Path) -> None:
    """Formatting, symbol restoration, sensitivity label, tree break, and missing-file checks."""
    assert format_p_display(float("nan")) == "NA"
    assert format_p_display(1e-20) == "< 2.2e-16"
    assert format_p_display(5e-5) == "5.00e-05"
    assert format_p_display(0.0042) == "0.004"
    assert format_p_display(0.256) == "0.256"

    assert format_p_eq(float("nan")) == "p = NA"
    assert format_p_eq(0.0) == "p < 2.2e-16"
    assert format_p_eq(0.0121) == "p = 0.012"

    assert bh_stars(0.0005, True) == "***"
    assert bh_stars(0.005, True) == "**"
    assert bh_stars(0.04, True) == "*"
    assert bh_stars(0.001, False) == ""

    assert clean_arg_class_label("BETA-LACTAM") == "Beta-lactam"
    assert clean_arg_class_label("CUSTOM_CLASS") == "Custom Class"

    assert restore_amrfinder_symbol("aph_6_-Id") == "aph(6)-Id"
    assert restore_amrfinder_symbol("aph_3___-Ib") == "aph(3'')-Ib"
    assert restore_amrfinder_symbol("aph_3__-Ia") == "aph(3')-Ia"
    assert restore_amrfinder_symbol("tet_A_") == "tet(A)"
    assert restore_amrfinder_symbol("aac_3_-IId") == "aac(3)-IId"

    assert "Primary:" in clean_sensitivity_label("primary_80id_70scov_excl_biocide")
    assert (
        clean_sensitivity_label("blastx_id90_scov50_excl_biocide") == "blastx >=90% id, >=50% scov"
    )
    assert clean_sensitivity_label("drop_family_Moraxellaceae") == "Leave out Moraxellaceae"
    assert clean_sensitivity_label("drop_country_China") == "Leave out China"
    assert sensitivity_group_block("threshold_grid") == "Alignment Threshold Grid"

    nwk = tmp_path / "gap.nwk"
    nwk.write_text(
        "((O1:0.2,O2:0.3):0.1,(I1:0.1,I2:0.1,I3:0.1,I4:0.1):1.5);\n",
        encoding="utf-8",
    )
    tr = Phylo.read(str(nwk), "newick")
    brk = compute_tree_axis_break(tr)
    assert brk is not None and brk[0] < brk[1]

    with pytest.raises(FileNotFoundError):
        load_fig4_cohort_data(tmp_path)
    with pytest.raises(FileNotFoundError):
        load_supplement_balance(tmp_path)
    bad_json = tmp_path / "phase1_summary.json"
    bad_json.write_text("[1, 2, 3]", encoding="utf-8")
    with pytest.raises(ValueError, match="Expected JSON object"):
        load_fig4_cohort_data(tmp_path)


def test_all_figure_loaders_and_render_synthetic(tmp_path: Path) -> None:
    """Every figure data loader and full render pipeline executes cleanly on synthetic results."""
    res_dir = tmp_path / "results"
    out_dir = tmp_path / "figs"
    _write_synthetic_results(res_dir)

    fig1 = load_fig1_matrix_data(res_dir)
    assert len(fig1.panels) == 3
    assert fig1.panel_b_m == 1
    assert fig1.panels[0].annot_text[0][0] == "2**"
    assert math.isclose(fig1.panels[0].log2_or[0, 0], 2.0)
    assert np.isnan(fig1.panels[1].log2_or[0, 1])  # missing As x SULFONAMIDE in v1

    fig2 = load_fig2_h4_data(res_dir)
    assert fig2.n_dual == 1
    assert fig2.tn21_excluded_n == 1
    assert math.isclose(fig2.tn21_excluded_median_kb, 19.4)
    assert math.isclose(fig2.obs_median_kb, 3.65)

    fig3 = load_fig3_phylo_data(res_dir)
    assert len(fig3) == 2
    mera_df = fig3[0].tip_df.set_index("tip_id")
    assert mera_df.loc["TIP_1", "region_strip"] == "Mixed"
    assert bool(mera_df.loc["TIP_1", "has_truncated_or_pseudo"]) is True
    assert "[LT_001]" in str(mera_df.loc["TIP_1", "short_label"])
    assert "[trunc]" in str(mera_df.loc["TIP_1", "short_label"])
    assert fig3[0].trunc_member_notes == ["ACC_TRUNC collapsed into ACC1"]

    fig4 = load_fig4_cohort_data(res_dir)
    assert fig4.final_total == 4
    assert fig4.plsdb_version == "2024_05_31_v2"
    assert (
        int(
            fig4.region_group_df.loc[
                fig4.region_group_df["region"] == "South Asia", "group_a"
            ].iloc[0]
        )
        == 0
    )

    fig5 = load_fig5_ladder_and_group_data(res_dir)
    assert len(fig5.ladder_df) == 2
    assert fig5.ladder_df.loc[1, "len_p_eq"] == "p < 2.2e-16"
    assert len(fig5.group_effects_df) == 6
    assert len(fig5.h3b_decomp_df) == 8
    assert "EXPLORATORY" in fig5.label

    fig6 = load_fig6_synteny_data(res_dir, top_n=4)
    assert len(fig6.plasmids) == 1
    assert fig6.tn21_breakdown_summary["total"] == 1
    assert fig6.tn21_breakdown_summary["mer_linked"] == 1
    assert set(fig6.plasmids[0].features_df["feature_class"]) == {
        "MRG",
        "ARG",
        "INTI1",
        "IS",
        "RELAXASE",
    }

    sens_df = load_supplement_sensitivity(res_dir)
    assert len(sens_df) == 1
    bal_df = load_supplement_balance(res_dir)
    assert (
        bal_df.loc[bal_df["covariate"] == "host_family", "balance_tier"].iloc[0]
        == "Matched by design"
    )
    assert (
        bal_df.loc[bal_df["covariate"] == "length_bp", "balance_tier"].iloc[0]
        == "Balanced incidentally (not matched)"
    )
    assert bal_df.loc[bal_df["covariate"] == "region", "balance_tier"].iloc[0] == "Not balanced"

    pg = load_supplement_per_gene_hits(res_dir)
    assert list(pg.arg_primary_df["gene_symbol"]) == ["sul1"]
    assert set(pg.integron_biocide_df["gene_symbol"]) == {"intI1", "qacEdelta1"}

    conc = load_supplement_concordance(res_dir)
    assert len(conc) == 7
    assert "internal (same reference DB)" in set(conc["scope"])

    make_mod = importlib.import_module("05_make_figures")
    written = make_mod.generate_all_figures(res_dir, out_dir)
    assert len(written) == 33
    assert all(p.exists() and p.stat().st_size > 0 for p in written)
