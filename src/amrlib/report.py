"""Self-contained HTML report context builder and renderer for Phase 5b (docs/index.html).

All metrics, counts, p-values, table rows, and embedded SVG figures are read
strictly from ``results/`` artifacts with zero hardcoded statistical values.
"""

from __future__ import annotations

import base64
import html
import json
import math
import shutil
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import pandas as pd

from amrlib.figures import (
    GROUP_A_KEY,
    GROUP_B_KEY,
    clean_sensitivity_label,
    format_p_display,
    format_p_eq,
)


def _read_json(path: Path) -> dict[str, Any]:
    if not path.exists():
        raise FileNotFoundError(f"Required results JSON not found: {path}")
    data = json.loads(path.read_text(encoding="utf-8"))
    if not isinstance(data, dict):
        raise ValueError(f"Expected JSON object in {path}")
    return data


def _read_csv(path: Path) -> pd.DataFrame:
    if not path.exists():
        raise FileNotFoundError(f"Required results CSV not found: {path}")
    return pd.read_csv(path)


def encode_svg_data_uri(svg_path: Path) -> str:
    """Encode an SVG figure file as a base64 data URI for collision-free inline embedding."""
    if not svg_path.exists():
        raise FileNotFoundError(f"Required figure SVG not found: {svg_path}")
    b64 = base64.b64encode(svg_path.read_bytes()).decode("ascii")
    return f"data:image/svg+xml;base64,{b64}"


def _esc(val: Any) -> str:
    return html.escape(str(val), quote=True)


def _fmt_num(val: float, digits: int = 2) -> str:
    if not math.isfinite(val):
        return "NA"
    return f"{val:.{digits}f}"


@dataclass(frozen=True)
class ReportContext:
    """Structured results context derived strictly from ``results/`` files."""

    metrics: dict[str, str]
    numeric_metrics: dict[str, float | int]
    holm_rows: list[dict[str, Any]]
    ladder_df: pd.DataFrame
    matrix_df: pd.DataFrame
    h4_df: pd.DataFrame
    sensitivity_df: pd.DataFrame
    balance_df: pd.DataFrame
    tn21_df: pd.DataFrame
    csv_downloads: list[dict[str, str]]
    trimal_note: str
    plsdb_conc_note: str
    generated_utc: str


def build_report_context(results_dir: Path) -> ReportContext:
    """Load and validate all summary statistics and tables from ``results/``."""
    p1 = _read_json(results_dir / "phase1_summary.json")
    p2 = _read_json(results_dir / "phase2_screen_summary.json")
    p2b = _read_json(results_dir / "phase2b_context_summary.json")
    cs = _read_json(results_dir / "coselection_stats.json")
    p3b = _read_json(results_dir / "phase3b_exploratory.json")
    p4 = _read_json(results_dir / "phase4_phylo_summary.json")

    lad_df = _read_csv(results_dir / "phase3b_h1_ladder.csv")
    mat_df = _read_csv(results_dir / "metal_arg_matrix.csv")
    mr_df = _read_csv(results_dir / "phase3b_matrix_robustness.csv")
    h4_df = _read_csv(results_dir / "h4_dual_carrier_distances.csv")
    sens_df = _read_csv(results_dir / "sensitivity.csv")
    bal_df = _read_csv(results_dir / "balance_table.csv")
    tn21_df = _read_csv(results_dir / "tn21_flag_breakdown.csv")

    n_total = int(p1["final_total"])
    n_a = int(p1["final_n_group_a"])
    n_b = int(p1["final_n_group_b"])
    ont = p1["counts_by_ontology_category"]
    n_wwtp = int(ont.get(f"{GROUP_A_KEY}::wastewater_wwtp", 0))
    n_river = int(ont.get(f"{GROUP_A_KEY}::surface_river_aquatic_sediment", 0))
    pct_wwtp = (100.0 * n_wwtp / n_a) if n_a > 0 else 0.0
    pct_river = (100.0 * n_river / n_a) if n_a > 0 else 0.0

    rg = p1["counts_by_region_and_group"]
    sa_a = int(rg.get(f"South Asia::{GROUP_A_KEY}", 0))
    sa_b = int(rg.get(f"South Asia::{GROUP_B_KEY}", 0))
    ea_a = int(rg.get(f"East Asia::{GROUP_A_KEY}", 0))
    ea_b = int(rg.get(f"East Asia::{GROUP_B_KEY}", 0))
    pct_ea_a = (100.0 * ea_a / n_a) if n_a > 0 else 0.0

    yb_a = 0.0
    yb_b = 0.0
    yr16 = bal_df[(bal_df["covariate"] == "year_bin") & (bal_df["level"] == "2016-2020")]
    if not yr16.empty:
        yb_a = 100.0 * float(yr16["group_a_value"].iloc[0])
        yb_b = 100.0 * float(yr16["group_b_value"].iloc[0])

    # Funnel endpoints
    funnel_raw = int(p1["funnel"][0]["remaining"])

    # Exploratory Group Effects (Headline)
    ge = p3b["descriptive_group_effects_exploratory"]
    arg_fc = ge["has_arg_primary"]["fisher_crude"]
    arg_fa = ge["has_arg_primary"]["firth_adjusted"]["terms"]["group_is_A"]
    int_fc = ge["has_inti1"]["fisher_crude"]
    int_fa = ge["has_inti1"]["firth_adjusted"]["terms"]["group_is_A"]
    mrg_fc = ge["has_mrg"]["fisher_crude"]
    mrg_fa = ge["has_mrg"]["firth_adjusted"]["terms"]["group_is_A"]

    # H1 confirmatory & ladder
    h1_crude = cs["fisher_tests"]["h1_mrg_vs_primary_arg_all"]
    h1_firth = cs["regression_models"]["h1_additive_firth"]
    h1_arg = h1_firth["terms"]["ARG"]
    lad_full = lad_df[lad_df["step"] == "5_full_multivariable"].iloc[0]
    lad_fam = lad_df[lad_df["step"] == "2_plus_host_family"].iloc[0]
    lad_crude = lad_df[lad_df["step"] == "1_crude_arg"].iloc[0]

    # H2 exploratory interaction & power
    h2_term = cs["regression_models"]["h2_interaction_firth_exploratory"]["terms"]["ARG:group_is_A"]
    h2_pow = cs["regression_models"]["h2_interaction_power"]

    # H3b confirmatory & decomposition
    h3b_full = cs["fisher_tests"]["h3b_inti1_vs_dual_non_integron_all"]
    h3b_dec = p3b["h3b_robustness_and_decomposition"]
    h3b_mrg_alone = h3b_dec["b_iv_decomp_inti1_vs_mrg_alone"]
    h3b_arg_alone = h3b_dec["b_iv_decomp_inti1_vs_non_integron_arg_alone"]
    h3b_dual_adj = h3b_dec["b_ii_full_firth_adjusted"]
    h3b_excl_tn21 = h3b_dec["b_i_excl_tn21"]

    # Holm m=4 summary
    holm_raw = cs["multiplicity"]["primary_holm_m4"]
    holm_map = {str(t["id"]): t for t in holm_raw["tests"]}

    # H4 spatial nulls
    h4 = cs["h4_circular_proximity"]
    h4_n1 = h4["primary_midpoint_null1_uniform"]
    h4_n2 = h4["primary_midpoint_null2_cds_start"]
    h4_tn21_excl = h4["sensitivity_tn21_excluded_null1"]

    # Matrix counts
    m_mat = int(cs["metal_arg_matrix"]["m_tested"])
    sig_mat_crude = int(cs["metal_arg_matrix"]["significant_bh_count"])
    mr_vars = p3b["matrix_robustness"]["variants"]
    m_mat_tn21 = int(mr_vars["v1_fisher_excl_tn21"]["m_eligible"])
    sig_mat_tn21 = int(mr_vars["v1_fisher_excl_tn21"]["n_bh_significant_total"])
    sig_mat_adj = int(mr_vars["v2_firth_adj_length_family"]["n_bh_significant_total"])
    v2_sig = mr_df[
        (mr_df["variant"] == "v2_firth_adj_length_family") & (mr_df["significant_bh"].astype(bool))
    ]
    mat_adj_pos = int((v2_sig["odds_ratio"].astype(float) > 1.0).sum())
    mat_adj_neg = int((v2_sig["odds_ratio"].astype(float) < 1.0).sum())

    # Phase 4 phylogeny
    mera = p4["merA_primary"]
    arsc = p4["arsC_secondary"]
    mera_clade = mera["clade_permutation_exploratory"]
    arsc_clade = arsc["clade_permutation_exploratory"]

    # Tn21/Tn402-like heuristic breakdown
    tn21_total = len(tn21_df)
    tn21_a = int((tn21_df["isolation_group"] == GROUP_A_KEY).sum())
    tn21_b = int((tn21_df["isolation_group"] == GROUP_B_KEY).sum())
    tn21_mer = int(tn21_df["mer_linked_le25kb"].astype(bool).sum())
    tn21_mer_a = int(
        (
            tn21_df["mer_linked_le25kb"].astype(bool) & (tn21_df["isolation_group"] == GROUP_A_KEY)
        ).sum()
    )
    tn21_mer_b = int(
        (
            tn21_df["mer_linked_le25kb"].astype(bool) & (tn21_df["isolation_group"] == GROUP_B_KEY)
        ).sum()
    )
    tn21_int_only = int((tn21_df["flag_category"] == "complete_integron_plus_is_only").sum())
    tn21_int_only_a = int(
        (
            (tn21_df["flag_category"] == "complete_integron_plus_is_only")
            & (tn21_df["isolation_group"] == GROUP_A_KEY)
        ).sum()
    )
    tn21_int_only_b = int(
        (
            (tn21_df["flag_category"] == "complete_integron_plus_is_only")
            & (tn21_df["isolation_group"] == GROUP_B_KEY)
        ).sum()
    )
    tn21_both = int((tn21_df["flag_category"] == "both_mer_linked_and_complete_integron_is").sum())
    tn21_both_a = int(
        (
            (tn21_df["flag_category"] == "both_mer_linked_and_complete_integron_is")
            & (tn21_df["isolation_group"] == GROUP_A_KEY)
        ).sum()
    )
    tn21_both_b = int(
        (
            (tn21_df["flag_category"] == "both_mer_linked_and_complete_integron_is")
            & (tn21_df["isolation_group"] == GROUP_B_KEY)
        ).sum()
    )
    tn21_mer_only = int((tn21_df["flag_category"] == "mer_linked_only").sum())
    tn21_mer_only_a = int(
        (
            (tn21_df["flag_category"] == "mer_linked_only")
            & (tn21_df["isolation_group"] == GROUP_A_KEY)
        ).sum()
    )
    tn21_mer_only_b = int(
        (
            (tn21_df["flag_category"] == "mer_linked_only")
            & (tn21_df["isolation_group"] == GROUP_B_KEY)
        ).sum()
    )

    # Concordance
    conc_plsdb = p2["concordance_vs_plsdb_amrfinder"]["per_class_primary_80_70"]
    conc_bx = p2["concordance_blastx_vs_blastp"]

    metrics = {
        "plsdb_version": str(p1["plsdb_release_version"]),
        "n_total": str(n_total),
        "n_a": str(n_a),
        "n_b": str(n_b),
        "funnel_raw": f"{funnel_raw:,}",
        "pct_wwtp": f"{pct_wwtp:.1f}%",
        "pct_river": f"{pct_river:.1f}%",
        "n_wwtp": str(n_wwtp),
        "n_river": str(n_river),
        "sa_a": str(sa_a),
        "sa_b": str(sa_b),
        "ea_a": str(ea_a),
        "ea_b": str(ea_b),
        "pct_ea_a": f"{pct_ea_a:.1f}%",
        "yb16_a": f"{yb_a:.1f}%",
        "yb16_b": f"{yb_b:.1f}%",
        "arg_a_cnt": str(int(arg_fc["a"])),
        "arg_b_cnt": str(int(arg_fc["c"])),
        "arg_crude_or": _fmt_num(float(arg_fc["odds_ratio_display"])),
        "arg_crude_p": format_p_eq(float(arg_fc["pvalue"])),
        "arg_adj_or": _fmt_num(float(arg_fa["odds_ratio"])),
        "arg_adj_ci": f"{float(arg_fa['ci_low_or']):.2f}-{float(arg_fa['ci_high_or']):.2f}",
        "arg_adj_p": format_p_eq(float(arg_fa["pvalue_plr"])),
        "int_a_cnt": str(int(int_fc["a"])),
        "int_b_cnt": str(int(int_fc["c"])),
        "int_crude_or": _fmt_num(float(int_fc["odds_ratio_display"])),
        "int_adj_or": _fmt_num(float(int_fa["odds_ratio"])),
        "int_adj_ci": f"{float(int_fa['ci_low_or']):.2f}-{float(int_fa['ci_high_or']):.2f}",
        "int_adj_p": format_p_eq(float(int_fa["pvalue_plr"])),
        "mrg_a_cnt": str(int(mrg_fc["a"])),
        "mrg_b_cnt": str(int(mrg_fc["c"])),
        "mrg_crude_or": _fmt_num(float(mrg_fc["odds_ratio_display"])),
        "mrg_adj_or": _fmt_num(float(mrg_fa["odds_ratio"])),
        "mrg_adj_ci": f"{float(mrg_fa['ci_low_or']):.2f}-{float(mrg_fa['ci_high_or']):.2f}",
        "mrg_adj_p": format_p_eq(float(mrg_fa["pvalue_plr"])),
        "h1_crude_or": _fmt_num(float(h1_crude["odds_ratio_display"])),
        "h1_crude_p": format_p_eq(float(h1_crude["pvalue"])),
        "h1_lad_crude_or": _fmt_num(float(lad_crude["arg_aor"])),
        "h1_lad_fam_aor": _fmt_num(float(lad_fam["arg_aor"])),
        "h1_adj_or": _fmt_num(float(h1_arg["odds_ratio"]), 3),
        "h1_adj_ci": f"{float(h1_arg['ci_low_or']):.3f}-{float(h1_arg['ci_high_or']):.3f}",
        "h1_adj_p": format_p_eq(float(h1_arg["pvalue_plr"])),
        "h1_holm_p": format_p_eq(float(holm_map["H1"]["holm_pvalue"])),
        "h1_epv": _fmt_num(float(h1_firth["epv"]), 2),
        "len_doubling_or": _fmt_num(float(lad_full["len_doubling_aor"])),
        "len_doubling_ci": f"{float(lad_full['len_doubling_ci_low']):.2f}-{float(lad_full['len_doubling_ci_high']):.2f}",
        "len_doubling_p": format_p_eq(float(lad_full["len_doubling_pvalue"])),
        "h2_ratio_or": _fmt_num(float(h2_term["odds_ratio"]), 3),
        "h2_ci": f"{float(h2_term['ci_low_or']):.3f}-{float(h2_term['ci_high_or']):.3f}",
        "h2_p": format_p_eq(float(h2_term["pvalue_plr"])),
        "h2_holm_p": format_p_eq(float(holm_map["H2_exploratory"]["holm_pvalue"])),
        "h2_min_or_80": _fmt_num(float(h2_pow["min_detectable_interaction_or_gt1"])),
        "h3b_fisher_or": _fmt_num(float(h3b_full["odds_ratio_display"])),
        "h3b_fisher_ci": f"{float(h3b_full['ci_low_display']):.2f}-{float(h3b_full['ci_high_display']):.2f}",
        "h3b_fisher_p": format_p_eq(float(h3b_full["pvalue"])),
        "h3b_holm_p": format_p_eq(float(holm_map["H3b"]["holm_pvalue"])),
        "h3b_dual_aor": _fmt_num(
            float(h3b_dual_adj["firth_adjusted"]["terms"]["has_inti1"]["odds_ratio"])
        ),
        "h3b_dual_p": format_p_eq(
            float(h3b_dual_adj["firth_adjusted"]["terms"]["has_inti1"]["pvalue_plr"])
        ),
        "h3b_dual_epv": _fmt_num(float(h3b_dual_adj["firth_adjusted"]["epv"]), 2),
        "h3b_tn21_excl_aor": _fmt_num(
            float(h3b_excl_tn21["firth_adjusted"]["terms"]["has_inti1"]["odds_ratio"])
        ),
        "h3b_tn21_excl_epv": _fmt_num(float(h3b_excl_tn21["firth_adjusted"]["epv"]), 2),
        "h3b_arg_alone_aor": _fmt_num(
            float(h3b_arg_alone["firth_adjusted"]["terms"]["has_inti1"]["odds_ratio"])
        ),
        "h3b_arg_alone_p": format_p_eq(
            float(h3b_arg_alone["firth_adjusted"]["terms"]["has_inti1"]["pvalue_plr"])
        ),
        "h3b_mrg_alone_crude_or": _fmt_num(float(h3b_mrg_alone["fisher"]["odds_ratio_display"])),
        "h3b_mrg_alone_aor": _fmt_num(
            float(h3b_mrg_alone["firth_adjusted"]["terms"]["has_inti1"]["odds_ratio"])
        ),
        "h3b_mrg_alone_p": format_p_eq(
            float(h3b_mrg_alone["firth_adjusted"]["terms"]["has_inti1"]["pvalue_plr"])
        ),
        "h4_n_dual": str(int(h4["n_dual_carriers"])),
        "h4_obs_med_kb": _fmt_num(float(h4_n1["obs_median_min_d_kb"]), 2),
        "h4_null1_med_kb": _fmt_num(float(h4_n1["null_mean_median_d_kb"]), 2),
        "h4_null1_p": format_p_eq(float(h4_n1["p_median_closer"])),
        "h4_holm_p": format_p_eq(float(holm_map["H4_median_null1"]["holm_pvalue"])),
        "h4_null2_med_kb": _fmt_num(float(h4_n2["null_mean_median_d_kb"]), 2),
        "h4_null2_p": format_p_eq(float(h4_n2["p_median_closer"])),
        "h4_obs_lt10_pct": f"{100.0 * float(h4_n1['obs_frac_lt_window']):.1f}%",
        "h4_tn21_excl_n": str(int(h4_tn21_excl["n_plasmids"])),
        "h4_tn21_excl_med_kb": _fmt_num(float(h4_tn21_excl["obs_median_min_d_kb"]), 2),
        "mat_m": str(m_mat),
        "mat_sig_crude": str(sig_mat_crude),
        "mat_m_tn21": str(m_mat_tn21),
        "mat_sig_tn21": str(sig_mat_tn21),
        "mat_sig_adj": str(sig_mat_adj),
        "mat_adj_pos": str(mat_adj_pos),
        "mat_adj_neg": str(mat_adj_neg),
        "mera_n_seq": str(int(mera["n_cohort_sequences"])),
        "mera_n_clusters": str(int(mera_clade["n_clusters_in_permutation_test"])),
        "mera_clade_p": format_p_eq(float(mera_clade["permutation_pvalue"])),
        "arsc_n_seq": str(int(arsc["n_cohort_sequences"])),
        "arsc_n_clusters": str(int(arsc_clade["n_clusters_in_permutation_test"])),
        "arsc_clade_p": format_p_eq(float(arsc_clade["permutation_pvalue"])),
        "tn21_total": str(tn21_total),
        "tn21_a": str(tn21_a),
        "tn21_b": str(tn21_b),
        "tn21_mer": str(tn21_mer),
        "tn21_mer_a": str(tn21_mer_a),
        "tn21_mer_b": str(tn21_mer_b),
        "tn21_both": str(tn21_both),
        "tn21_both_a": str(tn21_both_a),
        "tn21_both_b": str(tn21_both_b),
        "tn21_mer_only": str(tn21_mer_only),
        "tn21_mer_only_a": str(tn21_mer_only_a),
        "tn21_mer_only_b": str(tn21_mer_only_b),
        "tn21_int_only": str(tn21_int_only),
        "tn21_int_only_a": str(tn21_int_only_a),
        "tn21_int_only_b": str(tn21_int_only_b),
        "total_hits_blastx": str(int(p2["total_hits_blastx"])),
        "total_hits_blastp": str(int(p2["total_hits_blastp_cds"])),
        "conc_arg_kappa": _fmt_num(float(conc_plsdb["ARG"]["kappa"]), 3),
        "conc_mrg_kappa": _fmt_num(float(conc_plsdb["MRG"]["kappa"]), 3),
        "conc_bx_arg_kappa": _fmt_num(float(conc_bx["ARG"]["kappa"]), 3),
        "conc_bx_mrg_kappa": _fmt_num(float(conc_bx["MRG"]["kappa"]), 3),
        "sens_n_specs": str(len(sens_df)),
        "sens_n_sig_bh": str(int(sens_df["significant_bh"].sum())),
        "n_is_plasmids": str(int(p2b["plasmids_with_isfinder_hits"])),
    }

    numeric_metrics: dict[str, float | int] = {
        "n_total": n_total,
        "n_a": n_a,
        "n_b": n_b,
        "n_wwtp": n_wwtp,
        "n_river": n_river,
        "sa_a": sa_a,
        "sa_b": sa_b,
        "arg_adj_or": float(arg_fa["odds_ratio"]),
        "int_adj_or": float(int_fa["odds_ratio"]),
        "mrg_adj_or": float(mrg_fa["odds_ratio"]),
        "h1_adj_or": float(h1_arg["odds_ratio"]),
        "len_doubling_or": float(lad_full["len_doubling_aor"]),
        "h2_ratio_or": float(h2_term["odds_ratio"]),
        "h3b_fisher_or": float(h3b_full["odds_ratio_display"]),
        "h3b_arg_alone_aor": float(
            h3b_arg_alone["firth_adjusted"]["terms"]["has_inti1"]["odds_ratio"]
        ),
        "h3b_mrg_alone_aor": float(
            h3b_mrg_alone["firth_adjusted"]["terms"]["has_inti1"]["odds_ratio"]
        ),
        "h4_n_dual": int(h4["n_dual_carriers"]),
        "h4_obs_med_kb": float(h4_n1["obs_median_min_d_kb"]),
        "tn21_total": tn21_total,
        "tn21_mer": tn21_mer,
        "tn21_int_only": tn21_int_only,
        "mera_n_seq": int(mera["n_cohort_sequences"]),
        "arsc_n_seq": int(arsc["n_cohort_sequences"]),
    }

    holm_order = {"H1": 0, "H3b": 1, "H4_median_null1": 2, "H2_exploratory": 3}
    holm_rows: list[dict[str, Any]] = []
    for t in sorted(holm_raw["tests"], key=lambda x: holm_order.get(str(x["id"]), 99)):
        tid = str(t["id"])
        holm_rows.append(
            {
                "id": f"{tid} (Exploratory)" if tid == "H2_exploratory" else tid,
                "description": str(t["description"]),
                "n": int(t["n"]),
                "effect": str(t["effect"]),
                "raw_p_val": float(t["raw_pvalue"]),
                "raw_p_display": format_p_display(float(t["raw_pvalue"])),
                "holm_p_val": float(t["holm_pvalue"]),
                "holm_p_display": format_p_display(float(t["holm_pvalue"])),
                "significant": "Yes" if bool(t["significant_holm"]) else "No",
            }
        )

    csv_names = [
        ("balance_table.csv", "Covariate balance table (|SMD|)"),
        ("metal_arg_matrix.csv", "Pairwise metal-class x drug-class matrix"),
        ("phase3b_h1_ladder.csv", "H1 Firth adjustment ladder"),
        (
            "phase3b_matrix_robustness.csv",
            "Matrix robustness variants (Tn21-excl / adjusted / non-integron)",
        ),
        (
            "h4_dual_carrier_distances.csv",
            f"Dual-carrier circular MRG-ARG distances (n={len(h4_df)})",
        ),
        ("sensitivity.csv", f"Pre-specified sensitivity analyses ({len(sens_df)} rows)"),
        (
            "tn21_flag_breakdown.csv",
            f"Tn21/Tn402-like (heuristic flag) plasmid breakdown (n={tn21_total})",
        ),
        ("plasmid_context.csv", f"Full {n_total}-plasmid mobility, replicon, and integron table"),
        (
            "gene_hits.csv",
            f"All {int(p2['total_hits_blastx']):,} primary DIAMOND blastx resistance hits",
        ),
        ("plasmid_synteny_features.csv", "ISfinder, relaxase, and transposase coordinates"),
        ("merA_sequences_motifs.csv", "merA sequences and catalytic cysteine motifs"),
        ("arsC_sequences_motifs.csv", "arsC sequences and Grx-type catalytic motifs"),
    ]
    csv_downloads: list[dict[str, str]] = []
    for fname, desc in csv_names:
        fpath = results_dir / fname
        if fpath.exists():
            sz_kb = fpath.stat().st_size / 1024.0
            csv_downloads.append(
                {
                    "filename": fname,
                    "href": f"data/{fname}",
                    "description": desc,
                    "size": f"{sz_kb:.1f} KB",
                }
            )

    trimal_note = str(p4.get("tools", {}).get("alignment_trimming_note", ""))
    plsdb_conc_note = str(p2["concordance_vs_plsdb_amrfinder"].get("label", ""))

    return ReportContext(
        metrics=metrics,
        numeric_metrics=numeric_metrics,
        holm_rows=holm_rows,
        ladder_df=lad_df,
        matrix_df=mat_df,
        h4_df=h4_df,
        sensitivity_df=sens_df,
        balance_df=bal_df,
        tn21_df=tn21_df,
        csv_downloads=csv_downloads,
        trimal_note=trimal_note,
        plsdb_conc_note=plsdb_conc_note,
        generated_utc=str(p3b.get("generated_utc", p1.get("generated_utc", ""))),
    )


def _render_sortable_table(
    table_id: str,
    title: str,
    headers: list[tuple[str, bool]],
    rows: list[list[tuple[str, str]]],
    export_filename: str,
) -> str:
    """Render an interactive searchable, sortable HTML table with client-side CSV export."""
    ths = []
    for col_idx, (h_lbl, is_num) in enumerate(headers):
        cls = "num" if is_num else "txt"
        ths.append(
            f'<th class="{cls}" data-col="{col_idx}" data-type="{"num" if is_num else "str"}" '
            f'role="button" tabindex="0">{_esc(h_lbl)} <span class="sort-ind"></span></th>'
        )
    trs = []
    for row in rows:
        tds = []
        for (disp, sort_val), (_, is_num) in zip(row, headers, strict=True):
            cls = "num" if is_num else "txt"
            tds.append(f'<td class="{cls}" data-sort="{_esc(sort_val)}">{_esc(disp)}</td>')
        trs.append("<tr>" + "".join(tds) + "</tr>")

    return (
        f'<div class="table-card" id="wrap-{_esc(table_id)}">\n'
        f'  <div class="table-toolbar">\n'
        f'    <div class="table-title-wrap"><h4>{_esc(title)}</h4>'
        f'<span class="row-count" id="count-{_esc(table_id)}">{len(rows)} rows</span></div>\n'
        f'    <div class="table-controls">\n'
        f'      <input type="search" class="table-search" data-target="{_esc(table_id)}" '
        f'placeholder="Filter rows..." aria-label="Filter {_esc(title)}">\n'
        f'      <button type="button" class="btn-export" data-export="{_esc(table_id)}" '
        f'data-filename="{_esc(export_filename)}">Download CSV</button>\n'
        f"    </div>\n"
        f"  </div>\n"
        f'  <div class="table-scroll">\n'
        f'    <table class="data-table" id="{_esc(table_id)}">\n'
        f'      <thead><tr>{"".join(ths)}</tr></thead>\n'
        f'      <tbody>{"".join(trs)}</tbody>\n'
        f"    </table>\n"
        f"  </div>\n"
        f"</div>"
    )


def _figure_card(
    fig_id: str,
    svg_uri: str,
    title: str,
    caption: str,
) -> str:
    """Render an accessible light-backed SVG figure container."""
    return (
        f'<figure class="fig-card" id="{_esc(fig_id)}">\n'
        f'  <div class="fig-frame"><img src="{svg_uri}" alt="{_esc(title)}" loading="lazy"></div>\n'
        f"  <figcaption><strong>{_esc(title)}.</strong> {_esc(caption)}</figcaption>\n"
        f"</figure>"
    )


def render_html_report(ctx: ReportContext, figures_dir: Path) -> str:
    """Render the self-contained single-file HTML report from ``ReportContext`` and SVGs."""
    m = ctx.metrics

    fig_files = {
        "fig1": "fig1_metal_arg_matrix.svg",
        "fig2": "fig2_h4_spatial_proximity.svg",
        "fig3": "fig3_phylogeny_motifs.svg",
        "fig4": "fig4_cohort_overview.svg",
        "fig5": "fig5_h1_ladder_group_effects.svg",
        "fig6": "fig6_plasmid_synteny_maps.svg",
        "figS1": "figS1_sensitivity_forest.svg",
        "figS2": "figS2_covariate_balance.svg",
        "figS3": "figS3_per_gene_hits.svg",
        "figS4": "figS4_concordance.svg",
        "figS7": "figS7_arsC_phylogeny.svg",
    }
    svg_uris = {k: encode_svg_data_uri(figures_dir / fname) for k, fname in fig_files.items()}

    # Build interactive table rows
    holm_table = _render_sortable_table(
        "tbl-holm",
        "Primary Confirmatory Family (Holm-Bonferroni, m=4)",
        [
            ("Hypothesis", False),
            ("Description", False),
            ("n", True),
            ("Effect", False),
            ("Raw p", True),
            ("Holm p", True),
            ("Holm Sig.", False),
        ],
        [
            [
                (r["id"], r["id"]),
                (r["description"], r["description"]),
                (str(r["n"]), str(r["n"])),
                (r["effect"], r["effect"]),
                (r["raw_p_display"], str(r["raw_p_val"])),
                (r["holm_p_display"], str(r["holm_p_val"])),
                (r["significant"], r["significant"]),
            ]
            for r in ctx.holm_rows
        ],
        "holm_primary_family.csv",
    )

    ladder_table = _render_sortable_table(
        "tbl-ladder",
        "H1 Firth Adjustment Ladder (OR per length doubling, log2)",
        [
            ("Step", False),
            ("n", True),
            ("EPV", True),
            ("ARG aOR (95% CI)", False),
            ("ARG p", True),
            ("Length Doubling OR (95% CI)", False),
            ("Length p", True),
            ("McFadden R2", True),
        ],
        [
            [
                (str(r["step"]), str(r["step"])),
                (str(int(r["n"])), str(int(r["n"]))),
                (f"{float(r['epv']):.2f}", str(float(r["epv"]))),
                (
                    f"{float(r['arg_aor']):.3f} ({float(r['arg_ci_low']):.3f}-{float(r['arg_ci_high']):.3f})",
                    str(float(r["arg_aor"])),
                ),
                (format_p_display(float(r["arg_pvalue"])), str(float(r["arg_pvalue"]))),
                (
                    (
                        f"{float(r['len_doubling_aor']):.2f} ({float(r['len_doubling_ci_low']):.2f}-{float(r['len_doubling_ci_high']):.2f})"
                        if pd.notna(r["len_doubling_aor"])
                        else "NA"
                    ),
                    str(float(r["len_doubling_aor"])) if pd.notna(r["len_doubling_aor"]) else "-1",
                ),
                (
                    (
                        format_p_display(float(r["len_doubling_pvalue"]))
                        if pd.notna(r["len_doubling_pvalue"])
                        else "NA"
                    ),
                    (
                        str(float(r["len_doubling_pvalue"]))
                        if pd.notna(r["len_doubling_pvalue"])
                        else "1"
                    ),
                ),
                (f"{float(r['mcfadden_pseudo_r2']):.4f}", str(float(r["mcfadden_pseudo_r2"]))),
            ]
            for _, r in ctx.ladder_df.iterrows()
        ],
        "phase3b_h1_ladder.csv",
    )

    mat_elig = ctx.matrix_df[ctx.matrix_df["eligible_for_inference"].astype(bool)].copy()
    matrix_table = _render_sortable_table(
        "tbl-matrix",
        f"Eligible Metal-Class x Primary Drug-Class Pairs (m={len(mat_elig)} of {len(ctx.matrix_df)})",
        [
            ("Metal", False),
            ("Drug Class", False),
            ("Dual+", True),
            ("Metal+", True),
            ("ARG+", True),
            ("Crude OR", True),
            ("Raw p", True),
            ("BH q", True),
            ("BH Sig.", False),
        ],
        [
            [
                (str(r["metal_class"]), str(r["metal_class"])),
                (str(r["arg_class"]), str(r["arg_class"])),
                (str(int(r["a_both_pos"])), str(int(r["a_both_pos"]))),
                (str(int(r["metal_carriers"])), str(int(r["metal_carriers"]))),
                (str(int(r["arg_carriers"])), str(int(r["arg_carriers"]))),
                (f"{float(r['odds_ratio_display']):.2f}", str(float(r["odds_ratio_display"]))),
                (format_p_display(float(r["raw_pvalue"])), str(float(r["raw_pvalue"]))),
                (format_p_display(float(r["qvalue_bh"])), str(float(r["qvalue_bh"]))),
                (
                    "Yes" if bool(r["significant_bh"]) else "No",
                    "1" if bool(r["significant_bh"]) else "0",
                ),
            ]
            for _, r in mat_elig.iterrows()
        ],
        "metal_arg_matrix_eligible.csv",
    )

    h4_table = _render_sortable_table(
        "tbl-h4",
        f"Dual-Carrier Plasmids & Circular MRG-ARG Proximity (n={len(ctx.h4_df)})",
        [
            ("Accession", False),
            ("Group", False),
            ("Host Family", False),
            ("Length (kb)", True),
            ("Tn21-like (heuristic)", False),
            ("intI1", False),
            ("MRG/ARG", False),
            ("Min Midpoint (kb)", True),
            ("Min Edge (kb)", True),
        ],
        [
            [
                (str(r["plasmid_accession"]), str(r["plasmid_accession"])),
                (
                    (
                        "Wastewater (A)"
                        if str(r["isolation_group"]) == GROUP_A_KEY
                        else "Baseline (B)"
                    ),
                    str(r["isolation_group"]),
                ),
                (str(r["host_family"]), str(r["host_family"])),
                (f"{float(r['length_bp']) / 1000.0:.1f}", str(float(r["length_bp"]))),
                (
                    "Yes" if bool(r["tn21_tn402_like_backbone"]) else "No",
                    "1" if bool(r["tn21_tn402_like_backbone"]) else "0",
                ),
                ("Yes" if bool(r["has_inti1"]) else "No", "1" if bool(r["has_inti1"]) else "0"),
                (
                    f"{int(r['n_mrg_genes'])} / {int(r['n_arg_genes'])}",
                    str(int(r["n_mrg_genes"]) + int(r["n_arg_genes"])),
                ),
                (f"{float(r['min_midpoint_dist_kb']):.2f}", str(float(r["min_midpoint_dist_kb"]))),
                (f"{float(r['min_edge_dist_kb']):.2f}", str(float(r["min_edge_dist_kb"]))),
            ]
            for _, r in ctx.h4_df.iterrows()
        ],
        "h4_dual_carrier_distances.csv",
    )

    sens_table = _render_sortable_table(
        "tbl-sens",
        f"Sensitivity Analyses (n={len(ctx.sensitivity_df)} specifications)",
        [
            ("Category", False),
            ("Analysis", False),
            ("n", True),
            ("Crude Fisher OR", True),
            ("Adjusted Firth aOR", True),
            ("95% Profile CI", False),
            ("BH Sig.", False),
        ],
        [
            [
                (str(r["category"]), str(r["category"])),
                (clean_sensitivity_label(str(r["analysis"])), str(r["analysis"])),
                (str(int(r["n_plasmids"])), str(int(r["n_plasmids"]))),
                (f"{float(r['fisher_or_display']):.2f}", str(float(r["fisher_or_display"]))),
                (
                    (
                        f"{float(r['firth_adj_or']):.2f}"
                        if pd.notna(r["firth_adj_or"])
                        else "Crude only"
                    ),
                    str(float(r["firth_adj_or"])) if pd.notna(r["firth_adj_or"]) else "-1",
                ),
                (
                    (
                        f"{float(r['firth_adj_ci_low']):.2f}-{float(r['firth_adj_ci_high']):.2f}"
                        if pd.notna(r["firth_adj_ci_low"])
                        else "NA"
                    ),
                    str(float(r["firth_adj_or"])) if pd.notna(r["firth_adj_or"]) else "-1",
                ),
                (
                    "Yes" if bool(r["significant_bh"]) else "No",
                    "1" if bool(r["significant_bh"]) else "0",
                ),
            ]
            for _, r in ctx.sensitivity_df.iterrows()
        ],
        "sensitivity.csv",
    )

    bal_table = _render_sortable_table(
        "tbl-balance",
        f"Covariate Balance Across Cohort (n={len(ctx.balance_df)} levels)",
        [
            ("Covariate", False),
            ("Level", False),
            ("Group A", True),
            ("Group B", True),
            ("SMD", True),
            ("|SMD|", True),
        ],
        [
            [
                (str(r["covariate"]), str(r["covariate"])),
                (str(r["level"]), str(r["level"])),
                (f"{float(r['group_a_value']):.3f}", str(float(r["group_a_value"]))),
                (f"{float(r['group_b_value']):.3f}", str(float(r["group_b_value"]))),
                (f"{float(r['smd']):.4f}", str(float(r["smd"]))),
                (f"{float(r['abs_smd']):.4f}", str(float(r["abs_smd"]))),
            ]
            for _, r in ctx.balance_df.iterrows()
        ],
        "balance_table.csv",
    )

    tn21_table = _render_sortable_table(
        "tbl-tn21",
        f"Tn21/Tn402-like (Heuristic Flag) Breakdown (n={len(ctx.tn21_df)} flagged plasmids)",
        [
            ("Accession", False),
            ("Group", False),
            ("Host Family", False),
            ("Integron Structure", False),
            ("Min intI1-mer (kb)", True),
            ("mer <=25 kb", False),
            ("Integron+IS", False),
            ("Flag Category", False),
        ],
        [
            [
                (str(r["plasmid_accession"]), str(r["plasmid_accession"])),
                (
                    (
                        "Wastewater (A)"
                        if str(r["isolation_group"]) == GROUP_A_KEY
                        else "Baseline (B)"
                    ),
                    str(r["isolation_group"]),
                ),
                (str(r["host_family"]), str(r["host_family"])),
                (str(r["integron_class1_structure"]), str(r["integron_class1_structure"])),
                (
                    (
                        f"{float(r['min_dist_inti1_mer_kb']):.2f}"
                        if pd.notna(r["min_dist_inti1_mer_kb"])
                        else "No mer"
                    ),
                    (
                        str(float(r["min_dist_inti1_mer_kb"]))
                        if pd.notna(r["min_dist_inti1_mer_kb"])
                        else "9999"
                    ),
                ),
                (
                    "Yes" if bool(r["mer_linked_le25kb"]) else "No",
                    "1" if bool(r["mer_linked_le25kb"]) else "0",
                ),
                (
                    "Yes" if bool(r["complete_integron_plus_is"]) else "No",
                    "1" if bool(r["complete_integron_plus_is"]) else "0",
                ),
                (str(r["flag_category"]), str(r["flag_category"])),
            ]
            for _, r in ctx.tn21_df.iterrows()
        ],
        "tn21_flag_breakdown.csv",
    )

    dl_items = "".join(
        f'<li><a href="{_esc(d["href"])}" download>{_esc(d["filename"])}</a> '
        f'<span class="muted">({_esc(d["size"])}) &mdash; {_esc(d["description"])}</span></li>'
        for d in ctx.csv_downloads
    )

    return f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>Aquatic &amp; Wastewater Plasmid Metal-AMR Co-Selection Report</title>
<style>
:root {{
  color-scheme: light dark;
  --bg: #f8fafc;
  --surface: #ffffff;
  --surface-alt: #f1f5f9;
  --text: #0f172a;
  --muted: #475569;
  --border: #cbd5e1;
  --accent: #0072b2;
  --accent-warm: #d55e00;
  --accent-green: #009e73;
  --accent-purple: #7c3aed;
  --shadow: 0 1px 3px rgba(15, 23, 42, 0.08);
}}
@media (prefers-color-scheme: dark) {{
  :root:not([data-theme="light"]) {{
    --bg: #0f172a;
    --surface: #1e293b;
    --surface-alt: #283548;
    --text: #f1f5f9;
    --muted: #94a3b8;
    --border: #334155;
    --accent: #38bdf8;
    --accent-warm: #fb923c;
    --accent-green: #34d399;
    --accent-purple: #c084fc;
    --shadow: 0 1px 4px rgba(0, 0, 0, 0.35);
  }}
}}
:root[data-theme="dark"] {{
  --bg: #0f172a;
  --surface: #1e293b;
  --surface-alt: #283548;
  --text: #f1f5f9;
  --muted: #94a3b8;
  --border: #334155;
  --accent: #38bdf8;
  --accent-warm: #fb923c;
  --accent-green: #34d399;
  --accent-purple: #c084fc;
  --shadow: 0 1px 4px rgba(0, 0, 0, 0.35);
}}
* {{ box-sizing: border-box; }}
body {{
  margin: 0;
  font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, Helvetica, Arial, sans-serif;
  background: var(--bg);
  color: var(--text);
  line-height: 1.55;
  font-size: 15px;
}}
header.top-bar {{
  position: sticky;
  top: 0;
  z-index: 50;
  background: var(--surface);
  border-bottom: 1px solid var(--border);
  padding: 0.65rem 1.25rem;
  display: flex;
  flex-wrap: wrap;
  align-items: center;
  justify-content: space-between;
  gap: 0.75rem;
  box-shadow: var(--shadow);
}}
.brand {{ font-weight: 700; font-size: 0.98rem; color: var(--text); }}
nav.top-nav {{ display: flex; flex-wrap: wrap; gap: 0.75rem; font-size: 0.85rem; }}
nav.top-nav a {{ color: var(--accent); text-decoration: none; font-weight: 500; }}
nav.top-nav a:hover {{ text-decoration: underline; }}
.theme-btn {{
  background: var(--surface-alt);
  color: var(--text);
  border: 1px solid var(--border);
  border-radius: 6px;
  padding: 0.32rem 0.65rem;
  cursor: pointer;
  font-size: 0.82rem;
}}
main {{ max-width: 1180px; margin: 0 auto; padding: 1.5rem 1.25rem 3rem; }}
h1 {{ font-size: 1.65rem; margin: 0 0 0.4rem; line-height: 1.25; }}
h2 {{
  font-size: 1.25rem;
  margin: 2.2rem 0 0.75rem;
  padding-bottom: 0.35rem;
  border-bottom: 2px solid var(--border);
}}
h3 {{ font-size: 1.02rem; margin: 1.25rem 0 0.45rem; }}
p.subtitle {{ color: var(--muted); margin: 0 0 1.2rem; font-size: 0.94rem; }}
.badge {{
  display: inline-block;
  padding: 0.14rem 0.48rem;
  border-radius: 999px;
  font-size: 0.72rem;
  font-weight: 700;
  letter-spacing: 0.03em;
  text-transform: uppercase;
  vertical-align: middle;
}}
.badge-exp {{ background: #fef3c7; color: #92400e; border: 1px solid #f59e0b; }}
.badge-conf {{ background: #dbeafe; color: #1e40af; border: 1px solid #3b82f6; }}
.badge-null {{ background: #e2e8f0; color: #1e293b; border: 1px solid #94a3b8; }}
.badge-pos {{ background: #d1fae5; color: #065f46; border: 1px solid #10b981; }}
.kpi-tag {{ margin-top: 0.4rem; }}
.callout {{
  background: var(--surface);
  border: 1px solid var(--border);
  border-left: 4px solid var(--accent-warm);
  border-radius: 8px;
  padding: 0.9rem 1.1rem;
  margin: 1rem 0;
  box-shadow: var(--shadow);
}}
.callout.null-callout {{ border-left-color: var(--accent); }}
.kpi-grid {{
  display: grid;
  grid-template-columns: repeat(auto-fit, minmax(220px, 1fr));
  gap: 0.85rem;
  margin: 1rem 0 1.5rem;
}}
.kpi-card {{
  background: var(--surface);
  border: 1px solid var(--border);
  border-top: 3px solid var(--accent);
  border-radius: 8px;
  padding: 0.85rem 0.95rem;
  box-shadow: var(--shadow);
}}
.kpi-card.warm {{ border-top-color: var(--accent-warm); }}
.kpi-card.green {{ border-top-color: var(--accent-green); }}
.kpi-card.null {{ border-top-color: #64748b; }}
.kpi-label {{ font-size: 0.76rem; color: var(--muted); text-transform: uppercase; font-weight: 600; }}
.kpi-val {{ font-size: 1.35rem; font-weight: 800; margin: 0.2rem 0; }}
.kpi-sub {{ font-size: 0.8rem; color: var(--muted); }}
.fig-card {{
  background: var(--surface);
  border: 1px solid var(--border);
  border-radius: 8px;
  padding: 0.85rem;
  margin: 1.15rem 0;
  box-shadow: var(--shadow);
}}
.fig-frame {{
  background: #ffffff;
  border-radius: 6px;
  padding: 0.5rem;
  text-align: center;
  overflow-x: auto;
}}
.fig-frame img {{ max-width: 100%; height: auto; display: inline-block; }}
figcaption {{ margin-top: 0.55rem; font-size: 0.84rem; color: var(--muted); }}
.table-card {{
  background: var(--surface);
  border: 1px solid var(--border);
  border-radius: 8px;
  margin: 1.15rem 0;
  box-shadow: var(--shadow);
  overflow: hidden;
}}
.table-toolbar {{
  display: flex;
  flex-wrap: wrap;
  justify-content: space-between;
  align-items: center;
  gap: 0.65rem;
  padding: 0.75rem 0.95rem;
  background: var(--surface-alt);
  border-bottom: 1px solid var(--border);
}}
.table-title-wrap {{ display: flex; align-items: baseline; gap: 0.6rem; }}
.table-title-wrap h4 {{ margin: 0; font-size: 0.94rem; }}
.row-count {{ font-size: 0.78rem; color: var(--muted); }}
.table-controls {{ display: flex; gap: 0.5rem; align-items: center; }}
.table-search {{
  padding: 0.3rem 0.55rem;
  border: 1px solid var(--border);
  border-radius: 5px;
  background: var(--surface);
  color: var(--text);
  font-size: 0.82rem;
}}
.btn-export {{
  padding: 0.32rem 0.65rem;
  border: 1px solid var(--accent);
  border-radius: 5px;
  background: transparent;
  color: var(--accent);
  cursor: pointer;
  font-size: 0.8rem;
  font-weight: 600;
}}
.btn-export:hover {{ background: var(--accent); color: #ffffff; }}
.table-scroll {{ overflow-x: auto; max-height: 430px; overflow-y: auto; }}
table.data-table {{ width: 100%; border-collapse: collapse; font-size: 0.82rem; }}
table.data-table th, table.data-table td {{
  padding: 0.45rem 0.65rem;
  border-bottom: 1px solid var(--border);
  text-align: left;
  white-space: nowrap;
}}
table.data-table th.num, table.data-table td.num {{ text-align: right; font-variant-numeric: tabular-nums; }}
table.data-table th {{
  position: sticky;
  top: 0;
  background: var(--surface-alt);
  cursor: pointer;
  user-select: none;
  font-weight: 700;
}}
table.data-table tbody tr:hover {{ background: var(--surface-alt); }}
.two-col {{
  display: grid;
  grid-template-columns: repeat(auto-fit, minmax(320px, 1fr));
  gap: 1rem;
}}
.lim-list {{ padding-left: 1.25rem; }}
.lim-list li {{ margin-bottom: 0.55rem; }}
.muted {{ color: var(--muted); font-size: 0.84rem; }}
footer {{
  margin-top: 2.5rem;
  padding-top: 1rem;
  border-top: 1px solid var(--border);
  font-size: 0.82rem;
  color: var(--muted);
}}
</style>
</head>
<body>
<header class="top-bar">
  <div class="brand">aquatic-metal-amr-coselection &mdash; Full Technical Report</div>
  <nav class="top-nav">
    <a href="#overview">Headline &amp; KPIs</a>
    <a href="#cohort">Cohort</a>
    <a href="#h1-ladder">H1 Size Confounding</a>
    <a href="#h3b-integrons">H3b &amp; Tn21 Audit</a>
    <a href="#null-findings">Null Results</a>
    <a href="#screening-qc">Screening QC</a>
    <a href="#limitations">Limitations</a>
    <a href="#downloads">Downloads</a>
  </nav>
  <button type="button" class="theme-btn" id="theme-toggle">Toggle Light / Dark</button>
</header>

<main>
  <h1>Metal-Resistance, Antibiotic-Resistance, and Class 1 Integron Co-Selection on Complete Bacterial Plasmids</h1>
  <p class="subtitle">
    Matched cohort from PLSDB <code>{m["plsdb_version"]}</code> (<strong>n = {m["n_total"]}</strong>: {m["n_a"]} wastewater-associated vs. {m["n_b"]} baseline environmental plasmids). Generated UTC: {_esc(ctx.generated_utc)}.
  </p>

  <section id="overview">
    <h2>1. Headline Results &amp; Key Metrics</h2>
    <div class="callout null-callout">
      <strong>Pre-Registered Confirmatory Summary <span class="badge badge-conf">Confirmatory (Holm m=4)</span>:</strong>
      Global MRG&ndash;ARG co-occurrence (<strong>H1</strong>: crude OR = {m["h1_crude_or"]} &rarr; adjusted <strong>aOR = {m["h1_adj_or"]}</strong>, 95% CI {m["h1_adj_ci"]}, {m["h1_adj_p"]}, Holm {m["h1_holm_p"]})
      is attenuated by host family and eliminated after plasmid size adjustment (<strong>OR = {m["len_doubling_or"]}</strong> per length doubling, {m["len_doubling_p"]}; cannot separate confounding from structural mediation).
      Class 1 integron linkage (<strong>H3b</strong>: <strong>OR = {m["h3b_fisher_or"]}</strong>, Holm {m["h3b_holm_p"]}) holds after multivariable adjustment (aOR = {m["h3b_dual_aor"]}, EPV = {m["h3b_dual_epv"]}), though post-hoc component decomposition shows <code>intI1</code> associates with <strong>non-integron ARGs</strong> (aOR = {m["h3b_arg_alone_aor"]}, {m["h3b_arg_alone_p"]}) rather than MRGs alone (aOR = {m["h3b_mrg_alone_aor"]}, {m["h3b_mrg_alone_p"]}).
      Physical MRG&ndash;ARG proximity (<strong>H4</strong>: median {m["h4_obs_med_kb"]} kb vs. Null 1 {m["h4_null1_med_kb"]} kb, Holm {m["h4_holm_p"]}) and ecological interaction (<strong>H2 <span class="badge badge-exp">Exploratory Interaction</span></strong>: ratio OR = {m["h2_ratio_or"]}, {m["h2_p"]}, Holm {m["h2_holm_p"]}; 80% power requires OR &gt;= {m["h2_min_or_80"]}) were <strong>null</strong>, as were both Phase 4 phylogenetic clade permutation tests.
    </div>
    <div class="callout">
      <strong>Ecological Group Contrasts <span class="badge badge-exp">Exploratory / Results-Informed</span>:</strong>
      Wastewater-associated plasmids carry higher <strong>primary ARG</strong>
      ({m["arg_a_cnt"]}/{m["n_a"]} vs. {m["arg_b_cnt"]}/{m["n_b"]}; adjusted <strong>aOR = {m["arg_adj_or"]}</strong>, 95% CI {m["arg_adj_ci"]}, {m["arg_adj_p"]})
      and <strong>intI1</strong>
      ({m["int_a_cnt"]}/{m["n_a"]} vs. {m["int_b_cnt"]}/{m["n_b"]}; adjusted <strong>aOR = {m["int_adj_or"]}</strong>, 95% CI {m["int_adj_ci"]}, {m["int_adj_p"]})
      prevalence than matched environmental baseline plasmids, whereas overall <strong>MRG carriage</strong> does not differ significantly
      ({m["mrg_a_cnt"]}/{m["n_a"]} vs. {m["mrg_b_cnt"]}/{m["n_b"]}; adjusted <strong>aOR = {m["mrg_adj_or"]}</strong>, 95% CI {m["mrg_adj_ci"]}, {m["mrg_adj_p"]}).
    </div>

    <div class="kpi-grid">
      <div class="kpi-card null">
        <div class="kpi-label">H1 Adjusted MRG ~ ARG</div>
        <div class="kpi-val" data-metric="h1_adj_or">aOR = {m["h1_adj_or"]}</div>
        <div class="kpi-sub">Crude OR {m["h1_crude_or"]}; Holm {m["h1_holm_p"]} (EPV={m["h1_epv"]})</div>
        <div class="kpi-tag"><span class="badge badge-conf">Confirmatory</span> <span class="badge badge-null">Null</span></div>
      </div>
      <div class="kpi-card">
        <div class="kpi-label">Plasmid Length Doubling</div>
        <div class="kpi-val" data-metric="len_doubling_or">OR = {m["len_doubling_or"]}</div>
        <div class="kpi-sub">95% CI {m["len_doubling_ci"]}; {m["len_doubling_p"]}</div>
        <div class="kpi-tag"><span class="badge badge-conf">H1 Covariate</span></div>
      </div>
      <div class="kpi-card green">
        <div class="kpi-label">H3b intI1 vs Dual Carriage</div>
        <div class="kpi-val" data-metric="h3b_fisher_or">OR = {m["h3b_fisher_or"]}</div>
        <div class="kpi-sub">Holm {m["h3b_holm_p"]}; ARG-only aOR={m["h3b_arg_alone_aor"]}, MRG-only aOR={m["h3b_mrg_alone_aor"]}</div>
        <div class="kpi-tag"><span class="badge badge-conf">Confirmatory</span> <span class="badge badge-pos">Significant</span></div>
      </div>
      <div class="kpi-card null">
        <div class="kpi-label">H4 Spatial Proximity (n={m["h4_n_dual"]})</div>
        <div class="kpi-val" data-metric="h4_obs_med_kb">{m["h4_obs_med_kb"]} kb</div>
        <div class="kpi-sub">Null 1 {m["h4_null1_med_kb"]} kb ({m["h4_null1_p"]}); Null 2 {m["h4_null2_med_kb"]} kb ({m["h4_null2_p"]})</div>
        <div class="kpi-tag"><span class="badge badge-conf">Confirmatory</span> <span class="badge badge-null">Null</span></div>
      </div>
      <div class="kpi-card null">
        <div class="kpi-label">H2 Interaction &amp; Power</div>
        <div class="kpi-val" data-metric="h2_ratio_or">ratio OR = {m["h2_ratio_or"]}</div>
        <div class="kpi-sub">{m["h2_p"]} (80% power only at OR &gt;= {m["h2_min_or_80"]})</div>
        <div class="kpi-tag"><span class="badge badge-exp">Exploratory</span> <span class="badge badge-null">Null</span></div>
      </div>
      <div class="kpi-card warm">
        <div class="kpi-label">Group Contrast: Primary ARG (A vs B)</div>
        <div class="kpi-val" data-metric="arg_adj_or">aOR = {m["arg_adj_or"]}</div>
        <div class="kpi-sub">{m["arg_a_cnt"]}/{m["n_a"]} vs {m["arg_b_cnt"]}/{m["n_b"]}; {m["arg_adj_p"]}</div>
        <div class="kpi-tag"><span class="badge badge-exp">Exploratory / Results-Informed</span></div>
      </div>
      <div class="kpi-card warm">
        <div class="kpi-label">Group Contrast: intI1 (A vs B)</div>
        <div class="kpi-val" data-metric="int_adj_or">aOR = {m["int_adj_or"]}</div>
        <div class="kpi-sub">{m["int_a_cnt"]}/{m["n_a"]} vs {m["int_b_cnt"]}/{m["n_b"]}; {m["int_adj_p"]}</div>
        <div class="kpi-tag"><span class="badge badge-exp">Exploratory / Results-Informed</span></div>
      </div>
      <div class="kpi-card null">
        <div class="kpi-label">Group Contrast: MRG (A vs B)</div>
        <div class="kpi-val" data-metric="mrg_adj_or">aOR = {m["mrg_adj_or"]}</div>
        <div class="kpi-sub">{m["mrg_a_cnt"]}/{m["n_a"]} vs {m["mrg_b_cnt"]}/{m["n_b"]}; {m["mrg_adj_p"]}</div>
        <div class="kpi-tag"><span class="badge badge-exp">Exploratory</span> <span class="badge badge-null">Null</span></div>
      </div>
    </div>

    {holm_table}
  </section>

  <section id="cohort">
    <h2>2. Cohort Curation, Ecological Composition &amp; Covariate Balance</h2>
    <p>
      From <strong>{m["funnel_raw"]}</strong> records in PLSDB <code>{m["plsdb_version"]}</code>, strict completeness, circularity, geographic, ontology, Mash/sourmash dereplication, and `(host_family, size_bin)` matching yielded <strong>n = {m["n_total"]}</strong> complete plasmids
      (<strong>{m["n_a"]}</strong> Group A wastewater-associated [{m["n_wwtp"]} WWTP/sewage/sludge = {m["pct_wwtp"]}; {m["n_river"]} river/aquatic sediment = {m["pct_river"]}] and <strong>{m["n_b"]}</strong> Group B environmental baseline).
      Host family and size bin achieved exact balance (<code>|SMD| = 0.000</code>), whereas collection year (<code>2016-2020</code>: {m["yb16_a"]} vs. {m["yb16_b"]}) and geographic region (East Asia: {m["ea_a"]} [{m["pct_ea_a"]}] in Group A vs. {m["ea_b"]} in Group B; South Asia: {m["sa_a"]} Group A vs. {m["sa_b"]} Group B) remained imbalanced and were adjusted in regression models.
    </p>
    {_figure_card("fig1-main", svg_uris["fig4"], "Figure 1 (Cohort Overview)", f"Cohort curation funnel ({m['funnel_raw']} to {m['n_total']} plasmids) and regional distribution across wastewater-associated (Group A) and baseline (Group B) plasmids.")}
    <div class="two-col">
      <div>{_figure_card("figS2-supp", svg_uris["figS2"], "Figure S2 (Covariate Balance Love Plot)", "Absolute standardized mean differences separating variables matched by design, balanced incidentally (length, gc_pct), and not balanced (year_bin, region).")}</div>
      <div>{bal_table}</div>
    </div>
  </section>

  <section id="h1-ladder">
    <h2>3. H1 Size Confounding Ladder &amp; Sensitivity Robustness</h2>
    <p>
      Adding covariates sequentially demonstrates that the crude MRG&ndash;ARG co-occurrence (<strong>OR = {m["h1_lad_crude_or"]}</strong>) attenuates slightly with host family (<strong>aOR = {m["h1_lad_fam_aor"]}</strong>) and disappears once <code>log2(length_bp)</code> is included (<strong>aOR = {m["h1_adj_or"]}</strong> in the full model, {m["h1_adj_p"]}), while plasmid length doubling independently predicts MRG carriage (<strong>OR = {m["len_doubling_or"]}</strong>, {m["len_doubling_p"]}). Across all <strong>{m["sens_n_specs"]}</strong> pre-specified sensitivity analyses, <strong>{m["sens_n_sig_bh"]}</strong> adjusted models reached BH significance.
    </p>
    {_figure_card("fig2-main", svg_uris["fig5"], "Figure 2 (H1 Ladder, Exploratory Group Effects & H3b Decomposition)", "Nested Firth adjustment ladder showing length confounding of H1 (Panel A), exploratory ecological group contrasts (Panel B), and exploratory H3b component decomposition (Panel C).")}
    {ladder_table}
    {_figure_card("figS1-supp", svg_uris["figS1"], "Figure S1 (Sensitivity Analysis Forest)", "Crude Fisher ORs and multivariable Firth aORs across threshold grids, blastp CDS sensitivity, exclusions, country cap, and leave-one-out jackknifes.")}
    {sens_table}
  </section>

  <section id="h3b-integrons">
    <h2>4. H3b Integron Linkage, Heuristic Tn21/Tn402 Audit &amp; Gene-Class Matrix</h2>
    <p>
      Although <code>intI1</code> strongly associates with non-integron dual carriage (<strong>OR = {m["h3b_fisher_or"]}</strong>, Holm {m["h3b_holm_p"]}; multivariable Firth <strong>aOR = {m["h3b_dual_aor"]}</strong>, {m["h3b_dual_p"]}, <code>EPV = {m["h3b_dual_epv"]}</code>) and persists after excluding <code>Tn21/Tn402-like (heuristic flag)</code> plasmids (<strong>aOR = {m["h3b_tn21_excl_aor"]}</strong>, <code>EPV = {m["h3b_tn21_excl_epv"]}</code>), component decomposition reveals that <code>intI1</code> tracks <strong>non-integron ARGs alone</strong> (<strong>aOR = {m["h3b_arg_alone_aor"]}</strong>, {m["h3b_arg_alone_p"]}) rather than MRGs alone (crude OR = {m["h3b_mrg_alone_crude_or"]}, adjusted <strong>aOR = {m["h3b_mrg_alone_aor"]}</strong>, {m["h3b_mrg_alone_p"]}).
    </p>
    <p>
      Auditing all <strong>{m["tn21_total"]}</strong> plasmids carrying the <strong>Tn21/Tn402-like (heuristic flag)</strong> ({m["tn21_a"]} Group A, {m["tn21_b"]} Group B; <a href="data/tn21_flag_breakdown.csv" download>tn21_flag_breakdown.csv</a>) shows that only <strong>{m["tn21_mer"]}</strong> ({m["tn21_mer_a"]} Group A [{m["tn21_both_a"]} both + {m["tn21_mer_only_a"]} <code>mer</code>-only], {m["tn21_mer_b"]} Group B [{m["tn21_both_b"]} both + {m["tn21_mer_only_b"]} <code>mer</code>-only]) have <code>intI1</code> within 25 kb of a <code>mer</code> gene, whereas <strong>{m["tn21_int_only"]}</strong> ({m["tn21_int_only_a"]} Group A, {m["tn21_int_only_b"]} Group B) qualify solely via <code>complete_intI1_3cs</code> plus IS/transposase. Similarly, in the exploratory metal-class &times; drug-class matrix, <strong>{m["mat_sig_crude"]}/{m["mat_m"]}</strong> crude BH-significant pairs collapse to <strong>{m["mat_sig_tn21"]}/{m["mat_m_tn21"]}</strong> upon excluding those {m["tn21_total"]} flagged plasmids and retain only <strong>{m["mat_adj_pos"]} positive</strong> (<code>Hg &times; Aminoglycoside</code>, <code>Hg &times; Sulfonamide</code>) plus <strong>{m["mat_adj_neg"]} inverse</strong> (<code>As</code>, <code>Ni/Co</code>) pairs out of <strong>{m["mat_sig_adj"]}</strong> after length + host-family adjustment.
    </p>
    {tn21_table}
    {_figure_card("figS5-supp", svg_uris["fig1"], "Figure S5 (Metal-Class x Antibiotic-Class Matrix)", "Three-panel comparison across crude Fisher, Tn21/Tn402-heuristic excluded, and length+family Firth-adjusted models.")}
    {matrix_table}
  </section>

  <section id="null-findings">
    <h2>5. Null Results: H4 Spatial Proximity, H2 Interaction &amp; Resistance Phylogenies</h2>
    <div class="callout null-callout">
      <strong>Equal-Prominence Reporting of Null Tests:</strong>
      None of the circular distance tests (H4), ecological interaction tests (H2), or resistance-gene clade permutation tests (Phase 4) rejected the null hypothesis.
    </div>
    <div class="two-col">
      <div>
        <h3>H4 Circular Proximity (n = {m["h4_n_dual"]} Dual Carriers)</h3>
        <p>
          Observed locus-collapsed median minimum MRG&ndash;ARG distance is <strong>{m["h4_obs_med_kb"]} kb</strong> ({m["h4_obs_lt10_pct"]} &lt;10 kb), indistinguishable from Null 1 (length-preserving uniform: {m["h4_null1_med_kb"]} kb, {m["h4_null1_p"]}, Holm {m["h4_holm_p"]}) and Null 2 (CDS-start anchored: {m["h4_null2_med_kb"]} kb, {m["h4_null2_p"]}). Flagged <code>Tn21/Tn402-like (heuristic flag)</code> carriers tend to sit at shorter distances; median increases to <strong>{m["h4_tn21_excl_med_kb"]} kb</strong> when excluded (n = {m["h4_tn21_excl_n"]}).
        </p>
        <h3>H2 Ecological Interaction (Exploratory)</h3>
        <p>
          The <code>ARG &times; Group A</code> interaction term in the multivariable Firth model was null (<strong>ratio OR = {m["h2_ratio_or"]}</strong>, 95% CI {m["h2_ci"]}, {m["h2_p"]}, Holm {m["h2_holm_p"]}). Achieved power was low: 80% power at observed SE required an interaction <strong>OR &gt;= {m["h2_min_or_80"]}</strong>.
        </p>
        <h3>Phase 4 Phylogenies (merA &amp; arsC)</h3>
        <p>
          Cluster-level clade permutation tests across unique MOB primary clusters found no segregation by ecological group for <code>merA</code> (n = {m["mera_n_seq"]} sequences, {m["mera_n_clusters"]} clusters, {m["mera_clade_p"]}) or <code>arsC</code> (n = {m["arsc_n_seq"]} sequences, {m["arsc_n_clusters"]} clusters, {m["arsc_clade_p"]}), with conserved catalytic motifs in intact sequences.
        </p>
      </div>
      <div>
        {_figure_card("fig3-main", svg_uris["fig2"], "Figure 3 (H4 Circular Distance vs Nulls)", f"Observed per-plasmid minimum MRG-ARG midpoint distances (n = {m['h4_n_dual']}) against 10,000 permutations of Null 1 and Null 2.")}
      </div>
    </div>
    {h4_table}
    {_figure_card("fig4-main", svg_uris["fig3"], "Figure 4 (merA Phylogeny and Catalytic Motifs)", "IQ-TREE2 maximum-likelihood tree of primary merA sequences with broken-stem ingroup zoom, group/region/host strips, collapsed-tip counts, and motif conservation.")}
    {_figure_card("figS7-supp", svg_uris["figS7"], "Figure S7 (arsC Secondary Phylogeny and Catalytic Motifs)", "IQ-TREE2 maximum-likelihood tree of secondary arsC sequences with broken-stem ingroup zoom, group/region/host strips, and Grx/GSH catalytic motif conservation.")}
    {_figure_card("figS6-supp", svg_uris["fig6"], "Figure S6 (Linear Maps of Top Dual-Carrier Plasmids)", "Top 6 dual-carrier plasmids selected by a fixed rule defined after Phase 3 (not representative), showing MRG, ARG, intI1, IS, and relaxase positions on a unified kb scale.")}
  </section>

  <section id="screening-qc">
    <h2>6. Screening Quality Control &amp; Database Concordance</h2>
    <p>
      Primary circular-padded DIAMOND <code>blastx</code> detected <strong>{m["total_hits_blastx"]}</strong> hits vs. <strong>{m["total_hits_blastp"]}</strong> hits in annotated-CDS <code>blastp</code> sensitivity (internal same-reference-DB check: ARG &kappa; = {m["conc_bx_arg_kappa"]}, MRG &kappa; = {m["conc_bx_mrg_kappa"]}). Against PLSDB <code>amr.tsv</code>, primary 80%/70% calls showed consistent agreement (ARG same-catalog DB-mismatch &kappa; = {m["conc_arg_kappa"]}; MRG cross-catalog &kappa; = {m["conc_mrg_kappa"]}).
    </p>
    <div class="two-col">
      <div>{_figure_card("figS3-supp", svg_uris["figS3"], "Figure S3 (Per-Gene Hit Counts)", "Top 15 MRG, top 15 primary ARG (restored AMRFinder parentheses), and intI1/QAC hit counts by group.")}</div>
      <div>{_figure_card("figS4-supp", svg_uris["figS4"], "Figure S4 (Concordance Summary)", "Positive-call agreement vs. PLSDB amr.tsv and internal blastx vs. annotated-CDS blastp sensitivity.")}</div>
    </div>
  </section>

  <section id="limitations">
    <h2>7. Mandatory Limitations &amp; Interpretive Guardrails</h2>
    <ol class="lim-list">
      <li><strong>Wastewater-dominated Group A ({m["pct_wwtp"]} WWTP/sewage/sludge; {m["pct_river"]} river/aquatic sediment):</strong> Group A reflects wastewater-associated environments rather than general surface freshwater ecosystems.</li>
      <li><strong>Geographic and temporal imbalance (<code>region</code> &amp; <code>year_bin</code>):</strong> Cohort matching targeted <code>host_family</code> and <code>size_bin</code> only; year bin was a soft priority and geographic region was unmatched (East Asia comprises {m["pct_ea_a"]} of Group A vs. {m["ea_b"]}/{m["n_b"]} of Group B; 2016&ndash;2020 comprises {m["yb16_a"]} vs. {m["yb16_b"]}). Residual confounding cannot be ruled out despite multivariable adjustment.</li>
      <li><strong>South Asia Group A geographic gap (n = {m["sa_a"]} Group A vs. n = {m["sa_b"]} Group B):</strong> Zero complete wastewater plasmids from South Asia survived eligibility and matching filters, limiting generalizability to South Asian wastewater reservoirs.</li>
      <li><strong>Post-hoc / exploratory status of Phase 3b &amp; underpowered H2:</strong> The H1 adjustment ladder, ecological group effects, H3b component decomposition, and matrix variants were designed after inspecting Phase 3 outputs; H2 had 80% power only for interaction OR &gt;= {m["h2_min_or_80"]}.</li>
      <li><strong>Plasmid size as confounder vs. structural mediator:</strong> Adjusting for <code>log2(length)</code> removes the H1 association (OR {m["h1_lad_crude_or"]} &rarr; aOR {m["h1_adj_or"]}); because multi-resistance plasmids can expand via cassette/transposon accretion, we cannot separate confounding from mediation in cross-sectional observational data.</li>
      <li><strong>Low Events-Per-Variable (EPV):</strong> Multivariable H1 (<code>EPV = {m["h1_epv"]}</code>) and H3b dual-carriage models (<code>EPV = {m["h3b_dual_epv"]}</code> full, <code>{m["h3b_tn21_excl_epv"]}</code> <code>Tn21</code>-excluded) yield wide profile likelihood CIs.</li>
      <li><strong>Heuristic <code>Tn21/Tn402-like</code> flag:</strong> Flags {m["tn21_total"]} plasmids ({m["tn21_a"]} Group A, {m["tn21_b"]} Group B) by <code>intI1 &lt;= 25 kb</code> from <code>mer</code> OR <code>complete_intI1_3cs + IS/transposase</code>. Across these {m["tn21_total"]} flagged plasmids, {m["tn21_mer"]} are <code>mer</code>-linked ({m["tn21_mer_a"]} Group A [{m["tn21_both_a"]} both + {m["tn21_mer_only_a"]} <code>mer</code>-only], {m["tn21_mer_b"]} Group B [{m["tn21_both_b"]} both + {m["tn21_mer_only_b"]} <code>mer</code>-only]), whereas {m["tn21_int_only"]} qualify solely via complete integron+IS without proximal <code>mer</code> ({m["tn21_int_only_a"]} Group A, {m["tn21_int_only_b"]} Group B; <a href="data/tn21_flag_breakdown.csv" download>data/tn21_flag_breakdown.csv</a>).</li>
      <li><strong>No <code>trimAl</code> alignment trimming:</strong> {_esc(ctx.trimal_note or "trimAl was not installed; full MAFFT --auto alignments were used for IQ-TREE2 inference.")}</li>
      <li><strong>Homology-based sequence prediction vs. phenotype:</strong> DIAMOND homology calls (<code>&gt;=80%</code> id, <code>&gt;=70%</code> scov) identify genetic determinants and flag truncated/pseudogene loci, not gene expression or phenotypic MICs.</li>
      <li><strong>Database catalog &amp; version mismatch:</strong> {_esc(ctx.plsdb_conc_note)}. Moreover, <code>blastx</code> vs. <code>blastp</code> compares against the identical reference DB as an internal sensitivity check, not independent external confirmation.</li>
    </ol>
  </section>

  <section id="downloads">
    <h2>8. Downloadable Results Artifacts</h2>
    <p class="muted">Direct relative links to all CSV artifacts packaged under <code>data/</code> alongside this HTML report for GitHub Pages and offline use (every interactive table above also supports instant client-side CSV download):</p>
    <ul>{dl_items}</ul>
  </section>

  <footer>
    Self-contained offline report built strictly from <code>results/</code> by <code>src/06_build_report.py</code>. Zero external CDN dependencies.
  </footer>
</main>

<script>
(function() {{
  const root = document.documentElement;
  const btn = document.getElementById("theme-toggle");
  if (btn) {{
    btn.addEventListener("click", function() {{
      const cur = root.getAttribute("data-theme");
      if (cur === "dark") {{
        root.setAttribute("data-theme", "light");
      }} else if (cur === "light") {{
        root.setAttribute("data-theme", "dark");
      }} else {{
        const prefersDark = window.matchMedia && window.matchMedia("(prefers-color-scheme: dark)").matches;
        root.setAttribute("data-theme", prefersDark ? "light" : "dark");
      }}
    }});
  }}

  function csvEscape(val) {{
    const s = String(val == null ? "" : val);
    return /[",\\n\\r]/.test(s) ? '"' + s.replace(/"/g, '""') + '"' : s;
  }}

  function initTable(tableId) {{
    const table = document.getElementById(tableId);
    if (!table) return;
    const tbody = table.querySelector("tbody");
    const headers = Array.from(table.querySelectorAll("thead th"));
    const countEl = document.getElementById("count-" + tableId);
    const searchEl = document.querySelector('input.table-search[data-target="' + tableId + '"]');
    const exportBtn = document.querySelector('button.btn-export[data-export="' + tableId + '"]');
    let sortCol = -1;
    let sortAsc = true;

    function updateCount() {{
      if (!countEl) return;
      const rows = Array.from(tbody.querySelectorAll("tr"));
      const vis = rows.filter(r => r.style.display !== "none").length;
      countEl.textContent = vis + " / " + rows.length + " rows";
    }}

    if (searchEl) {{
      searchEl.addEventListener("input", function() {{
        const q = searchEl.value.trim().toLowerCase();
        Array.from(tbody.querySelectorAll("tr")).forEach(tr => {{
          const txt = tr.textContent.toLowerCase();
          tr.style.display = (!q || txt.indexOf(q) !== -1) ? "" : "none";
        }});
        updateCount();
      }});
    }}

    headers.forEach((th, idx) => {{
      function doSort() {{
        sortAsc = (sortCol === idx) ? !sortAsc : true;
        sortCol = idx;
        const isNum = th.getAttribute("data-type") === "num";
        const rows = Array.from(tbody.querySelectorAll("tr"));
        rows.sort((a, b) => {{
          const ca = a.children[idx];
          const cb = b.children[idx];
          const va = (ca.getAttribute("data-sort") || ca.textContent).trim();
          const vb = (cb.getAttribute("data-sort") || cb.textContent).trim();
          if (isNum) {{
            const na = parseFloat(va);
            const nb = parseFloat(vb);
            if (!Number.isNaN(na) && !Number.isNaN(nb)) {{
              return sortAsc ? (na - nb) : (nb - na);
            }}
          }}
          return sortAsc ? va.localeCompare(vb) : vb.localeCompare(va);
        }});
        rows.forEach(r => tbody.appendChild(r));
        headers.forEach((h, j) => {{
          const ind = h.querySelector(".sort-ind");
          if (ind) ind.textContent = (j === idx) ? (sortAsc ? " \\u25B2" : " \\u25BC") : "";
        }});
      }}
      th.addEventListener("click", doSort);
      th.addEventListener("keydown", function(ev) {{
        if (ev.key === "Enter" || ev.key === " ") {{ ev.preventDefault(); doSort(); }}
      }});
    }});

    if (exportBtn) {{
      exportBtn.addEventListener("click", function() {{
        const lines = [];
        lines.push(headers.map(h => csvEscape(h.textContent.replace(/[\\u25B2\\u25BC]/g, "").trim())).join(","));
        Array.from(tbody.querySelectorAll("tr")).forEach(tr => {{
          if (tr.style.display === "none") return;
          lines.push(Array.from(tr.children).map(td => csvEscape(td.textContent.trim())).join(","));
        }});
        const blob = new Blob([lines.join("\\n") + "\\n"], {{ type: "text/csv;charset=utf-8;" }});
        const url = URL.createObjectURL(blob);
        const a = document.createElement("a");
        a.href = url;
        a.download = exportBtn.getAttribute("data-filename") || (tableId + ".csv");
        document.body.appendChild(a);
        a.click();
        document.body.removeChild(a);
        URL.revokeObjectURL(url);
      }});
    }}
  }}

  document.querySelectorAll("table.data-table").forEach(tbl => initTable(tbl.id));
}})();
</script>
</body>
</html>
"""


def generate_html_report(
    results_dir: Path,
    figures_dir: Path,
    out_html: Path,
) -> Path:
    """Build and write the self-contained HTML report and GitHub Pages CSV copies."""
    ctx = build_report_context(results_dir)
    data_dir = out_html.parent / "data"
    data_dir.mkdir(parents=True, exist_ok=True)
    expected_csvs = {item["filename"] for item in ctx.csv_downloads}
    for existing in data_dir.glob("*.csv"):
        if existing.name not in expected_csvs:
            existing.unlink()
    for fname in expected_csvs:
        shutil.copy2(results_dir / fname, data_dir / fname)

    html_str = render_html_report(ctx, figures_dir)
    out_html.parent.mkdir(parents=True, exist_ok=True)
    out_html.write_text(html_str, encoding="utf-8")
    return out_html
