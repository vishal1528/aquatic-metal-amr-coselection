"""LaTeX macro generation and compilation utilities for Phase 5c Technical Note."""

from __future__ import annotations

import json
import math
import re
import subprocess
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import pandas as pd

from amrlib.config import load_config
from amrlib.figures import GROUP_A_KEY, GROUP_B_KEY

_MACRO_DEF_RE = re.compile(r"^\\newcommand\{\\([A-Za-z]+)\}\{(.*)\}$")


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


def tex_escape(text: str) -> str:
    """Escape LaTeX special characters in plain text strings."""
    return (
        text.replace("\\", "\\textbackslash{}")
        .replace("_", "\\_")
        .replace("%", "\\%")
        .replace("&", "\\&")
    )


def format_tex_p(pval: float, with_prefix: bool = True) -> str:
    """Format p-values for LaTeX without ever emitting literal ``p = 0.0``.

    Values below ``2.2e-16`` render as ``p < 2.2e-16`` (math mode).
    """
    prefix = "p " if with_prefix else ""
    if not math.isfinite(pval) or pval < 2.2e-16:
        return f"${prefix}< 2.2\\times 10^{{-16}}$"
    eq = "= " if with_prefix else ""
    if pval < 1e-4:
        exp_str = f"{pval:.2e}"
        mant, exp = exp_str.split("e")
        return f"${prefix}{eq}{mant}\\times 10^{{{int(exp)}}}$"
    if pval < 0.01:
        return f"${prefix}{eq}{pval:.4f}$"
    return f"${prefix}{eq}{pval:.3f}$"


def format_tex_ci(low: float, high: float, digits: int = 2) -> str:
    """Format confidence interval cleanly with en-dash for LaTeX tables/prose."""
    return f"{low:.{digits}f}--{high:.{digits}f}"


def compute_paper_macros(results_dir: Path, config_path: Path | None = None) -> dict[str, str]:
    """Derive every numeric and categorical macro strictly from ``results/`` and config."""
    cfg: dict[str, Any] = {}
    if config_path is not None:
        cfg = load_config(config_path)
    elif Path("config/config.yaml").exists():
        cfg = load_config(Path("config/config.yaml"))

    paper_cfg = cfg.get("paper", {})
    derep_cfg = cfg.get("selection", {}).get("dereplication", {})

    p1 = _read_json(results_dir / "phase1_summary.json")
    p2 = _read_json(results_dir / "phase2_screen_summary.json")
    p2b = _read_json(results_dir / "phase2b_context_summary.json")
    cs = _read_json(results_dir / "coselection_stats.json")
    p3b = _read_json(results_dir / "phase3b_exploratory.json")
    p4 = _read_json(results_dir / "phase4_phylo_summary.json")

    lad_df = _read_csv(results_dir / "phase3b_h1_ladder.csv")
    mr_df = _read_csv(results_dir / "phase3b_matrix_robustness.csv")
    sens_df = _read_csv(results_dir / "sensitivity.csv")
    bal_df = _read_csv(results_dir / "balance_table.csv")
    tn21_df = _read_csv(results_dir / "tn21_flag_breakdown.csv")

    funnel_map = {str(x["step"]): int(x["remaining"]) for x in p1["funnel"]}
    n_total = int(p1["final_total"])
    n_a = int(p1["final_n_group_a"])
    n_b = int(p1["final_n_group_b"])
    ont = p1["counts_by_ontology_category"]
    n_wwtp = int(ont.get(f"{GROUP_A_KEY}::wastewater_wwtp", 0))
    n_river = int(ont.get(f"{GROUP_A_KEY}::surface_river_aquatic_sediment", 0))
    pct_wwtp = (100.0 * n_wwtp / n_a) if n_a > 0 else 0.0
    pct_river = (100.0 * n_river / n_a) if n_a > 0 else 0.0

    fams = p1["counts_by_family"]
    rg = p1["counts_by_region_and_group"]
    ea_a = int(rg.get(f"East Asia::{GROUP_A_KEY}", 0))
    ea_b = int(rg.get(f"East Asia::{GROUP_B_KEY}", 0))
    sa_a = int(rg.get(f"South Asia::{GROUP_A_KEY}", 0))
    sa_b = int(rg.get(f"South Asia::{GROUP_B_KEY}", 0))

    yb_a = 0.0
    yb_b = 0.0
    yr16 = bal_df[(bal_df["covariate"] == "year_bin") & (bal_df["level"] == "2016-2020")]
    if not yr16.empty:
        yb_a = 100.0 * float(yr16["group_a_value"].iloc[0])
        yb_b = 100.0 * float(yr16["group_b_value"].iloc[0])

    # Phase 2 & 2b
    conc_plsdb = p2["concordance_vs_plsdb_amrfinder"]["per_class_primary_80_70"]
    conc_bx = p2["concordance_blastx_vs_blastp"]
    mob = p2b["mobility_counts_by_group"]

    # Confirmatory Holm m=4 & H1/H2/H3b/H4
    holm_map = {str(t["id"]): t for t in cs["multiplicity"]["primary_holm_m4"]["tests"]}
    h1_crude = cs["fisher_tests"]["h1_mrg_vs_primary_arg_all"]
    h1_firth = cs["regression_models"]["h1_additive_firth"]
    h1_arg = h1_firth["terms"]["ARG"]

    lad_steps = {str(r["step"]): r for _, r in lad_df.iterrows()}
    s1 = lad_steps["1_crude_arg"]
    s2 = lad_steps["2_plus_host_family"]
    s3 = lad_steps["3_plus_log2_length_doubling"]
    s4 = lad_steps["4_plus_host_family_and_log2_length"]
    s5 = lad_steps["5_full_multivariable"]

    h3b_crude = cs["fisher_tests"]["h3b_inti1_vs_dual_non_integron_all"]
    h3b_dec = p3b["h3b_robustness_and_decomposition"]
    b_i = h3b_dec["b_i_excl_tn21"]
    b_ii = h3b_dec["b_ii_full_firth_adjusted"]
    b_mrg = h3b_dec["b_iv_decomp_inti1_vs_mrg_alone"]
    b_arg = h3b_dec["b_iv_decomp_inti1_vs_non_integron_arg_alone"]
    b_i_fa = b_i["firth_adjusted"]
    b_ii_fa = b_ii["firth_adjusted"]
    b_mrg_fa = b_mrg["firth_adjusted"]
    b_arg_fa = b_arg["firth_adjusted"]

    # Tn21 breakdown counts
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

    # Matrix robustness
    mr_vars = p3b["matrix_robustness"]["variants"]
    v2_sig = mr_df[
        (mr_df["variant"] == "v2_firth_adj_length_family") & (mr_df["significant_bh"].astype(bool))
    ]
    mat_adj_pos = int((v2_sig["odds_ratio"].astype(float) > 1.0).sum())
    mat_adj_neg = int((v2_sig["odds_ratio"].astype(float) < 1.0).sum())

    # H4 & H2
    h4 = cs["h4_circular_proximity"]
    h4_n1 = h4["primary_midpoint_null1_uniform"]
    h4_n2 = h4["primary_midpoint_null2_cds_start"]
    h4_edge = h4["sensitivity_edge_to_edge_null1"]
    h4_tn21 = h4["sensitivity_tn21_excluded_null1"]

    h2_term = cs["regression_models"]["h2_interaction_firth_exploratory"]["terms"]["ARG:group_is_A"]
    h2_pow = cs["regression_models"]["h2_interaction_power"]

    # Phase 4
    mera = p4["merA_primary"]
    arsc = p4["arsC_secondary"]
    mera_c = mera["clade_permutation_exploratory"]
    arsc_c = arsc["clade_permutation_exploratory"]

    # Group effects (exploratory)
    ge = p3b["descriptive_group_effects_exploratory"]
    g_arg_fc = ge["has_arg_primary"]["fisher_crude"]
    g_arg_fa = ge["has_arg_primary"]["firth_adjusted"]["terms"]["group_is_A"]
    g_int_fc = ge["has_inti1"]["fisher_crude"]
    g_int_fa = ge["has_inti1"]["firth_adjusted"]["terms"]["group_is_A"]
    g_mrg_fc = ge["has_mrg"]["fisher_crude"]
    g_mrg_fa = ge["has_mrg"]["firth_adjusted"]["terms"]["group_is_A"]

    return {
        "ValAuthorName": tex_escape(str(paper_cfg.get("author_name", "Vishal Prasad"))),
        "ValAuthorAffiliation": tex_escape(
            str(
                paper_cfg.get(
                    "author_affiliation",
                    "Dyal Singh College, University of Delhi, New Delhi, India",
                )
            )
        ),
        "ValAuthorEmail": tex_escape(str(paper_cfg.get("author_email", "vp6345980@gmail.com"))),
        "ValMashThresh": str(
            p1.get("sourmash_threshold", derep_cfg.get("mash_distance_threshold", 0.001))
        ),
        "ValSourmashK": str(int(derep_cfg.get("sourmash_ksize", 21))),
        "ValSourmashAni": f"{100.0 * float(derep_cfg.get('sourmash_ani_threshold', 0.999)):.1f}\\%",
        "ValPlsdbVersion": tex_escape(str(p1["plsdb_release_version"])),
        "ValFunnelRaw": f"{funnel_map['0_raw_plsdb_nuccore']:,}",
        "ValFunnelActive": f"{funnel_map['1_active_plasmid_status']:,}",
        "ValFunnelComplete": f"{funnel_map['2_complete_circular_length']:,}",
        "ValFunnelGeo": f"{funnel_map['3_explicit_source_and_country']:,}",
        "ValFunnelOnto": f"{funnel_map['4_ontology_group_a_or_b']:,}",
        "ValFunnelFam": f"{funnel_map['5_target_host_families']:,}",
        "ValFunnelDerep": f"{funnel_map['6_dereplicated_mash_sourmash']:,}",
        "ValDerepRemoved": f"{int(p1['dereplication']['n_removed']):,}",
        "ValFunnelMatched": f"{funnel_map['7_covariate_matched_sampling']:,}",
        "ValNTotal": str(n_total),
        "ValNA": str(n_a),
        "ValNB": str(n_b),
        "ValCdsTotal": f"{int(p1['cds_total_extracted']):,}",
        "ValOriginWrap": str(int(p1["origin_wrapping_cds"])),
        "ValNWwtp": str(n_wwtp),
        "ValPctWwtp": f"{pct_wwtp:.1f}\\%",
        "ValNRiver": str(n_river),
        "ValPctRiver": f"{pct_river:.1f}\\%",
        "ValFamEntero": str(int(fams.get("Enterobacteriaceae", 0))),
        "ValFamMorax": str(int(fams.get("Moraxellaceae", 0))),
        "ValFamPseudo": str(int(fams.get("Pseudomonadaceae", 0))),
        "ValFamAero": str(int(fams.get("Aeromonadaceae", 0))),
        "ValFamVibrio": str(int(fams.get("Vibrionaceae", 0))),
        "ValEaA": str(ea_a),
        "ValPctEaA": f"{(100.0 * ea_a / n_a) if n_a else 0.0:.1f}\\%",
        "ValEaB": str(ea_b),
        "ValPctEaB": f"{(100.0 * ea_b / n_b) if n_b else 0.0:.1f}\\%",
        "ValSaA": str(sa_a),
        "ValSaB": str(sa_b),
        "ValYbSixteenA": f"{yb_a:.1f}\\%",
        "ValYbSixteenB": f"{yb_b:.1f}\\%",
        "ValHitsBlastx": f"{int(p2['total_hits_blastx']):,}",
        "ValHitsBlastp": f"{int(p2['total_hits_blastp_cds']):,}",
        "ValPlasmidsIS": str(int(p2b["plasmids_with_isfinder_hits"])),
        "ValMobConjA": str(int(mob.get(f"{GROUP_A_KEY}::conjugative", 0))),
        "ValMobConjB": str(int(mob.get(f"{GROUP_B_KEY}::conjugative", 0))),
        "ValMobMobA": str(int(mob.get(f"{GROUP_A_KEY}::mobilizable", 0))),
        "ValMobMobB": str(int(mob.get(f"{GROUP_B_KEY}::mobilizable", 0))),
        "ValConcArgKappa": f"{float(conc_plsdb['ARG']['kappa']):.3f}",
        "ValConcMrgKappa": f"{float(conc_plsdb['MRG']['kappa']):.3f}",
        "ValConcArgAgree": f"{100.0 * float(conc_plsdb['ARG']['agreement']):.1f}\\%",
        "ValConcMrgAgree": f"{100.0 * float(conc_plsdb['MRG']['agreement']):.1f}\\%",
        "ValConcBxArgKappa": f"{float(conc_bx['ARG']['kappa']):.3f}",
        "ValConcBxMrgKappa": f"{float(conc_bx['MRG']['kappa']):.3f}",
        "ValHOneFisherOR": f"{float(h1_crude['odds_ratio_display']):.2f}",
        "ValHOneFisherP": format_tex_p(float(h1_crude["pvalue"])),
        "ValHOneAdjOR": f"{float(h1_arg['odds_ratio']):.3f}",
        "ValHOneAdjCI": format_tex_ci(float(h1_arg["ci_low_or"]), float(h1_arg["ci_high_or"]), 3),
        "ValHOneAdjP": format_tex_p(float(h1_arg["pvalue_plr"])),
        "ValHOneRawPVal": format_tex_p(float(holm_map["H1"]["raw_pvalue"]), False),
        "ValHOneHolmP": format_tex_p(float(holm_map["H1"]["holm_pvalue"])),
        "ValHOneHolmPVal": format_tex_p(float(holm_map["H1"]["holm_pvalue"]), False),
        "ValHOneEPV": f"{float(h1_firth['epv']):.2f}",
        "ValLadOneOR": f"{float(s1['arg_aor']):.2f}",
        "ValLadOneCI": format_tex_ci(float(s1["arg_ci_low"]), float(s1["arg_ci_high"])),
        "ValLadOneP": format_tex_p(float(s1["arg_pvalue"]), False),
        "ValLadOneEPV": f"{float(s1['epv']):.1f}",
        "ValLadOneRtwo": f"{float(s1['mcfadden_pseudo_r2']):.3f}",
        "ValLadTwoOR": f"{float(s2['arg_aor']):.2f}",
        "ValLadTwoCI": format_tex_ci(float(s2["arg_ci_low"]), float(s2["arg_ci_high"])),
        "ValLadTwoP": format_tex_p(float(s2["arg_pvalue"]), False),
        "ValLadTwoPEq": format_tex_p(float(s2["arg_pvalue"]), True),
        "ValLadTwoEPV": f"{float(s2['epv']):.1f}",
        "ValLadTwoRtwo": f"{float(s2['mcfadden_pseudo_r2']):.3f}",
        "ValLadThreeOR": f"{float(s3['arg_aor']):.2f}",
        "ValLadThreeCI": format_tex_ci(float(s3["arg_ci_low"]), float(s3["arg_ci_high"])),
        "ValLadThreeP": format_tex_p(float(s3["arg_pvalue"]), False),
        "ValLadThreePEq": format_tex_p(float(s3["arg_pvalue"]), True),
        "ValLadThreeLenOR": f"{float(s3['len_doubling_aor']):.2f}",
        "ValLadThreeLenCI": format_tex_ci(
            float(s3["len_doubling_ci_low"]), float(s3["len_doubling_ci_high"])
        ),
        "ValLadThreeLenP": format_tex_p(float(s3["len_doubling_pvalue"]), False),
        "ValLadThreeEPV": f"{float(s3['epv']):.1f}",
        "ValLadThreeRtwo": f"{float(s3['mcfadden_pseudo_r2']):.3f}",
        "ValLadFourOR": f"{float(s4['arg_aor']):.2f}",
        "ValLadFourCI": format_tex_ci(float(s4["arg_ci_low"]), float(s4["arg_ci_high"])),
        "ValLadFourP": format_tex_p(float(s4["arg_pvalue"]), False),
        "ValLadFourLenOR": f"{float(s4['len_doubling_aor']):.2f}",
        "ValLadFourLenCI": format_tex_ci(
            float(s4["len_doubling_ci_low"]), float(s4["len_doubling_ci_high"])
        ),
        "ValLadFourLenP": format_tex_p(float(s4["len_doubling_pvalue"]), False),
        "ValLadFourEPV": f"{float(s4['epv']):.1f}",
        "ValLadFourRtwo": f"{float(s4['mcfadden_pseudo_r2']):.3f}",
        "ValLadFiveOR": f"{float(s5['arg_aor']):.3f}",
        "ValLadFiveCI": format_tex_ci(float(s5["arg_ci_low"]), float(s5["arg_ci_high"]), 3),
        "ValLadFiveP": format_tex_p(float(s5["arg_pvalue"]), False),
        "ValLadFiveLenOR": f"{float(s5['len_doubling_aor']):.2f}",
        "ValLadFiveLenCI": format_tex_ci(
            float(s5["len_doubling_ci_low"]), float(s5["len_doubling_ci_high"])
        ),
        "ValLadFiveLenP": format_tex_p(float(s5["len_doubling_pvalue"])),
        "ValLadFiveLenPRaw": format_tex_p(float(s5["len_doubling_pvalue"]), False),
        "ValLadFiveEPV": f"{float(s5['epv']):.2f}",
        "ValLadFiveRtwo": f"{float(s5['mcfadden_pseudo_r2']):.3f}",
        "ValSensTotal": str(len(sens_df)),
        "ValSensSigBH": str(int(sens_df["significant_bh"].sum())),
        "ValHThreeBFisherOR": f"{float(h3b_crude['odds_ratio_display']):.2f}",
        "ValHThreeBFisherCI": format_tex_ci(
            float(h3b_crude["ci_low_display"]), float(h3b_crude["ci_high_display"])
        ),
        "ValHThreeBFisherP": format_tex_p(float(h3b_crude["pvalue"])),
        "ValHThreeBRawPVal": format_tex_p(float(holm_map["H3b"]["raw_pvalue"]), False),
        "ValHThreeBHolmP": format_tex_p(float(holm_map["H3b"]["holm_pvalue"])),
        "ValHThreeBHolmPVal": format_tex_p(float(holm_map["H3b"]["holm_pvalue"]), False),
        "ValHThreeBAdjOR": f"{float(b_ii_fa['terms']['has_inti1']['odds_ratio']):.2f}",
        "ValHThreeBAdjCI": format_tex_ci(
            float(b_ii_fa["terms"]["has_inti1"]["ci_low_or"]),
            float(b_ii_fa["terms"]["has_inti1"]["ci_high_or"]),
        ),
        "ValHThreeBAdjP": format_tex_p(float(b_ii_fa["terms"]["has_inti1"]["pvalue_plr"])),
        "ValHThreeBAdjPVal": format_tex_p(
            float(b_ii_fa["terms"]["has_inti1"]["pvalue_plr"]), False
        ),
        "ValHThreeBEPV": f"{float(b_ii_fa['epv']):.2f}",
        "ValHThreeBExclTnFisherOR": f"{float(b_i['fisher']['odds_ratio_display']):.2f}",
        "ValHThreeBExclTnAdjOR": f"{float(b_i_fa['terms']['has_inti1']['odds_ratio']):.2f}",
        "ValHThreeBExclTnAdjCI": format_tex_ci(
            float(b_i_fa["terms"]["has_inti1"]["ci_low_or"]),
            float(b_i_fa["terms"]["has_inti1"]["ci_high_or"]),
        ),
        "ValHThreeBExclTnAdjP": format_tex_p(float(b_i_fa["terms"]["has_inti1"]["pvalue_plr"])),
        "ValHThreeBExclTnAdjPVal": format_tex_p(
            float(b_i_fa["terms"]["has_inti1"]["pvalue_plr"]), False
        ),
        "ValHThreeBExclTnEPV": f"{float(b_i_fa['epv']):.1f}",
        "ValHThreeBGtTenARG": str(int(h3b_dec["gt10kb_non_integron_arg_plasmid_count"])),
        "ValHThreeBGtTenDual": str(int(h3b_dec["gt10kb_dual_plasmid_count"])),
        "ValHThreeBArgAloneFisherOR": f"{float(b_arg['fisher']['odds_ratio_display']):.2f}",
        "ValHThreeBArgAloneAdjOR": f"{float(b_arg_fa['terms']['has_inti1']['odds_ratio']):.2f}",
        "ValHThreeBArgAloneAdjCI": format_tex_ci(
            float(b_arg_fa["terms"]["has_inti1"]["ci_low_or"]),
            float(b_arg_fa["terms"]["has_inti1"]["ci_high_or"]),
        ),
        "ValHThreeBArgAloneAdjP": format_tex_p(float(b_arg_fa["terms"]["has_inti1"]["pvalue_plr"])),
        "ValHThreeBArgAloneAdjPVal": format_tex_p(
            float(b_arg_fa["terms"]["has_inti1"]["pvalue_plr"]), False
        ),
        "ValHThreeBArgAloneEPV": f"{float(b_arg_fa['epv']):.2f}",
        "ValHThreeBMrgAloneFisherOR": f"{float(b_mrg['fisher']['odds_ratio_display']):.2f}",
        "ValHThreeBMrgAloneAdjOR": f"{float(b_mrg_fa['terms']['has_inti1']['odds_ratio']):.2f}",
        "ValHThreeBMrgAloneAdjCI": format_tex_ci(
            float(b_mrg_fa["terms"]["has_inti1"]["ci_low_or"]),
            float(b_mrg_fa["terms"]["has_inti1"]["ci_high_or"]),
        ),
        "ValHThreeBMrgAloneAdjP": format_tex_p(float(b_mrg_fa["terms"]["has_inti1"]["pvalue_plr"])),
        "ValHThreeBMrgAloneAdjPVal": format_tex_p(
            float(b_mrg_fa["terms"]["has_inti1"]["pvalue_plr"]), False
        ),
        "ValHThreeBMrgAloneEPV": f"{float(b_mrg_fa['epv']):.2f}",
        "ValTnTotal": str(tn21_total),
        "ValTnA": str(tn21_a),
        "ValTnB": str(tn21_b),
        "ValTnMer": str(tn21_mer),
        "ValTnMerA": str(tn21_mer_a),
        "ValTnMerB": str(tn21_mer_b),
        "ValTnBothA": str(tn21_both_a),
        "ValTnBothB": str(tn21_both_b),
        "ValTnMerOnlyA": str(tn21_mer_only_a),
        "ValTnMerOnlyB": str(tn21_mer_only_b),
        "ValTnIntOnly": str(tn21_int_only),
        "ValTnIntOnlyA": str(tn21_int_only_a),
        "ValTnIntOnlyB": str(tn21_int_only_b),
        "ValMatM": str(int(cs["metal_arg_matrix"]["m_tested"])),
        "ValMatSigCrude": str(int(cs["metal_arg_matrix"]["significant_bh_count"])),
        "ValMatMTn": str(int(mr_vars["v1_fisher_excl_tn21"]["m_eligible"])),
        "ValMatSigTn": str(int(mr_vars["v1_fisher_excl_tn21"]["n_bh_significant_total"])),
        "ValMatMAdj": str(int(mr_vars["v2_firth_adj_length_family"]["m_eligible"])),
        "ValMatSigAdj": str(int(mr_vars["v2_firth_adj_length_family"]["n_bh_significant_total"])),
        "ValMatAdjPos": str(mat_adj_pos),
        "ValMatAdjNeg": str(mat_adj_neg),
        "ValHFourN": str(int(h4["n_dual_carriers"])),
        "ValHFourObsMed": f"{float(h4_n1['obs_median_min_d_kb']):.2f}",
        "ValHFourNullOneMed": f"{float(h4_n1['null_mean_median_d_kb']):.2f}",
        "ValHFourNullOneP": format_tex_p(float(h4_n1["p_median_closer"])),
        "ValHFourRawPVal": format_tex_p(float(holm_map["H4_median_null1"]["raw_pvalue"]), False),
        "ValHFourHolmP": format_tex_p(float(holm_map["H4_median_null1"]["holm_pvalue"])),
        "ValHFourHolmPVal": format_tex_p(float(holm_map["H4_median_null1"]["holm_pvalue"]), False),
        "ValHFourNullTwoMed": f"{float(h4_n2['null_mean_median_d_kb']):.2f}",
        "ValHFourNullTwoP": format_tex_p(float(h4_n2["p_median_closer"])),
        "ValHFourLtTenPct": f"{100.0 * float(h4_n1['obs_frac_lt_window']):.1f}\\%",
        "ValHFourEdgeObsMed": f"{float(h4_edge['obs_median_min_d_kb']):.2f}",
        "ValHFourEdgeNullOneMed": f"{float(h4_edge['null_mean_median_d_kb']):.2f}",
        "ValHFourEdgeNullOneP": format_tex_p(float(h4_edge["p_median_closer"])),
        "ValHFourTnExclN": str(int(h4_tn21["n_plasmids"])),
        "ValHFourTnExclMed": f"{float(h4_tn21['obs_median_min_d_kb']):.2f}",
        "ValHTwoRatioOR": f"{float(h2_term['odds_ratio']):.3f}",
        "ValHTwoCI": format_tex_ci(float(h2_term["ci_low_or"]), float(h2_term["ci_high_or"]), 3),
        "ValHTwoP": format_tex_p(float(h2_term["pvalue_plr"])),
        "ValHTwoRawPVal": format_tex_p(float(holm_map["H2_exploratory"]["raw_pvalue"]), False),
        "ValHTwoHolmP": format_tex_p(float(holm_map["H2_exploratory"]["holm_pvalue"])),
        "ValHTwoHolmPVal": format_tex_p(float(holm_map["H2_exploratory"]["holm_pvalue"]), False),
        "ValHTwoMinOR": f"{float(h2_pow['min_detectable_interaction_or_gt1']):.2f}",
        "ValMerANSeq": str(int(mera["n_cohort_sequences"])),
        "ValMerANClusters": str(int(mera_c["n_clusters_in_permutation_test"])),
        "ValMerACladeP": format_tex_p(float(mera_c["permutation_pvalue"])),
        "ValMerAIntactAll": str(int(mera["motif_summary"]["all_catalytic_cys_intact"])),
        "ValArsCNSeq": str(int(arsc["n_cohort_sequences"])),
        "ValArsCNClusters": str(int(arsc_c["n_clusters_in_permutation_test"])),
        "ValArsCCladeP": format_tex_p(float(arsc_c["permutation_pvalue"])),
        "ValArsCIntactAll": str(
            int(arsc["motif_summary"]["intact_grx_catalytic_cys12_and_arg_triad"])
        ),
        "ValGrpArgA": str(int(g_arg_fc["a"])),
        "ValGrpArgB": str(int(g_arg_fc["c"])),
        "ValGrpArgCrudeOR": f"{float(g_arg_fc['odds_ratio_display']):.2f}",
        "ValGrpArgAdjOR": f"{float(g_arg_fa['odds_ratio']):.2f}",
        "ValGrpArgAdjCI": format_tex_ci(
            float(g_arg_fa["ci_low_or"]), float(g_arg_fa["ci_high_or"])
        ),
        "ValGrpArgAdjP": format_tex_p(float(g_arg_fa["pvalue_plr"])),
        "ValGrpArgAdjPVal": format_tex_p(float(g_arg_fa["pvalue_plr"]), False),
        "ValGrpIntA": str(int(g_int_fc["a"])),
        "ValGrpIntB": str(int(g_int_fc["c"])),
        "ValGrpIntCrudeOR": f"{float(g_int_fc['odds_ratio_display']):.2f}",
        "ValGrpIntAdjOR": f"{float(g_int_fa['odds_ratio']):.2f}",
        "ValGrpIntAdjCI": format_tex_ci(
            float(g_int_fa["ci_low_or"]), float(g_int_fa["ci_high_or"])
        ),
        "ValGrpIntAdjP": format_tex_p(float(g_int_fa["pvalue_plr"])),
        "ValGrpIntAdjPVal": format_tex_p(float(g_int_fa["pvalue_plr"]), False),
        "ValGrpMrgA": str(int(g_mrg_fc["a"])),
        "ValGrpMrgB": str(int(g_mrg_fc["c"])),
        "ValGrpMrgCrudeOR": f"{float(g_mrg_fc['odds_ratio_display']):.2f}",
        "ValGrpMrgAdjOR": f"{float(g_mrg_fa['odds_ratio']):.2f}",
        "ValGrpMrgAdjCI": format_tex_ci(
            float(g_mrg_fa["ci_low_or"]), float(g_mrg_fa["ci_high_or"])
        ),
        "ValGrpMrgAdjP": format_tex_p(float(g_mrg_fa["pvalue_plr"])),
        "ValGrpMrgAdjPVal": format_tex_p(float(g_mrg_fa["pvalue_plr"]), False),
    }


def write_macros_tex(macros: dict[str, str], out_path: Path) -> Path:
    """Write sorted LaTeX ``\\newcommand`` definitions to ``out_path``."""
    out_path.parent.mkdir(parents=True, exist_ok=True)
    lines = [
        "% Auto-generated from results/*.json and results/*.csv by src/amrlib/paper.py",
        "% Do not edit manually.",
    ]
    for name in sorted(macros):
        lines.append(f"\\newcommand{{\\{name}}}{{{macros[name]}}}")
    out_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return out_path


def parse_macros_tex(macros_path: Path) -> dict[str, str]:
    """Parse ``\\newcommand{\\Name}{Value}`` definitions from ``macros.tex``."""
    parsed: dict[str, str] = {}
    for line in macros_path.read_text(encoding="utf-8").splitlines():
        m = _MACRO_DEF_RE.match(line.strip())
        if m:
            parsed[m.group(1)] = m.group(2)
    return parsed


@dataclass(frozen=True)
class LatexCompileSummary:
    """Compilation result and log diagnostics for ``technical_note.tex``."""

    pdf_path: Path
    page_count: int
    overfull_boxes: list[str]
    latex_warnings: list[str]


def parse_latex_log(log_path: Path) -> tuple[int, list[str], list[str]]:
    """Extract page count, Overfull box lines, and warnings from a pdflatex log."""
    txt = log_path.read_text(encoding="utf-8", errors="ignore")
    pages_m = re.search(r"Output written on [^(]+\((\d+)\s+page", txt)
    page_count = int(pages_m.group(1)) if pages_m else 0
    overfull = [
        line.strip()
        for line in txt.splitlines()
        if line.startswith("Overfull \\hbox") or line.startswith("Overfull \\vbox")
    ]
    warnings = [
        line.strip()
        for line in txt.splitlines()
        if "LaTeX Warning:" in line or "Package natbib Warning:" in line
    ]
    return page_count, overfull, warnings


def compile_technical_note(
    paper_dir: Path, tex_name: str = "technical_note.tex"
) -> LatexCompileSummary:
    """Run pdflatex -> bibtex -> pdflatex -> pdflatex inside ``paper_dir``."""
    stem = Path(tex_name).stem
    pdf_cmd = ["pdflatex", "-interaction=nonstopmode", "-halt-on-error", tex_name]
    bib_cmd = ["bibtex", stem]

    for cmd in (pdf_cmd, bib_cmd, pdf_cmd, pdf_cmd):
        res = subprocess.run(cmd, cwd=paper_dir, capture_output=True, text=True, check=False)
        if res.returncode != 0:
            raise RuntimeError(
                f"Command {' '.join(cmd)} failed (exit {res.returncode}):\n"
                f"{res.stdout[-1500:]}\n{res.stderr[-1500:]}"
            )

    pdf_path = paper_dir / f"{stem}.pdf"
    log_path = paper_dir / f"{stem}.log"
    page_count, overfull, warnings = parse_latex_log(log_path)
    return LatexCompileSummary(
        pdf_path=pdf_path,
        page_count=page_count,
        overfull_boxes=overfull,
        latex_warnings=warnings,
    )
