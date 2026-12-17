"""Phase 3b (EXPLORATORY / RESULTS-INFORMED): H1 ladder, H3b & matrix robustness, and group effects."""

from __future__ import annotations

import argparse
import importlib
import json
import logging
from collections.abc import Sequence
from dataclasses import asdict
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from amrlib.config import (
    load_config,
    resolve_path,
    resolve_tool,
    sha256_file,
    update_run_metadata,
    utc_now_iso,
)
from amrlib.stats_utils import (
    apply_bh_fdr,
    build_numeric_design_matrix,
    circular_midpoint_distance_kb,
    fit_firth_logistic,
    fit_r_logistf,
    format_pvalue,
)

coselection_mod = importlib.import_module("03_coselection")

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(name)s: %(message)s",
)
logger = logging.getLogger("03b_exploratory")


def _fit_firth_unified(
    df: pd.DataFrame,
    outcome_col: str,
    numeric_cols: Sequence[str],
    cat_specs: Sequence[tuple[str, str]],
    rscript_exe: Path | None,
    alpha: float = 0.05,
    use_r: bool = True,
) -> dict[str, Any]:
    """Fit Firth logistic regression (R logistf + Python parity when enabled) and format summary."""
    if df.empty or df[outcome_col].nunique() < 2:
        return {"status": "insufficient_variation", "n": len(df)}
    for nc in numeric_cols:
        if df[nc].nunique() < 2:
            return {"status": "constant_predictor", "n": len(df), "constant_col": nc}

    num_pairs = [(nc, df[nc].astype(float).to_numpy()) for nc in numeric_cols]
    cat_tuples = [
        (col, df[col].fillna("Unknown").astype(str).tolist(), ref)
        for col, ref in cat_specs
        if col in df.columns
    ]
    x_mat, y_vec, names = build_numeric_design_matrix(
        df[outcome_col].astype(int).to_numpy(),
        numeric_predictors=num_pairs,
        categorical_predictors=cat_tuples,
    )
    py_res = fit_firth_logistic(x_mat, y_vec, names, alpha=alpha, compute_profile_ci=True)
    terms_out: dict[str, dict[str, Any]] = {
        k: {**asdict(v), "pvalue_display": format_pvalue(v.pvalue_plr)}
        for k, v in py_res.terms.items()
    }
    engine = "python_jeffreys_firth"
    r_val: dict[str, Any] | None = None

    if use_r and rscript_exe is not None:
        try:
            r_res = fit_r_logistf(x_mat, y_vec, names, rscript_exe=rscript_exe, alpha=alpha)
            terms_out = {
                k: {**v, "pvalue_display": format_pvalue(v["pvalue_plr"])}
                for k, v in r_res["terms"].items()
            }
            engine = "r_logistf"
            coef_diffs = [abs(py_res.terms[k].coef - r_res["terms"][k]["coef"]) for k in names]
            r_val = {
                "logistf_version": r_res["logistf_version"],
                "max_abs_coef_diff": float(max(coef_diffs)) if coef_diffs else 0.0,
            }
        except Exception as exc:
            logger.warning("R logistf failed; retaining Python Firth (%s): %s", outcome_col, exc)

    return {
        "status": py_res.status,
        "engine": engine,
        "n": py_res.n,
        "n_events": py_res.n_events,
        "df_predictors": py_res.df_predictors,
        "epv": round(py_res.epv, 3),
        "mcfadden_pseudo_r2": round(py_res.mcfadden_pseudo_r2, 5),
        "aic": round(py_res.aic, 3),
        "max_vif": round(py_res.max_vif, 3) if py_res.max_vif is not None else None,
        "r_logistf_validation": r_val,
        "terms": terms_out,
    }


def _compute_gt10kb_non_integron_arg_plasmids(
    hits_ann: pd.DataFrame,
    proximity_kb: float = 10.0,
) -> set[str]:
    """Identify plasmids carrying >=1 non-integron ARG situated >`proximity_kb` from any intI1."""
    if hits_ann.empty:
        return set()
    kept_accs: set[str] = set()
    for acc, sub in hits_ann.groupby("plasmid_accession"):
        non_int = sub[sub["is_non_integron_arg"]]
        if non_int.empty:
            continue
        inti1_rows = sub[sub["gene_class"] == "INTI1"]
        if inti1_rows.empty:
            kept_accs.add(str(acc))
            continue
        length_bp = int(sub["plasmid_length_bp"].iloc[0])
        inti1_mids = inti1_rows["midpoint_bp"].astype(float).tolist()
        for _, arow in non_int.iterrows():
            amid = float(arow["midpoint_bp"])
            min_d = min(circular_midpoint_distance_kb(amid, imid, length_bp) for imid in inti1_mids)
            if min_d > proximity_kb:
                kept_accs.add(str(acc))
                break
    return kept_accs


def _run_h1_adjustment_ladder(
    plasmid_df: pd.DataFrame,
    rscript_exe: Path | None,
    alpha: float,
) -> tuple[list[dict[str, Any]], pd.DataFrame]:
    """Run sequential H1 Firth ladder reporting plasmid length OR per doubling."""
    steps = [
        ("1_crude_arg", ["has_arg_primary"], []),
        ("2_plus_host_family", ["has_arg_primary"], [("host_family", "Enterobacteriaceae")]),
        ("3_plus_log2_length_doubling", ["has_arg_primary", "log2_length_c"], []),
        (
            "4_plus_host_family_and_log2_length",
            ["has_arg_primary", "log2_length_c"],
            [("host_family", "Enterobacteriaceae")],
        ),
        (
            "5_full_multivariable",
            ["has_arg_primary", "group_is_A", "log2_length_c"],
            [
                ("host_family", "Enterobacteriaceae"),
                ("year_bin", "2016-2020"),
                ("region_collapsed", "Other"),
                ("predicted_mobility", "non-mobilizable"),
            ],
        ),
    ]
    ladder_rows: list[dict[str, Any]] = []
    details: list[dict[str, Any]] = []
    for step_id, num_cols, cats in steps:
        res = _fit_firth_unified(
            plasmid_df,
            outcome_col="has_mrg",
            numeric_cols=num_cols,
            cat_specs=cats,
            rscript_exe=rscript_exe,
            alpha=alpha,
        )
        t_arg = res.get("terms", {}).get("has_arg_primary", {})
        t_len = res.get("terms", {}).get("log2_length_c", {})
        row = {
            "step": step_id,
            "n": res.get("n", 0),
            "n_events": res.get("n_events", 0),
            "df_predictors": res.get("df_predictors", 0),
            "epv": res.get("epv"),
            "arg_aor": round(float(t_arg["odds_ratio"]), 4) if t_arg else None,
            "arg_ci_low": round(float(t_arg["ci_low_or"]), 4) if t_arg else None,
            "arg_ci_high": round(float(t_arg["ci_high_or"]), 4) if t_arg else None,
            "arg_pvalue": t_arg.get("pvalue_plr"),
            "arg_pvalue_display": t_arg.get("pvalue_display", "NA"),
            "len_doubling_aor": round(float(t_len["odds_ratio"]), 4) if t_len else None,
            "len_doubling_ci_low": round(float(t_len["ci_low_or"]), 4) if t_len else None,
            "len_doubling_ci_high": round(float(t_len["ci_high_or"]), 4) if t_len else None,
            "len_doubling_pvalue": t_len.get("pvalue_plr") if t_len else None,
            "len_doubling_pvalue_display": t_len.get("pvalue_display", "NA") if t_len else "NA",
            "mcfadden_pseudo_r2": res.get("mcfadden_pseudo_r2"),
            "aic": res.get("aic"),
        }
        ladder_rows.append(row)
        details.append({"step": step_id, **res})
    return details, pd.DataFrame(ladder_rows)


def _run_h3b_robustness(
    plasmid_df: pd.DataFrame,
    hits_ann: pd.DataFrame,
    rscript_exe: Path | None,
    alpha: float,
) -> dict[str, Any]:
    """Run exploratory H3b robustness checks and component decomposition."""
    cov_cats = [
        ("host_family", "Enterobacteriaceae"),
        ("region_collapsed", "Other"),
        ("year_bin", "2016-2020"),
    ]
    cov_nums = ["has_inti1", "log2_length_c"]

    df_no_tn21 = plasmid_df[~plasmid_df["tn21_tn402_like_backbone"]].copy()
    gt10_accs = _compute_gt10kb_non_integron_arg_plasmids(hits_ann, proximity_kb=10.0)
    plasmid_df["has_arg_non_integron_gt10kb"] = (
        plasmid_df["plasmid_accession"].astype(str).isin(gt10_accs).astype(int)
    )
    plasmid_df["has_dual_non_integron_gt10kb"] = (
        (plasmid_df["has_mrg"] == 1) & (plasmid_df["has_arg_non_integron_gt10kb"] == 1)
    ).astype(int)

    def _pair_fisher_and_firth(sub: pd.DataFrame, y_col: str, label: str) -> dict[str, Any]:
        fi = coselection_mod._fisher_dict(sub, y_col, "has_inti1", label)
        if fi.get("status") == "ok":
            fi["pvalue_display"] = format_pvalue(fi.get("pvalue"))
        reg = _fit_firth_unified(
            sub,
            outcome_col=y_col,
            numeric_cols=cov_nums,
            cat_specs=cov_cats,
            rscript_exe=rscript_exe,
            alpha=alpha,
        )
        return {"fisher": fi, "firth_adjusted": reg}

    return {
        "b_i_excl_tn21": _pair_fisher_and_firth(
            df_no_tn21, "has_dual_non_integron", "H3b excluding Tn21/Tn402-like (n=478)"
        ),
        "b_ii_full_firth_adjusted": _pair_fisher_and_firth(
            plasmid_df, "has_dual_non_integron", "H3b full cohort Firth-adjusted (n=500)"
        ),
        "b_iii_excl_args_within_10kb_of_inti1": _pair_fisher_and_firth(
            plasmid_df,
            "has_dual_non_integron_gt10kb",
            "H3b excluding ARGs <=10 kb from intI1 (n=500)",
        ),
        "b_iv_decomp_inti1_vs_mrg_alone": _pair_fisher_and_firth(
            plasmid_df, "has_mrg", "Decomposition: intI1 vs MRG carriage alone (n=500)"
        ),
        "b_iv_decomp_inti1_vs_non_integron_arg_alone": _pair_fisher_and_firth(
            plasmid_df,
            "has_arg_non_integron",
            "Decomposition: intI1 vs non-integron ARG carriage alone (n=500)",
        ),
        "gt10kb_non_integron_arg_plasmid_count": int(
            plasmid_df["has_arg_non_integron_gt10kb"].sum()
        ),
        "gt10kb_dual_plasmid_count": int(plasmid_df["has_dual_non_integron_gt10kb"].sum()),
    }


def _evaluate_matrix_variant(
    variant_name: str,
    df_sub: pd.DataFrame,
    hits_sub: pd.DataFrame,
    use_non_integron_arg: bool,
    use_firth: bool,
    orig_sig_pairs: set[tuple[str, str]],
    min_carriers: int,
    min_expected: float,
    alpha: float,
) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    """Evaluate all eligible metal x drug pairs for one Phase 3b robustness variant."""
    if df_sub.empty or hits_sub.empty:
        return [], {
            "variant": variant_name,
            "n_plasmids": len(df_sub),
            "m_eligible": 0,
            "n_bh_significant": 0,
            "orig_15_eligible_count": 0,
            "orig_15_surviving_bh": [],
            "orig_15_lost_or_ineligible": sorted(f"{m}::{a}" for m, a in orig_sig_pairs),
        }

    accs = df_sub["plasmid_accession"].astype(str).tolist()
    acc_set = set(accs)
    n_tot = len(accs)

    mrg_hits = hits_sub[
        (hits_sub["gene_class"] == "MRG") & (hits_sub["plasmid_accession"].isin(acc_set))
    ]
    arg_flag = "is_non_integron_arg" if use_non_integron_arg else "is_primary_arg"
    arg_hits = hits_sub[hits_sub[arg_flag] & hits_sub["plasmid_accession"].isin(acc_set)]

    metal_sets: dict[str, set[str]] = {
        str(k): set(g["plasmid_accession"].astype(str))
        for k, g in mrg_hits.groupby("collapsed_metal_class")
    }
    arg_sets: dict[str, set[str]] = {
        str(k): set(g["plasmid_accession"].astype(str))
        for k, g in arg_hits.groupby("metal_or_drug_class")
    }

    rows: list[dict[str, Any]] = []
    # Check every pair present in orig_sig_pairs or eligible combinations
    all_metals = sorted(set(metal_sets) | {m for m, _ in orig_sig_pairs})
    all_args = sorted(set(arg_sets) | {a for _, a in orig_sig_pairs})

    for mcls in all_metals:
        m_set = metal_sets.get(mcls, set())
        for acls in all_args:
            a_set = arg_sets.get(acls, set())
            in_orig15 = (mcls, acls) in orig_sig_pairs
            if (not m_set or not a_set) and not in_orig15:
                continue
            a = len(m_set & a_set)
            b = len(a_set - m_set)
            c = len(m_set - a_set)
            d = n_tot - (a + b + c)
            m_pos, a_pos = len(m_set), len(a_set)
            min_exp = (
                min((a + b) * (a + c), (a + b) * (b + d), (c + d) * (a + c), (c + d) * (b + d))
                / n_tot
                if n_tot > 0
                else 0.0
            )
            reasons: list[str] = []
            if m_pos < min_carriers:
                reasons.append(f"metal_carriers<{min_carriers}")
            if a_pos < min_carriers:
                reasons.append(f"arg_carriers<{min_carriers}")
            if min_exp < min_expected:
                reasons.append(f"min_expected<{min_expected}")
            eligible = len(reasons) == 0

            # Only log rows that are either eligible OR in the original 15 pairs for clean comparison
            if not eligible and not in_orig15:
                continue

            effect_or: float | None = None
            ci_lo: float | None = None
            ci_hi: float | None = None
            raw_p: float | None = None
            if eligible:
                if use_firth:
                    y_m = [1 if acc in m_set else 0 for acc in accs]
                    x_a = [1.0 if acc in a_set else 0.0 for acc in accs]
                    x_mat, y_vec, names = build_numeric_design_matrix(
                        y_m,
                        numeric_predictors=[
                            ("arg_pos", x_a),
                            ("log2_length_c", df_sub["log2_length_c"].astype(float).to_numpy()),
                        ],
                        categorical_predictors=[
                            (
                                "host_family",
                                df_sub["host_family"].astype(str).tolist(),
                                "Enterobacteriaceae",
                            )
                        ],
                    )
                    fres = fit_firth_logistic(
                        x_mat, y_vec, names, alpha=alpha, compute_profile_ci=True
                    )
                    t_a = fres.terms.get("arg_pos")
                    if t_a is not None:
                        effect_or, ci_lo, ci_hi, raw_p = (
                            t_a.odds_ratio,
                            t_a.ci_low_or,
                            t_a.ci_high_or,
                            t_a.pvalue_plr,
                        )
                else:
                    fi = coselection_mod.fisher_exact_with_ci(a, b, c, d)
                    effect_or, ci_lo, ci_hi, raw_p = (
                        fi.odds_ratio_display,
                        fi.ci_low_display,
                        fi.ci_high_display,
                        fi.pvalue,
                    )

            rows.append(
                {
                    "variant": variant_name,
                    "metal_class": mcls,
                    "arg_class": acls,
                    "was_in_original_15": in_orig15,
                    "n_plasmids": n_tot,
                    "metal_carriers": m_pos,
                    "arg_carriers": a_pos,
                    "a_both_pos": a,
                    "eligible": eligible,
                    "exclusion_reason": ";".join(reasons),
                    "odds_ratio": round(effect_or, 4) if effect_or is not None else None,
                    "ci_low": round(ci_lo, 4) if ci_lo is not None else None,
                    "ci_high": round(ci_hi, 4) if ci_hi is not None else None,
                    "raw_pvalue": raw_p if eligible else float("nan"),
                    "pvalue_display": format_pvalue(raw_p) if eligible else "NA",
                    "qvalue_bh": float("nan"),
                    "significant_bh": False,
                }
            )

    if rows:
        pvals = np.array([r["raw_pvalue"] for r in rows], dtype=float)
        qvals, sigs = apply_bh_fdr(pvals, alpha=alpha)
        for idx_r, r in enumerate(rows):
            if np.isfinite(qvals[idx_r]):
                r["qvalue_bh"] = float(qvals[idx_r])
                r["significant_bh"] = bool(sigs[idx_r])

    surviving = sorted(
        f"{r['metal_class']}::{r['arg_class']}"
        for r in rows
        if r["was_in_original_15"] and r["significant_bh"]
    )
    lost = sorted(f"{m}::{a}" for m, a in orig_sig_pairs if f"{m}::{a}" not in set(surviving))
    summary = {
        "variant": variant_name,
        "n_plasmids": n_tot,
        "m_eligible": sum(1 for r in rows if r["eligible"]),
        "n_bh_significant_total": sum(1 for r in rows if r["significant_bh"]),
        "orig_15_eligible_count": sum(1 for r in rows if r["was_in_original_15"] and r["eligible"]),
        "orig_15_surviving_count": len(surviving),
        "orig_15_surviving_bh": surviving,
        "orig_15_lost_or_ineligible": lost,
    }
    return rows, summary


def run_phase3b_exploratory(config_path: Path) -> dict[str, Any]:
    """Run all pre-committed Phase 3b exploratory / results-informed analyses."""
    cfg = load_config(config_path)
    paths_cfg = cfg["paths"]
    stat_cfg = cfg["statistics"]
    alpha = float(stat_cfg["alpha"])

    meta_dir = resolve_path(paths_cfg["data_metadata"])
    results_dir = resolve_path(paths_cfg["results"])
    results_dir.mkdir(parents=True, exist_ok=True)

    selected_df = pd.read_csv(meta_dir / "plasmids_selected.csv")
    hits_df = pd.read_csv(results_dir / "gene_hits.csv")
    ctx_df = pd.read_csv(results_dir / "plasmid_context.csv")
    orig_mat_path = results_dir / "metal_arg_matrix.csv"

    out_json = results_dir / "phase3b_exploratory.json"
    out_ladder_csv = results_dir / "phase3b_h1_ladder.csv"
    out_mat_csv = results_dir / "phase3b_matrix_robustness.csv"
    out_md = results_dir / "phase3b_report.md"

    if selected_df.empty:
        payload_empty = {"generated_utc": utc_now_iso(), "status": "no_plasmids", "n_plasmids": 0}
        out_json.write_text(json.dumps(payload_empty, indent=2) + "\n", encoding="utf-8")
        pd.DataFrame().to_csv(out_ladder_csv, index=False)
        pd.DataFrame().to_csv(out_mat_csv, index=False)
        out_md.write_text("# Phase 3b Exploratory Report: Empty cohort\n", encoding="utf-8")
        return payload_empty

    hits_ann = coselection_mod._classify_arg_and_metal(hits_df, ctx_df, cfg)
    plasmid_df = coselection_mod._build_plasmid_table(selected_df, ctx_df, hits_ann, cfg)
    log2_len = np.log2(plasmid_df["length_bp"].astype(float).clip(lower=1.0))
    plasmid_df["log2_length_c"] = log2_len - float(log2_len.mean())

    rscript_exe = resolve_tool("rscript", cfg)

    # 1. H1 adjustment ladder (OR per doubling of plasmid length)
    ladder_details, ladder_df = _run_h1_adjustment_ladder(
        plasmid_df, rscript_exe=rscript_exe, alpha=alpha
    )
    ladder_df.to_csv(out_ladder_csv, index=False)

    # 2. H3b robustness & component decomposition
    h3b_rob = _run_h3b_robustness(plasmid_df, hits_ann, rscript_exe=rscript_exe, alpha=alpha)

    # 3. Matrix robustness variants (c)
    orig_sig_pairs: set[tuple[str, str]] = set()
    if orig_mat_path.exists():
        om = pd.read_csv(orig_mat_path)
        for _, r in om[om["significant_bh"].fillna(False).astype(bool)].iterrows():
            orig_sig_pairs.add((str(r["metal_class"]), str(r["arg_class"])))

    min_carriers = int(stat_cfg.get("matrix_min_carriers_per_class", 5))
    min_exp = float(stat_cfg.get("min_expected_cell_for_inference", 1.0))
    df_no_tn21 = plasmid_df[~plasmid_df["tn21_tn402_like_backbone"]].copy()

    matrix_rows: list[dict[str, Any]] = []
    matrix_summaries: dict[str, Any] = {}
    for vname, df_v, non_int, firth_flag in [
        ("v1_fisher_excl_tn21", df_no_tn21, False, False),
        ("v2_firth_adj_length_family", plasmid_df, False, True),
        ("v3a_fisher_non_integron_arg", plasmid_df, True, False),
        ("v3b_firth_non_integron_arg_adj_length_family", plasmid_df, True, True),
    ]:
        rows_v, sum_v = _evaluate_matrix_variant(
            variant_name=vname,
            df_sub=df_v,
            hits_sub=hits_ann,
            use_non_integron_arg=non_int,
            use_firth=firth_flag,
            orig_sig_pairs=orig_sig_pairs,
            min_carriers=min_carriers,
            min_expected=min_exp,
            alpha=alpha,
        )
        matrix_rows.extend(rows_v)
        matrix_summaries[vname] = sum_v
    pd.DataFrame(matrix_rows).to_csv(out_mat_csv, index=False)

    # 4. Descriptive Group Effects (Group A Wastewater vs Group B Baseline, EXPLORATORY)
    grp_cats = [
        ("host_family", "Enterobacteriaceae"),
        ("region_collapsed", "Other"),
        ("year_bin", "2016-2020"),
    ]
    group_effects: dict[str, Any] = {}
    for out_col, label in [
        ("has_arg_primary", "Primary ARG carriage (Group A vs Group B)"),
        ("has_inti1", "intI1 carriage (Group A vs Group B)"),
        ("has_mrg", "MRG carriage (Group A vs Group B, reference)"),
    ]:
        fi_g = coselection_mod._fisher_dict(plasmid_df, out_col, "group_is_A", label)
        if fi_g.get("status") == "ok":
            fi_g["pvalue_display"] = format_pvalue(fi_g.get("pvalue"))
        reg_g = _fit_firth_unified(
            plasmid_df,
            outcome_col=out_col,
            numeric_cols=["group_is_A", "log2_length_c"],
            cat_specs=grp_cats,
            rscript_exe=rscript_exe,
            alpha=alpha,
        )
        group_effects[out_col] = {"fisher_crude": fi_g, "firth_adjusted": reg_g}

    payload: dict[str, Any] = {
        "generated_utc": utc_now_iso(),
        "status": "ok",
        "label": "EXPLORATORY / RESULTS-INFORMED (Addendum 3, post-Phase 3)",
        "n_plasmids": len(plasmid_df),
        "h1_adjustment_ladder": {
            "table": ladder_df.to_dict(orient="records"),
            "models": ladder_details,
        },
        "h3b_robustness_and_decomposition": h3b_rob,
        "matrix_robustness": {
            "original_15_bh_pairs": sorted(f"{m}::{a}" for m, a in orig_sig_pairs),
            "variants": matrix_summaries,
        },
        "descriptive_group_effects_exploratory": group_effects,
    }
    out_json.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")

    # Render concise Phase 3b report
    md_lines = [
        "# Phase 3b Report (EXPLORATORY / RESULTS-INFORMED)",
        "",
        f"- **Generated (UTC)**: {payload['generated_utc']}",
        f"- **Cohort**: `n = {len(plasmid_df)}` (`n_excl_tn21 = {len(df_no_tn21)}`)",
        "",
        "## 1. H1 Firth Adjustment Ladder (OR per Doubling of Plasmid Length)",
        "",
        "| Step | n | EPV | ARG aOR (95% CI) | ARG p | Length Doubling OR (95% CI) | Length p | McFadden R2 |",
        "|---|---:|---:|---|---:|---|---:|---:|",
    ]
    for r in ladder_df.to_dict(orient="records"):
        a_str = (
            f"{r['arg_aor']} ({r['arg_ci_low']}-{r['arg_ci_high']})"
            if r["arg_aor"] is not None
            else "NA"
        )
        l_str = (
            f"{r['len_doubling_aor']} ({r['len_doubling_ci_low']}-{r['len_doubling_ci_high']})"
            if r["len_doubling_aor"] is not None
            else "NA"
        )
        md_lines.append(
            f"| {r['step']} | {r['n']} | {r['epv']} | {a_str} | {r['arg_pvalue_display']} | {l_str} | {r['len_doubling_pvalue_display']} | {r['mcfadden_pseudo_r2']} |"
        )
    md_lines.append("")
    out_md.write_text("\n".join(md_lines), encoding="utf-8")

    update_run_metadata(
        results_dir / "run_metadata.json",
        section="phase3b_exploratory",
        payload={
            "timestamp_utc": utc_now_iso(),
            "outputs": {
                "phase3b_exploratory_json": str(out_json),
                "phase3b_exploratory_sha256": sha256_file(out_json),
                "phase3b_h1_ladder_csv": str(out_ladder_csv),
                "phase3b_matrix_robustness_csv": str(out_mat_csv),
                "phase3b_report_md": str(out_md),
            },
        },
    )
    logger.info("Phase 3b exploratory pipeline complete.")
    return payload


def main() -> None:
    """CLI entrypoint for Phase 3b exploratory analyses."""
    parser = argparse.ArgumentParser(description="Run Phase 3b exploratory analyses.")
    parser.add_argument("--config", type=Path, default=Path("config/config.yaml"))
    args = parser.parse_args()
    run_phase3b_exploratory(args.config)


if __name__ == "__main__":
    main()
