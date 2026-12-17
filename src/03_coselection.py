"""Phase 3: Pre-registered plasmid co-selection tests, regression, H4 circular proximity, and sensitivities."""

from __future__ import annotations

import argparse
import json
import logging
import math
import re
from dataclasses import asdict
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import statsmodels.api as sm
from numpy.typing import NDArray
from scipy import stats

from amrlib.config import (
    load_config,
    resolve_path,
    resolve_tool,
    sha256_file,
    update_run_metadata,
    utc_now_iso,
)
from amrlib.genbank import extract_cds_from_genbank
from amrlib.homology import deduplicate_circular_loci, parse_diamond_blastx_circular
from amrlib.stats_utils import (
    CircularInterval,
    DualPlasmidSpec,
    FirthRegressionResult,
    FisherResult,
    PermutationNullSummary,
    apply_bh_fdr,
    apply_holm,
    circular_edge_distance_kb,
    circular_interval_midpoint,
    circular_midpoint_distance_kb,
    cmh_stratified_test,
    collapse_circular_loci,
    estimate_interaction_power,
    fisher_exact_with_ci,
    fit_firth_logistic,
    fit_r_logistf,
    run_circular_proximity_permutations,
)

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(name)s: %(message)s",
)
logger = logging.getLogger("03_coselection")

_FAA_COORD_RE = re.compile(r"^(\d+)\.\.(\d+)$")


def _circular_in_arc(pos: float, start_bp: float, end_bp: float, length_bp: int) -> bool:
    """Return True if circular point `pos` lies inside forward arc `[start_bp, end_bp]` mod L."""
    p = pos % float(length_bp)
    s = start_bp % float(length_bp)
    e = end_bp % float(length_bp)
    if s <= e:
        return s <= p <= e
    return p >= s or p <= e


def _classify_arg_and_metal(
    hits_df: pd.DataFrame,
    ctx_df: pd.DataFrame,
    cfg: dict[str, Any],
) -> pd.DataFrame:
    """Annotate hits with `is_primary_arg`, `is_non_integron_arg`, and `collapsed_metal_class`."""
    if hits_df.empty:
        out = hits_df.copy()
        out["is_primary_arg"] = pd.Series(dtype=bool)
        out["is_non_integron_arg"] = pd.Series(dtype=bool)
        out["collapsed_metal_class"] = pd.Series(dtype=object)
        return out

    stat_cfg = cfg["statistics"]
    ctx_cfg = cfg["context"]
    excluded_dc = {str(x).upper() for x in stat_cfg.get("excluded_biocide_drug_classes", [])}
    excluded_prefixes = tuple(
        str(x).lower() for x in stat_cfg.get("excluded_biocide_symbol_prefixes", [])
    )
    struct_symbols = {str(x).lower() for x in stat_cfg.get("integron_structural_arg_symbols", [])}
    metal_map = {str(k): str(v) for k, v in stat_cfg.get("metal_class_collapse", {}).items()}
    metal_default = str(stat_cfg.get("metal_class_default", "other"))
    max_span_kb = float(ctx_cfg.get("integron_max_span_kb", 20.0))

    df = hits_df.reset_index(drop=True).copy()
    gcls = df["gene_class"].astype(str)
    sym_low = df["gene_symbol"].astype(str).str.lower()
    dc_up = df["metal_or_drug_class"].astype(str).str.upper()

    is_biocide = dc_up.isin(excluded_dc)
    if excluded_prefixes:
        is_biocide = is_biocide | sym_low.str.startswith(excluded_prefixes)

    df["is_primary_arg"] = (gcls == "ARG") & (~is_biocide)
    df["collapsed_metal_class"] = np.where(
        gcls == "MRG",
        df["metal_or_drug_class"].astype(str).map(lambda x: metal_map.get(x, metal_default)),
        "",
    )

    # Identify all ARGs inside a called class 1 integron (structural 3'-CS or cassette arc)
    ctx_map: dict[str, dict[str, Any]] = {}
    if not ctx_df.empty:
        ctx_map = ctx_df.set_index("plasmid_accession").to_dict(orient="index")

    non_int_flags: list[bool] = [False] * len(df)
    for acc, sub_idx in df.groupby("plasmid_accession").groups.items():
        sub = df.loc[sub_idx]
        cinfo = ctx_map.get(str(acc), {})
        istruct = str(cinfo.get("integron_class1_structure", "none"))
        cassettes_str = str(cinfo.get("integron_cassette_args", "") or "")
        cassette_syms = {s.strip().lower() for s in cassettes_str.split(";") if s.strip()}

        # Build any called integron arcs between intI1 and qacE*/sul1 within max_span_kb
        arcs: list[tuple[float, float, int]] = []
        if istruct in {"complete_intI1_3cs", "partial_intI1_sul1_or_qac"}:
            inti1_rows = sub[sub["gene_class"] == "INTI1"]
            cs_rows = sub[
                sub["gene_symbol"].astype(str).str.lower().isin({"sul1", "qacedelta1", "qace"})
            ]
            for _, ih in inti1_rows.iterrows():
                i_mid = float(ih["midpoint_bp"])
                plasmid_len = int(ih["plasmid_length_bp"])
                for _, ch in cs_rows.iterrows():
                    c_mid = float(ch["midpoint_bp"])
                    if circular_midpoint_distance_kb(i_mid, c_mid, plasmid_len) <= max_span_kb:
                        cw = (c_mid - i_mid) % float(plasmid_len)
                        a_s, a_e = (i_mid, c_mid) if cw <= plasmid_len / 2.0 else (c_mid, i_mid)
                        arcs.append((a_s, a_e, plasmid_len))

        for row_idx in sub_idx:
            if not bool(df.at[row_idx, "is_primary_arg"]):
                continue
            sym = str(df.at[row_idx, "gene_symbol"]).lower()
            if sym in struct_symbols or sym in cassette_syms:
                continue
            pos = float(df.at[row_idx, "midpoint_bp"])
            in_called_arc = any(
                _circular_in_arc(pos, a_s, a_e, length_arc) for a_s, a_e, length_arc in arcs
            )
            if not in_called_arc:
                non_int_flags[int(row_idx)] = True

    df["is_non_integron_arg"] = non_int_flags
    return df


def _build_plasmid_table(
    selected_df: pd.DataFrame,
    ctx_df: pd.DataFrame,
    hits_ann: pd.DataFrame,
    cfg: dict[str, Any],
) -> pd.DataFrame:
    """Aggregate plasmid-level binary indicators and regression covariates cleanly."""
    if selected_df.empty:
        return pd.DataFrame()

    stat_cfg = cfg["statistics"]
    reg_map = {str(k): str(v) for k, v in stat_cfg.get("region_collapse", {}).items()}
    reg_default = str(stat_cfg.get("region_default", "Other"))

    ctx_cols = [
        "plasmid_accession",
        "predicted_mobility",
        "mob_primary_cluster_id",
        "integron_class1_structure",
        "tn21_tn402_like_backbone",
        "size_bin",
        "year_bin",
    ]
    ctx_avail = [c for c in ctx_cols if c in ctx_df.columns]
    merged = selected_df.copy()
    if not ctx_df.empty and len(ctx_avail) > 1:
        extra_cols = [c for c in ctx_avail if c != "plasmid_accession" and c not in merged.columns]
        merged = merged.merge(
            ctx_df[["plasmid_accession", *extra_cols]], on="plasmid_accession", how="left"
        )
    if "predicted_mobility" not in merged.columns:
        merged["predicted_mobility"] = "Unknown"
    if "mob_primary_cluster_id" not in merged.columns:
        merged["mob_primary_cluster_id"] = merged["plasmid_accession"]
    if "integron_class1_structure" not in merged.columns:
        merged["integron_class1_structure"] = "none"
    if "tn21_tn402_like_backbone" not in merged.columns:
        merged["tn21_tn402_like_backbone"] = False

    mrg_accs = (
        set(hits_ann.loc[hits_ann["gene_class"] == "MRG", "plasmid_accession"].astype(str))
        if not hits_ann.empty
        else set()
    )
    arg_pri_accs = (
        set(hits_ann.loc[hits_ann["is_primary_arg"], "plasmid_accession"].astype(str))
        if not hits_ann.empty
        else set()
    )
    arg_all_accs = (
        set(hits_ann.loc[hits_ann["gene_class"] == "ARG", "plasmid_accession"].astype(str))
        if not hits_ann.empty
        else set()
    )
    arg_nonint_accs = (
        set(hits_ann.loc[hits_ann["is_non_integron_arg"], "plasmid_accession"].astype(str))
        if not hits_ann.empty
        else set()
    )
    inti1_accs = (
        set(hits_ann.loc[hits_ann["gene_class"] == "INTI1", "plasmid_accession"].astype(str))
        if not hits_ann.empty
        else set()
    )

    merged["has_mrg"] = merged["plasmid_accession"].astype(str).isin(mrg_accs).astype(int)
    merged["has_arg_primary"] = (
        merged["plasmid_accession"].astype(str).isin(arg_pri_accs).astype(int)
    )
    merged["has_arg_incl_biocide"] = (
        merged["plasmid_accession"].astype(str).isin(arg_all_accs).astype(int)
    )
    merged["has_arg_non_integron"] = (
        merged["plasmid_accession"].astype(str).isin(arg_nonint_accs).astype(int)
    )
    merged["has_inti1"] = merged["plasmid_accession"].astype(str).isin(inti1_accs).astype(int)

    merged["has_dual_primary"] = (
        (merged["has_mrg"] == 1) & (merged["has_arg_primary"] == 1)
    ).astype(int)
    merged["has_dual_non_integron"] = (
        (merged["has_mrg"] == 1) & (merged["has_arg_non_integron"] == 1)
    ).astype(int)
    merged["has_dual_incl_biocide"] = (
        (merged["has_mrg"] == 1) & (merged["has_arg_incl_biocide"] == 1)
    ).astype(int)

    merged["group_is_A"] = (
        merged["isolation_group"].astype(str) == "Group_A_Polluted_Aquatic_Wastewater"
    ).astype(int)
    merged["region_collapsed"] = (
        merged["region"].astype(str).map(lambda x: reg_map.get(x, reg_default))
    )
    log_len = np.log10(merged["length_bp"].astype(float).clip(lower=1.0))
    merged["log10_length_c"] = log_len - float(log_len.mean())
    merged["predicted_mobility"] = merged["predicted_mobility"].fillna("Unknown").astype(str)
    merged["tn21_tn402_like_backbone"] = (
        merged["tn21_tn402_like_backbone"].fillna(False).astype(bool)
    )
    return merged


def _fisher_dict(
    df: pd.DataFrame,
    y_col: str,
    x_col: str,
    label: str,
) -> dict[str, Any]:
    """Compute Fisher 2x2 summary dict on binary columns."""
    if df.empty:
        return {"label": label, "status": "empty_input", "n": 0}
    x = df[x_col].astype(int) == 1
    y = df[y_col].astype(int) == 1
    a = int(np.sum(x & y))
    b = int(np.sum(x & (~y)))
    c = int(np.sum((~x) & y))
    d = int(np.sum((~x) & (~y)))
    res: FisherResult = fisher_exact_with_ci(a, b, c, d)
    return {"label": label, "status": "ok", "n": len(df), **asdict(res)}


def _build_design_matrix(
    df: pd.DataFrame,
    arg_col: str = "has_arg_primary",
    include_interaction: bool = False,
    use_size_bin: bool = False,
    include_year_region_mob: bool = True,
) -> tuple[NDArray[np.float64], NDArray[np.int64], list[str]]:
    """Build numeric design matrix X (with intercept) and binary outcome y = has_mrg."""
    y_vec = df["has_mrg"].astype(int).to_numpy()
    cols: list[NDArray[np.float64]] = [np.ones(len(df), dtype=np.float64)]
    names: list[str] = ["(Intercept)"]

    arg_v = df[arg_col].astype(float).to_numpy()
    grp_v = df["group_is_A"].astype(float).to_numpy()
    cols.extend([arg_v, grp_v])
    names.extend(["ARG", "group_is_A"])

    if include_interaction:
        cols.append(arg_v * grp_v)
        names.append("ARG:group_is_A")

    if use_size_bin:
        cat_specs: list[tuple[str, str]] = [("size_bin", "10-50kb")]
    else:
        cols.append(df["log10_length_c"].astype(float).to_numpy())
        names.append("log10_length_c")
        cat_specs = []

    cat_specs.append(("host_family", "Enterobacteriaceae"))
    if include_year_region_mob:
        cat_specs.extend(
            [
                ("year_bin", "2016-2020"),
                ("region_collapsed", "Other"),
                ("predicted_mobility", "non-mobilizable"),
            ]
        )

    for col_name, preferred_ref in cat_specs:
        if col_name not in df.columns:
            continue
        vals = df[col_name].fillna("Unknown").astype(str)
        levels = sorted(vals.unique().tolist())
        if len(levels) <= 1:
            continue
        ref = preferred_ref if preferred_ref in levels else str(vals.value_counts().index[0])
        for lvl in levels:
            if lvl == ref:
                continue
            ind = (vals == lvl).astype(float).to_numpy()
            if float(np.std(ind)) == 0.0:
                continue
            cols.append(ind)
            names.append(f"{col_name}[{lvl}]")

    x_mat = np.column_stack(cols).astype(np.float64)
    return x_mat, y_vec, names


def _fit_regression_suite(
    df: pd.DataFrame,
    rscript_exe: Path | None,
    alpha: float,
    arg_col: str = "has_arg_primary",
    include_interaction: bool = False,
    use_size_bin: bool = False,
    include_year_region_mob: bool = True,
) -> dict[str, Any]:
    """Fit Firth (R logistf + Python parity), standard GLM, and PTU-cluster-robust GLM/GEE."""
    if df.empty or df["has_mrg"].nunique() < 2 or df[arg_col].nunique() < 2:
        return {"status": "insufficient_variation", "n": len(df)}

    x_mat, y_vec, names = _build_design_matrix(
        df,
        arg_col=arg_col,
        include_interaction=include_interaction,
        use_size_bin=use_size_bin,
        include_year_region_mob=include_year_region_mob,
    )
    py_res: FirthRegressionResult = fit_firth_logistic(
        x_mat, y_vec, names, alpha=alpha, compute_profile_ci=True
    )
    out: dict[str, Any] = {
        "status": py_res.status,
        "primary_engine": "python_jeffreys_firth",
        "n": py_res.n,
        "n_events": py_res.n_events,
        "df_predictors": py_res.df_predictors,
        "epv": round(py_res.epv, 3),
        "converged": py_res.converged,
        "penalized_loglik_full": round(py_res.penalized_loglik_full, 6),
        "penalized_loglik_null": round(py_res.penalized_loglik_null, 6),
        "mcfadden_pseudo_r2": round(py_res.mcfadden_pseudo_r2, 5),
        "aic": round(py_res.aic, 3),
        "max_vif": round(py_res.max_vif, 3) if py_res.max_vif is not None else None,
        "dispersion_pearson": (
            round(py_res.dispersion_pearson, 4) if py_res.dispersion_pearson is not None else None
        ),
        "separation_detected": py_res.separation_detected,
        "terms_python": {k: asdict(v) for k, v in py_res.terms.items()},
    }

    # Validate / run canonical R logistf when available
    if rscript_exe is not None:
        try:
            r_res = fit_r_logistf(x_mat, y_vec, names, rscript_exe=rscript_exe, alpha=alpha)
            coef_diffs = [
                abs(py_res.terms[k].coef - r_res["terms"][k]["coef"])
                for k in names
                if k in py_res.terms
            ]
            p_diffs = [
                abs(py_res.terms[k].pvalue_plr - r_res["terms"][k]["pvalue_plr"])
                for k in names
                if k in py_res.terms
            ]
            ci_diffs = [
                max(
                    abs(py_res.terms[k].ci_low_or - r_res["terms"][k]["ci_low_or"]),
                    abs(py_res.terms[k].ci_high_or - r_res["terms"][k]["ci_high_or"]),
                )
                for k in names
                if k in py_res.terms
            ]
            out["primary_engine"] = "r_logistf_validated_against_python"
            out["terms_r_logistf"] = r_res["terms"]
            out["r_logistf_validation"] = {
                "logistf_version": r_res["logistf_version"],
                "max_abs_coef_diff": float(max(coef_diffs)) if coef_diffs else 0.0,
                "max_abs_pvalue_plr_diff": float(max(p_diffs)) if p_diffs else 0.0,
                "max_abs_ci_or_diff": float(max(ci_diffs)) if ci_diffs else 0.0,
            }
            # Expose authoritative R logistf terms under "terms"
            out["terms"] = r_res["terms"]
        except Exception as exc:
            logger.warning("R logistf failed; using Python Jeffreys/Firth fallback: %s", exc)
            out["r_logistf_error"] = str(exc)
            out["terms"] = out["terms_python"]
    else:
        out["terms"] = out["terms_python"]

    # Cluster-robust GLM (clusters = mob_primary_cluster_id) + GEE Exchangeable
    clusters = pd.factorize(df["mob_primary_cluster_id"].astype(str))[0]
    try:
        glm_mod = sm.GLM(y_vec, x_mat, family=sm.families.Binomial())
        glm_cl = glm_mod.fit(cov_type="cluster", cov_kwds={"groups": clusters})
        cl_terms: dict[str, dict[str, float]] = {}
        z_c = float(stats.norm.ppf(1.0 - alpha / 2.0))
        for j, name in enumerate(names):
            b = float(glm_cl.params[j])
            se = float(glm_cl.bse[j])
            p_v = float(glm_cl.pvalues[j])
            cl_terms[name] = {
                "coef": b,
                "se_cluster": se,
                "odds_ratio": float(math.exp(min(30.0, max(-30.0, b)))),
                "ci_low_or": float(math.exp(min(30.0, max(-30.0, b - z_c * se)))),
                "ci_high_or": float(math.exp(min(30.0, max(-30.0, b + z_c * se)))),
                "pvalue_wald": p_v,
            }
        out["cluster_robust_glm"] = {
            "status": "ok",
            "n_clusters": len(np.unique(clusters)),
            "terms": cl_terms,
        }
    except Exception as exc:
        out["cluster_robust_glm"] = {"status": "failed", "error": str(exc)}

    try:
        order = np.argsort(clusters, kind="stable")
        gee_mod = sm.GEE(
            y_vec[order],
            x_mat[order],
            groups=clusters[order],
            family=sm.families.Binomial(),
            cov_struct=sm.cov_struct.Exchangeable(),
        )
        gee_fit = gee_mod.fit()
        gee_terms: dict[str, dict[str, float]] = {}
        z_c = float(stats.norm.ppf(1.0 - alpha / 2.0))
        for j, name in enumerate(names):
            b = float(gee_fit.params[j])
            se = float(gee_fit.bse[j])
            gee_terms[name] = {
                "coef": b,
                "se_gee": se,
                "odds_ratio": float(math.exp(min(30.0, max(-30.0, b)))),
                "ci_low_or": float(math.exp(min(30.0, max(-30.0, b - z_c * se)))),
                "ci_high_or": float(math.exp(min(30.0, max(-30.0, b + z_c * se)))),
                "pvalue_wald": float(gee_fit.pvalues[j]),
            }
        out["gee_exchangeable"] = {
            "status": "ok",
            "n_clusters": len(np.unique(clusters)),
            "exchangeable_alpha": float(gee_fit.cov_struct.dep_params),
            "terms": gee_terms,
        }
    except Exception as exc:
        out["gee_exchangeable"] = {"status": "failed", "error": str(exc)}

    return out


def _run_metal_arg_matrix(
    plasmid_df: pd.DataFrame,
    hits_ann: pd.DataFrame,
    out_csv: Path,
    min_carriers: int,
    min_expected: float,
    alpha: float,
) -> dict[str, Any]:
    """Compute collapsed-metal x primary-ARG pairwise Fisher matrix with eligibility + BH-FDR."""
    cols = [
        "metal_class",
        "arg_class",
        "n_plasmids",
        "metal_carriers",
        "arg_carriers",
        "a_both_pos",
        "b_arg_only",
        "c_metal_only",
        "d_both_neg",
        "min_expected_cell",
        "eligible_for_inference",
        "exclusion_reason",
        "odds_ratio_exact",
        "odds_ratio_display",
        "ci_low_display",
        "ci_high_display",
        "haldane_anscombe_applied",
        "raw_pvalue",
        "qvalue_bh",
        "significant_bh",
    ]
    if plasmid_df.empty or hits_ann.empty:
        pd.DataFrame(columns=cols).to_csv(out_csv, index=False)
        return {"status": "empty_input", "m_tested": 0, "total_pairs": 0, "pairs": []}

    all_accs = plasmid_df["plasmid_accession"].astype(str).tolist()
    n_tot = len(all_accs)
    mrg_hits = hits_ann[hits_ann["gene_class"] == "MRG"]
    arg_hits = hits_ann[hits_ann["is_primary_arg"]]

    metal_sets: dict[str, set[str]] = {}
    for mcls, grp in mrg_hits.groupby("collapsed_metal_class"):
        metal_sets[str(mcls)] = set(grp["plasmid_accession"].astype(str))

    arg_sets: dict[str, set[str]] = {}
    for acls, grp in arg_hits.groupby("metal_or_drug_class"):
        arg_sets[str(acls)] = set(grp["plasmid_accession"].astype(str))

    rows: list[dict[str, Any]] = []
    for mcls in sorted(metal_sets):
        m_set = metal_sets[mcls]
        for acls in sorted(arg_sets):
            a_set = arg_sets[acls]
            a = len(m_set & a_set)
            b = len(a_set - m_set)
            c = len(m_set - a_set)
            d = n_tot - (a + b + c)
            m_pos = len(m_set)
            a_pos = len(a_set)
            row1, row2 = a + b, c + d
            col1, col2 = a + c, b + d
            exp_cells = [
                (row1 * col1) / n_tot,
                (row1 * col2) / n_tot,
                (row2 * col1) / n_tot,
                (row2 * col2) / n_tot,
            ]
            min_exp = float(min(exp_cells)) if n_tot > 0 else 0.0

            reasons: list[str] = []
            if m_pos < min_carriers:
                reasons.append(f"metal_carriers<{min_carriers}")
            if a_pos < min_carriers:
                reasons.append(f"arg_carriers<{min_carriers}")
            if min_exp < min_expected:
                reasons.append(f"min_expected<{min_expected}")
            eligible = len(reasons) == 0

            fres = fisher_exact_with_ci(a, b, c, d)
            rows.append(
                {
                    "metal_class": mcls,
                    "arg_class": acls,
                    "n_plasmids": n_tot,
                    "metal_carriers": m_pos,
                    "arg_carriers": a_pos,
                    "a_both_pos": a,
                    "b_arg_only": b,
                    "c_metal_only": c,
                    "d_both_neg": d,
                    "min_expected_cell": round(min_exp, 3),
                    "eligible_for_inference": eligible,
                    "exclusion_reason": ";".join(reasons),
                    "odds_ratio_exact": fres.odds_ratio_exact,
                    "odds_ratio_display": fres.odds_ratio_display,
                    "ci_low_display": fres.ci_low_display,
                    "ci_high_display": fres.ci_high_display,
                    "haldane_anscombe_applied": fres.haldane_anscombe_applied,
                    "raw_pvalue": fres.pvalue if eligible else float("nan"),
                    "qvalue_bh": float("nan"),
                    "significant_bh": False,
                }
            )

    mat_df = pd.DataFrame(rows, columns=cols)
    m_tested = int(mat_df["eligible_for_inference"].sum()) if not mat_df.empty else 0
    if m_tested > 0:
        qvals, sigs = apply_bh_fdr(mat_df["raw_pvalue"].to_numpy(), alpha=alpha)
        mat_df["qvalue_bh"] = qvals
        mat_df["significant_bh"] = sigs

    mat_df = mat_df.sort_values(
        by=["eligible_for_inference", "qvalue_bh", "raw_pvalue", "metal_class", "arg_class"],
        ascending=[False, True, True, True, True],
        na_position="last",
    ).reset_index(drop=True)
    mat_df.to_csv(out_csv, index=False)
    return {
        "status": "ok",
        "m_tested": m_tested,
        "total_pairs": len(mat_df),
        "significant_bh_count": int(mat_df["significant_bh"].sum()) if not mat_df.empty else 0,
        "output_csv": str(out_csv),
        "tested_pairs": mat_df[mat_df["eligible_for_inference"]].to_dict(orient="records"),
    }


def _load_cds_coords_for_plasmids(
    df_selected: pd.DataFrame,
    faa_dir: Path,
) -> dict[str, tuple[tuple[float, ...], tuple[float, ...]]]:
    """Read CDS start and midpoint coordinates per plasmid cleanly from cached .faa or .gbk."""
    coords: dict[str, tuple[tuple[float, ...], tuple[float, ...]]] = {}
    for _, row in df_selected.iterrows():
        acc = str(row["plasmid_accession"])
        length_bp = int(row["length_bp"])
        faa_path = faa_dir / f"{acc}.faa"
        starts: list[float] = []
        mids: list[float] = []
        if faa_path.exists():
            with faa_path.open("r", encoding="utf-8") as fh:
                for line in fh:
                    if not line.startswith(">"):
                        continue
                    parts = line[1:].strip().split("|")
                    if len(parts) < 5:
                        continue
                    m = _FAA_COORD_RE.match(parts[3])
                    if not m:
                        continue
                    s_bp = int(m.group(1))
                    e_bp = int(m.group(2))
                    spans = parts[4].endswith("=1") or (e_bp < s_bp)
                    starts.append(float(s_bp))
                    mids.append(
                        circular_interval_midpoint(s_bp, e_bp, length_bp, spans_origin=spans)
                    )
        else:
            gbk_raw = str(row.get("gbk_path", "") or "")
            if gbk_raw:
                gbk_path = resolve_path(gbk_raw)
                if gbk_path.exists():
                    _, cds_recs, _, _ = extract_cds_from_genbank(
                        gbk_path, expected_accession=acc, expected_length_bp=length_bp
                    )
                    for c in cds_recs:
                        starts.append(float(c.start_bp))
                        mids.append(float(c.midpoint_bp))
        coords[acc] = (tuple(starts), tuple(mids))
    return coords


def _to_circular_interval(row: pd.Series, length_bp: int) -> CircularInterval:
    """Convert a row from `gene_hits.csv` into a normalized `CircularInterval`."""
    s_bp = max(0, min(length_bp - 1, int(row["start_bp"])))
    e_bp = max(0, min(length_bp, int(row["end_bp"])))
    spans = bool(row.get("spans_origin", False)) or (e_bp < s_bp)
    g_len = (length_bp - s_bp) + e_bp if spans else max(1, e_bp - s_bp)
    mid = circular_interval_midpoint(s_bp, e_bp, length_bp, spans_origin=spans)
    return CircularInterval(
        start_bp=s_bp,
        end_bp=e_bp,
        spans_origin=spans,
        length_bp=max(1, min(length_bp, g_len)),
        midpoint_bp=mid,
        member_labels=(str(row["gene_symbol"]),),
    )


def _prepare_h4_locus_specs(
    plasmid_df: pd.DataFrame,
    hits_ann: pd.DataFrame,
    cds_coords: dict[str, tuple[tuple[float, ...], tuple[float, ...]]],
    locus_collapse_kb: float,
    out_csv: Path,
) -> tuple[list[DualPlasmidSpec], list[DualPlasmidSpec], pd.DataFrame]:
    """Build locus-collapsed dual-carrier specs for midpoint & edge-to-edge H4 tests."""
    dual_df = plasmid_df[plasmid_df["has_dual_primary"] == 1].copy()
    mid_specs: list[DualPlasmidSpec] = []
    edge_specs: list[DualPlasmidSpec] = []
    dist_rows: list[dict[str, Any]] = []

    for _, prow in dual_df.iterrows():
        acc = str(prow["plasmid_accession"])
        length_bp = int(prow["length_bp"])
        sub = hits_ann[hits_ann["plasmid_accession"] == acc]
        mrg_raw = [
            _to_circular_interval(r, length_bp)
            for _, r in sub[sub["gene_class"] == "MRG"].iterrows()
        ]
        arg_raw = [
            _to_circular_interval(r, length_bp) for _, r in sub[sub["is_primary_arg"]].iterrows()
        ]
        if not mrg_raw or not arg_raw:
            continue

        mrg_loci = collapse_circular_loci(mrg_raw, length_bp, collapse_window_kb=locus_collapse_kb)
        arg_loci = collapse_circular_loci(arg_raw, length_bp, collapse_window_kb=locus_collapse_kb)

        pair_mids: list[float] = []
        pair_edges: list[float] = []
        closest_pair = ("", "")
        best_mid = float("inf")
        best_edge = float("inf")

        for ml in mrg_loci:
            for al in arg_loci:
                dm = circular_midpoint_distance_kb(ml.midpoint_bp, al.midpoint_bp, length_bp)
                de = circular_edge_distance_kb(
                    ml.start_bp,
                    ml.end_bp,
                    al.start_bp,
                    al.end_bp,
                    length_bp,
                    spans_a=ml.spans_origin,
                    spans_b=al.spans_origin,
                )
                pair_mids.append(dm)
                pair_edges.append(de)
                if dm < best_mid:
                    best_mid = dm
                    closest_pair = (",".join(ml.member_labels), ",".join(al.member_labels))
                if de < best_edge:
                    best_edge = de

        starts_tp, mids_tp = cds_coords.get(acc, ((), ()))
        # Ensure at least enough anchors for rare edge cases without crashing
        if len(starts_tp) < len(mrg_loci) + len(arg_loci):
            starts_tp = tuple(float(iv.start_bp) for iv in [*mrg_loci, *arg_loci])
            mids_tp = tuple(float(iv.midpoint_bp) for iv in [*mrg_loci, *arg_loci])

        m_lens = tuple(iv.length_bp for iv in mrg_loci)
        a_lens = tuple(iv.length_bp for iv in arg_loci)
        mid_specs.append(
            DualPlasmidSpec(
                plasmid_id=acc,
                length_bp=length_bp,
                mrg_lengths_bp=m_lens,
                arg_lengths_bp=a_lens,
                obs_min_dist_kb=best_mid,
                cds_midpoints_bp=mids_tp,
                cds_starts_bp=starts_tp,
            )
        )
        edge_specs.append(
            DualPlasmidSpec(
                plasmid_id=acc,
                length_bp=length_bp,
                mrg_lengths_bp=m_lens,
                arg_lengths_bp=a_lens,
                obs_min_dist_kb=best_edge,
                cds_midpoints_bp=mids_tp,
                cds_starts_bp=starts_tp,
            )
        )
        dist_rows.append(
            {
                "plasmid_accession": acc,
                "isolation_group": str(prow["isolation_group"]),
                "host_family": str(prow["host_family"]),
                "country": str(prow["country"]),
                "length_bp": length_bp,
                "mob_primary_cluster_id": str(prow["mob_primary_cluster_id"]),
                "tn21_tn402_like_backbone": bool(prow["tn21_tn402_like_backbone"]),
                "has_inti1": bool(prow["has_inti1"]),
                "n_mrg_genes": len(mrg_raw),
                "n_arg_genes": len(arg_raw),
                "n_mrg_loci_5kb": len(mrg_loci),
                "n_arg_loci_5kb": len(arg_loci),
                "min_midpoint_dist_kb": round(best_mid, 4),
                "min_edge_dist_kb": round(best_edge, 4),
                "within_10kb_midpoint": bool(best_mid < 10.0),
                "within_10kb_edge": bool(best_edge < 10.0),
                "closest_mrg_locus": closest_pair[0],
                "closest_arg_locus": closest_pair[1],
            }
        )

    dist_df = pd.DataFrame(dist_rows)
    dist_df.to_csv(out_csv, index=False)
    return mid_specs, edge_specs, dist_df


def _run_h4_suite(
    mid_specs: list[DualPlasmidSpec],
    edge_specs: list[DualPlasmidSpec],
    dist_df: pd.DataFrame,
    n_perm: int,
    seed: int,
    window_kb: float,
) -> dict[str, Any]:
    """Run primary locus-collapsed H4 permutations + pre-specified Tn21/edge/group sensitivities."""
    null1_mid: PermutationNullSummary = run_circular_proximity_permutations(
        mid_specs,
        n_permutations=n_perm,
        seed=seed,
        window_kb=window_kb,
        null_model="uniform_nonoverlapping",
        distance_mode="midpoint",
    )
    null2_mid: PermutationNullSummary = run_circular_proximity_permutations(
        mid_specs,
        n_permutations=n_perm,
        seed=seed + 1,
        window_kb=window_kb,
        null_model="cds_start_placement",
        distance_mode="midpoint",
    )
    null1_edge: PermutationNullSummary = run_circular_proximity_permutations(
        edge_specs,
        n_permutations=n_perm,
        seed=seed + 2,
        window_kb=window_kb,
        null_model="uniform_nonoverlapping",
        distance_mode="edge",
    )
    null2_edge: PermutationNullSummary = run_circular_proximity_permutations(
        edge_specs,
        n_permutations=n_perm,
        seed=seed + 3,
        window_kb=window_kb,
        null_model="cds_start_placement",
        distance_mode="edge",
    )

    spec_by_id = {s.plasmid_id: s for s in mid_specs}
    # Sensitivity (i): collapse Tn21/Tn402-like dual carriers to 1 per mob_primary_cluster_id
    tn21_collapsed_ids: list[str] = []
    if not dist_df.empty:
        non_tn21 = dist_df[~dist_df["tn21_tn402_like_backbone"]]["plasmid_accession"].tolist()
        tn21_df = dist_df[dist_df["tn21_tn402_like_backbone"]].sort_values("plasmid_accession")
        tn21_reps = (
            tn21_df.drop_duplicates(subset=["mob_primary_cluster_id"], keep="first")[
                "plasmid_accession"
            ].tolist()
            if not tn21_df.empty
            else []
        )
        tn21_collapsed_ids = sorted(non_tn21 + tn21_reps)
    tn21_collapsed_specs = [spec_by_id[acc] for acc in tn21_collapsed_ids if acc in spec_by_id]

    tn21_excl_ids = (
        dist_df.loc[~dist_df["tn21_tn402_like_backbone"], "plasmid_accession"].tolist()
        if not dist_df.empty
        else []
    )
    tn21_excl_specs = [spec_by_id[acc] for acc in tn21_excl_ids if acc in spec_by_id]

    tn21_collapsed_null1 = run_circular_proximity_permutations(
        tn21_collapsed_specs,
        n_permutations=n_perm,
        seed=seed + 4,
        window_kb=window_kb,
        null_model="uniform_nonoverlapping",
        distance_mode="midpoint",
    )
    tn21_collapsed_null2 = run_circular_proximity_permutations(
        tn21_collapsed_specs,
        n_permutations=n_perm,
        seed=seed + 5,
        window_kb=window_kb,
        null_model="cds_start_placement",
        distance_mode="midpoint",
    )
    tn21_excluded_null1 = run_circular_proximity_permutations(
        tn21_excl_specs,
        n_permutations=n_perm,
        seed=seed + 6,
        window_kb=window_kb,
        null_model="uniform_nonoverlapping",
        distance_mode="midpoint",
    )
    tn21_excluded_null2 = run_circular_proximity_permutations(
        tn21_excl_specs,
        n_permutations=n_perm,
        seed=seed + 7,
        window_kb=window_kb,
        null_model="cds_start_placement",
        distance_mode="midpoint",
    )

    grp_a_ids = (
        set(
            dist_df.loc[
                dist_df["isolation_group"] == "Group_A_Polluted_Aquatic_Wastewater",
                "plasmid_accession",
            ]
        )
        if not dist_df.empty
        else set()
    )
    grp_b_ids = (
        set(dist_df.loc[dist_df["isolation_group"] == "Group_B_Baseline", "plasmid_accession"])
        if not dist_df.empty
        else set()
    )
    grp_a_null1 = run_circular_proximity_permutations(
        [spec_by_id[a] for a in grp_a_ids if a in spec_by_id],
        n_permutations=n_perm,
        seed=seed + 8,
        window_kb=window_kb,
        null_model="uniform_nonoverlapping",
        distance_mode="midpoint",
    )
    grp_b_null1 = run_circular_proximity_permutations(
        [spec_by_id[b] for b in grp_b_ids if b in spec_by_id],
        n_permutations=n_perm,
        seed=seed + 9,
        window_kb=window_kb,
        null_model="uniform_nonoverlapping",
        distance_mode="midpoint",
    )

    mwu_res: dict[str, Any] = {"status": "insufficient_dual_carriers"}
    if not dist_df.empty and len(grp_a_ids) > 0 and len(grp_b_ids) > 0:
        da = dist_df.loc[
            dist_df["plasmid_accession"].isin(grp_a_ids), "min_midpoint_dist_kb"
        ].to_numpy()
        db = dist_df.loc[
            dist_df["plasmid_accession"].isin(grp_b_ids), "min_midpoint_dist_kb"
        ].to_numpy()
        u_res = stats.mannwhitneyu(da, db, alternative="two-sided")
        mwu_res = {
            "status": "ok",
            "n_group_a": len(da),
            "n_group_b": len(db),
            "median_group_a_kb": round(float(np.median(da)), 4),
            "median_group_b_kb": round(float(np.median(db)), 4),
            "mannwhitney_u": float(u_res.statistic),
            "pvalue_two_sided": float(u_res.pvalue),
        }

    return {
        "n_dual_carriers": len(mid_specs),
        "total_mrg_loci_collapsed": (
            int(dist_df["n_mrg_loci_5kb"].sum()) if not dist_df.empty else 0
        ),
        "total_arg_loci_collapsed": (
            int(dist_df["n_arg_loci_5kb"].sum()) if not dist_df.empty else 0
        ),
        "total_mrg_genes_raw": int(dist_df["n_mrg_genes"].sum()) if not dist_df.empty else 0,
        "total_arg_genes_raw": int(dist_df["n_arg_genes"].sum()) if not dist_df.empty else 0,
        "primary_midpoint_null1_uniform": asdict(null1_mid),
        "primary_midpoint_null2_cds_start": asdict(null2_mid),
        "sensitivity_edge_to_edge_null1": asdict(null1_edge),
        "sensitivity_edge_to_edge_null2": asdict(null2_edge),
        "sensitivity_tn21_collapsed_per_cluster_null1": asdict(tn21_collapsed_null1),
        "sensitivity_tn21_collapsed_per_cluster_null2": asdict(tn21_collapsed_null2),
        "sensitivity_tn21_excluded_null1": asdict(tn21_excluded_null1),
        "sensitivity_tn21_excluded_null2": asdict(tn21_excluded_null2),
        "subgroup_group_a_null1": asdict(grp_a_null1),
        "subgroup_group_b_null1": asdict(grp_b_null1),
        "group_a_vs_b_distance_mannwhitney": mwu_res,
    }


def _quick_firth_or_p(
    df: pd.DataFrame,
    arg_col: str = "has_arg_primary",
    use_size_bin: bool = False,
) -> tuple[float | None, float | None, float | None, float | None]:
    """Run fast Python Firth model to obtain adjusted ARG OR, 95% CI, and PLR p-value."""
    if df.empty or df["has_mrg"].nunique() < 2 or df[arg_col].nunique() < 2:
        return None, None, None, None
    x_mat, y_vec, names = _build_design_matrix(
        df, arg_col=arg_col, include_interaction=False, use_size_bin=use_size_bin
    )
    res = fit_firth_logistic(x_mat, y_vec, names, compute_profile_ci=True)
    t = res.terms.get("ARG")
    if t is None:
        return None, None, None, None
    return t.odds_ratio, t.ci_low_or, t.ci_high_or, t.pvalue_plr


def _sensitivity_row(
    category: str,
    analysis: str,
    df: pd.DataFrame,
    arg_col: str = "has_arg_primary",
    use_size_bin: bool = False,
    run_firth: bool = True,
) -> dict[str, Any]:
    """Compute standardized row for `results/sensitivity.csv`."""
    f_all = _fisher_dict(df, "has_mrg", arg_col, analysis)
    adj_or: float | None = None
    adj_lo: float | None = None
    adj_hi: float | None = None
    adj_p: float | None = None
    if run_firth and not df.empty:
        adj_or, adj_lo, adj_hi, adj_p = _quick_firth_or_p(
            df, arg_col=arg_col, use_size_bin=use_size_bin
        )

    return {
        "category": category,
        "analysis": analysis,
        "n_plasmids": len(df),
        "n_mrg": int(df["has_mrg"].sum()) if not df.empty else 0,
        "n_arg": int(df[arg_col].sum()) if not df.empty else 0,
        "fisher_or_exact": f_all.get("odds_ratio_exact"),
        "fisher_or_display": f_all.get("odds_ratio_display"),
        "fisher_ci_low": f_all.get("ci_low_display"),
        "fisher_ci_high": f_all.get("ci_high_display"),
        "fisher_pvalue": f_all.get("pvalue"),
        "firth_adj_or": adj_or,
        "firth_adj_ci_low": adj_lo,
        "firth_adj_ci_high": adj_hi,
        "firth_adj_pvalue_plr": adj_p,
        "primary_inference_p": adj_p if adj_p is not None else f_all.get("pvalue"),
    }


def _reconstruct_threshold_df(
    base_df: pd.DataFrame,
    ctx_df: pd.DataFrame,
    raw_blastx_tsv: Path,
    selected_df: pd.DataFrame,
    cfg: dict[str, Any],
    id_min: float,
    cov_min: float,
) -> pd.DataFrame:
    """Re-filter raw DIAMOND 70/50 sweep at an alternative identity/coverage threshold pair."""
    lengths = dict(
        zip(
            selected_df["plasmid_accession"].astype(str),
            selected_df["length_bp"].astype(int),
            strict=True,
        )
    )
    parsed = parse_diamond_blastx_circular(
        raw_blastx_tsv,
        plasmid_lengths=lengths,
        identity_min_pct=id_min,
        cov_min_pct=cov_min,
        evalue_max=float(cfg["screening"]["evalue_max"]),
    )
    dedup = deduplicate_circular_loci(
        parsed, overlap_frac=float(cfg["screening"]["locus_overlap_dedup_frac"])
    )
    if dedup.empty:
        out = base_df.copy()
        out["has_mrg"] = 0
        out["has_arg_primary"] = 0
        return out
    ann_tmp = dedup.copy()
    parts = ann_tmp["sseqid"].astype(str).str.split("|")
    ann_tmp["gene_class"] = parts.str[0]
    ann_tmp["gene_symbol"] = parts.str[2]
    ann_tmp["metal_or_drug_class"] = parts.str[3]
    ann_tmp["plasmid_length_bp"] = ann_tmp["plasmid_accession"].map(lengths)
    classified = _classify_arg_and_metal(ann_tmp, ctx_df, cfg)
    return _build_plasmid_table(selected_df, ctx_df, classified, cfg)


def _run_bootstraps(
    plasmid_df: pd.DataFrame,
    dist_df: pd.DataFrame,
    n_boot: int,
    seed: int,
) -> dict[str, Any]:
    """Run seeded nonparametric bootstraps (`n_bootstrap = 2,000`) for key effect estimates."""
    if plasmid_df.empty or n_boot <= 0:
        return {"status": "skipped", "n_bootstrap": n_boot}

    rng = np.random.default_rng(np.random.PCG64(seed + 100))

    def _boot_or(sub: pd.DataFrame, y_c: str, x_c: str) -> dict[str, float] | None:
        if sub.empty:
            return None
        y_a = sub[y_c].to_numpy(dtype=int)
        x_a = sub[x_c].to_numpy(dtype=int)
        n = len(sub)
        vals: list[float] = []
        for _ in range(n_boot):
            idx = rng.integers(0, n, size=n)
            yb, xb = y_a[idx], x_a[idx]
            a = int(np.sum((xb == 1) & (yb == 1)))
            b = int(np.sum((xb == 1) & (yb == 0)))
            c = int(np.sum((xb == 0) & (yb == 1)))
            d = int(np.sum((xb == 0) & (yb == 0)))
            vals.append(math.log(((a + 0.5) * (d + 0.5)) / ((b + 0.5) * (c + 0.5))))
        arr = np.exp(np.asarray(vals, dtype=np.float64))
        return {
            "median_boot": round(float(np.median(arr)), 4),
            "ci95_low": round(float(np.percentile(arr, 2.5)), 4),
            "ci95_high": round(float(np.percentile(arr, 97.5)), 4),
        }

    # Case bootstrap for adjusted Firth ARG OR using fast no-profile solve
    x_mat, y_vec, names = _build_design_matrix(
        plasmid_df, arg_col="has_arg_primary", include_interaction=False
    )
    arg_idx = names.index("ARG")
    adj_ors: list[float] = []
    n_tot = len(plasmid_df)
    for _ in range(n_boot):
        idx = rng.integers(0, n_tot, size=n_tot)
        xb = x_mat[idx]
        yb = y_vec[idx]
        if yb.sum() == 0 or yb.sum() == n_tot or np.std(xb[:, arg_idx]) == 0.0:
            continue
        f_b = fit_firth_logistic(xb, yb, names, compute_profile_ci=False)
        if "ARG" in f_b.terms:
            adj_ors.append(f_b.terms["ARG"].odds_ratio)

    dist_boot: dict[str, Any] = {"status": "insufficient_dual_carriers"}
    if not dist_df.empty:
        da = dist_df.loc[
            dist_df["isolation_group"] == "Group_A_Polluted_Aquatic_Wastewater",
            "min_midpoint_dist_kb",
        ].to_numpy(dtype=np.float64)
        db = dist_df.loc[
            dist_df["isolation_group"] == "Group_B_Baseline",
            "min_midpoint_dist_kb",
        ].to_numpy(dtype=np.float64)
        all_d = dist_df["min_midpoint_dist_kb"].to_numpy(dtype=np.float64)
        all_meds = [
            float(np.median(all_d[rng.integers(0, len(all_d), len(all_d))])) for _ in range(n_boot)
        ]
        diffs: list[float] = []
        if len(da) > 0 and len(db) > 0:
            for _ in range(n_boot):
                ba = da[rng.integers(0, len(da), len(da))]
                bb = db[rng.integers(0, len(db), len(db))]
                diffs.append(float(np.median(ba) - np.median(bb)))
        dist_boot = {
            "status": "ok",
            "all_dual_median_kb_ci95": [
                round(float(np.percentile(all_meds, 2.5)), 4),
                round(float(np.percentile(all_meds, 97.5)), 4),
            ],
            "group_a_minus_b_median_kb_ci95": (
                [
                    round(float(np.percentile(diffs, 2.5)), 4),
                    round(float(np.percentile(diffs, 97.5)), 4),
                ]
                if diffs
                else None
            ),
        }

    return {
        "status": "ok",
        "n_bootstrap": n_boot,
        "or_mrg_arg_all": _boot_or(plasmid_df, "has_mrg", "has_arg_primary"),
        "or_mrg_arg_group_a": _boot_or(
            plasmid_df[plasmid_df["group_is_A"] == 1], "has_mrg", "has_arg_primary"
        ),
        "or_mrg_arg_group_b": _boot_or(
            plasmid_df[plasmid_df["group_is_A"] == 0], "has_mrg", "has_arg_primary"
        ),
        "or_h3b_inti1_nonintegron_dual": _boot_or(plasmid_df, "has_dual_non_integron", "has_inti1"),
        "adjusted_firth_arg_or": (
            {
                "n_valid_bootstraps": len(adj_ors),
                "median_boot": round(float(np.median(adj_ors)), 4),
                "ci95_low": round(float(np.percentile(adj_ors, 2.5)), 4),
                "ci95_high": round(float(np.percentile(adj_ors, 97.5)), 4),
            }
            if adj_ors
            else None
        ),
        "circular_distance_bootstrap": dist_boot,
    }


def _run_sensitivity_suite(
    plasmid_df: pd.DataFrame,
    selected_df: pd.DataFrame,
    ctx_df: pd.DataFrame,
    blastp_csv: Path,
    raw_blastx_tsv: Path,
    supp_zero_csv: Path,
    excl_integrity_csv: Path,
    cfg: dict[str, Any],
    out_csv: Path,
) -> dict[str, Any]:
    """Run all pre-registered sensitivity checks and save `results/sensitivity.csv`."""
    stat_cfg = cfg["statistics"]
    scr_cfg = cfg["screening"]
    seed = int(cfg["project"]["random_seed"])
    alpha = float(stat_cfg["alpha"])
    rows: list[dict[str, Any]] = []

    rows.append(_sensitivity_row("reference", "primary_80id_70scov_excl_biocide", plasmid_df))
    rows.append(
        _sensitivity_row(
            "biocide_scope",
            "primary_80id_70scov_incl_biocide_qac",
            plasmid_df,
            arg_col="has_arg_incl_biocide",
        )
    )
    rows.append(
        _sensitivity_row("regression_spec", "firth_using_size_bin", plasmid_df, use_size_bin=True)
    )

    # Identity x coverage sensitivity grid parsed cleanly from raw 70/50 sweep
    if raw_blastx_tsv.exists() and not selected_df.empty:
        for id_v in scr_cfg.get("sensitivity_identities_pct", [70.0, 80.0, 90.0]):
            for cov_v in scr_cfg.get("sensitivity_qcovs_pct", [50.0, 70.0, 90.0]):
                df_grid = _reconstruct_threshold_df(
                    plasmid_df, ctx_df, raw_blastx_tsv, selected_df, cfg, float(id_v), float(cov_v)
                )
                rows.append(
                    _sensitivity_row(
                        "threshold_grid",
                        f"blastx_id{int(id_v)}_scov{int(cov_v)}_excl_biocide",
                        df_grid,
                    )
                )

    # Annotated CDS blastp sensitivity
    if blastp_csv.exists() and not selected_df.empty:
        bp_df = pd.read_csv(blastp_csv)
        if not bp_df.empty:
            bp_df["plasmid_length_bp"] = bp_df["plasmid_accession"].map(
                dict(
                    zip(
                        selected_df["plasmid_accession"].astype(str),
                        selected_df["length_bp"].astype(int),
                        strict=True,
                    )
                )
            )
            bp_df["midpoint_bp"] = 0.0
            bp_cls = _classify_arg_and_metal(bp_df, ctx_df, cfg)
            df_bp = _build_plasmid_table(selected_df, ctx_df, bp_cls, cfg)
            rows.append(_sensitivity_row("screen_mode", "blastp_annotated_cds_excl_biocide", df_bp))

    # Exclude intI1-carrying plasmids
    rows.append(
        _sensitivity_row(
            "integron_exclusion",
            "exclude_intI1_positive_plasmids",
            plasmid_df[plasmid_df["has_inti1"] == 0].copy(),
        )
    )

    # Exclude top-N largest Mash/MOB clusters
    top_n = int(stat_cfg.get("top_clusters_exclude_sensitivity", 5))
    top_clusters = (
        plasmid_df["mob_primary_cluster_id"].value_counts().head(top_n).index.tolist()
        if not plasmid_df.empty
        else []
    )
    rows.append(
        _sensitivity_row(
            "clonal_cluster_exclusion",
            f"exclude_top_{top_n}_mob_clusters",
            plasmid_df[~plasmid_df["mob_primary_cluster_id"].isin(top_clusters)].copy(),
        )
    )

    # Per-country cap (seeded cap at `per_country_cap_sensitivity`)
    cap = int(stat_cfg.get("per_country_cap_sensitivity", 30))
    if not plasmid_df.empty:
        rng_cap = np.random.default_rng(np.random.PCG64(seed + 77))
        kept_idx: list[int] = []
        for _, grp in plasmid_df.groupby("country", sort=True):
            idxs = grp.index.to_numpy()
            if len(idxs) > cap:
                chosen = rng_cap.choice(idxs, size=cap, replace=False)
                kept_idx.extend(int(i) for i in sorted(chosen))
            else:
                kept_idx.extend(int(i) for i in idxs)
        df_capped = plasmid_df.loc[sorted(kept_idx)].copy()
        rows.append(_sensitivity_row("geographic_cap", f"per_country_cap_{cap}", df_capped))

    # Leave-one-family-out jackknife
    for fam in sorted(plasmid_df["host_family"].dropna().unique().tolist()):
        sub_f = plasmid_df[plasmid_df["host_family"] != fam].copy()
        rows.append(_sensitivity_row("leave_one_family_out", f"drop_family_{fam}", sub_f))

    # Leave-one-country-out jackknife (countries with >= 10 plasmids to avoid trivial 1-row flips)
    country_counts = plasmid_df["country"].value_counts()
    for ctry in sorted(country_counts[country_counts >= 10].index.tolist()):
        sub_c = plasmid_df[plasmid_df["country"] != ctry].copy()
        rows.append(_sensitivity_row("leave_one_country_out", f"drop_country_{ctry}", sub_c))

    # Supplementary zero-CDS check note (kept out of main cohort; added strictly as sensitivity row)
    if supp_zero_csv.exists() and excl_integrity_csv.exists():
        z_excl = pd.read_csv(excl_integrity_csv)
        z_hits = pd.read_csv(supp_zero_csv)
        excl_dc = {str(x).upper() for x in stat_cfg.get("excluded_biocide_drug_classes", [])}
        excl_pref = tuple(
            str(x).lower() for x in stat_cfg.get("excluded_biocide_symbol_prefixes", [])
        )
        if not z_excl.empty and not z_hits.empty:
            z_is_bio = z_hits["metal_or_drug_class"].astype(str).str.upper().isin(excl_dc) | (
                z_hits["gene_symbol"].astype(str).str.lower().str.startswith(excl_pref)
            )
            z_arg_accs = set(
                z_hits.loc[
                    (z_hits["gene_class"] == "ARG") & (~z_is_bio), "plasmid_accession"
                ].astype(str)
            )
            z_mrg_accs = set(
                z_hits.loc[z_hits["gene_class"] == "MRG", "plasmid_accession"].astype(str)
            )
            z_add = pd.DataFrame(
                {
                    "plasmid_accession": z_excl["plasmid_accession"].astype(str),
                    "has_mrg": z_excl["plasmid_accession"].astype(str).isin(z_mrg_accs).astype(int),
                    "has_arg_primary": z_excl["plasmid_accession"]
                    .astype(str)
                    .isin(z_arg_accs)
                    .astype(int),
                }
            )
            comb_z = pd.concat(
                [plasmid_df[["plasmid_accession", "has_mrg", "has_arg_primary"]], z_add],
                ignore_index=True,
            )
            rows.append(
                _sensitivity_row(
                    "zero_cds_supplementary",
                    "main_plus_19_pyrodigal_zero_cds",
                    comb_z,
                    run_firth=False,
                )
            )

    sens_df = pd.DataFrame(rows)
    if not sens_df.empty:
        q_s, sig_s = apply_bh_fdr(sens_df["primary_inference_p"].to_numpy(dtype=float), alpha=alpha)
        sens_df["qvalue_bh"] = q_s
        sens_df["significant_bh"] = sig_s
    sens_df.to_csv(out_csv, index=False)
    m_sens = (
        int(np.sum(np.isfinite(sens_df["primary_inference_p"].to_numpy(dtype=float))))
        if not sens_df.empty
        else 0
    )
    return {"status": "ok", "m_sensitivity": m_sens, "output_csv": str(out_csv)}


def _build_phase3_report(stats_payload: dict[str, Any]) -> str:
    """Render concise Markdown report for Phase 3 results (all values strictly from outputs)."""
    lines: list[str] = [
        "# Phase 3 Statistical Report: Co-Selection, Multivariable Control, H4 Proximity, & Sensitivities",
        "",
        f"- **Generated (UTC)**: {stats_payload.get('generated_utc', '')}",
        f"- **Cohort size**: `n = {stats_payload.get('n_plasmids', 0)}`",
        "",
        "## 1. Primary Confirmatory Family (Holm-Bonferroni, Pre-Registered)",
        "",
        "| Hypothesis | Test Description | n | Effect Size | Raw p | Holm p (m=4) |",
        "|---|---|---:|---|---:|---:|",
    ]
    for row in stats_payload.get("multiplicity", {}).get("primary_holm_m4", {}).get("tests", []):
        p_raw = f"{row['raw_pvalue']:.4g}" if row.get("raw_pvalue") is not None else "NA"
        p_h = f"{row['holm_pvalue']:.4g}" if row.get("holm_pvalue") is not None else "NA"
        lines.append(
            f"| {row['id']} | {row['description']} | {row.get('n', '')} | {row.get('effect', '')} | {p_raw} | {p_h} |"
        )
    lines.append("")
    lines.append("## 2. Pairwise Collapsed-Metal x Primary-ARG Matrix (BH-FDR, Exploratory)")
    lines.append("")
    mat = stats_payload.get("metal_arg_matrix", {})
    lines.append(
        f"- Eligible pairs (`>=5` carriers in both classes, expected `>=1`): `m = {mat.get('m_tested', 0)}` / `{mat.get('total_pairs', 0)}` total pairs; BH-significant (`q < 0.05`): `{mat.get('significant_bh_count', 0)}`"
    )
    lines.append("")
    return "\n".join(lines)


def run_phase3_coselection(config_path: Path) -> dict[str, Any]:
    """Execute complete Phase 3 pre-registered co-selection statistical suite."""
    cfg = load_config(config_path)
    paths_cfg = cfg["paths"]
    stat_cfg = cfg["statistics"]
    seed = int(cfg["project"]["random_seed"])
    alpha = float(stat_cfg["alpha"])

    meta_dir = resolve_path(paths_cfg["data_metadata"])
    results_dir = resolve_path(paths_cfg["results"])
    faa_dir = resolve_path(paths_cfg["data_raw_faa"])
    results_dir.mkdir(parents=True, exist_ok=True)

    selected_csv = meta_dir / "plasmids_selected.csv"
    hits_csv = results_dir / "gene_hits.csv"
    ctx_csv = results_dir / "plasmid_context.csv"
    blastp_csv = results_dir / "gene_hits_blastp_cds.csv"
    raw_blastx_tsv = results_dir / "diamond_blastx_raw_70_50.tsv"
    supp_zero_csv = results_dir / "supplementary_zero_cds_hits.csv"
    excl_integrity_csv = meta_dir / "excluded_integrity.csv"

    selected_df = pd.read_csv(selected_csv) if selected_csv.exists() else pd.DataFrame()
    hits_df = pd.read_csv(hits_csv) if hits_csv.exists() else pd.DataFrame()
    ctx_df = pd.read_csv(ctx_csv) if ctx_csv.exists() else pd.DataFrame()

    stats_out = results_dir / "coselection_stats.json"
    sens_out = results_dir / "sensitivity.csv"
    mat_out = results_dir / "metal_arg_matrix.csv"
    h4_out = results_dir / "h4_dual_carrier_distances.csv"
    report_out = results_dir / "phase3_report.md"

    if selected_df.empty:
        empty_payload: dict[str, Any] = {
            "generated_utc": utc_now_iso(),
            "status": "no_plasmids",
            "n_plasmids": 0,
        }
        stats_out.write_text(json.dumps(empty_payload, indent=2) + "\n", encoding="utf-8")
        pd.DataFrame().to_csv(sens_out, index=False)
        pd.DataFrame().to_csv(mat_out, index=False)
        pd.DataFrame().to_csv(h4_out, index=False)
        report_out.write_text("# Phase 3 Report: Empty input cohort (n=0)\n", encoding="utf-8")
        return empty_payload

    hits_ann = _classify_arg_and_metal(hits_df, ctx_df, cfg)
    plasmid_df = _build_plasmid_table(selected_df, ctx_df, hits_ann, cfg)

    # 1. Contingency tables (Fisher exact + Haldane display fallback when cell=0)
    fisher_tests = {
        "h1_mrg_vs_primary_arg_all": _fisher_dict(
            plasmid_df, "has_mrg", "has_arg_primary", "MRG vs Primary ARG (All)"
        ),
        "h1_mrg_vs_primary_arg_group_a": _fisher_dict(
            plasmid_df[plasmid_df["group_is_A"] == 1],
            "has_mrg",
            "has_arg_primary",
            "MRG vs Primary ARG (Group A: Wastewater-associated)",
        ),
        "h1_mrg_vs_primary_arg_group_b": _fisher_dict(
            plasmid_df[plasmid_df["group_is_A"] == 0],
            "has_mrg",
            "has_arg_primary",
            "MRG vs Primary ARG (Group B: Baseline)",
        ),
        "sensitivity_mrg_vs_arg_incl_biocide_all": _fisher_dict(
            plasmid_df, "has_mrg", "has_arg_incl_biocide", "MRG vs Any ARG incl. qac/biocide (All)"
        ),
        "sensitivity_mrg_vs_arg_incl_biocide_group_a": _fisher_dict(
            plasmid_df[plasmid_df["group_is_A"] == 1],
            "has_mrg",
            "has_arg_incl_biocide",
            "MRG vs Any ARG incl. qac/biocide (Group A)",
        ),
        "sensitivity_mrg_vs_arg_incl_biocide_group_b": _fisher_dict(
            plasmid_df[plasmid_df["group_is_A"] == 0],
            "has_mrg",
            "has_arg_incl_biocide",
            "MRG vs Any ARG incl. qac/biocide (Group B)",
        ),
        "h3b_inti1_vs_dual_non_integron_all": _fisher_dict(
            plasmid_df,
            "has_dual_non_integron",
            "has_inti1",
            "H3b: intI1 vs Dual (MRG + non-integron ARG) [All, Primary]",
        ),
        "h3a_inti1_vs_dual_primary_arg_partly_circular_all": _fisher_dict(
            plasmid_df,
            "has_dual_primary",
            "has_inti1",
            "H3a: intI1 vs Dual (MRG + primary ARG) [All, Partly Circular]",
        ),
        "h3b_inti1_vs_dual_non_integron_group_a": _fisher_dict(
            plasmid_df[plasmid_df["group_is_A"] == 1],
            "has_dual_non_integron",
            "has_inti1",
            "H3b: intI1 vs Dual non-integron ARG (Group A)",
        ),
        "h3b_inti1_vs_dual_non_integron_group_b": _fisher_dict(
            plasmid_df[plasmid_df["group_is_A"] == 0],
            "has_dual_non_integron",
            "has_inti1",
            "H3b: intI1 vs Dual non-integron ARG (Group B)",
        ),
    }

    # 2. Cochran-Mantel-Haenszel & Breslow-Day stratification
    cmh_tests = {
        "by_host_family": asdict(
            cmh_stratified_test(
                plasmid_df["has_mrg"].to_numpy(dtype=int),
                plasmid_df["has_arg_primary"].to_numpy(dtype=int),
                plasmid_df["host_family"].astype(str).tolist(),
            )
        ),
        "by_host_family_x_size_bin": asdict(
            cmh_stratified_test(
                plasmid_df["has_mrg"].to_numpy(dtype=int),
                plasmid_df["has_arg_primary"].to_numpy(dtype=int),
                (
                    plasmid_df["host_family"].astype(str) + "|" + plasmid_df["size_bin"].astype(str)
                ).tolist(),
            )
        ),
        "by_host_family_x_region_x_year": asdict(
            cmh_stratified_test(
                plasmid_df["has_mrg"].to_numpy(dtype=int),
                plasmid_df["has_arg_primary"].to_numpy(dtype=int),
                (
                    plasmid_df["host_family"].astype(str)
                    + "|"
                    + plasmid_df["region_collapsed"].astype(str)
                    + "|"
                    + plasmid_df["year_bin"].astype(str)
                ).tolist(),
            )
        ),
    }

    # 3. Multivariable Firth regression (H1 additive + H2 interaction + core & size_bin checks)
    rscript_exe = resolve_tool("rscript", cfg)
    reg_h1 = _fit_regression_suite(
        plasmid_df, rscript_exe=rscript_exe, alpha=alpha, include_interaction=False
    )
    reg_h2 = _fit_regression_suite(
        plasmid_df, rscript_exe=rscript_exe, alpha=alpha, include_interaction=True
    )
    reg_incl_bio = _fit_regression_suite(
        plasmid_df,
        rscript_exe=rscript_exe,
        alpha=alpha,
        arg_col="has_arg_incl_biocide",
        include_interaction=True,
    )
    h2_int_term = reg_h2.get("terms", {}).get("ARG:group_is_A", {})
    h2_power = estimate_interaction_power(
        se_interaction=float(h2_int_term.get("se", float("nan"))),
        alpha=alpha,
        target_power=float(stat_cfg["power_target"]),
    )

    # 4. Metal x ARG matrix
    matrix_summary = _run_metal_arg_matrix(
        plasmid_df=plasmid_df,
        hits_ann=hits_ann,
        out_csv=mat_out,
        min_carriers=int(stat_cfg.get("matrix_min_carriers_per_class", 5)),
        min_expected=float(stat_cfg.get("min_expected_cell_for_inference", 1.0)),
        alpha=alpha,
    )

    # 5. H4 Circular Proximity (locus-collapsed <= 5 kb)
    cds_coords = _load_cds_coords_for_plasmids(selected_df, faa_dir=faa_dir)
    mid_specs, edge_specs, dist_df = _prepare_h4_locus_specs(
        plasmid_df=plasmid_df,
        hits_ann=hits_ann,
        cds_coords=cds_coords,
        locus_collapse_kb=float(stat_cfg.get("locus_collapse_window_kb", 5.0)),
        out_csv=h4_out,
    )
    h4_summary = _run_h4_suite(
        mid_specs=mid_specs,
        edge_specs=edge_specs,
        dist_df=dist_df,
        n_perm=int(stat_cfg.get("n_permutations", 10000)),
        seed=seed,
        window_kb=float(stat_cfg.get("linkage_window_kb", 10.0)),
    )

    # 6. Multiplicity Adjustment Families
    h1_t = reg_h1.get("terms", {}).get("ARG", {})
    h3b_f = fisher_tests["h3b_inti1_vs_dual_non_integron_all"]
    h3a_f = fisher_tests["h3a_inti1_vs_dual_primary_arg_partly_circular_all"]
    n1 = h4_summary["primary_midpoint_null1_uniform"]
    n2 = h4_summary["primary_midpoint_null2_cds_start"]
    e1 = h4_summary["sensitivity_edge_to_edge_null1"]
    e2 = h4_summary["sensitivity_edge_to_edge_null2"]
    t_col = h4_summary["sensitivity_tn21_collapsed_per_cluster_null1"]
    t_exc = h4_summary["sensitivity_tn21_excluded_null1"]

    primary_tests: list[dict[str, Any]] = [
        {
            "id": "H1",
            "description": "Adjusted ARG main effect on MRG (Firth multivariable regression)",
            "n": reg_h1.get("n", 0),
            "effect": (
                f"aOR={h1_t['odds_ratio']:.3f} (95% CI {h1_t['ci_low_or']:.3f}-{h1_t['ci_high_or']:.3f})"
                if h1_t
                else "NA"
            ),
            "raw_pvalue": h1_t.get("pvalue_plr") if h1_t else None,
        },
        {
            "id": "H2_exploratory",
            "description": "ARG x Group A interaction on MRG (Firth model, exploratory)",
            "n": reg_h2.get("n", 0),
            "effect": (
                f"ratio_OR={h2_int_term['odds_ratio']:.3f} (95% CI {h2_int_term['ci_low_or']:.3f}-{h2_int_term['ci_high_or']:.3f})"
                if h2_int_term
                else "NA"
            ),
            "raw_pvalue": h2_int_term.get("pvalue_plr") if h2_int_term else None,
        },
        {
            "id": "H3b",
            "description": "intI1 vs non-integron dual MRG+ARG carriage (Fisher exact)",
            "n": h3b_f.get("n", 0),
            "effect": (
                f"OR={h3b_f['odds_ratio_display']:.3f} (95% CI {h3b_f['ci_low_display']:.3f}-{h3b_f['ci_high_display']:.3f})"
                if h3b_f.get("status") == "ok"
                else "NA"
            ),
            "raw_pvalue": h3b_f.get("pvalue"),
        },
        {
            "id": "H4_median_null1",
            "description": "H4 locus-collapsed median min distance vs Null 1 (uniform non-overlapping)",
            "n": n1.get("n_plasmids", 0),
            "effect": (
                f"obs={n1['obs_median_min_d_kb']:.3f} kb vs null={n1['null_mean_median_d_kb']:.3f} kb (z={n1['z_score_median_d_kb']:.2f})"
                if n1.get("status") == "ok"
                else "NA"
            ),
            "raw_pvalue": n1.get("p_median_closer"),
        },
    ]
    p_m4 = np.array(
        [t["raw_pvalue"] if t["raw_pvalue"] is not None else float("nan") for t in primary_tests],
        dtype=float,
    )
    holm_m4, rej_m4 = apply_holm(p_m4, alpha=alpha)
    for idx_t, t_row in enumerate(primary_tests):
        t_row["holm_pvalue"] = float(holm_m4[idx_t]) if math.isfinite(holm_m4[idx_t]) else None
        t_row["significant_holm"] = bool(rej_m4[idx_t])

    # Also compute confirmatory-only Holm excluding exploratory H2 (m = 3)
    conf_m3_idx = [0, 2, 3]
    holm_m3, rej_m3 = apply_holm(p_m4[conf_m3_idx], alpha=alpha)
    confirmatory_m3: list[dict[str, Any]] = []
    for sub_i, orig_i in enumerate(conf_m3_idx):
        confirmatory_m3.append(
            {
                **{
                    k: v
                    for k, v in primary_tests[orig_i].items()
                    if k not in {"holm_pvalue", "significant_holm"}
                },
                "holm_pvalue_m3": float(holm_m3[sub_i]) if math.isfinite(holm_m3[sub_i]) else None,
                "significant_holm_m3": bool(rej_m3[sub_i]),
            }
        )

    # Secondary / Exploratory Family (BH-FDR)
    secondary_tests: list[dict[str, Any]] = [
        {
            "id": "H1_CMH_host_family",
            "description": "Cochran-Mantel-Haenszel MRG vs primary ARG stratified by host_family",
            "n": cmh_tests["by_host_family"]["n_obs_total"],
            "effect": f"CMH_OR={cmh_tests['by_host_family']['oddsratio_pooled']}",
            "raw_pvalue": cmh_tests["by_host_family"]["cmh_pvalue"],
        },
        {
            "id": "H1_cluster_robust_ARG",
            "description": "Cluster-robust GLM (mob_primary_cluster_id) adjusted ARG effect",
            "n": reg_h1.get("n", 0),
            "effect": (
                f"OR={reg_h1.get('cluster_robust_glm', {}).get('terms', {}).get('ARG', {}).get('odds_ratio')}"
            ),
            "raw_pvalue": reg_h1.get("cluster_robust_glm", {})
            .get("terms", {})
            .get("ARG", {})
            .get("pvalue_wald"),
        },
        {
            "id": "H3a_partly_circular",
            "description": "intI1 vs dual (MRG + primary ARG, flagged partly circular)",
            "n": h3a_f.get("n", 0),
            "effect": f"OR={h3a_f.get('odds_ratio_display')}",
            "raw_pvalue": h3a_f.get("pvalue"),
        },
        {
            "id": "H4_frac10kb_null1",
            "description": "H4 fraction <10 kb vs Null 1 (uniform non-overlapping)",
            "n": n1.get("n_plasmids", 0),
            "effect": f"obs={n1.get('obs_frac_lt_window')} vs null={n1.get('null_mean_frac_lt_window')}",
            "raw_pvalue": n1.get("p_frac_enriched"),
        },
        {
            "id": "H4_median_null2_cds_start",
            "description": "H4 median min distance vs Null 2 (CDS-start placement)",
            "n": n2.get("n_plasmids", 0),
            "effect": f"obs={n2.get('obs_median_min_d_kb')} vs null={n2.get('null_mean_median_d_kb')}",
            "raw_pvalue": n2.get("p_median_closer"),
        },
        {
            "id": "H4_frac10kb_null2_cds_start",
            "description": "H4 fraction <10 kb vs Null 2 (CDS-start placement)",
            "n": n2.get("n_plasmids", 0),
            "effect": f"obs={n2.get('obs_frac_lt_window')} vs null={n2.get('null_mean_frac_lt_window')}",
            "raw_pvalue": n2.get("p_frac_enriched"),
        },
        {
            "id": "H4_edge_median_null1",
            "description": "H4 edge-to-edge median min distance vs Null 1",
            "n": e1.get("n_plasmids", 0),
            "effect": f"obs={e1.get('obs_median_min_d_kb')} vs null={e1.get('null_mean_median_d_kb')}",
            "raw_pvalue": e1.get("p_median_closer"),
        },
        {
            "id": "H4_edge_median_null2",
            "description": "H4 edge-to-edge median min distance vs Null 2 (CDS-start)",
            "n": e2.get("n_plasmids", 0),
            "effect": f"obs={e2.get('obs_median_min_d_kb')} vs null={e2.get('null_mean_median_d_kb')}",
            "raw_pvalue": e2.get("p_median_closer"),
        },
        {
            "id": "H4_tn21_collapsed_null1",
            "description": "H4 median distance (Tn21 collapsed to 1/cluster) vs Null 1",
            "n": t_col.get("n_plasmids", 0),
            "effect": f"obs={t_col.get('obs_median_min_d_kb')} vs null={t_col.get('null_mean_median_d_kb')}",
            "raw_pvalue": t_col.get("p_median_closer"),
        },
        {
            "id": "H4_tn21_excluded_null1",
            "description": "H4 median distance (Tn21/Tn402-like excluded) vs Null 1",
            "n": t_exc.get("n_plasmids", 0),
            "effect": f"obs={t_exc.get('obs_median_min_d_kb')} vs null={t_exc.get('null_mean_median_d_kb')}",
            "raw_pvalue": t_exc.get("p_median_closer"),
        },
    ]
    p_sec = np.array(
        [t["raw_pvalue"] if t["raw_pvalue"] is not None else float("nan") for t in secondary_tests],
        dtype=float,
    )
    q_sec, rej_sec = apply_bh_fdr(p_sec, alpha=alpha)
    for idx_s, s_row in enumerate(secondary_tests):
        s_row["qvalue_bh"] = float(q_sec[idx_s]) if math.isfinite(q_sec[idx_s]) else None
        s_row["significant_bh"] = bool(rej_sec[idx_s])
    m_sec = int(np.sum(np.isfinite(p_sec)))

    # 7. Sensitivity suite + bootstraps
    sens_meta = _run_sensitivity_suite(
        plasmid_df=plasmid_df,
        selected_df=selected_df,
        ctx_df=ctx_df,
        blastp_csv=blastp_csv,
        raw_blastx_tsv=raw_blastx_tsv,
        supp_zero_csv=supp_zero_csv,
        excl_integrity_csv=excl_integrity_csv,
        cfg=cfg,
        out_csv=sens_out,
    )
    boot_summary = _run_bootstraps(
        plasmid_df=plasmid_df,
        dist_df=dist_df,
        n_boot=int(stat_cfg.get("n_bootstrap", 2000)),
        seed=seed,
    )

    counts_summary = {
        "n_total": len(plasmid_df),
        "primary_arg_plasmids_all": int(plasmid_df["has_arg_primary"].sum()),
        "primary_arg_plasmids_group_a": int(
            plasmid_df.loc[plasmid_df["group_is_A"] == 1, "has_arg_primary"].sum()
        ),
        "primary_arg_plasmids_group_b": int(
            plasmid_df.loc[plasmid_df["group_is_A"] == 0, "has_arg_primary"].sum()
        ),
        "non_integron_arg_plasmids_all": int(plasmid_df["has_arg_non_integron"].sum()),
        "dual_primary_arg_all": int(plasmid_df["has_dual_primary"].sum()),
        "dual_primary_arg_group_a": int(
            plasmid_df.loc[plasmid_df["group_is_A"] == 1, "has_dual_primary"].sum()
        ),
        "dual_primary_arg_group_b": int(
            plasmid_df.loc[plasmid_df["group_is_A"] == 0, "has_dual_primary"].sum()
        ),
        "dual_non_integron_arg_all": int(plasmid_df["has_dual_non_integron"].sum()),
        "dual_incl_biocide_all": int(plasmid_df["has_dual_incl_biocide"].sum()),
    }

    payload: dict[str, Any] = {
        "generated_utc": utc_now_iso(),
        "status": "ok",
        "n_plasmids": len(plasmid_df),
        "counts_after_biocide_and_integron_definitions": counts_summary,
        "fisher_tests": fisher_tests,
        "cmh_stratified_tests": cmh_tests,
        "regression_models": {
            "h1_additive_firth": reg_h1,
            "h2_interaction_firth_exploratory": reg_h2,
            "sensitivity_incl_biocide_firth": reg_incl_bio,
            "h2_interaction_power": h2_power,
        },
        "metal_arg_matrix": matrix_summary,
        "h4_circular_proximity": h4_summary,
        "multiplicity": {
            "primary_holm_m4": {
                "method": "holm",
                "m": int(np.sum(np.isfinite(p_m4))),
                "tests": primary_tests,
            },
            "confirmatory_holm_m3_no_h2": {
                "method": "holm",
                "m": int(np.sum(np.isfinite(p_m4[conf_m3_idx]))),
                "tests": confirmatory_m3,
            },
            "secondary_exploratory_bh": {"method": "fdr_bh", "m": m_sec, "tests": secondary_tests},
            "matrix_exploratory_bh": {"method": "fdr_bh", "m": matrix_summary["m_tested"]},
            "sensitivity_exploratory_bh": {"method": "fdr_bh", "m": sens_meta["m_sensitivity"]},
        },
        "bootstrap_ci": boot_summary,
        "sensitivity": sens_meta,
    }
    stats_out.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    report_out.write_text(_build_phase3_report(payload), encoding="utf-8")

    update_run_metadata(
        results_dir / "run_metadata.json",
        section="phase3_statistics",
        payload={
            "timestamp_utc": utc_now_iso(),
            "rscript_path": str(rscript_exe) if rscript_exe else None,
            "firth_primary_engine": reg_h1.get("primary_engine"),
            "firth_r_validation": reg_h1.get("r_logistf_validation"),
            "outputs": {
                "coselection_stats_json": str(stats_out),
                "coselection_stats_sha256": sha256_file(stats_out),
                "sensitivity_csv": str(sens_out),
                "sensitivity_sha256": sha256_file(sens_out),
                "metal_arg_matrix_csv": str(mat_out),
                "h4_dual_carrier_distances_csv": str(h4_out),
                "phase3_report_md": str(report_out),
            },
        },
    )
    logger.info("Phase 3 statistical pipeline complete (n=%d).", len(plasmid_df))
    return payload


def main() -> None:
    """CLI entrypoint for Phase 3 statistical testing."""
    parser = argparse.ArgumentParser(
        description="Run pre-registered Phase 3 plasmid co-selection statistical suite."
    )
    parser.add_argument("--config", type=Path, default=Path("config/config.yaml"))
    args = parser.parse_args()
    run_phase3_coselection(args.config)


if __name__ == "__main__":
    main()
