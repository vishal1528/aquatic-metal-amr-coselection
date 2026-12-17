"""Data preparation and summary loaders for Phase 5 publication and supplement figures.

Every loader reads strictly from artifacts inside ``results/`` (CSVs, JSONs, and
Newick tree files) with zero hardcoded study counts or statistical numbers.
"""

from __future__ import annotations

import json
import math
from dataclasses import dataclass
from pathlib import Path
from typing import Any, cast

import numpy as np
import pandas as pd
from Bio import Phylo

GROUP_A_KEY = "Group_A_Polluted_Aquatic_Wastewater"
GROUP_B_KEY = "Group_B_Baseline"
GROUP_LABELS = {
    GROUP_A_KEY: "Wastewater-associated (Group A)",
    GROUP_B_KEY: "Baseline (Group B)",
}

# Okabe-Ito colorblind-safe discrete palette
OKABE_ITO = {
    "blue": "#0072B2",
    "vermilion": "#D55E00",
    "green": "#009E73",
    "purple": "#CC79A7",
    "amber": "#E69F00",
    "sky": "#56B4E9",
    "yellow": "#F0E442",
    "navy": "#332288",
    "grey": "#7F7F7F",
    "lightgrey": "#D9D9D9",
    "darkgrey": "#404040",
}


def _read_json(path: Path) -> dict[str, Any]:
    """Load a JSON file into a dictionary."""
    if not path.exists():
        raise FileNotFoundError(f"Required results JSON not found: {path}")
    data = json.loads(path.read_text(encoding="utf-8"))
    if not isinstance(data, dict):
        raise ValueError(f"Expected JSON object in {path}")
    return data


def _read_csv(path: Path) -> pd.DataFrame:
    """Load a CSV file into a pandas DataFrame."""
    if not path.exists():
        raise FileNotFoundError(f"Required results CSV not found: {path}")
    return pd.read_csv(path)


def format_p_display(p_val: float) -> str:
    """Format a p-value safely without ever printing literal 'p = 0.0'."""
    if not math.isfinite(p_val):
        return "NA"
    if p_val < 2.2e-16:
        return "< 2.2e-16"
    if p_val < 1e-3:
        return f"{p_val:.2e}"
    if p_val < 0.01:
        return f"{p_val:.4f}"
    return f"{p_val:.3f}"


def bh_stars(q_val: float, significant: bool) -> str:
    """Return BH significance markers from q-value and significance flag."""
    if not significant or not math.isfinite(q_val):
        return ""
    if q_val < 0.001:
        return "***"
    if q_val < 0.01:
        return "**"
    return "*"


def clean_arg_class_label(raw: str) -> str:
    """Convert uppercase AMRFinder class strings into compact readable axis labels."""
    special = {
        "BETA-LACTAM": "Beta-lactam",
        "AMINOGLYCOSIDE": "Aminoglycoside",
        "SULFONAMIDE": "Sulfonamide",
        "TRIMETHOPRIM": "Trimethoprim",
        "TETRACYCLINE": "Tetracycline",
        "MACROLIDE": "Macrolide",
        "PHENICOL": "Phenicol",
        "QUINOLONE": "Quinolone",
        "BLEOMYCIN": "Bleomycin",
        "MACROLIDE/STREPTOGRAMIN": "Macrolide/Streptogramin",
    }
    if raw in special:
        return special[raw]
    return raw.replace("_", " ").title()


@dataclass(frozen=True)
class MatrixPanelData:
    """Prepared data for one panel of Figure 1."""

    title: str
    n_plasmids: int
    m_eligible: int
    n_significant: int
    log2_or: np.ndarray
    annot_text: list[list[str]]
    eligible_mask: np.ndarray


@dataclass(frozen=True)
class Fig1MatrixBundle:
    """All three matrix panels plus shared axis labels for Figure 1."""

    metal_classes: list[str]
    arg_classes: list[str]
    arg_labels: list[str]
    panels: list[MatrixPanelData]


def load_fig1_matrix_data(results_dir: Path) -> Fig1MatrixBundle:
    """Load Figure 1 metal x antibiotic matrices (crude, Tn21-excluded, adjusted)."""
    mat_df = _read_csv(results_dir / "metal_arg_matrix.csv")
    rob_df = _read_csv(results_dir / "phase3b_matrix_robustness.csv")
    stats = _read_json(results_dir / "coselection_stats.json")
    p3b = _read_json(results_dir / "phase3b_exploratory.json")

    elig_primary = mat_df[mat_df["eligible_for_inference"].astype(bool)].copy()
    if elig_primary.empty:
        raise ValueError("No eligible pairs found in metal_arg_matrix.csv")

    metal_order = (
        elig_primary.groupby("metal_class")["significant_bh"]
        .sum()
        .sort_values(ascending=False)
        .index.tolist()
    )
    all_metals = sorted(mat_df["metal_class"].astype(str).unique().tolist())
    for m_cls in all_metals:
        if m_cls not in metal_order:
            metal_order.append(m_cls)

    arg_stats = (
        elig_primary.groupby("arg_class")
        .agg(sig=("significant_bh", "sum"), n_both=("a_both_pos", "sum"))
        .sort_values(["sig", "n_both"], ascending=[False, False])
    )
    arg_order = [str(x) for x in arg_stats.index.tolist()]
    arg_labels = [clean_arg_class_label(x) for x in arg_order]

    def _build_panel(
        sub: pd.DataFrame,
        title_prefix: str,
        n_plasmids: int,
        elig_col: str,
        or_col: str,
        m_override: int | None = None,
        sig_override: int | None = None,
    ) -> MatrixPanelData:
        n_rows, n_cols = len(arg_order), len(metal_order)
        log2_arr = np.full((n_rows, n_cols), np.nan, dtype=float)
        elig_arr = np.zeros((n_rows, n_cols), dtype=bool)
        txt_grid: list[list[str]] = [["" for _ in range(n_cols)] for _ in range(n_rows)]

        lookup = {(str(r["metal_class"]), str(r["arg_class"])): r for _, r in sub.iterrows()}
        for i, a_cls in enumerate(arg_order):
            for j, m_cls in enumerate(metal_order):
                row = lookup.get((m_cls, a_cls))
                if row is None:
                    txt_grid[i][j] = "--"
                    continue
                is_elig = bool(row[elig_col])
                elig_arr[i, j] = is_elig
                both_n = int(row["a_both_pos"])
                if not is_elig:
                    txt_grid[i][j] = f"{both_n}"
                    continue
                or_val = float(row[or_col])
                if math.isfinite(or_val) and or_val > 0.0:
                    log2_arr[i, j] = math.log2(or_val)
                stars = bh_stars(float(row["qvalue_bh"]), bool(row["significant_bh"]))
                txt_grid[i][j] = f"{both_n}{stars}"

        m_elig = m_override if m_override is not None else int(sub[elig_col].sum())
        n_sig = sig_override if sig_override is not None else int(sub["significant_bh"].sum())
        title = f"{title_prefix}\n(n={n_plasmids}, m={m_elig}, sig={n_sig})"
        return MatrixPanelData(
            title=title,
            n_plasmids=n_plasmids,
            m_eligible=m_elig,
            n_significant=n_sig,
            log2_or=log2_arr,
            annot_text=txt_grid,
            eligible_mask=elig_arr,
        )

    n_all = int(stats["n_plasmids"])
    mat_meta = stats["metal_arg_matrix"]
    p_crude = _build_panel(
        mat_df,
        "A. Crude Fisher",
        n_all,
        elig_col="eligible_for_inference",
        or_col="odds_ratio_display",
        m_override=int(mat_meta["m_tested"]),
        sig_override=int(mat_meta["significant_bh_count"]),
    )

    v1_df = rob_df[rob_df["variant"] == "v1_fisher_excl_tn21"].copy()
    v1_meta = p3b["matrix_robustness"]["variants"]["v1_fisher_excl_tn21"]
    n_excl = (
        int(v1_df["n_plasmids"].iloc[0]) if not v1_df.empty else int(v1_meta.get("n_plasmids", 0))
    )
    p_tn21 = _build_panel(
        v1_df,
        "B. Tn21/Tn402 Excluded",
        n_excl,
        elig_col="eligible",
        or_col="odds_ratio",
        m_override=int(v1_meta["m_eligible"]),
        sig_override=int(v1_meta["n_bh_significant_total"]),
    )

    v2_df = rob_df[rob_df["variant"] == "v2_firth_adj_length_family"].copy()
    v2_meta = p3b["matrix_robustness"]["variants"]["v2_firth_adj_length_family"]
    n_adj = int(v2_df["n_plasmids"].iloc[0]) if not v2_df.empty else n_all
    p_adj = _build_panel(
        v2_df,
        "C. Length + Family Adjusted",
        n_adj,
        elig_col="eligible",
        or_col="odds_ratio",
        m_override=int(v2_meta["m_eligible"]),
        sig_override=int(v2_meta["n_bh_significant_total"]),
    )

    return Fig1MatrixBundle(
        metal_classes=metal_order,
        arg_classes=arg_order,
        arg_labels=arg_labels,
        panels=[p_crude, p_tn21, p_adj],
    )


@dataclass(frozen=True)
class Fig2H4Data:
    """Prepared H4 spatial distance and dual-null summary for Figure 2."""

    distances_df: pd.DataFrame
    n_dual: int
    window_kb: float
    n_permutations: int
    obs_median_kb: float
    obs_frac_lt_window: float
    null1: dict[str, Any]
    null2: dict[str, Any]
    edge_null1: dict[str, Any]
    edge_null2: dict[str, Any]


def load_fig2_h4_data(results_dir: Path) -> Fig2H4Data:
    """Load H4 dual-carrier distances and permutation null summaries."""
    dist_df = _read_csv(results_dir / "h4_dual_carrier_distances.csv")
    stats = _read_json(results_dir / "coselection_stats.json")
    h4 = stats["h4_circular_proximity"]
    n1 = h4["primary_midpoint_null1_uniform"]
    n2 = h4["primary_midpoint_null2_cds_start"]
    return Fig2H4Data(
        distances_df=dist_df,
        n_dual=int(h4["n_dual_carriers"]),
        window_kb=float(n1["window_kb"]),
        n_permutations=int(n1["n_permutations"]),
        obs_median_kb=float(n1["obs_median_min_d_kb"]),
        obs_frac_lt_window=float(n1["obs_frac_lt_window"]),
        null1=n1,
        null2=n2,
        edge_null1=h4["sensitivity_edge_to_edge_null1"],
        edge_null2=h4["sensitivity_edge_to_edge_null2"],
    )


@dataclass(frozen=True)
class PhyloTreePanelData:
    """Prepared tree, tip metadata strips, and motif summary for one gene in Figure 3."""

    gene: str
    tree: Any
    tip_order: list[str]
    tip_df: pd.DataFrame
    summary: dict[str, Any]
    motif_summary_lines: list[str]


def _aggregate_tip_metadata(
    ann_df: pd.DataFrame,
    cmap_df: pd.DataFrame,
    mot_df: pd.DataFrame,
) -> pd.DataFrame:
    """Merge tree tip annotations with member-level regions and truncation flags."""
    mot_idx = mot_df.set_index("seq_id")
    cmap_lookup = {str(r["rep_seq_id"]): r for _, r in cmap_df.iterrows()}

    records: list[dict[str, Any]] = []
    for _, row in ann_df.iterrows():
        tid = str(row["tip_id"])
        ttype = str(row["tip_type"])
        grp = str(row["isolation_group"])
        n_seq = int(row["n_sequences"])
        n_a = int(row["n_group_a"])
        n_b = int(row["n_group_b"])
        fam = str(row["host_family"]) if pd.notna(row["host_family"]) else ttype
        region_val = ttype
        has_trunc = False

        if ttype == "Cohort_Representative" and tid in cmap_lookup:
            mids = [
                x.strip() for x in str(cmap_lookup[tid]["member_seq_ids"]).split(";") if x.strip()
            ]
            sub = mot_idx.loc[[m for m in mids if m in mot_idx.index]]
            if not sub.empty:
                regs = sorted(sub["region"].dropna().astype(str).unique().tolist())
                region_val = regs[0] if len(regs) == 1 else "Mixed"
                has_trunc = bool(
                    (sub["is_truncated"].astype(bool) | sub["is_pseudogene"].astype(bool)).any()
                )
        elif ttype == "Cohort_Representative" and tid in mot_idx.index:
            sub_r = mot_idx.loc[tid]
            region_val = str(sub_r["region"])
            has_trunc = bool(sub_r["is_truncated"] or sub_r["is_pseudogene"])

        if ttype == "Cohort_Representative":
            acc = str(row["plasmid_accession"]) if pd.notna(row["plasmid_accession"]) else tid
            short_lbl = f"{acc} (n={n_seq}: {n_a}A/{n_b}B)"
            if has_trunc:
                short_lbl += " [trunc]"
        else:
            disp = str(row["display_label"])
            short_lbl = disp.split("|")[0] if "|" in disp else disp

        records.append(
            {
                "tip_id": tid,
                "tip_type": ttype,
                "short_label": short_lbl,
                "group_strip": grp if grp in ("Group_A", "Group_B", "Mixed_A_and_B") else ttype,
                "region_strip": region_val,
                "host_strip": fam,
                "n_sequences": n_seq,
                "n_group_a": n_a,
                "n_group_b": n_b,
                "has_truncated_or_pseudo": has_trunc,
                "clade": str(row["clade"]),
            }
        )
    return pd.DataFrame(records)


def _build_motif_summary_lines(gene: str, gene_sum: dict[str, Any]) -> list[str]:
    """Format catalytic motif and cluster-level clade permutation lines from JSON."""
    mot = gene_sum["motif_summary"]
    n_seq = int(gene_sum["n_cohort_sequences"])
    n_rep = int(gene_sum["n_representative_tips"])
    n_col = int(gene_sum["n_collapsed_near_identical"])
    n_trunc = int(gene_sum["n_truncated_or_pseudogene"])
    clade_test = gene_sum["clade_permutation_exploratory"]
    p_str = format_p_display(float(clade_test["permutation_pvalue"]))
    lines = [
        f"Cohort seqs: n={n_seq} -> {n_rep} tips ({n_col} collapsed >=99.5% aa)",
        f"Truncated/pseudogene: {n_trunc}/{n_seq}",
    ]
    if gene == "merA":
        lines.append(
            f"HMA C11/C14: {mot['intact_hma_cys11_cys14']}/{n_seq} | "
            f"Core C136/C141: {mot['intact_core_redox_cys136_cys141']}/{n_seq}"
        )
        lines.append(f"C-term C558/C559: {mot['intact_cterm_vicinal_cys558_cys559']}/{n_seq}")
    else:
        lines.append(
            f"Grx/GSH C12+Arg triad: {mot['intact_grx_catalytic_cys12_and_arg_triad']}/{n_seq}"
        )
    lines.append(
        f"Cluster clade perm (exploratory): n={clade_test['n_clusters_in_permutation_test']} clusters, p={p_str}"
    )
    return lines


def load_fig3_phylo_data(results_dir: Path) -> list[PhyloTreePanelData]:
    """Load merA primary and arsC secondary trees, annotations, and motif summaries."""
    p4 = _read_json(results_dir / "phase4_phylo_summary.json")
    panels: list[PhyloTreePanelData] = []
    for gene, sum_key in (("merA", "merA_primary"), ("arsC", "arsC_secondary")):
        tree = cast(Any, Phylo).read(str(results_dir / f"{gene}_phylogeny.nwk"), "newick")
        tree.ladderize()
        tip_order = [str(cl.name) for cl in tree.get_terminals()]
        ann_df = _read_csv(results_dir / f"{gene}_tree_annotations.csv")
        cmap_df = _read_csv(results_dir / f"{gene}_collapsed_map.csv")
        mot_df = _read_csv(results_dir / f"{gene}_sequences_motifs.csv")
        tip_df = _aggregate_tip_metadata(ann_df, cmap_df, mot_df).set_index("tip_id")
        tip_df = tip_df.loc[tip_order].reset_index()
        gene_sum = p4[sum_key]
        panels.append(
            PhyloTreePanelData(
                gene=gene,
                tree=tree,
                tip_order=tip_order,
                tip_df=tip_df,
                summary=gene_sum,
                motif_summary_lines=_build_motif_summary_lines(gene, gene_sum),
            )
        )
    return panels


@dataclass(frozen=True)
class Fig4CohortData:
    """Prepared funnel and region x group counts for Figure 4."""

    funnel_df: pd.DataFrame
    region_group_df: pd.DataFrame
    final_total: int
    final_n_group_a: int
    final_n_group_b: int


def load_fig4_cohort_data(results_dir: Path) -> Fig4CohortData:
    """Load cohort selection funnel and region x ecological group counts."""
    p1 = _read_json(results_dir / "phase1_summary.json")
    funnel_df = pd.DataFrame(p1["funnel"])
    rg_raw = p1["counts_by_region_and_group"]
    reg_totals = p1["counts_by_region"]

    reg_rows: list[dict[str, Any]] = []
    for reg, total in sorted(reg_totals.items(), key=lambda kv: (-int(kv[1]), kv[0])):
        n_a = int(rg_raw.get(f"{reg}::{GROUP_A_KEY}", 0))
        n_b = int(rg_raw.get(f"{reg}::{GROUP_B_KEY}", 0))
        reg_rows.append(
            {
                "region": reg,
                "total": int(total),
                "group_a": n_a,
                "group_b": n_b,
            }
        )
    return Fig4CohortData(
        funnel_df=funnel_df,
        region_group_df=pd.DataFrame(reg_rows),
        final_total=int(p1["final_total"]),
        final_n_group_a=int(p1["final_n_group_a"]),
        final_n_group_b=int(p1["final_n_group_b"]),
    )


@dataclass(frozen=True)
class Fig5LadderAndGroupData:
    """Prepared H1 adjustment ladder and exploratory group effects for Figure 5."""

    ladder_df: pd.DataFrame
    group_effects_df: pd.DataFrame
    n_plasmids: int
    label: str


def load_fig5_ladder_and_group_data(results_dir: Path) -> Fig5LadderAndGroupData:
    """Load H1 Firth adjustment ladder and exploratory group-effect contrasts."""
    lad_df = _read_csv(results_dir / "phase3b_h1_ladder.csv")
    p3b = _read_json(results_dir / "phase3b_exploratory.json")
    ge_raw = p3b["descriptive_group_effects_exploratory"]

    step_labels = {
        "1_crude_arg": "1. Crude ARG",
        "2_plus_host_family": "2. + Host family",
        "3_plus_log2_length_doubling": "3. + log2(Length)",
        "4_plus_host_family_and_log2_length": "4. + Family + log2(Len)",
        "5_full_multivariable": "5. Full multivariable",
    }
    lad_df = lad_df.copy()
    lad_df["step_label"] = lad_df["step"].map(lambda s: step_labels.get(str(s), str(s)))

    endpoint_labels = {
        "has_mrg": "MRG carriage",
        "has_arg_primary": "Primary ARG carriage",
        "has_inti1": "intI1 carriage",
    }
    ge_rows: list[dict[str, Any]] = []
    for key in ("has_mrg", "has_arg_primary", "has_inti1"):
        block = ge_raw[key]
        fc = block["fisher_crude"]
        fa = block["firth_adjusted"]["terms"]["group_is_A"]
        ge_rows.append(
            {
                "endpoint_key": key,
                "endpoint_label": endpoint_labels[key],
                "model_type": "Crude Fisher",
                "or_val": float(fc["odds_ratio_display"]),
                "ci_low": float(fc["ci_low_display"]),
                "ci_high": float(fc["ci_high_display"]),
                "pvalue_display": str(fc["pvalue_display"]),
                "n_a_pos": int(fc["a"]),
                "n_b_pos": int(fc["c"]),
                "n_total": int(fc["n"]),
            }
        )
        ge_rows.append(
            {
                "endpoint_key": key,
                "endpoint_label": endpoint_labels[key],
                "model_type": "Adjusted Firth",
                "or_val": float(fa["odds_ratio"]),
                "ci_low": float(fa["ci_low_or"]),
                "ci_high": float(fa["ci_high_or"]),
                "pvalue_display": str(fa["pvalue_display"]),
                "n_a_pos": int(fc["a"]),
                "n_b_pos": int(fc["c"]),
                "n_total": int(fc["n"]),
            }
        )
    return Fig5LadderAndGroupData(
        ladder_df=lad_df,
        group_effects_df=pd.DataFrame(ge_rows),
        n_plasmids=int(p3b["n_plasmids"]),
        label=str(p3b.get("label", "EXPLORATORY / RESULTS-INFORMED")),
    )


@dataclass(frozen=True)
class PlasmidSyntenyTrack:
    """All mapped features for one dual-carrier plasmid on a unified kb coordinate scale."""

    plasmid_accession: str
    length_kb: float
    isolation_group: str
    host_family: str
    tn21_like: bool
    has_inti1: bool
    min_midpoint_dist_kb: float
    n_mrg: int
    n_arg: int
    features_df: pd.DataFrame


@dataclass(frozen=True)
class Fig6SyntenyData:
    """Collection of top dual-carrier plasmids and shared max length scale."""

    plasmids: list[PlasmidSyntenyTrack]
    max_length_kb: float


def load_fig6_synteny_data(results_dir: Path, top_n: int = 6) -> Fig6SyntenyData:
    """Load top N dual-carrier plasmids and merge MRG/ARG/intI1 with IS/relaxase features."""
    h4_df = _read_csv(results_dir / "h4_dual_carrier_distances.csv")
    hits_df = _read_csv(results_dir / "gene_hits.csv")
    syn_df = _read_csv(results_dir / "plasmid_synteny_features.csv")

    ranked = h4_df.assign(total_res=h4_df["n_mrg_genes"] + h4_df["n_arg_genes"]).sort_values(
        ["total_res", "n_arg_genes", "plasmid_accession"],
        ascending=[False, False, True],
    )
    selected = ranked.head(top_n)
    if selected.empty:
        raise ValueError("No dual-carrier plasmids found in h4_dual_carrier_distances.csv")

    tracks: list[PlasmidSyntenyTrack] = []
    max_kb = 0.0
    for _, row in selected.iterrows():
        acc = str(row["plasmid_accession"])
        len_kb = float(row["length_bp"]) / 1000.0
        max_kb = max(max_kb, len_kb)

        h_sub = hits_df[hits_df["plasmid_accession"] == acc].copy()
        s_sub = syn_df[
            (syn_df["plasmid_accession"] == acc)
            & (syn_df["feature_class"].isin(["IS", "RELAXASE"]))
        ].copy()

        feat_rows: list[dict[str, Any]] = []
        for _, hr in h_sub.iterrows():
            feat_rows.append(
                {
                    "feature_class": str(hr["gene_class"]),
                    "feature_label": str(hr["gene_symbol"]),
                    "start_kb": float(hr["start_bp"]) / 1000.0,
                    "end_kb": float(hr["end_bp"]) / 1000.0,
                    "midpoint_kb": float(hr["midpoint_bp"]) / 1000.0,
                }
            )
        for _, sr in s_sub.iterrows():
            feat_rows.append(
                {
                    "feature_class": str(sr["feature_class"]),
                    "feature_label": str(sr["feature_label"]),
                    "start_kb": float(sr["start_bp"]) / 1000.0,
                    "end_kb": float(sr["end_bp"]) / 1000.0,
                    "midpoint_kb": float(sr["midpoint_bp"]) / 1000.0,
                }
            )

        tracks.append(
            PlasmidSyntenyTrack(
                plasmid_accession=acc,
                length_kb=len_kb,
                isolation_group=str(row["isolation_group"]),
                host_family=str(row["host_family"]),
                tn21_like=bool(row["tn21_tn402_like_backbone"]),
                has_inti1=bool(row["has_inti1"]),
                min_midpoint_dist_kb=float(row["min_midpoint_dist_kb"]),
                n_mrg=int(row["n_mrg_genes"]),
                n_arg=int(row["n_arg_genes"]),
                features_df=pd.DataFrame(feat_rows),
            )
        )
    return Fig6SyntenyData(plasmids=tracks, max_length_kb=max_kb)


def load_supplement_sensitivity(results_dir: Path) -> pd.DataFrame:
    """Load sensitivity forest table from results/sensitivity.csv."""
    df = _read_csv(results_dir / "sensitivity.csv")
    return df.copy()


def load_supplement_balance(results_dir: Path) -> pd.DataFrame:
    """Load covariate balance Love-plot table from results/balance_table.csv."""
    df = _read_csv(results_dir / "balance_table.csv")
    df = df.copy()
    df["matched_covariate"] = df["covariate"].isin(
        ["host_family", "size_bin", "length_bp", "log10_length_bp", "gc_pct"]
    )
    df["display_label"] = df["covariate"].astype(str) + ": " + df["level"].astype(str)
    return df


@dataclass(frozen=True)
class SupplementPerGeneData:
    """Top MRG, primary ARG, and intI1/biocide gene counts by ecological group."""

    mrg_df: pd.DataFrame
    arg_primary_df: pd.DataFrame
    integron_biocide_df: pd.DataFrame


def load_supplement_per_gene_hits(results_dir: Path, top_k: int = 15) -> SupplementPerGeneData:
    """Aggregate per-gene hit counts by ecological group from results/gene_hits.csv."""
    hits = _read_csv(results_dir / "gene_hits.csv")
    is_qac = hits["gene_symbol"].astype(str).str.lower().str.startswith("qac") | (
        hits["metal_or_drug_class"].astype(str) == "QUATERNARY_AMMONIUM"
    )

    def _agg(sub: pd.DataFrame, limit: int | None) -> pd.DataFrame:
        if sub.empty:
            return pd.DataFrame(columns=["gene_symbol", "group_a", "group_b", "total", "n_trunc"])
        tmp = sub.assign(
            is_a=sub["isolation_group"] == GROUP_A_KEY,
            is_b=sub["isolation_group"] == GROUP_B_KEY,
            is_tp=sub["is_truncated"].astype(bool) | sub["is_pseudogene"].astype(bool),
        )
        grp = (
            tmp.groupby("gene_symbol", as_index=False)
            .agg(group_a=("is_a", "sum"), group_b=("is_b", "sum"), n_trunc=("is_tp", "sum"))
            .assign(total=lambda d: d["group_a"] + d["group_b"])
            .sort_values(["total", "gene_symbol"], ascending=[False, True])
        )
        if limit is not None:
            grp = grp.head(limit)
        return grp.reset_index(drop=True)

    mrg_df = _agg(hits[hits["gene_class"] == "MRG"], top_k)
    arg_df = _agg(hits[(hits["gene_class"] == "ARG") & (~is_qac)], top_k)
    int_bio_df = _agg(hits[(hits["gene_class"] == "INTI1") | is_qac], None)
    return SupplementPerGeneData(
        mrg_df=mrg_df,
        arg_primary_df=arg_df,
        integron_biocide_df=int_bio_df,
    )


def load_supplement_concordance(results_dir: Path) -> pd.DataFrame:
    """Load PLSDB amr.tsv and blastx vs blastp concordance metrics."""
    p2 = _read_json(results_dir / "phase2_screen_summary.json")
    plsdb = p2["concordance_vs_plsdb_amrfinder"]
    bx_bp = p2["concordance_blastx_vs_blastp"]

    rows: list[dict[str, Any]] = []
    for mode_key, mode_lbl in (
        ("per_class_primary_80_70", "Primary 80/70 vs PLSDB"),
        ("per_class_matched_cutoff_95_90", "Matched 95/90 vs PLSDB"),
    ):
        block = plsdb[mode_key]
        for cls in ("ARG", "MRG"):
            d = block[cls]
            scope = "Same-catalog (DB mismatch)" if cls == "ARG" else "Cross-catalog"
            rows.append(
                {
                    "comparison": f"{cls}: {mode_lbl}",
                    "scope": scope,
                    "both_pos": int(d["both_pos"]),
                    "ours_only": int(d["b_only"]),
                    "comp_only": int(d["a_only"]),
                    "both_neg": int(d["both_neg"]),
                    "agreement": float(d["agreement"]),
                    "kappa": float(d["kappa"]),
                    "n": int(d["n"]),
                }
            )
    for cls in ("MRG", "ARG", "INTI1"):
        d = bx_bp[cls]
        rows.append(
            {
                "comparison": f"{cls}: blastx vs CDS blastp",
                "scope": "Circular nucleotide vs CDS",
                "both_pos": int(d["both_pos"]),
                "ours_only": int(d["a_only"]),
                "comp_only": int(d["b_only"]),
                "both_neg": int(d["both_neg"]),
                "agreement": float(d["agreement"]),
                "kappa": float(d["kappa"]),
                "n": int(d["n"]),
            }
        )
    return pd.DataFrame(rows)
