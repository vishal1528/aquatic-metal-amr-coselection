"""Phase 5a: Generate publication-grade main (Fig 1-6) and supplement (Fig S1-S4) figures.

All plotted counts, effect sizes, intervals, p-values, tree annotations, and plasmid
coordinates are loaded strictly from ``results/`` artifacts via ``amrlib.figures``.
"""

from __future__ import annotations

import argparse
import math
import sys
from pathlib import Path
from typing import Any

import matplotlib

matplotlib.use("Agg")

import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.axes import Axes
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.figure import Figure
from matplotlib.lines import Line2D

from amrlib.config import load_config, resolve_path
from amrlib.figures import (
    GROUP_A_KEY,
    OKABE_ITO,
    Fig1MatrixBundle,
    Fig2H4Data,
    Fig4CohortData,
    Fig5LadderAndGroupData,
    Fig6SyntenyData,
    PhyloTreePanelData,
    SupplementPerGeneData,
    format_p_display,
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
)

# Colorblind-safe blue-white-vermilion diverging colormap
DIV_CMAP = LinearSegmentedColormap.from_list(
    "cb_blue_white_vermilion",
    ["#2166AC", "#F7F7F7", "#D55E00"],
    N=256,
)


def _configure_matplotlib() -> None:
    """Apply uniform publication typography and clean spine defaults."""
    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
            "font.size": 8.0,
            "axes.titlesize": 9.0,
            "axes.titleweight": "bold",
            "axes.labelsize": 8.0,
            "xtick.labelsize": 7.0,
            "ytick.labelsize": 7.0,
            "legend.fontsize": 7.0,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "svg.fonttype": "none",
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
        }
    )


def _save_figure(fig: Figure, out_dir: Path, stem: str) -> list[Path]:
    """Save figure as 300 dpi PNG, SVG, and PDF, then close it."""
    out_dir.mkdir(parents=True, exist_ok=True)
    written: list[Path] = []
    for ext in ("png", "svg", "pdf"):
        out_path = out_dir / f"{stem}.{ext}"
        save_kwargs: dict[str, Any] = {"bbox_inches": "tight", "pad_inches": 0.06}
        if ext == "png":
            save_kwargs["dpi"] = 300
        fig.savefig(out_path, **save_kwargs)
        written.append(out_path)
    plt.close(fig)
    return written


def render_fig1_matrix(bundle: Fig1MatrixBundle, out_dir: Path) -> list[Path]:
    """Render Figure 1: 3-panel metal x antibiotic co-occurrence matrix (2-column, 7.2 in)."""
    fig = plt.figure(figsize=(7.2, 4.4))
    gs = fig.add_gridspec(1, 4, width_ratios=[1.0, 1.0, 1.0, 0.055], wspace=0.14)
    axes = [fig.add_subplot(gs[0, idx]) for idx in range(3)]
    cax = fig.add_subplot(gs[0, 3])

    vmin, vmax = -4.0, 4.0
    cmap = DIV_CMAP.with_extremes(bad="#EBEBEB")

    n_rows = len(bundle.arg_labels)
    n_cols = len(bundle.metal_classes)
    im_handle = None

    for idx, (ax, panel) in enumerate(zip(axes, bundle.panels, strict=True)):
        masked = np.ma.masked_invalid(panel.log2_or)
        im_handle = ax.imshow(
            masked,
            cmap=cmap,
            vmin=vmin,
            vmax=vmax,
            aspect="auto",
            interpolation="nearest",
        )
        for i in range(n_rows):
            for j in range(n_cols):
                txt = panel.annot_text[i][j]
                val = panel.log2_or[i, j]
                is_elig = bool(panel.eligible_mask[i, j])
                if not is_elig:
                    ax.add_patch(
                        mpatches.Rectangle(
                            (j - 0.5, i - 0.5),
                            1.0,
                            1.0,
                            fill=False,
                            edgecolor="#CCCCCC",
                            linewidth=0.5,
                        )
                    )
                    txt_color = "#6E6E6E"
                else:
                    txt_color = "#FFFFFF" if (np.isfinite(val) and abs(val) >= 2.2) else "#111111"
                ax.text(
                    j,
                    i,
                    txt,
                    ha="center",
                    va="center",
                    fontsize=6.5,
                    color=txt_color,
                    fontweight="bold" if "*" in txt else "normal",
                )

        ax.set_xticks(range(n_cols))
        ax.set_xticklabels(bundle.metal_classes, rotation=30, ha="right", fontsize=7.0)
        ax.set_yticks(range(n_rows))
        if idx == 0:
            ax.set_yticklabels(bundle.arg_labels, fontsize=7.0)
        else:
            ax.set_yticklabels([])
            ax.tick_params(axis="y", length=0)
        ax.set_title(panel.title, fontsize=8.0, pad=6)
        ax.set_xticks(np.arange(-0.5, n_cols, 1), minor=True)
        ax.set_yticks(np.arange(-0.5, n_rows, 1), minor=True)
        ax.grid(which="minor", color="#FFFFFF", linewidth=0.8)
        ax.tick_params(which="minor", length=0)
        for spine in ax.spines.values():
            spine.set_visible(True)
            spine.set_color("#AAAAAA")
            spine.set_linewidth(0.6)

    if im_handle is not None:
        cbar = fig.colorbar(im_handle, cax=cax)
        tick_vals = [-3.0, -2.0, -1.0, 0.0, 1.0, 2.0, 3.0]
        cbar.set_ticks(tick_vals)
        cbar.set_ticklabels(["0.125", "0.25", "0.5", "1", "2", "4", "8"])
        cbar.set_label("Odds Ratio (log2 scale)", fontsize=7.5)
        cbar.ax.tick_params(labelsize=6.5)

    fig.text(
        0.5,
        -0.02,
        "Cell numbers = dual-carrier plasmid count; * q < 0.05, ** q < 0.01, *** q < 0.001 (BH within panel); grey = ineligible (expected < 1 or < 5 carriers).",
        ha="center",
        va="top",
        fontsize=6.5,
        color="#444444",
    )
    return _save_figure(fig, out_dir, "fig1_metal_arg_matrix")


def render_fig2_h4_proximity(data: Fig2H4Data, out_dir: Path) -> list[Path]:
    """Render Figure 2: H4 observed circular distances vs both nulls (1-column, 3.5 in)."""
    fig = plt.figure(figsize=(3.5, 4.9))
    gs = fig.add_gridspec(2, 1, height_ratios=[1.15, 1.0], hspace=0.44)
    ax_top = fig.add_subplot(gs[0, 0])
    ax_bot = fig.add_subplot(gs[1, 0])

    df = data.distances_df
    dists = df["min_midpoint_dist_kb"].to_numpy(dtype=float)
    max_x = max(100.0, float(np.ceil(dists.max() / 10.0) * 10.0))
    bins = np.arange(0.0, max_x + 5.0, 5.0)

    ax_top.axvspan(
        0.0,
        data.window_kb,
        color=OKABE_ITO["yellow"],
        alpha=0.28,
        label=f"<{data.window_kb:.0f} kb cassette window",
    )
    ax_top.hist(
        dists,
        bins=bins.tolist(),
        color=OKABE_ITO["sky"],
        edgecolor="#FFFFFF",
        alpha=0.85,
        linewidth=0.7,
    )

    tn21_mask = df["tn21_tn402_like_backbone"].astype(bool).to_numpy()
    rng = np.random.default_rng(20250531)
    y_jit = -0.55 - 0.55 * rng.random(len(dists))
    ax_top.scatter(
        dists[~tn21_mask],
        y_jit[~tn21_mask],
        s=14,
        color=OKABE_ITO["blue"],
        alpha=0.9,
        label="Non-Tn21 dual carrier",
        zorder=4,
    )
    ax_top.scatter(
        dists[tn21_mask],
        y_jit[tn21_mask],
        s=18,
        marker="^",
        color=OKABE_ITO["vermilion"],
        alpha=0.95,
        label="Tn21/Tn402-like",
        zorder=5,
    )

    ax_top.axvline(
        data.obs_median_kb,
        color="#111111",
        linestyle="--",
        linewidth=1.3,
        label=f"Obs median ({data.obs_median_kb:.1f} kb)",
    )
    ax_top.axvline(
        float(data.null1["null_mean_median_d_kb"]),
        color=OKABE_ITO["purple"],
        linestyle=":",
        linewidth=1.2,
        label=f"Null 1 mean ({float(data.null1['null_mean_median_d_kb']):.1f} kb)",
    )
    ax_top.axvline(
        float(data.null2["null_mean_median_d_kb"]),
        color=OKABE_ITO["green"],
        linestyle="-.",
        linewidth=1.2,
        label=f"Null 2 mean ({float(data.null2['null_mean_median_d_kb']):.1f} kb)",
    )
    ax_top.axhline(0.0, color="#333333", linewidth=0.6)
    ax_top.set_xlim(0.0, max_x)
    ax_top.set_ylim(-1.35, None)
    ax_top.set_xlabel("Min MRG-ARG midpoint distance (kb)")
    ax_top.set_ylabel("Dual-carrier plasmids")
    ax_top.set_title(
        f"A. Observed Circular Distances (n={data.n_dual} dual carriers)", fontsize=8.5
    )
    ax_top.legend(loc="upper right", frameon=True, framealpha=0.9, fontsize=6.0)

    # Bottom panel: 2 sub-comparisons (Median distance kb + <10 kb %)
    ax_bot.set_axis_off()
    gs_sub = gs[1, 0].subgridspec(1, 2, wspace=0.35)
    ax_d = fig.add_subplot(gs_sub[0, 0])
    ax_f = fig.add_subplot(gs_sub[0, 1])

    models = ["Null 1\n(Uniform)", "Null 2\n(CDS-start)"]
    y_pos = np.array([1.0, 0.0])

    # Left subpanel: Median min distance (kb)
    for y, n_dict, col in (
        (1.0, data.null1, OKABE_ITO["purple"]),
        (0.0, data.null2, OKABE_ITO["green"]),
    ):
        mean_v = float(n_dict["null_mean_median_d_kb"])
        lo_v = float(n_dict["null_ci95_low_d_kb"])
        hi_v = float(n_dict["null_ci95_high_d_kb"])
        ax_d.errorbar(
            mean_v,
            y,
            xerr=[[mean_v - lo_v], [hi_v - mean_v]],
            fmt="o",
            color=col,
            ecolor=col,
            capsize=3,
            markersize=4.5,
        )
        p_txt = format_p_display(float(n_dict["p_median_closer"]))
        ax_d.text(hi_v + 0.5, y, f"p={p_txt}", va="center", ha="left", fontsize=6.0)
    ax_d.axvline(data.obs_median_kb, color="#111111", linestyle="--", linewidth=1.2)
    ax_d.scatter([data.obs_median_kb], [0.5], marker="D", s=26, color="#111111", zorder=5)
    ax_d.set_yticks(y_pos)
    ax_d.set_yticklabels(models, fontsize=6.5)
    ax_d.set_ylim(-0.55, 1.55)
    ax_d.set_xlim(4.0, 29.0)
    ax_d.set_xlabel("Median min d (kb)", fontsize=7.0)
    ax_d.set_title("B. Median Distance", fontsize=8.0)

    # Right subpanel: Fraction < 10 kb (%)
    obs_pct = 100.0 * data.obs_frac_lt_window
    for y, n_dict, col in (
        (1.0, data.null1, OKABE_ITO["purple"]),
        (0.0, data.null2, OKABE_ITO["green"]),
    ):
        mean_p = 100.0 * float(n_dict["null_mean_frac_lt_window"])
        lo_p = 100.0 * float(n_dict["null_ci95_low_frac"])
        hi_p = 100.0 * float(n_dict["null_ci95_high_frac"])
        ax_f.errorbar(
            mean_p,
            y,
            xerr=[[mean_p - lo_p], [hi_p - mean_p]],
            fmt="o",
            color=col,
            ecolor=col,
            capsize=3,
            markersize=4.5,
        )
        p_txt = format_p_display(float(n_dict["p_frac_enriched"]))
        ax_f.text(hi_p + 1.5, y, f"p={p_txt}", va="center", ha="left", fontsize=6.0)
    ax_f.axvline(obs_pct, color="#111111", linestyle="--", linewidth=1.2)
    ax_f.scatter([obs_pct], [0.5], marker="D", s=26, color="#111111", zorder=5)
    ax_f.set_yticks(y_pos)
    ax_f.set_yticklabels([])
    ax_f.set_ylim(-0.55, 1.55)
    ax_f.set_xlim(10.0, 88.0)
    ax_f.set_xlabel(f"<{data.window_kb:.0f} kb (%) ", fontsize=7.0)
    ax_f.set_title(f"C. <{data.window_kb:.0f} kb Fraction", fontsize=8.0)

    fig.text(
        0.5,
        -0.01,
        f"Black diamond/dashed = observed (n={data.n_dual}, median={data.obs_median_kb:.2f} kb, {obs_pct:.1f}% <{data.window_kb:.0f} kb); "
        f"circles = 95% null intervals ({data.n_permutations:,} perms). Limited power at n={data.n_dual}; no spatial clustering detected.",
        ha="center",
        va="top",
        fontsize=5.8,
        color="#444444",
        wrap=True,
    )
    return _save_figure(fig, out_dir, "fig2_h4_spatial_proximity")


def _draw_phylo_panel(
    ax: Axes,
    panel: PhyloTreePanelData,
    panel_letter: str,
) -> None:
    """Draw one phylogenetic tree panel with aligned group/region/host strips & counts."""
    tree = panel.tree
    terminals = tree.get_terminals()
    n_tips = len(terminals)
    y_coords: dict[Any, float] = {cl: float(n_tips - 1 - idx) for idx, cl in enumerate(terminals)}

    def _compute_y(clade: Any) -> float:
        if clade in y_coords:
            return y_coords[clade]
        child_ys = [_compute_y(ch) for ch in clade.clades]
        y_val = sum(child_ys) / len(child_ys)
        y_coords[clade] = y_val
        return y_val

    _compute_y(tree.root)
    x_coords: dict[Any, float] = {tree.root: 0.0}

    def _compute_x(clade: Any) -> None:
        for ch in clade.clades:
            bl = float(ch.branch_length) if ch.branch_length is not None else 0.0
            x_coords[ch] = x_coords[clade] + bl
            _compute_x(ch)

    _compute_x(tree.root)
    max_x = max(x_coords.values()) if x_coords else 1.0
    if max_x <= 0.0:
        max_x = 1.0

    # Draw tree branches
    for cl in tree.find_clades(order="preorder"):
        xc = x_coords[cl]
        yc = y_coords[cl]
        if cl.clades:
            ys = [y_coords[ch] for ch in cl.clades]
            ax.plot([xc, xc], [min(ys), max(ys)], color="#333333", linewidth=0.9)
            for ch in cl.clades:
                ax.plot(
                    [xc, x_coords[ch]], [y_coords[ch], y_coords[ch]], color="#333333", linewidth=0.9
                )
            if cl is not tree.root and cl.name and "/" in str(cl.name):
                parts = str(cl.name).split("/")
                try:
                    ufb = float(parts[-1])
                    if ufb >= 70.0:
                        ax.text(
                            xc - 0.01 * max_x,
                            yc + 0.15,
                            str(cl.name),
                            ha="right",
                            va="bottom",
                            fontsize=5.2,
                            color="#555555",
                        )
                except ValueError:
                    pass

    group_colors = {
        "Group_A": OKABE_ITO["vermilion"],
        "Group_B": OKABE_ITO["blue"],
        "Mixed_A_and_B": OKABE_ITO["purple"],
        "UniProt_Reference": "#555555",
        "BacMet2_Context": "#999999",
        "Outgroup": "#CCCCCC",
    }
    region_colors = {
        "East Asia": OKABE_ITO["green"],
        "Europe": OKABE_ITO["sky"],
        "Mixed": "#AA4499",
        "Southeast Asia": "#DDCC77",
        "Oceania": "#882255",
        "Latin America & Caribbean": "#CC6677",
        "UniProt_Reference": "#555555",
        "BacMet2_Context": "#999999",
        "Outgroup": "#CCCCCC",
    }
    host_colors = {
        "Enterobacteriaceae": OKABE_ITO["navy"],
        "Moraxellaceae": OKABE_ITO["amber"],
        "Pseudomonadaceae": "#44AA99",
        "UniProt_Reference": "#555555",
        "BacMet2_Context": "#999999",
        "Outgroup": "#CCCCCC",
    }

    tip_meta = panel.tip_df.set_index("tip_id")
    strip_w = 0.068 * max_x
    strip_gap = 0.025 * max_x
    s0 = max_x * 1.03
    s1 = s0 + strip_w + strip_gap
    s2 = s1 + strip_w + strip_gap
    bar_x0 = s2 + strip_w + 0.04 * max_x
    max_n = max(1, int(panel.tip_df["n_sequences"].max()))
    bar_max_w = 0.16 * max_x

    for hdr_x, hdr_txt in ((s0, "Grp"), (s1, "Reg"), (s2, "Host"), (bar_x0, "n")):
        ax.text(
            hdr_x + (strip_w / 2.0 if hdr_txt != "n" else 0.0),
            n_tips - 0.15,
            hdr_txt,
            ha="center" if hdr_txt != "n" else "left",
            va="bottom",
            fontsize=6.0,
            fontweight="bold",
            color="#222222",
        )

    for cl in terminals:
        tid = str(cl.name)
        y = y_coords[cl]
        xt = x_coords[cl]
        row = tip_meta.loc[tid]
        # Dashed connector from branch tip to strip
        if xt < s0 - 0.01 * max_x:
            ax.plot([xt, s0 - 0.008 * max_x], [y, y], color="#BBBBBB", linestyle=":", linewidth=0.6)

        for sx, col_val in (
            (s0, group_colors.get(str(row["group_strip"]), "#DDDDDD")),
            (s1, region_colors.get(str(row["region_strip"]), "#DDDDDD")),
            (s2, host_colors.get(str(row["host_strip"]), "#DDDDDD")),
        ):
            ax.add_patch(
                mpatches.Rectangle(
                    (sx, y - 0.36),
                    strip_w,
                    0.72,
                    facecolor=col_val,
                    edgecolor="#FFFFFF",
                    linewidth=0.4,
                )
            )

        n_seq = int(row["n_sequences"])
        is_cohort = str(row["tip_type"]) == "Cohort_Representative"
        if is_cohort:
            bw = (n_seq / max_n) * bar_max_w
            ax.add_patch(
                mpatches.Rectangle(
                    (bar_x0, y - 0.28),
                    bw,
                    0.56,
                    facecolor="#444444",
                    edgecolor="none",
                )
            )
            lbl_x = bar_x0 + bw + 0.012 * max_x
        else:
            lbl_x = bar_x0

        if bool(row["has_truncated_or_pseudo"]):
            ax.scatter([xt], [y], marker="^", s=22, color=OKABE_ITO["vermilion"], zorder=6)

        ax.text(
            lbl_x,
            y,
            str(row["short_label"]),
            ha="left",
            va="center",
            fontsize=6.0,
            fontweight="bold" if is_cohort else "normal",
            color="#111111" if is_cohort else "#555555",
        )

    ax.set_xlim(-0.02 * max_x, bar_x0 + bar_max_w + 0.72 * max_x)
    ax.set_ylim(-5.4 if panel.gene == "merA" else -4.6, n_tips + 0.6)
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
    ax.set_xlabel("Substitutions per site", fontsize=7.0)
    role_lbl = "Primary" if panel.gene == "merA" else "Secondary"
    model_lbl = str(panel.summary.get("tree", {}).get("best_fit_model", ""))
    ax.set_title(
        f"{panel_letter}. {panel.gene} ({role_lbl}, IQ-TREE2 {model_lbl})",
        loc="left",
        fontsize=8.5,
    )

    summary_txt = "\n".join(panel.motif_summary_lines)
    ax.text(
        0.01,
        0.015,
        summary_txt,
        transform=ax.transAxes,
        ha="left",
        va="bottom",
        fontsize=5.6,
        bbox={
            "boxstyle": "round,pad=0.32",
            "facecolor": "#F8F9FA",
            "edgecolor": "#CCCCCC",
            "alpha": 0.96,
        },
    )


def render_fig3_phylogeny(panels: list[PhyloTreePanelData], out_dir: Path) -> list[Path]:
    """Render Figure 3: merA primary & arsC secondary phylogenies + strips + motifs (2-col, 7.2 in)."""
    fig = plt.figure(figsize=(7.2, 8.0))
    n_tips_top = len(panels[0].tip_order)
    n_tips_bot = len(panels[1].tip_order)
    gs = fig.add_gridspec(2, 1, height_ratios=[n_tips_top + 4.8, n_tips_bot + 4.8], hspace=0.26)

    for idx, (panel, letter) in enumerate(zip(panels, ("A", "B"), strict=True)):
        ax = fig.add_subplot(gs[idx, 0])
        _draw_phylo_panel(ax, panel, letter)

    legend_handles = [
        mpatches.Patch(color=OKABE_ITO["vermilion"], label="Grp: A (Wastewater)"),
        mpatches.Patch(color=OKABE_ITO["blue"], label="Grp: B (Baseline)"),
        mpatches.Patch(color=OKABE_ITO["purple"], label="Grp: Mixed A/B"),
        mpatches.Patch(color=OKABE_ITO["green"], label="Reg: East Asia"),
        mpatches.Patch(color=OKABE_ITO["sky"], label="Reg: Europe"),
        mpatches.Patch(color="#AA4499", label="Reg: Mixed"),
        mpatches.Patch(color="#DDCC77", label="Reg: Other"),
        mpatches.Patch(color=OKABE_ITO["navy"], label="Host: Enterobact."),
        mpatches.Patch(color=OKABE_ITO["amber"], label="Host: Moraxell."),
        mpatches.Patch(color="#44AA99", label="Host: Pseudomon."),
        Line2D(
            [0],
            [0],
            marker="^",
            color="w",
            markerfacecolor=OKABE_ITO["vermilion"],
            markersize=6,
            label="Truncated/pseudogene",
        ),
    ]
    fig.legend(
        handles=legend_handles,
        loc="lower center",
        ncol=4,
        frameon=True,
        fontsize=6.0,
        bbox_to_anchor=(0.5, -0.055),
    )
    return _save_figure(fig, out_dir, "fig3_phylogeny_motifs")


def render_fig4_cohort_overview(data: Fig4CohortData, out_dir: Path) -> list[Path]:
    """Render Figure 4: cohort selection funnel + region x ecological group (2-column, 7.2 in)."""
    fig = plt.figure(figsize=(7.2, 3.8))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.1, 1.0], wspace=0.42)
    ax_f = fig.add_subplot(gs[0, 0])
    ax_r = fig.add_subplot(gs[0, 1])

    # Panel A: Funnel
    f_df = data.funnel_df.copy()
    step_labels = {
        "0_raw_plsdb_nuccore": "0. Raw PLSDB",
        "1_active_plasmid_status": "1. Active status",
        "2_complete_circular_length": "2. Circular/complete",
        "3_explicit_source_and_country": "3. Source + country",
        "4_ontology_group_a_or_b": "4. Group A / B",
        "5_target_host_families": "5. Target families",
        "6_dereplicated_mash_sourmash": "6. Dereplicated",
        "7_covariate_matched_sampling": "7. Matched sample",
        "8_genbank_fetched_verified": "8. GBK verified",
    }
    labels = [step_labels.get(str(s), str(s)) for s in f_df["step"]]
    rem = f_df["remaining"].to_numpy(dtype=float)
    exc = f_df["excluded"].to_numpy(dtype=int)
    y_pos = np.arange(len(f_df))[::-1]

    bars = ax_f.barh(y_pos, rem, color=OKABE_ITO["blue"], alpha=0.88, height=0.68)
    bars[-1].set_color(OKABE_ITO["green"])
    ax_f.set_xscale("log")
    ax_f.set_xlim(100.0, max(rem) * 14.0)
    ax_f.set_yticks(y_pos)
    ax_f.set_yticklabels(labels, fontsize=6.8)
    ax_f.set_xlabel("Remaining plasmids (log10 scale)")
    ax_f.set_title("A. Cohort Selection Funnel", fontsize=8.5)
    for y, r_val, e_val in zip(y_pos, rem, exc, strict=True):
        suffix = f" (-{e_val:,})" if e_val > 0 else ""
        ax_f.text(r_val * 1.15, y, f"{int(r_val):,}{suffix}", va="center", ha="left", fontsize=6.2)

    # Panel B: Region x Group grouped horizontal bars
    r_df = data.region_group_df.copy()
    ry = np.arange(len(r_df))[::-1]
    h = 0.36
    ga = r_df["group_a"].to_numpy(dtype=int)
    gb = r_df["group_b"].to_numpy(dtype=int)
    ax_r.barh(
        ry + h / 2.0,
        ga,
        height=h,
        color=OKABE_ITO["vermilion"],
        label=f"Wastewater-assoc. (A, n={data.final_n_group_a})",
    )
    ax_r.barh(
        ry - h / 2.0,
        gb,
        height=h,
        color=OKABE_ITO["blue"],
        label=f"Baseline (B, n={data.final_n_group_b})",
    )
    max_reg = max(1, int(max(ga.max(), gb.max())))
    ax_r.set_xlim(0.0, max_reg * 1.32)
    ax_r.set_yticks(ry)
    ax_r.set_yticklabels(r_df["region"].astype(str).tolist(), fontsize=6.8)
    ax_r.set_xlabel("Plasmids (n)")
    ax_r.set_title(f"B. Region x Ecological Group (n={data.final_total})", fontsize=8.5)
    for y, a_v, b_v in zip(ry, ga, gb, strict=True):
        ax_r.text(max(a_v, b_v) + 2.5, y, f"A={a_v}, B={b_v}", va="center", ha="left", fontsize=6.0)
    ax_r.legend(loc="lower right", frameon=True, fontsize=6.2)

    return _save_figure(fig, out_dir, "fig4_cohort_overview")


def render_fig5_ladder_and_groups(data: Fig5LadderAndGroupData, out_dir: Path) -> list[Path]:
    """Render Figure 5: H1 adjustment ladder + exploratory group effects (2-column, 7.2 in)."""
    fig = plt.figure(figsize=(7.2, 3.8))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.15, 1.0], wspace=0.45)
    ax_l = fig.add_subplot(gs[0, 0])
    ax_g = fig.add_subplot(gs[0, 1])

    # Panel A: H1 Adjustment Ladder
    lad = data.ladder_df
    y_idx = np.arange(len(lad))[::-1]
    ax_l.axvline(1.0, color="#666666", linestyle="--", linewidth=1.0)
    ax_l.errorbar(
        lad["arg_aor"],
        y_idx + 0.14,
        xerr=[lad["arg_aor"] - lad["arg_ci_low"], lad["arg_ci_high"] - lad["arg_aor"]],
        fmt="o",
        color=OKABE_ITO["blue"],
        capsize=3,
        markersize=5,
        label="Primary ARG aOR (MRG outcome)",
    )
    has_len = lad["len_doubling_aor"].notna()
    if has_len.any():
        sub_l = lad[has_len]
        y_sub = y_idx[has_len.to_numpy()]
        ax_l.errorbar(
            sub_l["len_doubling_aor"],
            y_sub - 0.14,
            xerr=[
                sub_l["len_doubling_aor"] - sub_l["len_doubling_ci_low"],
                sub_l["len_doubling_ci_high"] - sub_l["len_doubling_aor"],
            ],
            fmt="s",
            color=OKABE_ITO["vermilion"],
            capsize=3,
            markersize=4.5,
            label="Length doubling OR (log2 len)",
        )
    ax_l.set_xscale("log")
    ax_l.set_xlim(0.28, 140.0)
    ax_l.set_yticks(y_idx)
    ax_l.set_yticklabels(lad["step_label"].tolist(), fontsize=6.8)
    ax_l.set_ylim(-1.25, len(lad) - 0.35)
    ax_l.set_xlabel("Odds Ratio (95% profile CI, log scale)")
    ax_l.set_title(f"A. H1 Firth Adjustment Ladder (n={data.n_plasmids})", fontsize=8.5)
    for y, row in zip(y_idx, lad.itertuples(), strict=True):
        ax_l.text(
            125.0,
            y + 0.14,
            f"aOR={row.arg_aor:.2f}, EPV={row.epv:.1f}",
            ha="right",
            va="center",
            fontsize=5.8,
            color=OKABE_ITO["blue"],
        )
    ax_l.legend(loc="lower left", frameon=True, fontsize=5.8)

    # Panel B: Exploratory Group Effects
    ge = data.group_effects_df
    endpoints = ["MRG carriage", "Primary ARG carriage", "intI1 carriage"]
    y_base = np.arange(len(endpoints))[::-1]
    ax_g.axvline(1.0, color="#666666", linestyle="--", linewidth=1.0)
    for idx, ep in enumerate(endpoints):
        yb = y_base[idx]
        c_row = ge[(ge["endpoint_label"] == ep) & (ge["model_type"] == "Crude Fisher")].iloc[0]
        a_row = ge[(ge["endpoint_label"] == ep) & (ge["model_type"] == "Adjusted Firth")].iloc[0]
        ax_g.errorbar(
            c_row["or_val"],
            yb + 0.14,
            xerr=[[c_row["or_val"] - c_row["ci_low"]], [c_row["ci_high"] - c_row["or_val"]]],
            fmt="o",
            mfc="white",
            color=OKABE_ITO["grey"],
            ecolor=OKABE_ITO["grey"],
            capsize=3,
            markersize=5,
            label="Crude Fisher OR" if idx == 0 else None,
        )
        ax_g.errorbar(
            a_row["or_val"],
            yb - 0.14,
            xerr=[[a_row["or_val"] - a_row["ci_low"]], [a_row["ci_high"] - a_row["or_val"]]],
            fmt="s",
            color=OKABE_ITO["green"],
            ecolor=OKABE_ITO["green"],
            capsize=3,
            markersize=5,
            label="Adjusted Firth aOR" if idx == 0 else None,
        )
        ax_g.text(
            135.0,
            yb - 0.14,
            f"aOR={a_row['or_val']:.2f} (p={a_row['pvalue_display']})",
            ha="right",
            va="center",
            fontsize=5.8,
            color="#111111",
        )

    ax_g.set_xscale("log")
    ax_g.set_xlim(0.4, 155.0)
    ax_g.set_yticks(y_base)
    ax_g.set_yticklabels(endpoints, fontsize=7.0)
    ax_g.set_ylim(-0.95, len(endpoints) - 0.3)
    ax_g.set_xlabel("Group A vs. Group B Odds Ratio (log scale)")
    ax_g.set_title(
        "B. Ecological Group Effects\n[EXPLORATORY / RESULTS-INFORMED]",
        fontsize=8.0,
        color=OKABE_ITO["vermilion"],
    )
    ax_g.legend(loc="lower left", frameon=True, fontsize=5.8)

    return _save_figure(fig, out_dir, "fig5_h1_ladder_group_effects")


def render_fig6_synteny_maps(data: Fig6SyntenyData, out_dir: Path) -> list[Path]:
    """Render Figure 6: Linear maps of top dual-carrier plasmids on one kb scale (2-col, 7.2 in)."""
    n_p = len(data.plasmids)
    fig, ax = plt.subplots(figsize=(7.2, 1.05 + 0.72 * n_p))
    x_max = math.ceil(data.max_length_kb / 25.0) * 25.0

    for idx, trk in enumerate(data.plasmids):
        y = float(n_p - 1 - idx)
        # Backbone line
        ax.plot([0.0, trk.length_kb], [y, y], color="#444444", linewidth=2.2, zorder=2)

        grp_short = (
            "Group A (Wastewater)" if trk.isolation_group == GROUP_A_KEY else "Group B (Baseline)"
        )
        tn21_tag = " | Tn21-like" if trk.tn21_like else ""
        hdr = (
            f"{trk.plasmid_accession} | {grp_short} | {trk.host_family} | "
            f"{trk.length_kb:.1f} kb{tn21_tag} | MRG={trk.n_mrg}, ARG={trk.n_arg}, min d={trk.min_midpoint_dist_kb:.1f} kb"
        )
        ax.text(
            0.0,
            y + 0.36,
            hdr,
            ha="left",
            va="bottom",
            fontsize=6.4,
            fontweight="bold",
            color="#222222",
        )

        fdf = trk.features_df
        if not fdf.empty:
            is_df = fdf[fdf["feature_class"] == "IS"]
            if not is_df.empty:
                ax.scatter(
                    is_df["midpoint_kb"],
                    np.full(len(is_df), y - 0.14),
                    marker="|",
                    s=36,
                    color=OKABE_ITO["amber"],
                    linewidths=1.0,
                    zorder=3,
                )
            rel_df = fdf[fdf["feature_class"] == "RELAXASE"]
            if not rel_df.empty:
                ax.scatter(
                    rel_df["midpoint_kb"],
                    np.full(len(rel_df), y - 0.25),
                    marker="v",
                    s=26,
                    color=OKABE_ITO["purple"],
                    zorder=4,
                )
            mrg_df = fdf[fdf["feature_class"] == "MRG"]
            if not mrg_df.empty:
                ax.scatter(
                    mrg_df["midpoint_kb"],
                    np.full(len(mrg_df), y + 0.13),
                    marker="^",
                    s=24,
                    color=OKABE_ITO["green"],
                    zorder=4,
                )
            arg_df = fdf[fdf["feature_class"] == "ARG"]
            if not arg_df.empty:
                ax.scatter(
                    arg_df["midpoint_kb"],
                    np.full(len(arg_df), y + 0.23),
                    marker="s",
                    s=20,
                    color=OKABE_ITO["blue"],
                    zorder=4,
                )
            int_df = fdf[fdf["feature_class"] == "INTI1"]
            if not int_df.empty:
                ax.scatter(
                    int_df["midpoint_kb"],
                    np.full(len(int_df), y + 0.23),
                    marker="D",
                    s=28,
                    color=OKABE_ITO["vermilion"],
                    edgecolor="#111111",
                    linewidth=0.5,
                    zorder=5,
                )

    ax.set_xlim(-5.0, x_max + 5.0)
    ax.set_ylim(-1.05, n_p - 0.15)
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
    ax.set_xlabel("Plasmid coordinate (kb, shared linear scale)")
    ax.set_title(
        f"Linear Maps of Top {n_p} Dual-Carrier Plasmids (MRG, ARG, intI1, IS, Relaxase)",
        fontsize=8.8,
        pad=8,
    )
    legend_handles = [
        Line2D(
            [0],
            [0],
            marker="^",
            color="w",
            markerfacecolor=OKABE_ITO["green"],
            markersize=6,
            label="MRG",
        ),
        Line2D(
            [0],
            [0],
            marker="s",
            color="w",
            markerfacecolor=OKABE_ITO["blue"],
            markersize=5.5,
            label="ARG",
        ),
        Line2D(
            [0],
            [0],
            marker="D",
            color="w",
            markerfacecolor=OKABE_ITO["vermilion"],
            markeredgecolor="#111111",
            markersize=5.5,
            label="intI1",
        ),
        Line2D(
            [0],
            [0],
            marker="|",
            color=OKABE_ITO["amber"],
            markersize=8,
            linestyle="None",
            markeredgewidth=1.4,
            label="IS element (ISfinder)",
        ),
        Line2D(
            [0],
            [0],
            marker="v",
            color="w",
            markerfacecolor=OKABE_ITO["purple"],
            markersize=6,
            label="Relaxase (GenBank CDS)",
        ),
    ]
    ax.legend(handles=legend_handles, loc="lower center", ncol=5, frameon=True, fontsize=6.3)
    return _save_figure(fig, out_dir, "fig6_plasmid_synteny_maps")


def render_figs1_sensitivity_forest(df: pd.DataFrame, out_dir: Path) -> list[Path]:
    """Render Supplement Figure S1: Sensitivity forest plot across all grid/jackknife checks (2-col)."""
    n_rows = len(df)
    fig, ax = plt.subplots(figsize=(7.2, max(4.5, 0.23 * n_rows + 1.1)))
    y_pos = np.arange(n_rows)[::-1]

    ax.axvline(1.0, color="#666666", linestyle="--", linewidth=1.0)
    for y, row in zip(y_pos, df.itertuples(), strict=True):
        f_or = float(row.fisher_or_display)
        if np.isfinite(f_or) and f_or > 0.0:
            ax.scatter(
                [f_or],
                [y + 0.12],
                marker="D",
                s=16,
                facecolors="white",
                edgecolors=OKABE_ITO["grey"],
                zorder=3,
            )
        adj_or = float(row.firth_adj_or)
        lo = float(row.firth_adj_ci_low)
        hi = float(row.firth_adj_ci_high)
        if np.isfinite(adj_or) and np.isfinite(lo) and np.isfinite(hi):
            ax.errorbar(
                adj_or,
                y - 0.10,
                xerr=[[max(0.0, adj_or - lo)], [max(0.0, hi - adj_or)]],
                fmt="o",
                color=OKABE_ITO["blue"],
                ecolor=OKABE_ITO["blue"],
                capsize=2,
                markersize=3.8,
                zorder=4,
            )

    labels = [f"{r.analysis} (n={int(r.n_plasmids)})" for r in df.itertuples()]
    ax.set_xscale("log")
    ax.set_xlim(0.2, 28.0)
    ax.set_yticks(y_pos)
    ax.set_yticklabels(labels, fontsize=6.0)
    ax.set_ylim(-2.2, n_rows - 0.2)
    ax.set_xlabel("Odds Ratio for MRG ~ Primary ARG (95% profile CI, log scale)")
    n_sig = int(df["significant_bh"].sum())
    ax.set_title(
        f"Figure S1. Sensitivity Analysis Forest (n={n_rows} specifications; {n_sig} adjusted BH-significant)",
        fontsize=8.5,
    )
    legend_handles = [
        Line2D(
            [0],
            [0],
            marker="D",
            color="w",
            markerfacecolor="white",
            markeredgecolor=OKABE_ITO["grey"],
            markersize=5,
            label="Crude Fisher OR",
        ),
        Line2D(
            [0],
            [0],
            marker="o",
            color=OKABE_ITO["blue"],
            markersize=5,
            label="Adjusted Firth aOR (95% CI)",
        ),
    ]
    ax.legend(handles=legend_handles, loc="lower right", frameon=True, fontsize=6.5)
    return _save_figure(fig, out_dir, "figS1_sensitivity_forest")


def render_figs2_balance(df: pd.DataFrame, out_dir: Path, smd_thresh: float = 0.10) -> list[Path]:
    """Render Supplement Figure S2: Covariate balance Love plot (1-column, 3.5 in)."""
    n_rows = len(df)
    fig, ax = plt.subplots(figsize=(3.5, 5.1))
    y_pos = np.arange(n_rows)[::-1]

    ax.axvline(
        smd_thresh,
        color="#666666",
        linestyle="--",
        linewidth=1.0,
        label=f"|SMD| = {smd_thresh:.2f}",
    )
    matched = df["matched_covariate"].astype(bool).to_numpy()
    smds = df["abs_smd"].to_numpy(dtype=float)

    ax.scatter(
        smds[matched],
        y_pos[matched],
        s=24,
        color=OKABE_ITO["blue"],
        label="Matched / cohort-balanced",
        zorder=4,
    )
    ax.scatter(
        smds[~matched],
        y_pos[~matched],
        s=24,
        marker="^",
        color=OKABE_ITO["vermilion"],
        label="Unmatched observational",
        zorder=4,
    )
    ax.hlines(y_pos, 0.0, smds, color="#CCCCCC", linewidth=0.8, zorder=2)

    ax.set_xlim(0.0, max(1.02, float(smds.max()) * 1.15))
    ax.set_ylim(-1.2, n_rows - 0.3)
    ax.set_yticks(y_pos)
    ax.set_yticklabels(df["display_label"].tolist(), fontsize=5.8)
    ax.set_xlabel("|Standardized Mean Difference|")
    ax.set_title("Figure S2. Covariate Balance (Love Plot)", fontsize=8.3)
    ax.legend(loc="lower right", frameon=True, fontsize=5.8)
    return _save_figure(fig, out_dir, "figS2_covariate_balance")


def render_figs3_per_gene_hits(data: SupplementPerGeneData, out_dir: Path) -> list[Path]:
    """Render Supplement Figure S3: Per-gene hits by ecological group (2-column, 7.2 in)."""
    fig = plt.figure(figsize=(7.2, 5.4))
    gs = fig.add_gridspec(1, 3, width_ratios=[1.0, 1.0, 0.85], wspace=0.45)
    panels = [
        (fig.add_subplot(gs[0, 0]), data.mrg_df, "A. Top MRG Symbols"),
        (fig.add_subplot(gs[0, 1]), data.arg_primary_df, "B. Top Primary ARG Symbols"),
        (fig.add_subplot(gs[0, 2]), data.integron_biocide_df, "C. intI1 & QAC/Biocide"),
    ]
    for idx, (ax, sub, title) in enumerate(panels):
        y_pos = np.arange(len(sub))[::-1]
        ga = sub["group_a"].to_numpy(dtype=int)
        gb = sub["group_b"].to_numpy(dtype=int)
        ax.barh(
            y_pos,
            ga,
            color=OKABE_ITO["vermilion"],
            label="Group A (Wastewater)" if idx == 0 else None,
        )
        ax.barh(
            y_pos,
            gb,
            left=ga,
            color=OKABE_ITO["blue"],
            label="Group B (Baseline)" if idx == 0 else None,
        )
        max_tot = max(1, int((ga + gb).max()))
        ax.set_xlim(0.0, max_tot * 1.38)
        ax.set_yticks(y_pos)
        ax.set_yticklabels(sub["gene_symbol"].tolist(), fontsize=6.4)
        ax.set_xlabel("Hit count")
        ax.set_title(title, fontsize=8.0)
        for y, tot, nt in zip(y_pos, ga + gb, sub["n_trunc"].to_numpy(dtype=int), strict=True):
            t_note = f" ({nt}*)" if nt > 0 else ""
            ax.text(
                tot + max_tot * 0.025,
                y,
                f"{int(tot)}{t_note}",
                va="center",
                ha="left",
                fontsize=5.8,
            )

    fig.legend(loc="lower center", ncol=2, frameon=True, fontsize=6.8, bbox_to_anchor=(0.5, -0.02))
    fig.text(
        0.5,
        -0.06,
        "* Parenthetical count denotes truncated/pseudogene hits.",
        ha="center",
        va="top",
        fontsize=6.2,
        color="#444444",
    )
    return _save_figure(fig, out_dir, "figS3_per_gene_hits")


def render_figs4_concordance(df: pd.DataFrame, out_dir: Path) -> list[Path]:
    """Render Supplement Figure S4: PLSDB & blastx/blastp concordance (1-column, 3.5 in)."""
    fig = plt.figure(figsize=(3.5, 4.7))
    gs = fig.add_gridspec(2, 1, height_ratios=[1.15, 1.0], hspace=0.50)
    ax_top = fig.add_subplot(gs[0, 0])
    ax_bot = fig.add_subplot(gs[1, 0])

    n_rows = len(df)
    y_pos = np.arange(n_rows)[::-1]
    bp = df["both_pos"].to_numpy(dtype=float)
    oo = df["ours_only"].to_numpy(dtype=float)
    co = df["comp_only"].to_numpy(dtype=float)

    ax_top.barh(y_pos, bp, color=OKABE_ITO["green"], label="Both+")
    ax_top.barh(y_pos, oo, left=bp, color=OKABE_ITO["vermilion"], label="Primary only")
    ax_top.barh(y_pos, co, left=bp + oo, color=OKABE_ITO["sky"], label="Comparator only")
    ax_top.set_yticks(y_pos)
    ax_top.set_yticklabels(df["comparison"].tolist(), fontsize=5.7)
    ax_top.set_ylim(-2.0, n_rows - 0.3)
    ax_top.set_xlabel("Positive-plasmid count (out of n=500)")
    ax_top.set_title("A. Positive Call Concordance", fontsize=8.0)
    ax_top.legend(loc="lower right", ncol=3, frameon=True, fontsize=5.2)

    kappas = df["kappa"].to_numpy(dtype=float)
    agrees = df["agreement"].to_numpy(dtype=float)
    ax_bot.hlines(y_pos, 0.7, kappas, color="#BBBBBB", linewidth=1.0)
    ax_bot.scatter(kappas, y_pos, s=26, color=OKABE_ITO["blue"], label="Cohen's kappa", zorder=4)
    ax_bot.scatter(
        agrees, y_pos, s=22, marker="^", color=OKABE_ITO["amber"], label="Agreement", zorder=4
    )
    for y, k_v, sc in zip(y_pos, kappas, df["scope"].tolist(), strict=True):
        ax_bot.text(
            k_v - 0.015, y, f"{k_v:.3f} ({sc.split()[0]})", ha="right", va="center", fontsize=5.2
        )
    ax_bot.set_xlim(0.68, 1.03)
    ax_bot.set_yticks(y_pos)
    ax_bot.set_yticklabels(df["comparison"].tolist(), fontsize=5.7)
    ax_bot.set_ylim(-2.0, n_rows - 0.3)
    ax_bot.set_xlabel("Score")
    ax_bot.set_title("B. Cohen's Kappa & Agreement", fontsize=8.0)
    ax_bot.legend(loc="lower left", ncol=2, frameon=True, fontsize=5.2)

    return _save_figure(fig, out_dir, "figS4_concordance")


def generate_all_figures(results_dir: Path, out_dir: Path) -> list[Path]:
    """Generate all main (Fig 1-6) and supplement (Fig S1-S4) figures from results/."""
    _configure_matplotlib()
    written: list[Path] = []
    written.extend(render_fig1_matrix(load_fig1_matrix_data(results_dir), out_dir))
    written.extend(render_fig2_h4_proximity(load_fig2_h4_data(results_dir), out_dir))
    written.extend(render_fig3_phylogeny(load_fig3_phylo_data(results_dir), out_dir))
    written.extend(render_fig4_cohort_overview(load_fig4_cohort_data(results_dir), out_dir))
    written.extend(
        render_fig5_ladder_and_groups(load_fig5_ladder_and_group_data(results_dir), out_dir)
    )
    written.extend(render_fig6_synteny_maps(load_fig6_synteny_data(results_dir), out_dir))
    written.extend(
        render_figs1_sensitivity_forest(load_supplement_sensitivity(results_dir), out_dir)
    )
    written.extend(render_figs2_balance(load_supplement_balance(results_dir), out_dir))
    written.extend(render_figs3_per_gene_hits(load_supplement_per_gene_hits(results_dir), out_dir))
    written.extend(render_figs4_concordance(load_supplement_concordance(results_dir), out_dir))
    return written


def main() -> None:
    """CLI entrypoint for Phase 5a figure generation."""
    parser = argparse.ArgumentParser(
        description="Generate main and supplementary figures strictly from results/ outputs."
    )
    parser.add_argument(
        "--config",
        type=Path,
        default=Path("config/config.yaml"),
        help="Optional config.yaml used only to resolve paths.results.",
    )
    parser.add_argument(
        "--results-dir",
        type=Path,
        default=None,
        help="Override results directory (defaults to paths.results in config or 'results').",
    )
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=None,
        help="Override figure output directory (defaults to <results-dir>/figures).",
    )
    args = parser.parse_args()
    if args.results_dir is not None:
        results_dir = args.results_dir.resolve()
    elif args.config.exists():
        cfg = load_config(args.config.resolve())
        results_dir = resolve_path(cfg["paths"]["results"])
    else:
        results_dir = Path("results").resolve()
    out_dir = args.out_dir.resolve() if args.out_dir is not None else results_dir / "figures"

    written = generate_all_figures(results_dir, out_dir)
    for path in written:
        size_kb = path.stat().st_size / 1024.0
        sys.stdout.write(f"{path} ({size_kb:.1f} KB)\n")


if __name__ == "__main__":
    main()
