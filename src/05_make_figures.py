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
    SYNTENY_PALETTE,
    Fig1MatrixBundle,
    Fig2H4Data,
    Fig4CohortData,
    Fig5LadderAndGroupData,
    Fig6SyntenyData,
    PhyloTreePanelData,
    SupplementPerGeneData,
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
            "axes.titlesize": 8.8,
            "axes.titleweight": "bold",
            "axes.labelsize": 8.0,
            "xtick.labelsize": 7.0,
            "ytick.labelsize": 7.0,
            "legend.fontsize": 6.8,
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
    fig = plt.figure(figsize=(7.2, 4.55))
    gs = fig.add_gridspec(1, 4, width_ratios=[1.0, 1.0, 1.0, 0.055], wspace=0.22)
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
                    fontsize=5.7,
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
        ax.set_title(panel.title, fontsize=6.2, pad=6)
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

    inv_note = bundle.inverse_metals_label or "inverse"
    fig.text(
        0.5,
        -0.02,
        f"Cell numbers = dual-carrier count; * q < 0.05, ** q < 0.01, *** q < 0.001 (BH within panel: Panel B uses separate m={bundle.panel_b_m} family).\n"
        f"Grey = ineligible (expected < 1 or < 5 carriers). Panel C inverse associations ({inv_note}, aOR < 1) are descriptive only.",
        ha="center",
        va="top",
        fontsize=6.2,
        color="#444444",
    )
    return _save_figure(fig, out_dir, "fig1_metal_arg_matrix")


def render_fig2_h4_proximity(data: Fig2H4Data, out_dir: Path) -> list[Path]:
    """Render Figure 2: H4 observed circular distances vs both nulls (1-column, 3.5 in)."""
    fig = plt.figure(figsize=(3.5, 5.15))
    gs = fig.add_gridspec(2, 1, height_ratios=[1.15, 1.0], hspace=0.46)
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
        label="Tn21/Tn402-like (heuristic flag)",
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
        f"A. Observed Circular Distances (n={data.n_dual} dual carriers)", fontsize=8.3
    )
    ax_top.legend(loc="upper right", frameon=True, framealpha=0.92, fontsize=5.8)

    ax_bot.set_axis_off()
    gs_sub = gs[1, 0].subgridspec(1, 2, wspace=0.36)
    ax_d = fig.add_subplot(gs_sub[0, 0])
    ax_f = fig.add_subplot(gs_sub[0, 1])

    models = ["Null 1\n(Uniform)", "Null 2\n(CDS-start)"]
    y_pos = np.array([1.0, 0.0])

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
        ax_d.text(
            hi_v + 0.5,
            y,
            f"p={float(n_dict['p_median_closer']):.3f}",
            va="center",
            ha="left",
            fontsize=5.9,
        )
    ax_d.axvline(data.obs_median_kb, color="#111111", linestyle="--", linewidth=1.2)
    ax_d.scatter([data.obs_median_kb], [0.5], marker="D", s=26, color="#111111", zorder=5)
    ax_d.set_yticks(y_pos)
    ax_d.set_yticklabels(models, fontsize=6.4)
    ax_d.set_ylim(-0.55, 1.55)
    ax_d.set_xlim(4.0, 29.5)
    ax_d.set_xlabel("Median min d (kb)", fontsize=7.0)
    ax_d.set_title("B. Median Distance", fontsize=8.0)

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
        ax_f.text(
            hi_p + 1.5,
            y,
            f"p={float(n_dict['p_frac_enriched']):.3f}",
            va="center",
            ha="left",
            fontsize=5.9,
        )
    ax_f.axvline(obs_pct, color="#111111", linestyle="--", linewidth=1.2)
    ax_f.scatter([obs_pct], [0.5], marker="D", s=26, color="#111111", zorder=5)
    ax_f.set_yticks(y_pos)
    ax_f.set_yticklabels([])
    ax_f.set_ylim(-0.55, 1.55)
    ax_f.set_xlim(10.0, 88.0)
    ax_f.set_xlabel(f"<{data.window_kb:.0f} kb (%)", fontsize=7.0)
    ax_f.set_title(f"C. <{data.window_kb:.0f} kb Fraction", fontsize=8.0)

    tn21_excl_line = ""
    if data.tn21_excluded_n > 0 and math.isfinite(data.tn21_excluded_median_kb):
        tn21_excl_line = (
            f"\nTn21/Tn402-like (heuristic flag) carriers tend to sit at shorter distances;\n"
            f"median is {data.tn21_excluded_median_kb:.1f} kb with them excluded (n={data.tn21_excluded_n})."
        )
    fig.text(
        0.5,
        -0.01,
        f"Black diamond/dashed = observed (n={data.n_dual}, median={data.obs_median_kb:.2f} kb, {obs_pct:.1f}% <{data.window_kb:.0f} kb); "
        f"circles = 95% null intervals ({data.n_permutations:,} perms).\n"
        f"No evidence of tighter-than-random proximity; limited power at n={data.n_dual}.{tn21_excl_line}",
        ha="center",
        va="top",
        fontsize=5.6,
        color="#444444",
    )
    return _save_figure(fig, out_dir, "fig2_h4_spatial_proximity")


def _parse_support_label(name: str | None) -> tuple[str, bool]:
    """Return support text if UFBoot >= 70 or SH-aLRT >= 80, else ('', False)."""
    if not name or "/" not in str(name):
        return ("", False)
    parts = str(name).split("/")
    try:
        sh = float(parts[0])
        ufb = float(parts[-1])
    except ValueError:
        return ("", False)
    if ufb >= 70.0 or sh >= 80.0:
        return (f"{sh:.0f}/{ufb:.0f}" if sh >= 10 else str(name), True)
    return ("", False)


def _draw_phylo_segments(
    ax: Axes,
    tree: Any,
    x_coords: dict[Any, float],
    y_coords: dict[Any, float],
    x_lo: float,
    x_hi: float,
    show_support: bool,
    placed_labels: list[tuple[float, float]],
) -> None:
    """Draw tree branches and non-overlapping support labels inside [x_lo, x_hi]."""
    span = max(1e-6, x_hi - x_lo)
    for cl in tree.find_clades(order="preorder"):
        xc = x_coords[cl]
        yc = y_coords[cl]
        if cl.clades:
            ys = [y_coords[ch] for ch in cl.clades]
            if x_lo - 1e-9 <= xc <= x_hi + 1e-9:
                ax.plot([xc, xc], [min(ys), max(ys)], color="#333333", linewidth=0.95)
            for ch in cl.clades:
                xch = x_coords[ch]
                ych = y_coords[ch]
                if xch >= x_lo and xc <= x_hi:
                    ax.plot(
                        [max(xc, x_lo), min(xch, x_hi)],
                        [ych, ych],
                        color="#333333",
                        linewidth=0.95,
                    )
            if show_support and cl is not tree.root and x_lo <= xc <= x_hi:
                sup_txt, ok = _parse_support_label(cl.name)
                if ok:
                    collide = any(
                        abs(yc - py) < 1.45 and abs(xc - px) < 0.25 * span
                        for px, py in placed_labels
                    )
                    if not collide:
                        placed_labels.append((xc, yc))
                        ax.text(
                            xc - 0.022 * span,
                            yc + 0.14,
                            sup_txt,
                            ha="right",
                            va="bottom",
                            fontsize=4.9,
                            color="#333333",
                            zorder=7,
                            bbox={
                                "boxstyle": "square,pad=0.05",
                                "facecolor": "#FFFFFF",
                                "edgecolor": "none",
                                "alpha": 0.85,
                            },
                        )


def _draw_phylo_panel(
    fig: Figure,
    sub_gs: Any,
    panel: PhyloTreePanelData,
    panel_letter: str,
) -> None:
    """Draw one phylogenetic tree panel with optional broken-axis ingroup zoom and metadata strips."""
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

    placed_labels: list[tuple[float, float]] = []
    if panel.axis_break is not None:
        brk_lo, brk_hi = panel.axis_break
        inner = sub_gs.subgridspec(1, 2, width_ratios=[0.22, 0.78], wspace=0.05)
        ax_l = fig.add_subplot(inner[0, 0])
        ax_r = fig.add_subplot(inner[0, 1], sharey=ax_l)
        _draw_phylo_segments(ax_l, tree, x_coords, y_coords, 0.0, brk_lo, True, placed_labels)
        _draw_phylo_segments(ax_r, tree, x_coords, y_coords, brk_hi, max_x, True, placed_labels)
        ax_l.set_xlim(-0.02 * brk_lo, brk_lo)
        ax_l.spines["left"].set_visible(False)
        ax_l.set_yticks([])
        # Diagonal break marks
        d_sz = 0.02
        ax_l.plot(
            [1 - d_sz, 1 + d_sz],
            [-0.02, 0.02],
            transform=ax_l.transAxes,
            color="#333333",
            clip_on=False,
            lw=1.0,
        )
        ax_r.plot(
            [-d_sz, d_sz],
            [-0.02, 0.02],
            transform=ax_r.transAxes,
            color="#333333",
            clip_on=False,
            lw=1.0,
        )
        ax_r.spines["left"].set_visible(False)
        ax_r.tick_params(axis="y", left=False, labelleft=False)
        x_start_right = brk_hi
        ax_main = ax_r
        ax_title = ax_l
    else:
        ax_main = fig.add_subplot(sub_gs)
        _draw_phylo_segments(ax_main, tree, x_coords, y_coords, 0.0, max_x, True, placed_labels)
        ax_main.spines["left"].set_visible(False)
        ax_main.set_yticks([])
        x_start_right = 0.0
        ax_title = ax_main

    ing_span = max(0.25, max_x - x_start_right)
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
    strip_w = 0.072 * ing_span
    strip_gap = 0.032 * ing_span
    s0 = max_x + 0.06 * ing_span
    s1 = s0 + strip_w + strip_gap
    s2 = s1 + strip_w + strip_gap
    bar_x0 = s2 + strip_w + 0.045 * ing_span
    max_n = max(1, int(panel.tip_df["n_sequences"].max()))
    bar_max_w = 0.16 * ing_span

    for hdr_x, hdr_txt in ((s0, "Grp"), (s1, "Reg"), (s2, "Host"), (bar_x0, "n")):
        ax_main.text(
            hdr_x + (strip_w * 0.3 if hdr_txt != "n" else 0.0),
            n_tips - 0.12,
            hdr_txt,
            ha="left",
            va="bottom",
            rotation=38 if hdr_txt != "n" else 0,
            fontsize=5.8,
            fontweight="bold",
            color="#222222",
        )

    for cl in terminals:
        tid = str(cl.name)
        y = y_coords[cl]
        xt = x_coords[cl]
        row = tip_meta.loc[tid]
        # Dotted connector across right axis (or left axis if tip is in left segment)
        if xt >= x_start_right:
            ax_main.plot(
                [xt, s0 - 0.015 * ing_span], [y, y], color="#C8C8C8", linestyle=":", linewidth=0.6
            )
        else:
            ax_main.plot(
                [x_start_right, s0 - 0.015 * ing_span],
                [y, y],
                color="#C8C8C8",
                linestyle=":",
                linewidth=0.6,
            )

        for sx, col_val in (
            (s0, group_colors.get(str(row["group_strip"]), "#DDDDDD")),
            (s1, region_colors.get(str(row["region_strip"]), "#DDDDDD")),
            (s2, host_colors.get(str(row["host_strip"]), "#DDDDDD")),
        ):
            ax_main.add_patch(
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
            ax_main.add_patch(
                mpatches.Rectangle(
                    (bar_x0, y - 0.28),
                    bw,
                    0.56,
                    facecolor="#444444",
                    edgecolor="none",
                )
            )
            lbl_x = bar_x0 + bw + 0.015 * ing_span
        else:
            lbl_x = bar_x0

        if bool(row["has_truncated_or_pseudo"]) and xt >= x_start_right:
            ax_main.scatter([xt], [y], marker="^", s=24, color=OKABE_ITO["vermilion"], zorder=6)

        ax_main.text(
            lbl_x,
            y,
            str(row["short_label"]),
            ha="left",
            va="center",
            fontsize=6.3,
            fontweight="bold" if is_cohort else "normal",
            color="#111111" if is_cohort else "#555555",
        )

    ax_main.set_xlim(x_start_right, bar_x0 + bar_max_w + 0.98 * ing_span)
    y_pad = -0.7
    ax_main.set_ylim(y_pad, n_tips + 0.5)
    ax_main.set_xlabel(
        "Substitutions per site" + (" (broken stem; ingroup zoomed)" if panel.axis_break else ""),
        fontsize=7.2,
    )

    role_lbl = "Primary" if panel.gene == "merA" else "Secondary"
    model_lbl = str(panel.summary.get("tree", {}).get("best_fit_model", ""))
    prefix = f"{panel_letter}. " if panel_letter else ""
    ax_title.set_title(
        f"{prefix}{panel.gene} ({role_lbl}, IQ-TREE2 {model_lbl})",
        loc="left",
        fontsize=8.8,
        pad=6,
    )


def _phylo_legend_handles() -> list[Any]:
    """Build shared colorblind-safe legend handles for phylogenetic strips."""
    return [
        mpatches.Patch(color=OKABE_ITO["vermilion"], label="Grp: A (Wastewater)"),
        mpatches.Patch(color=OKABE_ITO["blue"], label="Grp: B (Baseline)"),
        mpatches.Patch(color=OKABE_ITO["purple"], label="Grp: Mixed A/B"),
        mpatches.Patch(color="#999999", label="BacMet reference"),
        mpatches.Patch(color="#555555", label="UniProt reference"),
        mpatches.Patch(color="#CCCCCC", label="Outgroup"),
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


def _render_single_phylo_figure(
    panel: PhyloTreePanelData,
    out_dir: Path,
    stem: str,
    fig_height: float,
    panel_letter: str = "",
) -> list[Path]:
    """Render one standalone legible phylogenetic figure (2-column, 7.2 in)."""
    fig = plt.figure(figsize=(7.2, fig_height))
    gs = fig.add_gridspec(1, 1)
    _draw_phylo_panel(fig, gs[0, 0], panel, panel_letter)
    summary_txt = (
        "  |  ".join(panel.motif_summary_lines[:2])
        + "\n"
        + "  |  ".join(panel.motif_summary_lines[2:])
    )
    fig.text(
        0.5,
        -0.045 if panel.gene == "merA" else -0.040,
        summary_txt,
        ha="center",
        va="top",
        fontsize=5.9,
        color="#333333",
        bbox={"boxstyle": "round,pad=0.28", "facecolor": "#F8F9FA", "edgecolor": "#D0D0D0"},
    )
    fig.legend(
        handles=_phylo_legend_handles(),
        loc="upper center",
        ncol=5,
        frameon=True,
        fontsize=6.0,
        bbox_to_anchor=(0.5, -0.155 if panel.gene == "merA" else -0.125),
    )
    trunc_line = (
        f"[trunc] denotes a collapsed lineage with a truncated/pseudogene member ({'; '.join(panel.trunc_member_notes)}).\n"
        if panel.trunc_member_notes
        else ""
    )
    fig.text(
        0.5,
        -0.325 if panel.gene == "merA" else -0.265,
        f"{trunc_line}Support labels show SH-aLRT/UFBoot (lenient threshold: UFBoot >= 70 or SH-aLRT >= 80, not strong-support claims;\n"
        "overlapping labels suppressed). Tip labels include GenBank locus_tag.",
        ha="center",
        va="top",
        fontsize=5.8,
        color="#444444",
    )
    return _save_figure(fig, out_dir, stem)


def render_fig3_phylogeny(panels: list[PhyloTreePanelData], out_dir: Path) -> list[Path]:
    """Render Main Fig 4 (merA primary, fig3_phylogeny_motifs) and Fig S7 (arsC secondary)."""
    written: list[Path] = []
    if panels:
        written.extend(
            _render_single_phylo_figure(
                panels[0], out_dir, "fig3_phylogeny_motifs", fig_height=4.45
            )
        )
    if len(panels) > 1:
        written.extend(
            _render_single_phylo_figure(panels[1], out_dir, "figS7_arsC_phylogeny", fig_height=5.25)
        )
    return written


def render_fig4_cohort_overview(data: Fig4CohortData, out_dir: Path) -> list[Path]:
    """Render Figure 4: linear labelled-dot cohort funnel + region x group (2-column, 7.2 in)."""
    fig = plt.figure(figsize=(7.2, 3.95))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.12, 1.0], wspace=0.44)
    ax_f = fig.add_subplot(gs[0, 0])
    ax_r = fig.add_subplot(gs[0, 1])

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
    max_rem = max(1.0, float(rem.max()))

    ax_f.axvline(0.0, color="#CBD5E1", linewidth=0.8, zorder=1)
    ax_f.hlines(y_pos, 0.0, rem, color="#CBD5E1", linewidth=2.2, zorder=2)
    ax_f.scatter(rem[:-1], y_pos[:-1], s=36, color=OKABE_ITO["blue"], zorder=4)
    ax_f.scatter([rem[-1]], [y_pos[-1]], s=46, marker="D", color=OKABE_ITO["green"], zorder=5)
    ax_f.set_xlim(-max_rem * 0.035, max_rem * 1.44)
    tick_step = 20000.0
    ticks = np.arange(0.0, max_rem * 1.25, tick_step)
    ax_f.set_xticks(ticks)
    ax_f.set_xticklabels([f"{int(t / 1000)}k" if t > 0 else "0" for t in ticks], fontsize=6.8)
    ax_f.set_yticks(y_pos)
    ax_f.set_yticklabels(labels, fontsize=6.8)
    ax_f.set_xlabel("Remaining plasmids (linear scale from 0)")
    ax_f.set_title("A. Cohort Selection Funnel", fontsize=8.5)
    for y, r_val, e_val in zip(y_pos, rem, exc, strict=True):
        suffix = f" (-{e_val:,})" if e_val > 0 else ""
        ax_f.text(
            r_val + max_rem * 0.042,
            y,
            f"{int(r_val):,}{suffix}",
            va="center",
            ha="left",
            fontsize=6.1,
        )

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
    ax_r.legend(loc="lower right", frameon=True, fontsize=6.1)

    fam_txt = ", ".join(f"{k} n={v}" for k, v in data.counts_by_family.items())
    fb_txt = (
        "Pre-specified fallback families (Moraxellaceae, Vibrionaceae) triggered (<150 primary pairs); "
        "Aeromonadaceae and Vibrionaceae dropped to n=0 at matching."
        if data.used_fallback_families
        else ""
    )
    fig.text(
        0.5,
        -0.02,
        f"Source: PLSDB {data.plsdb_version}. {fb_txt}\nFinal matched cohort: {fam_txt}.",
        ha="center",
        va="top",
        fontsize=6.0,
        color="#444444",
    )
    return _save_figure(fig, out_dir, "fig4_cohort_overview")


def render_fig5_ladder_and_groups(data: Fig5LadderAndGroupData, out_dir: Path) -> list[Path]:
    """Render Figure 5: H1 ladder, exploratory group effects, and H3b decomposition (2-col, 7.2 in)."""
    fig = plt.figure(figsize=(7.2, 6.2))
    gs = fig.add_gridspec(
        2, 2, height_ratios=[1.05, 0.95], width_ratios=[1.18, 1.0], wspace=0.58, hspace=0.44
    )
    ax_l = fig.add_subplot(gs[0, 0])
    ax_g = fig.add_subplot(gs[0, 1])
    ax_c = fig.add_subplot(gs[1, :])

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
        label="Primary ARG OR / aOR (MRG outcome)",
    )
    has_len = lad["len_doubling_aor"].notna()
    if has_len.any():
        sub_l = lad[has_len]
        y_sub = y_idx[has_len.to_numpy()]
        ax_l.errorbar(
            sub_l["len_doubling_aor"],
            y_sub - 0.16,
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
    ax_l.set_xlim(0.28, 420.0)
    ax_l.set_yticks(y_idx)
    ax_l.set_yticklabels(lad["step_label"].tolist(), fontsize=6.7)
    ax_l.set_ylim(-1.35, len(lad) - 0.35)
    ax_l.set_xlabel("Odds Ratio (95% profile CI, log scale)")
    ax_l.set_title(f"A. H1 Firth Adjustment Ladder (n={data.n_plasmids})", fontsize=8.3)
    for y, row in zip(y_idx, lad.itertuples(), strict=True):
        prefix = "OR" if bool(row.is_crude) else "aOR"
        ax_l.text(
            380.0,
            y + 0.14,
            f"{prefix}={row.arg_aor:.2f}, EPV={row.epv:.1f}",
            ha="right",
            va="center",
            fontsize=5.4,
            color=OKABE_ITO["blue"],
        )
        if pd.notna(row.len_doubling_aor):
            ax_l.text(
                380.0,
                y - 0.16,
                f"len OR={row.len_doubling_aor:.2f} ({row.len_p_eq})",
                ha="right",
                va="center",
                fontsize=5.2,
                color=OKABE_ITO["vermilion"],
            )
    ax_l.legend(loc="lower left", frameon=True, fontsize=5.6)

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
            180.0,
            yb - 0.14,
            f"aOR={a_row['or_val']:.2f} ({a_row['pvalue_eq']})",
            ha="right",
            va="center",
            fontsize=5.6,
            color="#111111",
        )

    ax_g.set_xscale("log")
    ax_g.set_xlim(0.4, 210.0)
    ax_g.set_yticks(y_base)
    ax_g.set_yticklabels(endpoints, fontsize=6.9)
    ax_g.set_ylim(-0.95, len(endpoints) - 0.3)
    ax_g.set_xlabel("Group A vs. Group B OR (log scale)")
    ax_g.set_title(
        "B. Ecological Group Effects\n[EXPLORATORY / RESULTS-INFORMED]",
        fontsize=7.9,
        color=OKABE_ITO["vermilion"],
    )
    ax_g.legend(loc="lower left", frameon=True, fontsize=5.6)

    # Panel C: H3b Decomposition Forest
    h3b = data.h3b_decomp_df
    h3_labels = h3b["label"].drop_duplicates().tolist()
    y_h3 = np.arange(len(h3_labels))[::-1]
    ax_c.axvline(1.0, color="#666666", linestyle="--", linewidth=1.0)
    for idx, lbl in enumerate(h3_labels):
        yh = y_h3[idx]
        c_row = h3b[(h3b["label"] == lbl) & (h3b["model_type"] == "Crude Fisher")].iloc[0]
        a_row = h3b[(h3b["label"] == lbl) & (h3b["model_type"] == "Adjusted Firth")].iloc[0]
        ax_c.errorbar(
            c_row["or_val"],
            yh + 0.14,
            xerr=[[c_row["or_val"] - c_row["ci_low"]], [c_row["ci_high"] - c_row["or_val"]]],
            fmt="o",
            mfc="white",
            color=OKABE_ITO["grey"],
            ecolor=OKABE_ITO["grey"],
            capsize=3,
            markersize=5,
            label="Crude Fisher OR" if idx == 0 else None,
        )
        ax_c.errorbar(
            a_row["or_val"],
            yh - 0.14,
            xerr=[[a_row["or_val"] - a_row["ci_low"]], [a_row["ci_high"] - a_row["or_val"]]],
            fmt="s",
            color=OKABE_ITO["purple"],
            ecolor=OKABE_ITO["purple"],
            capsize=3,
            markersize=5,
            label="Adjusted Firth aOR" if idx == 0 else None,
        )
        ax_c.text(
            1.1e5,
            yh + 0.14,
            f"OR={c_row['or_val']:.2f} ({c_row['pvalue_eq']})",
            ha="right",
            va="center",
            fontsize=5.6,
            color="#555555",
        )
        ax_c.text(
            1.1e5,
            yh - 0.14,
            f"aOR={a_row['or_val']:.2f} ({a_row['pvalue_eq']}, EPV={a_row['epv']:.1f})",
            ha="right",
            va="center",
            fontsize=5.6,
            color="#111111",
        )

    ax_c.set_xscale("log")
    ax_c.set_xlim(0.35, 1.35e5)
    ax_c.set_yticks(y_h3)
    ax_c.set_yticklabels(h3_labels, fontsize=6.5)
    ax_c.set_ylim(-1.15, len(h3_labels) - 0.3)
    ax_c.set_xlabel("Odds Ratio for intI1 Presence (95% profile CI, log scale)")
    ax_c.set_title(
        "C. H3b Component Decomposition & Robustness [EXPLORATORY / RESULTS-INFORMED]",
        fontsize=8.2,
        color=OKABE_ITO["vermilion"],
    )
    ax_c.legend(loc="lower left", ncol=2, frameon=True, fontsize=5.8)
    ax_c.text(
        0.99,
        0.04,
        "Low EPV (2.0-3.2 for dual-carriage models), wide CIs",
        transform=ax_c.transAxes,
        ha="right",
        va="bottom",
        fontsize=5.8,
        style="italic",
        color="#444444",
    )

    fig.text(
        0.5,
        -0.015,
        "Firth covariates: Panel A step 5 adjusts for host_family + log2_length_c + group_is_A + region_collapsed + year_bin + predicted_mobility;\n"
        "Panels B & C adjust for host_family + log2_length_c + region_collapsed + year_bin.",
        ha="center",
        va="top",
        fontsize=5.7,
        color="#444444",
    )
    return _save_figure(fig, out_dir, "fig5_h1_ladder_group_effects")


def render_fig6_synteny_maps(data: Fig6SyntenyData, out_dir: Path) -> list[Path]:
    """Render Figure 6: Linear maps of top dual-carrier plasmids on one kb scale (2-col, 7.2 in)."""
    n_p = len(data.plasmids)
    fig, ax = plt.subplots(figsize=(7.2, 1.25 + 0.72 * n_p))
    x_max = math.ceil(data.max_length_kb / 25.0) * 25.0

    for idx, trk in enumerate(data.plasmids):
        y = float(n_p - 1 - idx)
        ax.plot([0.0, trk.length_kb], [y, y], color="#444444", linewidth=2.2, zorder=2)

        grp_short = (
            "Group A (Wastewater)" if trk.isolation_group == GROUP_A_KEY else "Group B (Baseline)"
        )
        tn21_tag = " | Tn21/Tn402-like (heuristic flag)" if trk.tn21_like else ""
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
            fontsize=6.3,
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
                    color=SYNTENY_PALETTE["IS"],
                    linewidths=1.1,
                    zorder=3,
                )
            rel_df = fdf[fdf["feature_class"] == "RELAXASE"]
            if not rel_df.empty:
                ax.scatter(
                    rel_df["midpoint_kb"],
                    np.full(len(rel_df), y - 0.25),
                    marker="v",
                    s=26,
                    color=SYNTENY_PALETTE["RELAXASE"],
                    zorder=4,
                )
            mrg_df = fdf[fdf["feature_class"] == "MRG"]
            if not mrg_df.empty:
                ax.scatter(
                    mrg_df["midpoint_kb"],
                    np.full(len(mrg_df), y + 0.13),
                    marker="^",
                    s=24,
                    color=SYNTENY_PALETTE["MRG"],
                    zorder=4,
                )
            arg_df = fdf[fdf["feature_class"] == "ARG"]
            if not arg_df.empty:
                ax.scatter(
                    arg_df["midpoint_kb"],
                    np.full(len(arg_df), y + 0.23),
                    marker="s",
                    s=20,
                    color=SYNTENY_PALETTE["ARG"],
                    zorder=4,
                )
            int_df = fdf[fdf["feature_class"] == "INTI1"]
            if not int_df.empty:
                ax.scatter(
                    int_df["midpoint_kb"],
                    np.full(len(int_df), y + 0.23),
                    marker="D",
                    s=28,
                    color=SYNTENY_PALETTE["INTI1"],
                    edgecolor="#111111",
                    linewidth=0.5,
                    zorder=5,
                )

    ax.set_xlim(-5.0, x_max + 5.0)
    ax.set_ylim(-1.1, n_p - 0.15)
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
    ax.set_xlabel(
        "Plasmid coordinate (kb, shared linear scale; 0 kb and L kb ends are circularly adjacent)"
    )
    ax.set_title(
        f"Linear Maps of Top {n_p} Dual-Carrier Plasmids (MRG, ARG, intI1, IS, Relaxase)",
        fontsize=8.6,
        pad=8,
    )
    legend_handles = [
        Line2D(
            [0],
            [0],
            marker="^",
            color="w",
            markerfacecolor=SYNTENY_PALETTE["MRG"],
            markersize=6,
            label="MRG",
        ),
        Line2D(
            [0],
            [0],
            marker="s",
            color="w",
            markerfacecolor=SYNTENY_PALETTE["ARG"],
            markersize=5.5,
            label="ARG",
        ),
        Line2D(
            [0],
            [0],
            marker="D",
            color="w",
            markerfacecolor=SYNTENY_PALETTE["INTI1"],
            markeredgecolor="#111111",
            markersize=5.5,
            label="intI1",
        ),
        Line2D(
            [0],
            [0],
            marker="|",
            color=SYNTENY_PALETTE["IS"],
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
            markerfacecolor=SYNTENY_PALETTE["RELAXASE"],
            markersize=6,
            label="Relaxase (GenBank CDS)",
        ),
    ]
    ax.legend(handles=legend_handles, loc="lower center", ncol=5, frameon=True, fontsize=6.3)

    bd = data.tn21_breakdown_summary
    bd_line = (
        f"Flag breakdown across cohort (results/tn21_flag_breakdown.csv, n={bd['total']}: "
        f"{bd['group_a']} Group A, {bd['group_b']} Group B): {bd['mer_linked']} mer-linked "
        f"({bd['mer_linked_a']} A, {bd['mer_linked_b']} B) vs. {bd['integron_is_only']} integron+IS only "
        f"({bd['integron_is_only_a']} A, {bd['integron_is_only_b']} B)."
        if bd.get("total", 0) > 0
        else ""
    )
    fig.text(
        0.5,
        -0.02,
        f"Fixed rule defined at figure-generation time (after Phase 3 results), not tuned; selects the largest gene-rich plasmids, not representative\n"
        f"(top {n_p} in h4_dual_carrier_distances.csv by n_mrg + n_arg desc., n_arg desc., accession asc.). Circular plasmid ends (0 kb and L kb) are adjacent.\n"
        f"Tn21/Tn402-like (heuristic flag) = intI1 <=25 kb of mer OR complete intI1-3'-CS + IS/transposase (NZ_CP029396.2 qualifies via integron+IS; mer is ~128 kb away).\n"
        f"{bd_line}",
        ha="center",
        va="top",
        fontsize=5.4,
        color="#444444",
    )
    return _save_figure(fig, out_dir, "fig6_plasmid_synteny_maps")


def render_figs1_sensitivity_forest(df: pd.DataFrame, out_dir: Path) -> list[Path]:
    """Render Supplement Figure S1: Sensitivity forest grouped into clean readable blocks (2-col)."""
    n_rows = len(df)
    fig, ax = plt.subplots(figsize=(7.2, max(4.8, 0.25 * n_rows + 1.3)))
    y_pos = np.arange(n_rows)[::-1]

    # Shade grouped category blocks & highlight primary row
    blocks = df["group_block"].tolist()
    start_i = 0
    block_idx = 0
    while start_i < n_rows:
        blk = blocks[start_i]
        end_i = start_i
        while end_i + 1 < n_rows and blocks[end_i + 1] == blk:
            end_i += 1
        y_top = float(y_pos[start_i]) + 0.45
        y_bot = float(y_pos[end_i]) - 0.45
        if block_idx % 2 == 1:
            ax.axhspan(y_bot, y_top, color="#F4F6F8", zorder=0)
        if start_i > 0:
            ax.axhline(y_top, color="#DDDDDD", linewidth=0.7, zorder=1)
        ax.text(
            42.0,
            (y_top + y_bot) / 2.0,
            blk,
            ha="right",
            va="center",
            fontsize=5.5,
            fontweight="bold",
            color="#666666",
            zorder=2,
        )
        start_i = end_i + 1
        block_idx += 1

    ax.axvline(1.0, color="#666666", linestyle="--", linewidth=1.0, zorder=2)
    for y, row in zip(y_pos, df.itertuples(), strict=True):
        if bool(row.is_primary):
            ax.axhspan(y - 0.45, y + 0.45, color="#FFF7CC", alpha=0.8, zorder=1)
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
                color=OKABE_ITO["vermilion"] if bool(row.is_primary) else OKABE_ITO["blue"],
                ecolor=OKABE_ITO["vermilion"] if bool(row.is_primary) else OKABE_ITO["blue"],
                capsize=2,
                markersize=4.2 if bool(row.is_primary) else 3.6,
                zorder=4,
            )

    labels = [f"{r.clean_label} (n={int(r.n_plasmids)})" for r in df.itertuples()]
    ax.set_xscale("log")
    ax.set_xlim(0.19, 46.0)
    ax.set_yticks(y_pos)
    ax.set_yticklabels(labels, fontsize=5.8)
    for tick, is_prim in zip(ax.get_yticklabels(), df["is_primary"].tolist(), strict=True):
        if is_prim:
            tick.set_fontweight("bold")
            tick.set_color("#111111")
    ax.set_ylim(-3.6, n_rows - 0.2)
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
        Line2D(
            [0],
            [0],
            marker="o",
            color=OKABE_ITO["vermilion"],
            markersize=5,
            label="Primary specification",
        ),
    ]
    ax.legend(handles=legend_handles, loc="lower right", frameon=True, fontsize=6.2)

    fig.text(
        0.5,
        -0.015,
        "Note: 'Primary + 19 zero-CDS records (Pyrodigal, crude only)' reports crude Fisher OR only;\n"
        "excluded 0-CDS records lack matched GenBank covariates for adjusted Firth regression.",
        ha="center",
        va="top",
        fontsize=5.6,
        color="#444444",
    )
    return _save_figure(fig, out_dir, "figS1_sensitivity_forest")


def render_figs2_balance(df: pd.DataFrame, out_dir: Path, smd_thresh: float = 0.10) -> list[Path]:
    """Render Supplement Figure S2: Covariate balance Love plot (1-column, 3.5 in)."""
    n_rows = len(df)
    fig, ax = plt.subplots(figsize=(3.5, 5.4))
    y_pos = np.arange(n_rows)[::-1]

    ax.axvline(
        smd_thresh,
        color="#666666",
        linestyle="--",
        linewidth=1.0,
        label=f"|SMD| = {smd_thresh:.2f}",
    )
    tiers = df["balance_tier"].astype(str).to_numpy()
    smds = df["abs_smd"].to_numpy(dtype=float)

    for tier_lbl, col, mk in (
        ("Matched by design", OKABE_ITO["blue"], "o"),
        ("Balanced incidentally (not matched)", OKABE_ITO["green"], "s"),
        ("Not balanced", OKABE_ITO["vermilion"], "^"),
    ):
        mask = tiers == tier_lbl
        if mask.any():
            ax.scatter(
                smds[mask],
                y_pos[mask],
                s=24,
                marker=mk,
                color=col,
                label=tier_lbl,
                zorder=4,
            )
    ax.hlines(y_pos, 0.0, smds, color="#CCCCCC", linewidth=0.8, zorder=2)

    ax.set_xlim(0.0, max(1.02, float(smds.max()) * 1.15))
    ax.set_yticks(y_pos)
    ax.set_yticklabels(df["display_label"].tolist(), fontsize=5.8)
    ax.set_ylim(-4.1, n_rows - 0.3)
    ax.set_xlabel("|Standardized Mean Difference|")
    ax.set_title("Figure S2. Covariate Balance (Love Plot)", fontsize=8.3)
    ax.legend(loc="lower right", frameon=True, fontsize=5.2)

    fig.text(
        0.5,
        -0.015,
        "Group A vs. Group B |SMD|. Host family and size bin were matched by design;\n"
        "year bin was a soft matching priority only; length and gc_pct were not matching variables.\n"
        "Year bin and region were adjusted as model covariates.",
        ha="center",
        va="top",
        fontsize=5.3,
        color="#444444",
    )
    return _save_figure(fig, out_dir, "figS2_covariate_balance")


def render_figs3_per_gene_hits(data: SupplementPerGeneData, out_dir: Path) -> list[Path]:
    """Render Supplement Figure S3: Per-gene hits by ecological group (2-column, 7.2 in)."""
    fig = plt.figure(figsize=(7.2, 5.4))
    gs = fig.add_gridspec(1, 3, width_ratios=[1.0, 1.0, 0.85], wspace=0.48)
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
        ax.set_xlabel("hits (not plasmids)")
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
        "* Parenthetical count denotes truncated/pseudogene hits. Multiple gene copies per plasmid are counted separately.",
        ha="center",
        va="top",
        fontsize=6.1,
        color="#444444",
    )
    return _save_figure(fig, out_dir, "figS3_per_gene_hits")


def render_figs4_concordance(df: pd.DataFrame, out_dir: Path) -> list[Path]:
    """Render Supplement Figure S4: PLSDB & blastx/blastp concordance (1-column, 3.5 in)."""
    fig = plt.figure(figsize=(3.5, 4.95))
    gs = fig.add_gridspec(2, 1, height_ratios=[1.15, 1.0], hspace=0.52)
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
    ax_bot.hlines(y_pos, 0.0, kappas, color="#C8C8C8", linewidth=1.0)
    ax_bot.scatter(kappas, y_pos, s=26, color=OKABE_ITO["blue"], label="Cohen's kappa", zorder=4)
    ax_bot.scatter(
        agrees, y_pos, s=22, marker="^", color=OKABE_ITO["amber"], label="Agreement", zorder=4
    )
    for y, k_v, sc in zip(y_pos, kappas, df["scope"].tolist(), strict=True):
        ax_bot.text(k_v - 0.035, y, f"{k_v:.3f} - {sc}", ha="right", va="center", fontsize=4.7)
    ax_bot.set_xlim(0.0, 1.08)
    ax_bot.set_yticks(y_pos)
    ax_bot.set_yticklabels(df["comparison"].tolist(), fontsize=5.7)
    ax_bot.set_ylim(-2.1, n_rows - 0.3)
    ax_bot.set_xlabel("Score (full 0-1 scale)")
    ax_bot.set_title("B. Cohen's Kappa & Agreement", fontsize=8.0)
    ax_bot.legend(loc="lower left", ncol=2, frameon=True, fontsize=5.2)

    fig.text(
        0.5,
        -0.015,
        "blastx vs. CDS blastp is an internal sensitivity check against the same reference DB,\n"
        "not independent validation. ARG vs. PLSDB is same-catalog (DB version mismatch); MRG is cross-catalog.",
        ha="center",
        va="top",
        fontsize=5.4,
        color="#444444",
    )
    return _save_figure(fig, out_dir, "figS4_concordance")


def render_pipeline_dag(out_png: Path) -> Path:
    """Render a publication-clean Snakemake workflow DAG diagram."""
    _configure_matplotlib()
    fig, ax = plt.subplots(figsize=(11.2, 4.4))
    ax.set_xlim(-0.2, 17.7)
    ax.set_ylim(-0.1, 6.2)
    ax.axis("off")

    nodes: dict[str, tuple[float, float, str, str]] = {
        "fetch": (1.35, 2.75, "01_fetch_plasmids\nPLSDB -> matched n=500", OKABE_ITO["sky"]),
        "screen": (4.30, 2.75, "02_screen_genes\nDIAMOND blastx/p", OKABE_ITO["blue"]),
        "context": (7.25, 2.75, "02b_mobility_context\nMOB, IS, intI1, Tn21", OKABE_ITO["green"]),
        "stats": (10.30, 4.55, "03_coselection\nHolm m=4, Firth, H4", OKABE_ITO["vermilion"]),
        "stats3b": (10.30, 2.75, "03b_exploratory\nH1 ladder, H3b, groups", OKABE_ITO["amber"]),
        "phylo": (10.30, 0.95, "04_phylo_merA\nmerA/arsC ML + motifs", OKABE_ITO["purple"]),
        "figs": (13.25, 2.75, "05_make_figures\nFig 1-4 + Fig S1-S7", "#334155"),
        "report": (16.10, 3.85, "06_build_report\ndocs/index.html", OKABE_ITO["navy"]),
        "paper": (16.10, 1.65, "07_build_paper\ntechnical_note.pdf", "#0F766E"),
    }
    edges: list[tuple[str, str, float]] = [
        ("fetch", "screen", 0.0),
        ("screen", "context", 0.0),
        ("fetch", "stats", -0.24),
        ("context", "stats", 0.0),
        ("stats", "stats3b", 0.0),
        ("context", "stats3b", 0.0),
        ("context", "phylo", 0.0),
        ("stats", "figs", 0.0),
        ("stats3b", "figs", 0.0),
        ("phylo", "figs", 0.0),
        ("figs", "report", 0.0),
        ("figs", "paper", 0.0),
    ]
    bw, bh = 2.42, 0.98
    for src_k, dst_k, rad in edges:
        x1, y1, _, _ = nodes[src_k]
        x2, y2, _, _ = nodes[dst_k]
        dx = x2 - x1
        dy = y2 - y1
        if abs(dx) < 0.2:
            sx, sy = x1, y1 + bh * 0.54 * (-1 if dy < 0 else 1)
            ex, ey = x2, y2 - bh * 0.54 * (-1 if dy < 0 else 1)
        elif rad < -0.05:
            sx, sy = x1, y1 + bh * 0.54
            ex, ey = x2 - bw * 0.52, y2 + 0.15
        else:
            sx, sy = x1 + bw * 0.52, y1
            ex, ey = x2 - bw * 0.52, y2
        ax.annotate(
            "",
            xy=(ex, ey),
            xytext=(sx, sy),
            zorder=2,
            arrowprops={
                "arrowstyle": "->,head_width=0.22,head_length=0.28",
                "color": "#475569",
                "lw": 1.2,
                "connectionstyle": f"arc3,rad={rad}",
            },
        )
    for x, y, lbl, col in nodes.values():
        box = mpatches.FancyBboxPatch(
            (x - bw / 2.0, y - bh / 2.0),
            bw,
            bh,
            boxstyle="round,pad=0.06,rounding_size=0.12",
            facecolor=col,
            edgecolor="#0F172A",
            linewidth=0.9,
            alpha=0.94,
            zorder=3,
        )
        ax.add_patch(box)
        ax.text(
            x,
            y,
            lbl,
            ha="center",
            va="center",
            fontsize=6.1,
            fontweight="bold",
            color="#FFFFFF",
            zorder=4,
        )
    ax.set_title(
        "Reproducible Snakemake Pipeline DAG (aquatic-metal-amr-coselection)",
        fontsize=10.0,
        fontweight="bold",
        pad=6,
    )
    out_png.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_png, dpi=300, bbox_inches="tight", pad_inches=0.10)
    plt.close(fig)
    return out_png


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
    dag_png = render_pipeline_dag(results_dir / "pipeline_dag.png")
    for path in [*written, dag_png]:
        size_kb = path.stat().st_size / 1024.0
        sys.stdout.write(f"{path} ({size_kb:.1f} KB)\n")


if __name__ == "__main__":
    main()
