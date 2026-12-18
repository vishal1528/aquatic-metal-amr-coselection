#!/usr/bin/env python3
"""Generate LaTeX macros from results/ and compile paper/technical_note.pdf."""

from __future__ import annotations

import argparse
from pathlib import Path

from amrlib.config import load_config, resolve_path
from amrlib.paper import (
    compile_technical_note,
    compute_paper_macros,
    write_macros_tex,
)


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    """Parse CLI arguments for Phase 5c Technical Note build."""
    parser = argparse.ArgumentParser(
        description="Generate LaTeX macros from results/ and compile technical_note.pdf."
    )
    parser.add_argument(
        "--config",
        type=Path,
        default=Path("config/config.yaml"),
        help="Path to config YAML (default: config/config.yaml).",
    )
    parser.add_argument(
        "--results-dir",
        type=Path,
        default=None,
        help="Override results directory (default: paths.results from config).",
    )
    parser.add_argument(
        "--paper-dir",
        type=Path,
        default=None,
        help="Override paper directory (default: paths.paper from config).",
    )
    parser.add_argument(
        "--skip-compile",
        action="store_true",
        help="Only generate paper/macros.tex without invoking pdflatex/bibtex.",
    )
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    """Build macros.tex and optionally compile paper/technical_note.tex."""
    args = parse_args(argv)
    cfg = load_config(args.config)
    paths_cfg = cfg.get("paths", {})
    results_dir = (
        args.results_dir
        if args.results_dir is not None
        else resolve_path(str(paths_cfg.get("results", "results")))
    )
    paper_dir = (
        args.paper_dir
        if args.paper_dir is not None
        else resolve_path(str(paths_cfg.get("paper", "paper")))
    )

    macros = compute_paper_macros(results_dir, config_path=args.config)
    macros_path = write_macros_tex(macros, paper_dir / "macros.tex")
    print(f"Wrote {macros_path} ({len(macros)} macros)")

    if args.skip_compile:
        return 0

    summary = compile_technical_note(paper_dir, "technical_note.tex")
    print(
        f"Compiled {summary.pdf_path} "
        f"({summary.page_count} pages, "
        f"{summary.pdf_path.stat().st_size / 1024:.1f} KB, "
        f"{len(summary.overfull_boxes)} overfull boxes, "
        f"{len(summary.latex_warnings)} warnings)"
    )
    for box in summary.overfull_boxes:
        print(f"  OVERFULL: {box}")
    for warn in summary.latex_warnings:
        print(f"  WARNING: {warn}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
