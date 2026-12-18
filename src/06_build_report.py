#!/usr/bin/env python3
"""Build self-contained Phase 5b HTML report (docs/index.html) from results/."""

from __future__ import annotations

import argparse
from pathlib import Path

from amrlib.config import load_config, resolve_path
from amrlib.report import generate_html_report


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    """Parse CLI arguments for HTML report generation."""
    parser = argparse.ArgumentParser(
        description="Generate self-contained HTML report from results/ CSVs, JSONs, and SVGs."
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
        "--figures-dir",
        type=Path,
        default=None,
        help="Override figures directory (default: <results-dir>/figures).",
    )
    parser.add_argument(
        "--out-html",
        type=Path,
        default=None,
        help="Override output HTML path (default: <paths.docs>/index.html).",
    )
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    """Generate docs/index.html from configured results and figures directories."""
    args = parse_args(argv)
    cfg = load_config(args.config)
    paths_cfg = cfg.get("paths", {})
    results_dir = (
        args.results_dir
        if args.results_dir is not None
        else resolve_path(str(paths_cfg.get("results", "results")))
    )
    figures_dir = args.figures_dir if args.figures_dir is not None else results_dir / "figures"
    docs_dir = resolve_path(str(paths_cfg.get("docs", "docs")))
    out_html = args.out_html if args.out_html is not None else docs_dir / "index.html"

    written = generate_html_report(
        results_dir=results_dir,
        figures_dir=figures_dir,
        out_html=out_html,
    )
    size_bytes = written.stat().st_size
    print(f"Wrote {written} ({size_bytes / 1024:.1f} KB)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
