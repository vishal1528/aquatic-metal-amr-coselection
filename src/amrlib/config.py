"""Configuration loading, tool discovery, checksums, and provenance logging."""

from __future__ import annotations

import hashlib
import importlib.metadata
import json
import os
import platform
import shutil
import subprocess
import sys
import time
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import yaml


@dataclass(frozen=True)
class ToolInfo:
    """Version and availability metadata for an external CLI tool."""

    name: str
    available: bool
    path: str | None
    version: str | None
    note: str = ""


def repo_root() -> Path:
    """Return the repository root directory."""
    return Path(__file__).resolve().parents[2]


def resolve_path(path_str: str | Path, base_dir: Path | None = None) -> Path:
    """Resolve a relative path against base_dir (defaults to repository root)."""
    p = Path(path_str)
    if p.is_absolute():
        return p
    root = base_dir if base_dir is not None else repo_root()
    return (root / p).resolve()


def load_yaml(path: Path) -> dict[str, Any]:
    """Load a YAML file into a dictionary with validation."""
    if not path.exists():
        raise FileNotFoundError(f"YAML file not found: {path}")
    with path.open("r", encoding="utf-8") as handle:
        data = yaml.safe_load(handle)
    if not isinstance(data, dict):
        raise ValueError(f"Expected mapping at root of YAML file: {path}")
    return data


def load_config(config_path: Path | None = None) -> dict[str, Any]:
    """Load the pipeline configuration YAML."""
    target = config_path if config_path is not None else repo_root() / "config" / "config.yaml"
    return load_yaml(target)


def load_ontology(ontology_path: Path | None = None) -> dict[str, Any]:
    """Load the isolation-source classification ontology YAML."""
    target = (
        ontology_path
        if ontology_path is not None
        else repo_root() / "config" / "isolation_ontology.yaml"
    )
    return load_yaml(target)


def sha256_file(path: Path, chunk_size: int = 1024 * 1024) -> str:
    """Compute hex SHA256 digest of a file."""
    hasher = hashlib.sha256()
    with path.open("rb") as handle:
        while True:
            chunk = handle.read(chunk_size)
            if not chunk:
                break
            hasher.update(chunk)
    return hasher.hexdigest()


def utc_now_iso() -> str:
    """Return current UTC timestamp in ISO-8601 format."""
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def _expand_env_path(raw: str) -> Path:
    expanded = os.path.expandvars(raw)
    if "%LOCALAPPDATA%" in expanded:
        local_app = os.environ.get("LOCALAPPDATA", "")
        expanded = expanded.replace("%LOCALAPPDATA%", local_app)
    return Path(expanded)


def resolve_tool(name: str, config: dict[str, Any] | None = None) -> Path | None:
    """Locate an executable on explicit config override, PATH, or local bio_tools directories."""
    tools_cfg = (config or {}).get("tools", {})
    explicit = tools_cfg.get(name)
    if explicit:
        cand = _expand_env_path(str(explicit))
        if cand.exists():
            return cand

    found = shutil.which(name)
    if found:
        return Path(found)

    # Also check the active Python Scripts/bin directory (venv)
    py_bin_dir = Path(sys.executable).resolve().parent
    search_dirs = [str(py_bin_dir), *[str(d) for d in tools_cfg.get("local_search_dirs", [])]]
    suffixes = ["", ".exe", ".bat", ".cmd"] if os.name == "nt" else [""]
    for d in search_dirs:
        base = _expand_env_path(str(d))
        if not base.exists():
            continue
        for suf in suffixes:
            cand = base / f"{name}{suf}"
            if cand.exists() and cand.is_file():
                return cand
    return None


def _run_version_cmd(executable: Path, args: list[str]) -> tuple[bool, str | None]:
    """Run a version command safely without blocking on stdin."""
    try:
        proc = subprocess.run(
            [str(executable), *args],
            stdin=subprocess.DEVNULL,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
            encoding="utf-8",
            errors="replace",
            timeout=15,
            check=False,
        )
    except (OSError, subprocess.TimeoutExpired) as exc:
        return False, str(exc)

    lines = [
        ln.replace("\x0c", "").strip()
        for ln in (proc.stdout or "").splitlines()
        if ln.replace("\x0c", "").strip()
    ]
    # Skip MAFFT Windows informational banner lines
    filtered = [
        ln
        for ln in lines
        if "faster version for windows" not in ln.lower()
        and "preparing environment" not in ln.lower()
        and "anti-virus" not in ln.lower()
    ]
    candidates = filtered or lines
    for ln in candidates:
        if any(
            tok in ln.lower()
            for tok in (
                "miktex",
                "pdftex",
                "git ",
                "diamond version",
                "iq-tree",
                "v7.",
                "blast",
                "snakemake",
                "sourmash",
                "mash",
                "amrfinder",
                "trimal",
                "fasttree",
            )
        ):
            return proc.returncode == 0, ln
    for ln in candidates:
        if "version" in ln.lower():
            return proc.returncode == 0, ln
    return proc.returncode == 0, (candidates[-1] if candidates else None)


def collect_tool_versions(config: dict[str, Any] | None = None) -> dict[str, Any]:
    """Collect Python, Python library, and external bioinformatics CLI versions."""
    py_packages = [
        "biopython",
        "pandas",
        "numpy",
        "scipy",
        "statsmodels",
        "scikit-learn",
        "sourmash",
        "snakemake",
        "pycountry",
        "pyyaml",
        "requests",
        "pyhmmer",
        "matplotlib",
        "seaborn",
        "pygenomeviz",
        "pytest",
        "hypothesis",
        "ruff",
        "black",
        "mypy",
    ]
    pkg_versions: dict[str, str | None] = {}
    for pkg in py_packages:
        try:
            pkg_versions[pkg] = importlib.metadata.version(pkg)
        except importlib.metadata.PackageNotFoundError:
            pkg_versions[pkg] = None

    cli_specs: list[tuple[str, list[str], str]] = [
        ("git", ["--version"], "required"),
        ("snakemake", ["--version"], "workflow"),
        ("blastp", ["-version"], "phase2_homology"),
        ("makeblastdb", ["-version"], "phase2_homology"),
        ("diamond", ["version"], "phase2_homology"),
        ("mafft", ["--version"], "phase4_phylo"),
        ("iqtree2", ["--version"], "phase4_phylo"),
        ("fasttree", ["-help"], "phase4_phylo_fallback"),
        ("trimal", ["--version"], "phase4_optional"),
        ("amrfinder", ["--version"], "phase2_optional"),
        ("mash", ["--version"], "phase1_derep_alt"),
        ("sourmash", ["--version"], "phase1_derep"),
        ("pdflatex", ["--version"], "phase5_paper"),
    ]
    cli_info: dict[str, dict[str, Any]] = {}
    for name, args, role in cli_specs:
        exe = resolve_tool(name, config=config)
        if exe is None:
            cli_info[name] = {
                "available": False,
                "path": None,
                "version": None,
                "role": role,
            }
            continue
        ok, ver_str = _run_version_cmd(exe, args)
        cli_info[name] = {
            "available": ok or (ver_str is not None),
            "path": str(exe),
            "sha256": sha256_file(exe),
            "version": ver_str,
            "role": role,
        }

    return {
        "python": {
            "version": platform.python_version(),
            "implementation": platform.python_implementation(),
            "executable": str(Path(sys.executable).resolve()),
        },
        "platform": platform.platform(),
        "python_packages": pkg_versions,
        "cli_tools": cli_info,
    }


def update_run_metadata(
    metadata_path: Path,
    section: str,
    payload: dict[str, Any],
    *,
    lock_timeout_sec: float = 30.0,
) -> dict[str, Any]:
    """Atomically and process-safely merge a phase section into results/run_metadata.json."""
    metadata_path.parent.mkdir(parents=True, exist_ok=True)
    lock_path = metadata_path.with_suffix(".lock")
    lock_fd: int | None = None
    deadline = time.monotonic() + lock_timeout_sec
    while lock_fd is None:
        try:
            lock_fd = os.open(lock_path, os.O_CREAT | os.O_EXCL | os.O_WRONLY)
        except FileExistsError:
            if time.monotonic() >= deadline:
                # Reclaim stale lock if an earlier run aborted uncleanly
                lock_path.unlink(missing_ok=True)
                lock_fd = os.open(lock_path, os.O_CREAT | os.O_EXCL | os.O_WRONLY)
            else:
                time.sleep(0.05)

    try:
        current: dict[str, Any] = {}
        if metadata_path.exists():
            with metadata_path.open("r", encoding="utf-8") as handle:
                loaded = json.load(handle)
                if isinstance(loaded, dict):
                    current = loaded

        current["last_updated_utc"] = utc_now_iso()
        current[section] = payload

        tmp_path = metadata_path.with_name(f"{metadata_path.name}.{os.getpid()}.tmp")
        with tmp_path.open("w", encoding="utf-8") as handle:
            json.dump(current, handle, indent=2, sort_keys=False)
            handle.write("\n")
        tmp_path.replace(metadata_path)
        return current
    finally:
        if lock_fd is not None:
            os.close(lock_fd)
        lock_path.unlink(missing_ok=True)
