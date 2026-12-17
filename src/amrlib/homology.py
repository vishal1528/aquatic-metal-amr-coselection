"""Tabular BLAST/DIAMOND parser and overlapping-hit locus deduplication."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import pandas as pd

OUTFMT6_COLUMNS: list[str] = [
    "qseqid",
    "sseqid",
    "pident",
    "length",
    "qlen",
    "slen",
    "qstart",
    "qend",
    "sstart",
    "send",
    "evalue",
    "bitscore",
]


@dataclass(frozen=True)
class BlastHit:
    """Single filtered BLAST/DIAMOND protein hit."""

    qseqid: str
    sseqid: str
    pident: float
    qcov: float
    scov: float
    evalue: float
    bitscore: float


def parse_tabular_hits(
    tsv_path: Path,
    identity_min_pct: float = 80.0,
    qcov_min_pct: float = 70.0,
    evalue_max: float = 1e-10,
) -> pd.DataFrame:
    """Parse BLAST/DIAMOND custom outfmt-6 output and filter by thresholds."""
    expected_cols = [
        "qseqid",
        "sseqid",
        "pident",
        "qcov",
        "scov",
        "evalue",
        "bitscore",
    ]
    if not tsv_path.exists() or tsv_path.stat().st_size == 0:
        return pd.DataFrame(columns=expected_cols)

    df = pd.read_csv(
        tsv_path,
        sep="\t",
        names=OUTFMT6_COLUMNS,
        comment="#",
        header=None,
    )
    if df.empty:
        return pd.DataFrame(columns=expected_cols)

    for col in (
        "pident",
        "length",
        "qlen",
        "slen",
        "qstart",
        "qend",
        "sstart",
        "send",
        "evalue",
        "bitscore",
    ):
        df[col] = pd.to_numeric(df[col], errors="coerce")
    df = df.dropna(
        subset=["qseqid", "sseqid", "pident", "qlen", "slen", "evalue", "bitscore"]
    ).copy()
    if df.empty:
        return pd.DataFrame(columns=expected_cols)

    q_span = (df["qend"] - df["qstart"]).abs() + 1.0
    s_span = (df["send"] - df["sstart"]).abs() + 1.0
    df["qcov"] = (q_span / df["qlen"].clip(lower=1.0)) * 100.0
    df["scov"] = (s_span / df["slen"].clip(lower=1.0)) * 100.0

    keep = (
        (df["pident"] >= identity_min_pct)
        & (df["qcov"] >= qcov_min_pct)
        & (df["evalue"] <= evalue_max)
    )
    filtered = df.loc[keep, expected_cols].copy().reset_index(drop=True)
    return filtered


def deduplicate_locus_hits(hits_df: pd.DataFrame, locus_col: str = "qseqid") -> pd.DataFrame:
    """Resolve overlapping hits on the same CDS locus: best bitscore, pident, qcov, sseqid."""
    if hits_df.empty:
        return hits_df.copy()

    ranked = hits_df.sort_values(
        by=[locus_col, "bitscore", "pident", "qcov", "sseqid"],
        ascending=[True, False, False, False, True],
    )
    dedup = ranked.drop_duplicates(subset=[locus_col], keep="first").reset_index(drop=True)
    return dedup
