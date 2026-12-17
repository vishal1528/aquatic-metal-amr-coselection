"""Tabular BLAST/DIAMOND parser, circular blastx coordinate mapping, locus deduplication, and kappa concordance."""

from __future__ import annotations

import logging
import subprocess
import time
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from sklearn.metrics import cohen_kappa_score

from amrlib.stats_utils import _interval_to_arcs, circular_interval_midpoint

logger = logging.getLogger(__name__)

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

BLASTX_OUTFMT6_COLUMNS: list[str] = [
    *OUTFMT6_COLUMNS,
    "qframe",
    "qcovhsp",
    "scovhsp",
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
    """Parse BLAST/DIAMOND custom outfmt-6 output (blastp) and filter by thresholds."""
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


def circular_arc_overlap_bp(
    start_a: int,
    end_a: int,
    spans_a: bool,
    start_b: int,
    end_b: int,
    spans_b: bool,
    plasmid_length: int,
) -> int:
    """Compute exact overlapping base pairs between two circular intervals on [0, L)."""
    arcs_a = _interval_to_arcs(start_a, end_a, plasmid_length, spans_origin=spans_a)
    arcs_b = _interval_to_arcs(start_b, end_b, plasmid_length, spans_origin=spans_b)
    overlap = 0
    for sa, ea in arcs_a:
        for sb, eb in arcs_b:
            lo = max(sa, sb)
            hi = min(ea, eb)
            if hi > lo:
                overlap += hi - lo
    return overlap


def _circular_interval_len(start_bp: int, end_bp: int, spans_origin: bool, length_bp: int) -> int:
    if spans_origin or end_bp < start_bp:
        return (length_bp - start_bp) + end_bp
    return end_bp - start_bp


def parse_diamond_blastx_circular(
    tsv_path: Path,
    plasmid_lengths: Mapping[str, int],
    identity_min_pct: float = 80.0,
    cov_min_pct: float = 70.0,
    evalue_max: float = 1e-10,
) -> pd.DataFrame:
    """Parse circular-padded DIAMOND blastx output and map coordinates modulo plasmid length L."""
    cols = [
        "plasmid_accession",
        "plasmid_length_bp",
        "sseqid",
        "start_bp",
        "end_bp",
        "midpoint_bp",
        "hit_length_bp",
        "spans_origin",
        "strand",
        "pident",
        "scov",
        "evalue",
        "bitscore",
        "qframe",
    ]
    if not tsv_path.exists() or tsv_path.stat().st_size == 0:
        return pd.DataFrame(columns=cols)

    df = pd.read_csv(
        tsv_path,
        sep="\t",
        names=BLASTX_OUTFMT6_COLUMNS,
        comment="#",
        header=None,
    )
    if df.empty:
        return pd.DataFrame(columns=cols)

    num_cols = (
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
        "qframe",
    )
    for col in num_cols:
        df[col] = pd.to_numeric(df[col], errors="coerce")
    df = df.dropna(
        subset=["qseqid", "sseqid", "pident", "slen", "qstart", "qend", "evalue", "bitscore"]
    ).copy()

    s_span = (df["send"] - df["sstart"]).abs() + 1.0
    df["scov"] = np.minimum(100.0, (s_span / df["slen"].clip(lower=1.0)) * 100.0)
    keep = (
        (df["pident"] >= identity_min_pct)
        & (df["scov"] >= cov_min_pct)
        & (df["evalue"] <= evalue_max)
    )
    df = df[keep].copy()
    if df.empty:
        return pd.DataFrame(columns=cols)

    mapped_rows: list[dict[str, object]] = []
    for _, row in df.iterrows():
        acc = str(row["qseqid"]).strip()
        if acc not in plasmid_lengths:
            continue
        length_bp = int(plasmid_lengths[acc])
        raw_s = min(int(row["qstart"]), int(row["qend"])) - 1
        raw_e = max(int(row["qstart"]), int(row["qend"]))
        # Hits starting inside the appended circular tail duplicate hits starting in [0, L)
        if raw_s >= length_bp or raw_s < 0:
            continue

        # Clamp rare hits exceeding full L*2 only if sequence was shorter than pad
        if raw_e - raw_s > length_bp:
            raw_e = raw_s + length_bp

        if raw_e > length_bp:
            spans = True
            start_bp = raw_s
            end_bp = raw_e - length_bp
        else:
            spans = False
            start_bp = raw_s
            end_bp = raw_e

        hit_len = _circular_interval_len(start_bp, end_bp, spans, length_bp)
        mid_bp = circular_interval_midpoint(start_bp, end_bp, length_bp, spans_origin=spans)
        qframe = int(row["qframe"])
        strand = "+" if qframe > 0 else "-"
        mapped_rows.append(
            {
                "plasmid_accession": acc,
                "plasmid_length_bp": length_bp,
                "sseqid": str(row["sseqid"]).strip(),
                "start_bp": int(start_bp),
                "end_bp": int(end_bp),
                "midpoint_bp": round(mid_bp, 2),
                "hit_length_bp": int(hit_len),
                "spans_origin": bool(spans),
                "strand": strand,
                "pident": round(float(row["pident"]), 2),
                "scov": round(float(row["scov"]), 2),
                "evalue": float(row["evalue"]),
                "bitscore": float(row["bitscore"]),
                "qframe": qframe,
            }
        )

    return pd.DataFrame(mapped_rows, columns=cols)


def deduplicate_circular_loci(
    hits_df: pd.DataFrame,
    overlap_frac: float = 0.50,
) -> pd.DataFrame:
    """Resolve overlapping blastx hits on each plasmid by best bitscore -> pident -> scov -> sseqid."""
    if hits_df.empty:
        return hits_df.copy()

    ranked = hits_df.sort_values(
        by=["plasmid_accession", "bitscore", "pident", "scov", "sseqid"],
        ascending=[True, False, False, False, True],
    )
    kept_indices: list[object] = []

    for _acc, group in ranked.groupby("plasmid_accession", sort=False):
        accepted: list[tuple[int, int, bool, int, int]] = []
        for idx, row in group.iterrows():
            s = int(row["start_bp"])
            e = int(row["end_bp"])
            sp = bool(row["spans_origin"])
            length_bp = int(row["plasmid_length_bp"])
            hlen = max(1, int(row["hit_length_bp"]))

            overlaps = False
            for as_, ae_, asp_, alen_ in [(x[0], x[1], x[2], x[3]) for x in accepted]:
                ov = circular_arc_overlap_bp(s, e, sp, as_, ae_, asp_, length_bp)
                if ov / float(min(hlen, alen_)) >= overlap_frac:
                    overlaps = True
                    break
            if not overlaps:
                accepted.append((s, e, sp, hlen, length_bp))
                kept_indices.append(idx)

    return (
        ranked.loc[kept_indices]
        .sort_values(by=["plasmid_accession", "start_bp", "sseqid"])
        .reset_index(drop=True)
    )


def compute_cohens_kappa(y_a: Sequence[bool], y_b: Sequence[bool]) -> dict[str, float | int]:
    """Compute plasmid-level binary concordance statistics and Cohen's kappa."""
    arr_a = np.asarray(y_a, dtype=bool)
    arr_b = np.asarray(y_b, dtype=bool)
    if arr_a.shape != arr_b.shape:
        raise ValueError("Input vectors must have equal length")
    n = int(arr_a.size)
    if n == 0:
        return {
            "n": 0,
            "both_pos": 0,
            "a_only": 0,
            "b_only": 0,
            "both_neg": 0,
            "agreement": 0.0,
            "kappa": float("nan"),
        }

    both_pos = int(np.sum(arr_a & arr_b))
    a_only = int(np.sum(arr_a & ~arr_b))
    b_only = int(np.sum(~arr_a & arr_b))
    both_neg = int(np.sum(~arr_a & ~arr_b))
    agreement = float((both_pos + both_neg) / n)

    if np.array_equal(arr_a, arr_b):
        kappa = 1.0
    elif len(np.unique(arr_a)) == 1 and len(np.unique(arr_b)) == 1:
        kappa = 0.0
    else:
        kappa = float(cohen_kappa_score(arr_a.astype(int), arr_b.astype(int)))
        if not np.isfinite(kappa):
            kappa = 0.0

    return {
        "n": n,
        "both_pos": both_pos,
        "a_only": a_only,
        "b_only": b_only,
        "both_neg": both_neg,
        "agreement": round(agreement, 4),
        "kappa": round(kappa, 4),
    }


def _iter_fasta_records(fasta_path: Path) -> list[tuple[str, str]]:
    """Read `(header_line, seq_block)` pairs from a FASTA file cleanly."""
    records: list[tuple[str, str]] = []
    cur_header: str | None = None
    buf: list[str] = []
    with fasta_path.open("r", encoding="utf-8") as handle:
        for raw_line in handle:
            line = raw_line.rstrip("\r\n")
            if not line:
                continue
            if line.startswith(">"):
                if cur_header is not None:
                    records.append((cur_header, "\n".join(buf)))
                cur_header = line
                buf = []
            else:
                buf.append(line)
        if cur_header is not None:
            records.append((cur_header, "\n".join(buf)))
    return records


def run_diamond_resumable_batches(
    diamond_exe: Path,
    mode: str,
    db_dmnd: Path,
    query_fasta: Path,
    final_out_tsv: Path,
    batch_dir: Path,
    extra_args: Sequence[str],
    batch_size: int = 25,
    force: bool = False,
) -> dict[str, Any]:
    """Run DIAMOND blastx/blastp in resumable batches under `batch_dir`, skipping `.done` batches."""
    if mode not in {"blastx", "blastp"}:
        raise ValueError(f"Unsupported DIAMOND mode: {mode}")
    if batch_size <= 0:
        raise ValueError(f"batch_size must be > 0, got {batch_size}")

    batch_dir.mkdir(parents=True, exist_ok=True)
    final_out_tsv.parent.mkdir(parents=True, exist_ok=True)

    records = _iter_fasta_records(query_fasta)
    total_queries = len(records)
    if total_queries == 0:
        final_out_tsv.write_text("", encoding="utf-8")
        return {
            "command_template": [],
            "total_queries": 0,
            "n_batches": 0,
            "batches_cached": 0,
            "batches_executed": 0,
        }

    n_batches = (total_queries + batch_size - 1) // batch_size
    batch_tsvs: list[Path] = []
    cached_count = 0
    executed_count = 0
    cmd_template = [
        str(diamond_exe),
        mode,
        "--db",
        str(db_dmnd),
        "--query",
        "<batch_fasta>",
        "--out",
        "<batch_tsv>",
        *list(extra_args),
    ]

    for b_idx in range(n_batches):
        start = b_idx * batch_size
        end = min(total_queries, start + batch_size)
        chunk = records[start:end]

        b_fasta = batch_dir / f"batch_{b_idx:04d}.fasta"
        b_tsv = batch_dir / f"batch_{b_idx:04d}.tsv"
        b_part = batch_dir / f"batch_{b_idx:04d}.tsv.part"
        b_done = batch_dir / f"batch_{b_idx:04d}.done"
        batch_tsvs.append(b_tsv)

        if b_done.exists() and b_tsv.exists() and not force:
            cached_count += 1
            logger.info(
                "[%s] Skipping completed batch %d/%d (%d/%d queries)",
                mode,
                b_idx + 1,
                n_batches,
                end,
                total_queries,
            )
            continue

        with b_fasta.open("w", encoding="utf-8", newline="\n") as fh:
            for hdr, seq in chunk:
                fh.write(f"{hdr}\n{seq}\n")

        cmd = [
            str(diamond_exe),
            mode,
            "--db",
            str(db_dmnd),
            "--query",
            str(b_fasta),
            "--out",
            str(b_part),
            *list(extra_args),
        ]
        t0 = time.perf_counter()
        proc = subprocess.run(
            cmd,
            stdin=subprocess.DEVNULL,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
            encoding="utf-8",
            errors="replace",
            check=False,
        )
        if proc.returncode != 0:
            raise RuntimeError(
                f"DIAMOND {mode} batch {b_idx + 1}/{n_batches} failed ({proc.returncode}): {proc.stdout}"
            )
        b_part.replace(b_tsv)
        b_done.write_text(f"queries={len(chunk)}\n", encoding="utf-8")
        executed_count += 1
        dt = time.perf_counter() - t0
        logger.info(
            "[%s] Completed batch %d/%d (%d/%d queries, %.2fs)",
            mode,
            b_idx + 1,
            n_batches,
            end,
            total_queries,
            dt,
        )

    tmp_merged = final_out_tsv.with_suffix(final_out_tsv.suffix + ".part")
    with tmp_merged.open("w", encoding="utf-8", newline="\n") as out_h:
        for b_tsv in batch_tsvs:
            txt = b_tsv.read_text(encoding="utf-8")
            if txt:
                out_h.write(txt)
                if not txt.endswith("\n"):
                    out_h.write("\n")
    tmp_merged.replace(final_out_tsv)

    return {
        "command_template": cmd_template,
        "total_queries": total_queries,
        "n_batches": n_batches,
        "batches_cached": cached_count,
        "batches_executed": executed_count,
    }
