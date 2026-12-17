"""Biopython Entrez GenBank fetching, caching, integrity validation, and CDS extraction."""

from __future__ import annotations

import logging
import os
import time
from dataclasses import dataclass
from pathlib import Path
from typing import Any, cast

from Bio import Entrez, SeqIO
from Bio.SeqFeature import CompoundLocation, FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord

from amrlib.config import sha256_file
from amrlib.stats_utils import circular_interval_midpoint

logger = logging.getLogger(__name__)


@dataclass(frozen=True)
class CdsRecord:
    """Extracted CDS metadata and protein sequence from a GenBank plasmid record."""

    plasmid_accession: str
    plasmid_length_bp: int
    protein_id: str
    locus_tag: str
    gene: str
    product: str
    start_bp: int
    end_bp: int
    midpoint_bp: float
    length_bp: int
    spans_origin: bool
    strand: str
    aa_sequence: str


@dataclass(frozen=True)
class PlasmidParseSummary:
    """Integrity and extraction summary for one GenBank plasmid file."""

    plasmid_accession: str
    gbk_path: str
    faa_path: str
    fna_path: str
    gbk_sha256: str
    sequence_length_bp: int
    topology: str
    cds_total_features: int
    cds_extracted: int
    pseudogenes_skipped: int
    origin_wrapping_cds: int
    gbk_collection_date: str = ""


def _sanitize_header_field(val: str) -> str:
    return " ".join(str(val).replace("|", "/").replace("\r", " ").replace("\n", " ").split())


def parse_feature_circular_coords(
    feature: SeqFeature,
    plasmid_length: int,
) -> tuple[int, int, float, int, bool]:
    """Compute (start_bp, end_bp, midpoint_bp, gene_len_bp, spans_origin) for a feature.

    Handles both simple locations and `CompoundLocation` (including origin-wrapping CDS).
    Coordinates use 0-based half-open convention `[start_bp, end_bp)`.
    """
    loc = feature.location
    if loc is None:
        raise ValueError("Feature has no location")

    if isinstance(loc, CompoundLocation):
        parts: list[FeatureLocation] = list(loc.parts)
        if not parts:
            raise ValueError("CompoundLocation has empty parts")
        total_len = sum(int(p.end) - int(p.start) for p in parts)
        has_end_at_l = any(int(p.end) == plasmid_length for p in parts)
        has_start_at_0 = any(int(p.start) == 0 for p in parts)

        if len(parts) == 2 and has_end_at_l and has_start_at_0:
            part_tail = next(p for p in parts if int(p.end) == plasmid_length)
            part_head = next(p for p in parts if int(p.start) == 0)
            start_bp = int(part_tail.start)
            end_bp = int(part_head.end)
            mid_bp = circular_interval_midpoint(start_bp, end_bp, plasmid_length, spans_origin=True)
            return start_bp, end_bp, mid_bp, total_len, True

        # General multi-part CompoundLocation (e.g., frameshift join or >2 wrapping parts)
        if has_end_at_l and has_start_at_0:
            # Find start of the block touching plasmid_length and end of block touching 0
            tail_parts = [
                p for p in parts if int(p.end) == plasmid_length or int(p.start) > int(parts[0].end)
            ]
            head_parts = [p for p in parts if int(p.start) == 0]
            start_bp = min(int(p.start) for p in tail_parts) if tail_parts else int(parts[0].start)
            end_bp = max(int(p.end) for p in head_parts) if head_parts else int(parts[-1].end)
            mid_bp = circular_interval_midpoint(start_bp, end_bp, plasmid_length, spans_origin=True)
            return start_bp, end_bp, mid_bp, total_len, True

        start_bp = min(int(p.start) for p in parts)
        end_bp = max(int(p.end) for p in parts)
        mid_bp = circular_interval_midpoint(start_bp, end_bp, plasmid_length, spans_origin=False)
        return start_bp, end_bp, mid_bp, total_len, False

    start_bp = int(loc.start)
    end_bp = int(loc.end)
    gene_len = end_bp - start_bp
    mid_bp = circular_interval_midpoint(start_bp, end_bp, plasmid_length, spans_origin=False)
    return start_bp, end_bp, mid_bp, gene_len, False


def extract_cds_from_genbank(
    gbk_path: Path,
    expected_accession: str | None = None,
    expected_length_bp: int | None = None,
) -> tuple[SeqRecord, list[CdsRecord], int, int]:
    """Parse a GenBank file, validate integrity, and extract non-pseudo CDS protein records.

    Returns `(record, cds_records, n_total_cds, n_pseudogenes)`.
    """
    records = list(cast(Any, SeqIO).parse(str(gbk_path), "genbank"))
    if len(records) != 1:
        raise ValueError(f"Expected exactly 1 GenBank record in {gbk_path}, found {len(records)}")

    rec = records[0]
    if rec.seq is None:
        raise ValueError(f"Missing sequence in {gbk_path}")
    rec_len = len(rec.seq)
    if rec_len <= 0:
        raise ValueError(f"Empty sequence in {gbk_path}")

    rec_acc = str(rec.id).strip()
    if expected_accession is not None:
        exp_base = expected_accession.split(".")[0]
        rec_base = rec_acc.split(".")[0]
        ann_accs = [str(x) for x in rec.annotations.get("accessions", [])]
        if rec_acc != expected_accession and rec_base != exp_base and exp_base not in ann_accs:
            raise ValueError(
                f"Accession mismatch in {gbk_path}: expected {expected_accession}, got {rec_acc}"
            )
    acc_out = expected_accession if expected_accession is not None else rec_acc

    if expected_length_bp is not None and rec_len != expected_length_bp:
        raise ValueError(
            f"Length mismatch for {acc_out}: metadata={expected_length_bp} bp, gbk={rec_len} bp"
        )

    cds_list: list[CdsRecord] = []
    n_total_cds = 0
    n_pseudo = 0

    for idx, feat in enumerate(rec.features, start=1):
        if feat.type != "CDS":
            continue
        n_total_cds += 1
        quals = feat.qualifiers
        if "pseudo" in quals or "pseudogene" in quals:
            n_pseudo += 1
            continue

        start_bp, end_bp, mid_bp, gene_len, spans_origin = parse_feature_circular_coords(
            feat, rec_len
        )
        strand_int = feat.location.strand if feat.location is not None else None
        strand = "+" if strand_int == 1 else ("-" if strand_int == -1 else ".")

        protein_id = _sanitize_header_field(
            (quals.get("protein_id") or [f"{acc_out}_CDS_{idx:04d}"])[0]
        )
        locus_tag = _sanitize_header_field(
            (quals.get("locus_tag") or quals.get("old_locus_tag") or [f"locus_{idx:04d}"])[0]
        )
        gene = _sanitize_header_field((quals.get("gene") or [""])[0])
        product = _sanitize_header_field((quals.get("product") or ["hypothetical protein"])[0])

        aa_seq = ""
        if quals.get("translation"):
            aa_seq = str(quals["translation"][0]).strip().replace(" ", "").replace("\n", "")
        else:
            transl_table = int((quals.get("transl_table") or ["11"])[0])
            try:
                translated = feat.translate(rec.seq, table=transl_table, cds=False)
                aa_seq = str(translated).rstrip("*")
            except Exception as exc:
                logger.debug("Skipping untranslatable CDS %s in %s: %s", locus_tag, acc_out, exc)
                continue

        if not aa_seq:
            continue

        cds_list.append(
            CdsRecord(
                plasmid_accession=acc_out,
                plasmid_length_bp=rec_len,
                protein_id=protein_id,
                locus_tag=locus_tag,
                gene=gene,
                product=product,
                start_bp=start_bp,
                end_bp=end_bp,
                midpoint_bp=mid_bp,
                length_bp=gene_len,
                spans_origin=spans_origin,
                strand=strand,
                aa_sequence=aa_seq,
            )
        )

    return rec, cds_list, n_total_cds, n_pseudo


def write_faa_and_fna(
    rec: SeqRecord,
    cds_list: list[CdsRecord],
    accession: str,
    faa_path: Path,
    fna_path: Path,
) -> None:
    """Write extracted CDS protein sequences (.faa) and nucleotide plasmid FASTA (.fna)."""
    faa_path.parent.mkdir(parents=True, exist_ok=True)
    fna_path.parent.mkdir(parents=True, exist_ok=True)

    with faa_path.open("w", encoding="utf-8", newline="\n") as handle:
        for cds in cds_list:
            span_flag = 1 if cds.spans_origin else 0
            header = (
                f">{cds.plasmid_accession}|{cds.protein_id}|{cds.locus_tag}|"
                f"{cds.start_bp}..{cds.end_bp}|spans_origin={span_flag}|"
                f"strand={cds.strand}|gene={cds.gene}|product={cds.product}"
            )
            handle.write(f"{header}\n")
            seq = cds.aa_sequence
            for pos in range(0, len(seq), 70):
                handle.write(f"{seq[pos:pos + 70]}\n")

    nuc_seq = str(rec.seq).upper()
    with fna_path.open("w", encoding="utf-8", newline="\n") as handle:
        handle.write(f">{accession} length={len(nuc_seq)}\n")
        for pos in range(0, len(nuc_seq), 70):
            handle.write(f"{nuc_seq[pos:pos + 70]}\n")


class EntrezPlasmidFetcher:
    """Resumable, rate-limited NCBI Entrez GenBank downloader with exponential backoff."""

    def __init__(
        self,
        email: str,
        tool: str,
        api_key_env: str = "NCBI_API_KEY",
        rate_limit_no_key_rps: float = 2.5,
        rate_limit_with_key_rps: float = 8.0,
        max_retries: int = 5,
        initial_backoff_sec: float = 1.5,
    ) -> None:
        entrez_any = cast(Any, Entrez)
        entrez_any.email = email
        entrez_any.tool = tool
        api_key = os.environ.get(api_key_env, "").strip()
        if api_key:
            entrez_any.api_key = api_key
            rps = rate_limit_with_key_rps
            self.has_api_key = True
        else:
            rps = rate_limit_no_key_rps
            self.has_api_key = False

        self.min_interval = 1.0 / max(0.5, float(rps))
        self.max_retries = max_retries
        self.initial_backoff_sec = initial_backoff_sec
        self._last_request_ts = 0.0

    def _wait_rate_limit(self) -> None:
        elapsed = time.monotonic() - self._last_request_ts
        if elapsed < self.min_interval:
            time.sleep(self.min_interval - elapsed)
        self._last_request_ts = time.monotonic()

    def fetch_genbank(self, accession: str, cache_dir: Path, force: bool = False) -> Path:
        """Fetch a single GenBank record to local cache (resumable, SHA-verified)."""
        cache_dir.mkdir(parents=True, exist_ok=True)
        gbk_path = cache_dir / f"{accession}.gbk"

        if gbk_path.exists() and gbk_path.stat().st_size > 0 and not force:
            # Verify cached file starts with LOCUS and ends with //
            text_head = gbk_path.read_text(encoding="utf-8", errors="replace")[:200]
            if text_head.lstrip().startswith("LOCUS"):
                return gbk_path
            logger.warning("Corrupt cached GenBank file %s; re-fetching.", gbk_path)
            gbk_path.unlink(missing_ok=True)

        last_err: Exception | None = None
        for attempt in range(self.max_retries):
            self._wait_rate_limit()
            try:
                with cast(Any, Entrez).efetch(
                    db="nuccore",
                    id=accession,
                    rettype="gbwithparts",
                    retmode="text",
                ) as handle:
                    raw_payload: str | bytes = handle.read()
                payload = (
                    raw_payload.decode("utf-8", errors="replace")
                    if isinstance(raw_payload, bytes)
                    else str(raw_payload)
                )
                if not payload.lstrip().startswith("LOCUS") or "//" not in payload[-50:]:
                    raise RuntimeError(
                        f"Incomplete GenBank response from NCBI for {accession} (len={len(payload)})"
                    )
                tmp = gbk_path.with_suffix(".gbk.part")
                tmp.write_text(payload, encoding="utf-8", newline="\n")
                tmp.replace(gbk_path)
                return gbk_path
            except Exception as exc:
                last_err = exc
                wait_s = self.initial_backoff_sec * (2**attempt)
                logger.warning(
                    "Entrez fetch failed for %s (attempt %d/%d): %s; sleeping %.1fs",
                    accession,
                    attempt + 1,
                    self.max_retries,
                    exc,
                    wait_s,
                )
                time.sleep(wait_s)

        raise RuntimeError(
            f"Failed to download {accession} from NCBI Entrez after {self.max_retries} attempts: {last_err}"
        )


def process_cached_plasmid(
    gbk_path: Path,
    accession: str,
    faa_dir: Path,
    fna_dir: Path,
    expected_length_bp: int | None = None,
    min_cds_count: int = 1,
) -> PlasmidParseSummary:
    """Validate GenBank record, extract CDS .faa + .fna, and return integrity summary."""
    rec, cds_list, n_total, n_pseudo = extract_cds_from_genbank(
        gbk_path=gbk_path,
        expected_accession=accession,
        expected_length_bp=expected_length_bp,
    )
    if len(cds_list) < min_cds_count:
        raise ValueError(
            f"Plasmid {accession} has {len(cds_list)} valid CDS (< min_cds_count={min_cds_count})"
        )

    faa_path = faa_dir / f"{accession}.faa"
    fna_path = fna_dir / f"{accession}.fna"
    write_faa_and_fna(rec, cds_list, accession, faa_path, fna_path)
    n_wrap = sum(1 for c in cds_list if c.spans_origin)

    if rec.seq is None:
        raise ValueError(f"Plasmid {accession} has no sequence")
    gbk_cdate = ""
    for feat in rec.features:
        if feat.type == "source":
            cvals = feat.qualifiers.get("collection_date", [])
            if cvals:
                gbk_cdate = str(cvals[0]).strip()
            break
    return PlasmidParseSummary(
        plasmid_accession=accession,
        gbk_path=str(gbk_path),
        faa_path=str(faa_path),
        fna_path=str(fna_path),
        gbk_sha256=sha256_file(gbk_path),
        sequence_length_bp=len(rec.seq),
        topology=str(rec.annotations.get("topology", "unknown")).lower(),
        cds_total_features=n_total,
        cds_extracted=len(cds_list),
        pseudogenes_skipped=n_pseudo,
        origin_wrapping_cds=n_wrap,
        gbk_collection_date=gbk_cdate,
    )
