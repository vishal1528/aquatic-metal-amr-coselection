"""Additional unit tests covering edge cases in circular math, homology, Entrez, and country aliases."""

from __future__ import annotations

from pathlib import Path

import pandas as pd
import pytest
from Bio import Entrez

from amrlib.derep import compute_sourmash_redundant_pairs
from amrlib.genbank import EntrezPlasmidFetcher
from amrlib.homology import deduplicate_locus_hits, parse_tabular_hits
from amrlib.metadata import normalize_country
from amrlib.stats_utils import (
    apply_bh_fdr,
    circular_edge_distance_kb,
    circular_midpoint_distance_kb,
)


def test_circular_adjacent_to_origin_and_origin_spanning_pair() -> None:
    """Adjacent-to-origin points and two origin-spanning genes compute exact distances."""
    length_bp = 5000
    assert circular_midpoint_distance_kb(4999.0, 1.0, length_bp) == pytest.approx(0.002)
    assert (
        circular_edge_distance_kb(4900, 100, 4800, 200, length_bp, spans_a=True, spans_b=True)
        == 0.0
    )
    assert circular_edge_distance_kb(4950, 50, 200, 300, length_bp, spans_a=True) == pytest.approx(
        0.15
    )


@pytest.mark.parametrize("bad_p", [[-0.01], [1.05], [0.2, -0.1]])
def test_bh_fdr_rejects_invalid_pvalues(bad_p: list[float]) -> None:
    """BH-FDR rejects probabilities outside [0, 1]."""
    with pytest.raises(ValueError, match="\\[0, 1\\]"):
        apply_bh_fdr(bad_p)


def test_homology_tie_breakers_and_empty_dedup(tmp_path: Path) -> None:
    """Deduplication tie-breaks cleanly on qcov and alphabetical sseqid and handles empty df."""
    empty_df = pd.DataFrame(
        columns=["qseqid", "sseqid", "pident", "qcov", "scov", "evalue", "bitscore"]
    )
    assert deduplicate_locus_hits(empty_df).empty

    tsv = tmp_path / "ties.tsv"
    tsv.write_text(
        "CDS_1\tref_B\t90.0\t80\t100\t100\t1\t80\t1\t80\t1e-30\t150.0\n"
        "CDS_1\tref_A\t90.0\t90\t100\t100\t1\t90\t1\t90\t1e-30\t150.0\n",
        encoding="utf-8",
    )
    parsed = parse_tabular_hits(tsv, identity_min_pct=80.0, qcov_min_pct=70.0, evalue_max=1e-10)
    dedup = deduplicate_locus_hits(parsed)
    assert len(dedup) == 1
    assert dedup.iloc[0]["sseqid"] == "ref_A"


@pytest.mark.parametrize(
    "raw,exp_country,exp_region",
    [
        ("China: Beijing", "China", "East Asia"),
        ("Russia: Moscow", "Russian Federation", "Europe"),
        ("Taiwan", "Taiwan, Province of China", "East Asia"),
        ("Bangladesh: Dhaka", "Bangladesh", "South Asia"),
        ("Unknown_Planet_X", None, "Unknown"),
    ],
)
def test_normalize_country_aliases_expanded(
    raw: str, exp_country: str | None, exp_region: str
) -> None:
    """Expanded country alias coverage verifies South/East Asia and unparseable values."""
    country, _, region = normalize_country(raw)
    assert country == exp_country
    assert region == exp_region


def test_entrez_fetcher_retry_and_exhaustion(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Fetcher reads API key env var and raises RuntimeError after retry exhaustion."""
    monkeypatch.setenv("TEST_NCBI_KEY", "dummy_key_123")
    monkeypatch.setattr(
        Entrez, "efetch", lambda **kwargs: (_ for _ in ()).throw(OSError("timeout"))
    )
    fetcher = EntrezPlasmidFetcher(
        email="test@example.org",
        tool="test-tool",
        api_key_env="TEST_NCBI_KEY",
        rate_limit_with_key_rps=100.0,
        max_retries=2,
        initial_backoff_sec=0.001,
    )
    assert fetcher.has_api_key is True
    with pytest.raises(RuntimeError, match="Failed to download"):
        fetcher.fetch_genbank("NZ_FAKE_0001.1", tmp_path / "cache")


def test_sourmash_short_and_unequal_length_pairs() -> None:
    """Sourmash dereplication skips singletons and length-mismatched plasmids."""
    assert compute_sourmash_redundant_pairs({"ONLY_ONE": "ACGT" * 200}) == []
    s1 = ("ACGTACGTACGT" * 100)[:1200]
    s2 = s1[:600]  # 50% length ratio < 0.99
    assert compute_sourmash_redundant_pairs({"A": s1, "B": s2}, ksize=21, scaled=10) == []
