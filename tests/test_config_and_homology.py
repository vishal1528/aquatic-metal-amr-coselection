"""Tests for config/tool resolution, BLAST/DIAMOND parsing, and GenBank Entrez fetching."""

from __future__ import annotations

import io
from pathlib import Path
from typing import Any

import pandas as pd
import pytest
import requests

import amrlib.config as cfg_mod
from amrlib.config import (
    collect_tool_versions,
    load_config,
    load_ontology,
    load_yaml,
    resolve_path,
    resolve_tool,
)
from amrlib.genbank import EntrezPlasmidFetcher, process_cached_plasmid
from amrlib.homology import deduplicate_locus_hits, parse_tabular_hits
from amrlib.metadata import (
    build_isolation_audit,
    download_with_cache,
    extract_biosample_text_fields,
)

FIXTURE_GBK = Path(__file__).parent / "fixtures" / "sample_plasmid.gbk"


def test_config_and_tool_resolution(tmp_path: Path) -> None:
    """Config helpers resolve paths, load YAMLs, and detect local executables."""
    cfg = load_config()
    ont = load_ontology()
    assert "group_a_polluted_aquatic_wastewater" in ont
    assert resolve_path("data/metadata").is_absolute()

    with pytest.raises(FileNotFoundError):
        load_yaml(tmp_path / "missing.yaml")

    bad_yaml = tmp_path / "bad.yaml"
    bad_yaml.write_text("- item1\n- item2\n", encoding="utf-8")
    with pytest.raises(ValueError, match="mapping"):
        load_yaml(bad_yaml)

    fake_tool = tmp_path / "mytool.exe"
    fake_tool.write_text("", encoding="utf-8")
    custom_cfg: dict[str, Any] = {
        "tools": {
            "mytool": str(fake_tool),
            "local_search_dirs": [str(tmp_path)],
        }
    }
    assert resolve_tool("mytool", config=custom_cfg) == fake_tool
    assert resolve_tool("nonexistent_xyz_tool", config=cfg) is None

    vers = collect_tool_versions(cfg)
    assert "python" in vers and "cli_tools" in vers


def test_parse_tabular_hits_and_dedup(tmp_path: Path) -> None:
    """Parser filters by pident/qcov/evalue and resolves ties by bitscore -> pident -> qcov."""
    empty_tsv = tmp_path / "empty.tsv"
    empty_tsv.write_text("", encoding="utf-8")
    assert parse_tabular_hits(empty_tsv).empty

    tsv = tmp_path / "hits.tsv"
    rows = [
        # qseqid, sseqid, pident, len, qlen, slen, qstart, qend, sstart, send, evalue, bitscore
        "CDS_1\tmerA_ref1\t90.0\t100\t100\t100\t1\t100\t1\t100\t1e-50\t200.0",
        "CDS_1\tmerA_ref2\t95.0\t100\t100\t100\t1\t100\t1\t100\t1e-50\t200.0",
        "CDS_2\tsul1_ref1\t85.0\t80\t100\t100\t1\t80\t1\t80\t1e-30\t150.0",
        "CDS_2\tsul1_ref2\t99.0\t80\t100\t100\t1\t80\t1\t80\t1e-40\t180.0",
        # Below identity threshold
        "CDS_3\tlow_id\t75.0\t100\t100\t100\t1\t100\t1\t100\t1e-30\t120.0",
        # Below qcov threshold
        "CDS_4\tlow_cov\t95.0\t50\t100\t100\t1\t50\t1\t50\t1e-20\t110.0",
        # Above evalue threshold
        "CDS_5\thigh_eval\t95.0\t100\t100\t100\t1\t100\t1\t100\t1e-5\t90.0",
    ]
    tsv.write_text("\n".join(rows) + "\n", encoding="utf-8")

    parsed = parse_tabular_hits(tsv, identity_min_pct=80.0, qcov_min_pct=70.0, evalue_max=1e-10)
    assert set(parsed["qseqid"]) == {"CDS_1", "CDS_2"}

    dedup = deduplicate_locus_hits(parsed)
    assert len(dedup) == 2
    by_q = dedup.set_index("qseqid")
    # CDS_1 ties on bitscore=200 -> pident 95.0 wins
    assert by_q.loc["CDS_1", "sseqid"] == "merA_ref2"
    # CDS_2 bitscore 180 wins over 150
    assert by_q.loc["CDS_2", "sseqid"] == "sul1_ref2"


def test_biosample_extraction_audit_and_download_cache(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """BioSample text helper, audit table builder, and cached downloader behave safely."""
    df_bio = pd.DataFrame(
        [
            {
                "BIOSAMPLE_UID": 1,
                "ECOSYSTEM_query": "wastewater effluent",
                "ECOSYSTEM_tags": "wastewater",
                "LOCATION_name": "India",
                "NUCCORE_CreateDate": "2022-05-01",
            },
            {
                "BIOSAMPLE_UID": 2,
                "ECOSYSTEM_query": "",
                "ECOSYSTEM_tags": "",
                "LOCATION_name": "missing",
                "LOCATION_query": "Germany: Berlin",
                "NUCCORE_CreateDate": "2021-01-10",
            },
        ]
    )
    prepped = extract_biosample_text_fields(df_bio)
    assert prepped.loc[0, "raw_location"] == "India"
    assert prepped.loc[1, "raw_location"] == "Germany: Berlin"
    assert prepped.loc[0, "raw_collection_date"] == "2022-05-01"

    df_cls = pd.DataFrame(
        [
            {
                "isolation_text": "wastewater",
                "isolation_group": "Group_A",
                "ontology_category": "wastewater_wwtp",
                "exclusion_reason": "Matched Group A",
            },
            {
                "isolation_text": "wastewater",
                "isolation_group": "Group_A",
                "ontology_category": "wastewater_wwtp",
                "exclusion_reason": "Matched Group A",
            },
        ]
    )
    audit = build_isolation_audit(df_cls)
    assert int(audit.iloc[0]["count"]) == 2
    assert build_isolation_audit(pd.DataFrame()).empty

    # Cached file reuse
    cached_file = tmp_path / "data.csv"
    cached_file.write_text("a,b\n1,2\n", encoding="utf-8")
    info_cached = download_with_cache("https://example.org/data.csv", cached_file, force=False)
    assert info_cached["cached"] is True
    assert info_cached["bytes"] > 0

    # Mock HTML response guard
    class _FakeResp:
        def __init__(self, ctype: str, body: bytes) -> None:
            self.headers = {"Content-Type": ctype}
            self._body = body

        def raise_for_status(self) -> None:
            return None

        def iter_content(self, chunk_size: int = 1024) -> Any:
            yield self._body

        def __enter__(self) -> _FakeResp:
            return self

        def __exit__(self, *args: object) -> None:
            return None

    monkeypatch.setattr(
        requests,
        "get",
        lambda *args, **kwargs: _FakeResp("text/html; charset=utf-8", b"<html>err</html>"),
    )
    with pytest.raises(RuntimeError, match="Content-Type"):
        download_with_cache("https://example.org/bad.csv", tmp_path / "bad.csv", force=True)

    monkeypatch.setattr(
        requests,
        "get",
        lambda *args, **kwargs: _FakeResp("text/csv", b"col1,col2\nx,y\n"),
    )
    info_dl = download_with_cache("https://example.org/good.csv", tmp_path / "good.csv", force=True)
    assert info_dl["cached"] is False
    assert (tmp_path / "good.csv").exists()


def test_process_cached_plasmid_and_fetcher_mock(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """process_cached_plasmid writes .faa/.fna; EntrezPlasmidFetcher caches and retries."""
    gbk_copy = tmp_path / "gbk" / "TEST_PLASMID_1.1.gbk"
    gbk_copy.parent.mkdir(parents=True, exist_ok=True)
    gbk_copy.write_text(FIXTURE_GBK.read_text(encoding="utf-8"), encoding="utf-8")

    summary = process_cached_plasmid(
        gbk_path=gbk_copy,
        accession="TEST_PLASMID_1.1",
        faa_dir=tmp_path / "faa",
        fna_dir=tmp_path / "fna",
        expected_length_bp=1200,
        min_cds_count=1,
    )
    assert summary.cds_extracted == 4  # merA, sul1, repA, orfX (translated)
    assert summary.pseudogenes_skipped == 1
    assert summary.origin_wrapping_cds == 1

    # Mock Entrez.efetch
    from Bio import Entrez

    payload = FIXTURE_GBK.read_text(encoding="utf-8")
    monkeypatch.setattr(Entrez, "efetch", lambda **kwargs: io.StringIO(payload))
    fetcher = EntrezPlasmidFetcher(
        email="test@example.org",
        tool="test-tool",
        rate_limit_no_key_rps=100.0,
        max_retries=2,
        initial_backoff_sec=0.01,
    )
    fetched = fetcher.fetch_genbank("TEST_PLASMID_1.1", tmp_path / "cache")
    assert fetched.exists()
    # Second call uses cache
    assert fetcher.fetch_genbank("TEST_PLASMID_1.1", tmp_path / "cache") == fetched
    assert cfg_mod.sha256_file(fetched)


def test_update_run_metadata_stale_lock_recovery(tmp_path: Path) -> None:
    """Verify atomic metadata merge reclaims a stale lock file and cleans up."""
    meta = tmp_path / "run_metadata.json"
    stale_lock = meta.with_suffix(".lock")
    stale_lock.write_text("stale", encoding="utf-8")

    merged = cfg_mod.update_run_metadata(meta, "phase_test", {"ok": True}, lock_timeout_sec=0.05)
    assert merged["phase_test"] == {"ok": True}
    assert not stale_lock.exists()
    merged2 = cfg_mod.update_run_metadata(meta, "phase_second", {"n": 2})
    assert merged2["phase_test"] == {"ok": True}
    assert merged2["phase_second"] == {"n": 2}
