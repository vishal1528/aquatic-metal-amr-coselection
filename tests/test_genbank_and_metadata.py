"""Tests for GenBank parsing, metadata normalization, ontology assignment, and dereplication."""

from __future__ import annotations

from pathlib import Path

import pandas as pd
import pytest

from amrlib.config import load_ontology
from amrlib.derep import cluster_redundant_plasmids, compute_sourmash_redundant_pairs
from amrlib.genbank import extract_cds_from_genbank, write_faa_and_fna
from amrlib.metadata import OntologyClassifier, normalize_country, parse_collection_year

FIXTURE_GBK = Path(__file__).parent / "fixtures" / "sample_plasmid.gbk"


def test_genbank_cds_extraction_compound_and_pseudo(tmp_path: Path) -> None:
    """GenBank parser extracts CDS, resolves origin-wrapping CompoundLocation, skips pseudogenes."""
    rec, cds_list, n_total, n_pseudo = extract_cds_from_genbank(
        FIXTURE_GBK,
        expected_accession="TEST_PLASMID_1.1",
        expected_length_bp=1200,
    )
    assert n_total == 5
    assert n_pseudo == 1
    assert len(cds_list) == 4

    by_gene = {c.gene: c for c in cds_list}
    assert by_gene["merA"].strand == "+"
    assert by_gene["sul1"].strand == "-"
    assert by_gene["repA"].spans_origin is True
    assert by_gene["repA"].length_bp == 301
    assert by_gene["repA"].midpoint_bp == pytest.approx(1199.5)
    assert len(by_gene["orfX"].aa_sequence) > 0

    faa = tmp_path / "out.faa"
    fna = tmp_path / "out.fna"
    write_faa_and_fna(rec, cds_list, "TEST_PLASMID_1.1", faa, fna)
    faa_txt = faa.read_text(encoding="utf-8")
    assert ">TEST_PLASMID_1.1|TST00003.1|TST_0003|1049..150|spans_origin=1" in faa_txt
    assert "TST_0004" not in faa_txt


def test_genbank_integrity_errors() -> None:
    """Accession or sequence length mismatch raises explicit ValueError."""
    with pytest.raises(ValueError, match="Accession mismatch"):
        extract_cds_from_genbank(FIXTURE_GBK, expected_accession="WRONG_ACC.1")
    with pytest.raises(ValueError, match="Length mismatch"):
        extract_cds_from_genbank(
            FIXTURE_GBK, expected_accession="TEST_PLASMID_1.1", expected_length_bp=9999
        )


@pytest.mark.parametrize(
    "raw,exp_country,exp_region",
    [
        ("India: New Delhi, Yamuna River", "India", "South Asia"),
        ("USA: California", "United States", "North America"),
        ("Viet Nam: Hanoi", "Viet Nam", "Southeast Asia"),
        ("South Korea", "Korea, Republic of", "East Asia"),
        ("United Kingdom: London", "United Kingdom", "Europe"),
        ("Iran: Tehran", "Iran, Islamic Republic of", "Middle East & Central Asia"),
        ("not collected", None, "Unknown"),
        ("Missing", None, "Unknown"),
    ],
)
def test_normalize_country(raw: str, exp_country: str | None, exp_region: str) -> None:
    """Country normalization maps BioSample geo strings to ISO names and macro-regions."""
    country, _iso3, region = normalize_country(raw)
    assert country == exp_country
    assert region == exp_region


def test_parse_collection_year() -> None:
    """Year extraction parses ISO dates and rejects invalid/missing strings."""
    assert parse_collection_year("2021-07-14") == 2021
    assert parse_collection_year("14-Mar-2019") == 2019
    assert parse_collection_year("missing") is None
    assert parse_collection_year("1890") is None


def test_ontology_classifier_groups_and_exclusions() -> None:
    """Ontology classifier enforces clinical/host exclusions before Group A and Group B."""
    ont = load_ontology()
    clf = OntologyClassifier(ont)

    res_a = clf.classify("wastewater treatment plant activated sludge effluent")
    assert res_a.group == clf.group_a_label

    res_river = clf.classify("urban river water sediment")
    assert res_river.group == clf.group_a_label

    res_b = clf.classify("agricultural rhizosphere soil")
    assert res_b.group == clf.group_b_label

    res_excl_clin = clf.classify("Homo sapiens hospital patient urine")
    assert res_excl_clin.group == "Excluded"

    res_excl_pig = clf.classify("swine fecal sample from farm")
    assert res_excl_pig.group == "Excluded"

    res_excl_missing = clf.classify("not collected")
    assert res_excl_missing.group == "Excluded"


def test_dereplication_picks_richest_metadata() -> None:
    """Clonal clustering retains representative with collection_year, sublocation, and RefSeq."""
    df = pd.DataFrame(
        [
            {
                "plasmid_accession": "CP000001.1",
                "collection_year": None,
                "raw_location": "India",
                "length_bp": 50000,
            },
            {
                "plasmid_accession": "NZ_CP000002.1",
                "collection_year": 2022,
                "raw_location": "India: Chennai",
                "length_bp": 50000,
            },
            {
                "plasmid_accession": "NZ_CP000003.1",
                "collection_year": 2020,
                "raw_location": "China: Beijing",
                "length_bp": 65000,
            },
        ]
    )
    edges = [
        ("CP000001.1", "NZ_CP000002.1", 0.0004),
        ("NZ_CP000002.1", "NZ_CP000003.1", 0.025),
    ]
    res = cluster_redundant_plasmids(
        df=df,
        id_col="plasmid_accession",
        edges=edges,
        distance_threshold=0.001,
    )
    assert res.n_clusters == 2
    assert res.n_removed == 1
    assert set(res.kept_ids) == {"NZ_CP000002.1", "NZ_CP000003.1"}
    assert res.dropped_df.iloc[0]["representative_id"] == "NZ_CP000002.1"


def test_sourmash_redundant_pairs_detection() -> None:
    """sourmash detects identical/near-identical plasmid sequences and rejects divergent ones."""
    seq_a = ("ACGTACGTACGTTAGCTAGCTAGCTAGCTAGCTAGGATCCTAGGATCC" * 40)[:1500]
    seq_b = seq_a  # identical
    seq_c = ("TTTTCCCCAAAAGGGGATATATATGCGCGCGCATATATGGGGCCCCAAAA" * 40)[:1500]
    pairs = compute_sourmash_redundant_pairs(
        {"P1": seq_a, "P2": seq_b, "P3": seq_c},
        ksize=21,
        scaled=10,
        mash_distance_threshold=0.001,
    )
    assert len(pairs) == 1
    assert pairs[0][0] == "P1" and pairs[0][1] == "P2"
    assert pairs[0][2] == pytest.approx(0.0)
