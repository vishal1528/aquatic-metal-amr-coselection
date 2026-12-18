"""Unit tests for Phase 2 reference curation, circular DIAMOND blastx mapping, kappa, and integrons."""

from __future__ import annotations

import importlib
import subprocess
from pathlib import Path

import pandas as pd
import pytest

from amrlib import references as ref_mod
from amrlib.homology import (
    circular_arc_overlap_bp,
    compute_cohens_kappa,
    deduplicate_circular_loci,
    parse_diamond_blastx_circular,
    run_diamond_resumable_batches,
)
from amrlib.references import (
    build_amrfinder_arg_fasta,
    build_bacmet2_metal_fasta,
    build_curated_inti1_fasta,
    extract_metal_classes,
    make_diamond_db,
    parse_bacmet2_metal_mapping,
)


def test_bacmet2_metal_filtering_drops_biocides(tmp_path: Path) -> None:
    """BacMet2 filter keeps metal-conferring genes and drops pure biocide-only entries."""
    assert extract_metal_classes("Mercury (Hg), Organo-mercury") == ["Hg"]
    assert extract_metal_classes(
        "Copper (Cu), Zinc (Zn), Hydrochloric acid (HCl) [class: Acid]"
    ) == [
        "Cu",
        "Zn",
    ]
    assert extract_metal_classes("Triclosan [class: Phenolic compounds]") == []

    mapping_tsv = tmp_path / "mapping.txt"
    mapping_tsv.write_text(
        "BacMet_ID\tGene_name\tAccession\tOrganism\tLocation\tCompound\n"
        "BAC0001\tabeM\tQ5FAM9\tAcinetobacter\tChromosome\tTriclosan [class: Phenolic compounds]\n"
        "BAC0030\tarsA\tP08690\tEscherichia\tPlasmid\tArsenic (As), Antimony (Sb)\n"
        "BAC0100\tmerA\tP00392\tPseudomonas\tPlasmid\tMercury (Hg)\n",
        encoding="utf-8",
    )
    raw_fa = tmp_path / "bacmet.fa"
    raw_fa.write_text(
        ">BAC0001|abeM\nMMMMMM\n>BAC0030|arsA\nAAAAAA\n>BAC0100|merA\nCCCCCC\n",
        encoding="utf-8",
    )
    parsed_map = parse_bacmet2_metal_mapping(mapping_tsv)
    assert "BAC0001" not in parsed_map
    assert parsed_map["BAC0030"] == ("arsA", "As/Sb")

    out_fa = tmp_path / "metal_only.faa"
    info = build_bacmet2_metal_fasta(raw_fa, mapping_tsv, out_fa)
    assert info["kept_metal_proteins"] == 2
    assert info["dropped_biocide_only"] == 1
    fa_txt = out_fa.read_text(encoding="utf-8")
    assert ">MRG|BAC0030|arsA|As/Sb" in fa_txt
    assert ">MRG|BAC0100|merA|Hg" in fa_txt
    assert "abeM" not in fa_txt


def test_amrfinder_arg_filtering_excludes_virulence_and_point(tmp_path: Path) -> None:
    """AMRFinderPlus builder keeps acquired AMR + qacE, drops VIRULENCE, POINT, HEAT, METAL."""
    cat = tmp_path / "ReferenceGeneCatalog.txt"
    cat.write_text(
        "allele\tgene_family\ttype\tsubtype\tclass\tsubclass\trefseq_protein_accession\tgenbank_protein_accession\n"
        "\tblaNDM-1\tAMR\tAMR\tBETA-LACTAM\tCARBAPENEM\tWP_004201164.1\t\n"
        "qacEdelta1\tqacE\tSTRESS\tBIOCIDE\tQUATERNARY AMMONIUM\tQUATERNARY AMMONIUM\tWP_000679427.1\t\n"
        "\tstx2A\tVIRULENCE\tVIRULENCE\tSTX2\t\tAAA16360.1\t\n"
        "\tgyrA_ecol\tAMR\tPOINT\tQUINOLONE\t\tWP_000000001.1\t\n"
        "\tmerA\tSTRESS\tMETAL\tMERCURY\t\tWP_000000002.1\t\n",
        encoding="utf-8",
    )
    amrprot = tmp_path / "AMRProt.fa"
    amrprot.write_text(
        ">WP_004201164.1|1|1|blaNDM-1|blaNDM|BETA-LACTAM\nMMMKKK\n"
        ">WP_000679427.1|1|1|qacEdelta1|qacE|QUATERNARY\nMMMLLL\n"
        ">AAA16360.1|1|1|stx2A|stx2A|STX2\nMMMVVV\n"
        ">WP_000000001.1|1|1|gyrA|gyrA|QUINOLONE\nMMMPPP\n"
        ">WP_000000002.1|1|1|merA|merA|MERCURY\nMMMRRR\n",
        encoding="utf-8",
    )
    out_fa = tmp_path / "arg_only.faa"
    info = build_amrfinder_arg_fasta(amrprot, cat, out_fa, include_qac_biocide=True)
    assert info["kept_arg_proteins"] == 2
    assert info["skipped_non_arg"] == 3
    txt = out_fa.read_text(encoding="utf-8")
    assert ">ARG|WP_004201164.1|blaNDM-1|BETA-LACTAM" in txt
    assert ">ARG|WP_000679427.1|qacEdelta1|QUATERNARY_AMMONIUM" in txt


def test_circular_blastx_origin_wrap_and_locus_dedup(tmp_path: Path) -> None:
    """Circular blastx mapper resolves origin wrap, drops tail duplicates, deduplicates loci."""
    tsv = tmp_path / "blastx.tsv"
    # Plasmid P1 length = 10000 bp (padded to 15000 bp)
    rows = [
        # Origin-wrapping hit: 9701..10300 (1-based) => 0-based [9700, 300), length 600
        "P1\tMRG|BAC1|merA|Hg\t95.0\t200\t15000\t200\t9701\t10300\t1\t200\t1e-60\t310.0\t1\t4.0\t100.0",
        # Duplicate tail copy starting >= 10000 -> must be dropped
        "P1\tMRG|BAC1|merA|Hg\t95.0\t200\t15000\t200\t10001\t10200\t1\t200\t1e-60\t310.0\t1\t2.0\t100.0",
        # Competing hit overlapping [9700, 300) with lower bitscore -> must be deduplicated
        "P1\tMRG|BAC2|merA_alt|Hg\t92.0\t200\t15000\t200\t9710\t10290\t1\t200\t1e-55\t280.0\t1\t4.0\t100.0",
        # Distinct non-overlapping ARG on opposite side of plasmid
        "P1\tARG|WP1|sul1|SULFONAMIDE\t99.0\t279\t15000\t279\t4001\t4837\t1\t279\t1e-80\t400.0\t-1\t5.5\t100.0",
    ]
    tsv.write_text("\n".join(rows) + "\n", encoding="utf-8")

    parsed = parse_diamond_blastx_circular(
        tsv,
        plasmid_lengths={"P1": 10000},
        identity_min_pct=80.0,
        cov_min_pct=70.0,
        evalue_max=1e-10,
    )
    assert len(parsed) == 3  # tail duplicate dropped
    dedup = deduplicate_circular_loci(parsed, overlap_frac=0.50)
    assert len(dedup) == 2
    wrap_row = dedup[dedup["sseqid"].str.contains("merA")].iloc[0]
    assert bool(wrap_row["spans_origin"]) is True
    assert int(wrap_row["start_bp"]) == 9700
    assert int(wrap_row["end_bp"]) == 300
    assert wrap_row["sseqid"] == "MRG|BAC1|merA|Hg"

    # Check exact circular arc overlap helper across origin
    ov = circular_arc_overlap_bp(9700, 300, True, 9800, 100, True, 10000)
    assert ov == 300


def test_cohens_kappa_concordance() -> None:
    """Cohen's kappa handles perfect, chance/constant, partial, and empty arrays."""
    k_perf = compute_cohens_kappa([True, False, True, False], [True, False, True, False])
    assert k_perf["kappa"] == pytest.approx(1.0)
    assert k_perf["agreement"] == pytest.approx(1.0)

    k_part = compute_cohens_kappa(
        [True, True, True, False, False, False, True, False],
        [True, True, False, False, False, True, True, False],
    )
    assert 0.0 < float(k_part["kappa"]) < 1.0
    assert compute_cohens_kappa([], [])["n"] == 0


def test_integron_and_tn21_structure_derivation() -> None:
    """02b_mobility_context detects complete intI1-cassette-qacEdelta1-sul1 and Tn21 mer link."""
    mod = importlib.import_module("02b_mobility_context")
    hits = pd.DataFrame(
        [
            {"gene_class": "INTI1", "gene_symbol": "intI1", "midpoint_bp": 1000.0},
            {"gene_class": "ARG", "gene_symbol": "aadA1", "midpoint_bp": 2200.0},
            {"gene_class": "ARG", "gene_symbol": "qacEdelta1", "midpoint_bp": 3400.0},
            {"gene_class": "ARG", "gene_symbol": "sul1", "midpoint_bp": 4000.0},
            {"gene_class": "MRG", "gene_symbol": "merA", "midpoint_bp": 12000.0},
        ]
    )
    res = mod._derive_integron_and_tn21(
        acc="P1",
        length_bp=50000,
        hits_acc=hits,
        has_transposase_or_is=True,
        integron_max_span_kb=20.0,
        integron_3cs_max_gap_kb=2.0,
        tn21_mer_max_dist_kb=25.0,
    )
    assert res["integron_class1_structure"] == "complete_intI1_3cs"
    assert res["integron_cassette_args"] == "aadA1"
    assert res["tn21_tn402_like_backbone"] is True

    empty_res = mod._derive_integron_and_tn21("P2", 50000, pd.DataFrame(), False, 20.0, 2.0, 25.0)
    assert empty_res["integron_class1_structure"] == "none"


def test_curated_inti1_and_make_diamond_db_mock(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """build_curated_inti1_fasta extracts intI1 CDS and make_diamond_db checks exit codes."""
    gbk_txt = """LOCUS       AF071413                 120 bp    DNA     linear   BCT 01-JAN-2020
DEFINITION  Tn21 intI1 test snippet.
ACCESSION   AF071413
VERSION     AF071413.3
FEATURES             Location/Qualifiers
     source          1..120
                     /organism="Escherichia coli"
     CDS             1..90
                     /gene="intI1"
                     /protein_id="AAC33911.1"
                     /translation="MKTATAPLPPLRSVKVLDQLRERIRYLHYSLRTEQAYVNWVRAFIR"
ORIGIN
        1 atgcatgcat gcatgcatgc atgcatgcat gcatgcatgc atgcatgcat gcatgcatgc
       61 atgcatgcat gcatgcatgc atgcatgcat gcatgcatgc atgcatgcat gcatgcatgc
//
"""
    fake_gbk = tmp_path / "AF071413.3.gbk"
    fake_gbk.write_text(gbk_txt, encoding="utf-8")

    class _FakeFetcher:
        def __init__(self, **kwargs: object) -> None:
            pass

        def fetch_genbank(self, acc: str, cache_dir: Path) -> Path:
            return fake_gbk

    monkeypatch.setattr(ref_mod, "EntrezPlasmidFetcher", _FakeFetcher)
    out_fa = tmp_path / "inti1.faa"
    info = build_curated_inti1_fasta(
        ["AF071413.3"],
        tmp_path,
        {"email": "a@b.org", "tool": "t"},
        out_fa,
    )
    assert info["unique_inti1_proteins"] == 1
    assert ">INTI1|AAC33911.1|intI1|CLASS_1_INTEGRON" in out_fa.read_text(encoding="utf-8")

    def _fake_run(cmd: list[str], **kwargs: object) -> subprocess.CompletedProcess[str]:
        (tmp_path / "testdb.dmnd").write_bytes(b"DMND")
        return subprocess.CompletedProcess(cmd, 0, stdout="ok")

    monkeypatch.setattr(subprocess, "run", _fake_run)
    dmnd = make_diamond_db(Path("diamond.exe"), out_fa, tmp_path / "testdb")
    assert dmnd.exists()


def test_resumable_diamond_batches_skip_completed(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """run_diamond_resumable_batches runs missing batches and skips `.done` cached batches."""
    import subprocess as sp

    query = tmp_path / "queries.fasta"
    query.write_text(">Q1\nATGC\n>Q2\nGGGG\n>Q3\nCCCC\n", encoding="utf-8")
    out_tsv = tmp_path / "merged.tsv"
    batch_dir = tmp_path / "batches"

    calls: list[list[str]] = []

    def _fake_subproc(cmd: list[str], **kwargs: object) -> sp.CompletedProcess[str]:
        calls.append(cmd)
        out_idx = cmd.index("--out") + 1
        out_part = Path(cmd[out_idx])
        q_idx = cmd.index("--query") + 1
        q_name = Path(cmd[q_idx]).stem
        out_part.write_text(f"{q_name}\tHIT1\t99.0\n", encoding="utf-8")
        return sp.CompletedProcess(cmd, 0, stdout="")

    monkeypatch.setattr(sp, "run", _fake_subproc)
    meta1 = run_diamond_resumable_batches(
        diamond_exe=Path("diamond.exe"),
        mode="blastx",
        db_dmnd=tmp_path / "db.dmnd",
        query_fasta=query,
        final_out_tsv=out_tsv,
        batch_dir=batch_dir,
        extra_args=["--very-sensitive"],
        batch_size=2,
    )
    assert meta1["n_batches"] == 2
    assert meta1["batches_executed"] == 2
    assert meta1["batches_cached"] == 0
    assert len(calls) == 2
    assert len(out_tsv.read_text(encoding="utf-8").splitlines()) == 2

    # Second call should skip both batches via `.done` sentinels
    meta2 = run_diamond_resumable_batches(
        diamond_exe=Path("diamond.exe"),
        mode="blastx",
        db_dmnd=tmp_path / "db.dmnd",
        query_fasta=query,
        final_out_tsv=out_tsv,
        batch_dir=batch_dir,
        extra_args=["--very-sensitive"],
        batch_size=2,
    )
    assert meta2["batches_executed"] == 0
    assert meta2["batches_cached"] == 2
    assert len(calls) == 2


def test_extract_gbk_synteny_features_dual_match_records_both(tmp_path: Path) -> None:
    """CDS matching both relaxase and transposase regexes emit both feature classes and match count."""
    mod = importlib.import_module("02b_mobility_context")
    seq_60 = "atgcatgcat" * 6
    gbk_txt = f"""LOCUS       DUALTEST                 120 bp    DNA     circular BCT 01-JAN-2025
DEFINITION  Dual-match relaxase/transposase synteny test.
ACCESSION   DUALTEST
VERSION     DUALTEST.1
FEATURES             Location/Qualifiers
     source          1..120
     CDS             5..35
                     /gene="gmtY"
                     /product="gamma-mobile-trio recombinase GmtY"
     CDS             40..70
                     /gene="tnpA"
                     /product="IS6 family transposase"
     CDS             80..110
                     /gene="mobA"
                     /product="mobilization relaxase MobA"
ORIGIN
        1 {seq_60}
       61 {seq_60}
//
"""
    gbk_path = tmp_path / "DUALTEST.1.gbk"
    gbk_path.write_text(gbk_txt, encoding="utf-8")
    df_sel = pd.DataFrame(
        [{"plasmid_accession": "DUALTEST.1", "length_bp": 120, "gbk_path": str(gbk_path)}]
    )
    counts, feat_rows = mod._extract_gbk_synteny_features(df_sel)
    assert counts == {"DUALTEST.1": 2}
    classes_by_label = [(r["feature_label"], r["feature_class"]) for r in feat_rows]
    assert ("gmtY", "RELAXASE") in classes_by_label
    assert ("gmtY", "TRANSPOSASE") in classes_by_label
    assert ("tnpA", "TRANSPOSASE") in classes_by_label
    assert ("mobA", "RELAXASE") in classes_by_label
    assert sum(1 for r in feat_rows if r["feature_class"] == "TRANSPOSASE") == counts["DUALTEST.1"]


def test_build_tn21_flag_breakdown_categories() -> None:
    """build_tn21_flag_breakdown separates mer-linked, both, and integron+IS-only flags."""
    mod = importlib.import_module("02b_mobility_context")
    ctx_df = pd.DataFrame(
        [
            {
                "plasmid_accession": "P_BOTH",
                "isolation_group": "Group_A_Polluted_Aquatic_Wastewater",
                "host_family": "Enterobacteriaceae",
                "length_bp": 100000,
                "integron_class1_structure": "complete_intI1_3cs",
                "is_element_count_isfinder": 2,
                "transposase_cds_count": 1,
                "tn21_tn402_like_backbone": True,
            },
            {
                "plasmid_accession": "P_MER",
                "isolation_group": "Group_B_Baseline",
                "host_family": "Enterobacteriaceae",
                "length_bp": 100000,
                "integron_class1_structure": "intI1_only",
                "is_element_count_isfinder": 1,
                "transposase_cds_count": 0,
                "tn21_tn402_like_backbone": True,
            },
            {
                "plasmid_accession": "P_INT",
                "isolation_group": "Group_A_Polluted_Aquatic_Wastewater",
                "host_family": "Moraxellaceae",
                "length_bp": 100000,
                "integron_class1_structure": "complete_intI1_3cs",
                "is_element_count_isfinder": 1,
                "transposase_cds_count": 1,
                "tn21_tn402_like_backbone": True,
            },
            {
                "plasmid_accession": "P_NONE",
                "isolation_group": "Group_B_Baseline",
                "host_family": "Pseudomonadaceae",
                "length_bp": 50000,
                "integron_class1_structure": "none",
                "is_element_count_isfinder": 0,
                "transposase_cds_count": 0,
                "tn21_tn402_like_backbone": False,
            },
        ]
    )
    hits_df = pd.DataFrame(
        [
            {
                "plasmid_accession": "P_BOTH",
                "gene_class": "INTI1",
                "gene_symbol": "intI1",
                "midpoint_bp": 1000.0,
            },
            {
                "plasmid_accession": "P_BOTH",
                "gene_class": "MRG",
                "gene_symbol": "merA",
                "midpoint_bp": 8000.0,
            },
            {
                "plasmid_accession": "P_MER",
                "gene_class": "INTI1",
                "gene_symbol": "intI1",
                "midpoint_bp": 2000.0,
            },
            {
                "plasmid_accession": "P_MER",
                "gene_class": "MRG",
                "gene_symbol": "merT",
                "midpoint_bp": 15000.0,
            },
            {
                "plasmid_accession": "P_INT",
                "gene_class": "INTI1",
                "gene_symbol": "intI1",
                "midpoint_bp": 5000.0,
            },
            {
                "plasmid_accession": "P_INT",
                "gene_class": "MRG",
                "gene_symbol": "merA",
                "midpoint_bp": 55000.0,
            },
        ]
    )
    bd = mod.build_tn21_flag_breakdown(ctx_df, hits_df, tn21_mer_max_dist_kb=25.0).set_index(
        "plasmid_accession"
    )
    assert list(bd.index) == ["P_BOTH", "P_MER", "P_INT"]
    assert bd.loc["P_BOTH", "flag_category"] == "both_mer_linked_and_complete_integron_is"
    assert bd.loc["P_MER", "flag_category"] == "mer_linked_only"
    assert bd.loc["P_INT", "flag_category"] == "complete_integron_plus_is_only"
