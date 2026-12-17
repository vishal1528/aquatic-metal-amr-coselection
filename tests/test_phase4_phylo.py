"""Unit tests for Phase 4 phylogenetic helpers: translation frames, motif checks, collapsing, and clade permutation."""

from __future__ import annotations

from pathlib import Path
from typing import Any

import pandas as pd
import pytest
from Bio import Phylo

from amrlib.phylo import (
    AlignedRecord,
    _extract_circular_dna,
    _translate_best_frame,
    assign_clades_and_cluster_permutation_test,
    build_ml_or_nj_tree,
    collapse_near_identical_sequences,
    extract_gene_proteins_from_hits,
    fetch_uniprot_reference,
    inspect_arsc_motifs,
    inspect_mera_motifs,
    make_synthetic_alignment_helper,
    read_fasta_records,
    run_mafft_alignment,
    write_fasta_records,
)


def test_circular_dna_extract_and_frame_selection() -> None:
    """Origin-wrapping DNA slice and 3-frame translation select the intact frame."""
    # ATG=M, AAA=K, TGG=W, TGT=C -> M K W C preceded by 1-nt shift 'A'
    dna_wrap = "GTGC" + "ZZ" + "AATGAAATGGTGT"
    # Slice wrapping across end -> start
    dna = _extract_circular_dna("AAATTTCCCGGG", start_bp=9, end_bp=3, spans_origin=True, strand="+")
    assert dna == "GGGAAA"
    aa = _translate_best_frame("AATGAAATGGTGTTGC", ref_seq="XMKWCCX")
    assert "MKW" in aa
    assert len(dna_wrap) > 0


def test_inspect_mera_and_arsc_motifs_on_reference_positions() -> None:
    """Motif verifier anchors cleanly to P00392 (Cys11/14, Cys136/141, Cys558/559) and P08692 (Cys12/Arg triad)."""
    # Construct compact aligned reference + mutant + truncated MerA preserving 561 aa indices
    p00392 = list("A" * 561)
    for pos, ch in [
        (9, "G"),
        (10, "M"),
        (11, "C"),
        (12, "D"),
        (13, "S"),
        (14, "C"),
        (134, "T"),
        (135, "C"),
        (136, "C"),
        (137, "V"),
        (138, "N"),
        (139, "V"),
        (140, "G"),
        (141, "C"),
        (142, "V"),
        (143, "P"),
        (144, "S"),
        (145, "K"),
        (555, "Q"),
        (556, "L"),
        (557, "S"),
        (558, "C"),
        (559, "C"),
        (560, "A"),
        (561, "G"),
    ]:
        p00392[pos - 1] = ch
    ref_s = "".join(p00392)
    mut_s = ref_s[:135] + "S" + ref_s[136:]
    trunc_s = ref_s[:500] + "-" * 61

    recs = [
        AlignedRecord("P00392", ref_s),
        AlignedRecord("MUT_CORE", mut_s),
        AlignedRecord("TRUNC_CTERM", trunc_s),
    ]
    mdf = inspect_mera_motifs(recs, ref_id="P00392").set_index("seq_id")
    assert bool(mdf.loc["P00392", "all_catalytic_cys_intact"]) is True
    assert bool(mdf.loc["P00392", "intact_hma_cys11_cys14"]) is True
    assert bool(mdf.loc["MUT_CORE", "intact_core_redox_cys136_cys141"]) is False
    assert bool(mdf.loc["MUT_CORE", "intact_cterm_vicinal_cys558_cys559"]) is True
    assert bool(mdf.loc["TRUNC_CTERM", "intact_core_redox_cys136_cys141"]) is True
    assert bool(mdf.loc["TRUNC_CTERM", "intact_cterm_vicinal_cys558_cys559"]) is False

    # ArsC reference P08692 (141 aa)
    p08692 = list("A" * 141)
    for pos, ch in [(8, "H"), (12, "C"), (60, "R"), (94, "R"), (107, "R")]:
        p08692[pos - 1] = ch
    ars_ref = "".join(p08692)
    ars_trx = list("A" * 141)
    ars_trx[20:24] = list("NSCR")
    adf = inspect_arsc_motifs(
        [AlignedRecord("P08692", ars_ref), AlignedRecord("TRX_OUT", "".join(ars_trx))],
        ref_id="P08692",
    ).set_index("seq_id")
    assert bool(adf.loc["P08692", "intact_grx_catalytic_cys12_and_arg_triad"]) is True
    assert str(adf.loc["TRX_OUT", "arsc_family_call"]) == "Trx_type_or_variant"


def test_collapse_near_identical_nj_and_cluster_permutation_repro(tmp_path: Path) -> None:
    """Near-identical collapsing, NJ tree fallback, and cluster-level permutation test work deterministically."""
    # Create 8 cohort sequences in 2 distant clades + 1 outgroup
    clade1_seq = "MTHLKITGMTCDSC" + "ACGTACGT" * 20
    clade1_near = clade1_seq[:-1] + "A"  # 99.4%..99.6% -> let's ensure 173/174 = 99.43% or longer
    long1 = "MTHLKITGMTCDSC" + ("ACGTACGT" * 30)  # 254 aa
    long1_near = long1[:-1] + "W"  # 253/254 = 99.61% -> collapses at >=99.5%
    long2 = "MTHLKITGMTCDSC" + ("WWWWVVVV" * 30)
    out_seq = "ZZZZZZZZZZZZZZ" + ("YYYYTTTT" * 30)

    cohort_recs = [
        AlignedRecord("S1", long1),
        AlignedRecord("S2", long1_near),
        AlignedRecord("S3", long1),
        AlignedRecord("S4", "MTHLKITGMTCDSC" + ("AAAACCCC" * 30)),
        AlignedRecord("S5", long2),
        AlignedRecord("S6", "MTHLKITGMTCDSC" + ("GGGGTTTT" * 30)),
    ]
    meta = pd.DataFrame(
        [
            {
                "seq_id": "S1",
                "plasmid_accession": "P1",
                "mob_primary_cluster_id": "C1",
                "isolation_group": "Group_A_Polluted_Aquatic_Wastewater",
                "tn21_tn402_like_backbone": True,
                "is_truncated": False,
                "is_pseudogene": False,
                "aa_length": len(long1),
            },
            {
                "seq_id": "S2",
                "plasmid_accession": "P2",
                "mob_primary_cluster_id": "C2",
                "isolation_group": "Group_A_Polluted_Aquatic_Wastewater",
                "tn21_tn402_like_backbone": True,
                "is_truncated": False,
                "is_pseudogene": False,
                "aa_length": len(long1_near),
            },
            {
                "seq_id": "S3",
                "plasmid_accession": "P3",
                "mob_primary_cluster_id": "C3",
                "isolation_group": "Group_A_Polluted_Aquatic_Wastewater",
                "tn21_tn402_like_backbone": True,
                "is_truncated": False,
                "is_pseudogene": False,
                "aa_length": len(long1),
            },
            {
                "seq_id": "S4",
                "plasmid_accession": "P4",
                "mob_primary_cluster_id": "C4",
                "isolation_group": "Group_A_Polluted_Aquatic_Wastewater",
                "tn21_tn402_like_backbone": False,
                "is_truncated": False,
                "is_pseudogene": False,
                "aa_length": len(long1),
            },
            {
                "seq_id": "S5",
                "plasmid_accession": "P5",
                "mob_primary_cluster_id": "C5",
                "isolation_group": "Group_B_Baseline",
                "tn21_tn402_like_backbone": False,
                "is_truncated": False,
                "is_pseudogene": False,
                "aa_length": len(long2),
            },
            {
                "seq_id": "S6",
                "plasmid_accession": "P6",
                "mob_primary_cluster_id": "C6",
                "isolation_group": "Group_B_Baseline",
                "tn21_tn402_like_backbone": False,
                "is_truncated": False,
                "is_pseudogene": False,
                "aa_length": len(long2),
            },
        ]
    )
    reps, cmap, n_col = collapse_near_identical_sequences(
        cohort_recs, meta, identity_threshold_pct=99.5
    )
    assert n_col == 2 and len(reps) == 4
    assert len(clade1_seq) > 0 and len(clade1_near) > 0

    faa = tmp_path / "aln.faa"
    write_fasta_records([AlignedRecord("OG", out_seq), *reps], faa)
    nwk = tmp_path / "tree.nwk"
    tmeta = build_ml_or_nj_tree(faa, nwk, outgroup_ids=["OG"], iqtree2_exe=None)
    assert tmeta["method"] == "biopython_nj_fallback" and nwk.exists()
    assert len(list(Phylo.read(str(nwk), "newick").get_terminals())) == 5

    res1 = assign_clades_and_cluster_permutation_test(
        nwk, meta, collapsed_map_df=cmap, n_permutations=300, seed=42
    )
    res2 = assign_clades_and_cluster_permutation_test(
        nwk, meta, collapsed_map_df=cmap, n_permutations=300, seed=42
    )
    assert res1["status"] == "ok" and res1["exploratory"] is True
    assert res1["permutation_pvalue"] == pytest.approx(res2["permutation_pvalue"])
    assert res1["n_clusters_in_permutation_test"] == 6


def test_fetch_uniprot_extract_mafft_and_iqtree_mocked(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """UniProt caching, CDS/FNA hit extraction, MAFFT parsing, and IQ-TREE/fallback branches work cleanly."""
    payload = {
        "sequence": {"value": "MKWCGG"},
        "organism": {"scientificName": "Pseudomonas aeruginosa"},
        "proteinDescription": {"recommendedName": {"fullName": {"value": "Mercuric reductase"}}},
        "uniProtKBCrossReferences": [{"database": "PDB", "id": "1ZK7"}],
    }

    class _FakeResp:
        def __init__(self, data: dict[str, Any]) -> None:
            import json

            self._data = data
            self.text = json.dumps(data)

        def raise_for_status(self) -> None:
            return None

        def json(self) -> dict[str, Any]:
            return self._data

    calls: list[str] = []

    def _fake_get(url: str, timeout: int = 30) -> _FakeResp:
        calls.append(url)
        return _FakeResp(payload)

    monkeypatch.setattr("amrlib.phylo.requests.get", _fake_get)
    cache_dir = tmp_path / "uniprot"
    u1 = fetch_uniprot_reference("P00392", cache_dir)
    u2 = fetch_uniprot_reference("P00392", cache_dir)
    assert len(calls) == 1
    assert u1["cached"] is False and u2["cached"] is True
    assert u2["pdb_ids"] == ["1ZK7"] and u2["sequence"] == "MKWCGG"

    # Extract hits from annotated .faa and origin-wrapping/pseudogene .fna
    faa_dir = tmp_path / "faa"
    fna_dir = tmp_path / "fna"
    faa_dir.mkdir()
    fna_dir.mkdir()
    (faa_dir / "P1.1.faa").write_text(">P1.1|prot1|LOC_1\nMTHLKITGMTC\n", encoding="utf-8")
    # Reverse-complement wrap encoding ATG AAA TGG TGT -> AATGAAATGGTGT on - strand or simple forward
    (fna_dir / "P2.1.fna").write_text(">P2.1\nTGGTGTAACC\n", encoding="utf-8")
    hits_df = pd.DataFrame(
        [
            {
                "plasmid_accession": "P1.1",
                "gene_symbol": "merA",
                "start_bp": 1,
                "end_bp": 33,
                "spans_origin": False,
                "strand": "+",
                "matched_locus_tag": "LOC_1",
                "is_pseudogene": False,
                "is_truncated": False,
                "isolation_group": "Group_A_Polluted_Aquatic_Wastewater",
                "country": "India",
                "region": "South Asia",
                "host_family": "Enterobacteriaceae",
            },
            {
                "plasmid_accession": "P2.1",
                "gene_symbol": "merA",
                "start_bp": 8,
                "end_bp": 6,
                "spans_origin": True,
                "strand": "-",
                "matched_locus_tag": "nan",
                "is_pseudogene": True,
                "is_truncated": True,
                "isolation_group": "Group_B_Baseline",
                "country": "Germany",
                "region": "Europe",
                "host_family": "Pseudomonadaceae",
            },
        ]
    )
    ctx_df = pd.DataFrame(
        [
            {
                "plasmid_accession": "P1.1",
                "mob_primary_cluster_id": "CL1",
                "tn21_tn402_like_backbone": True,
                "integron_class1_structure": "complete",
            }
        ]
    )
    mdf_empty, recs_empty = extract_gene_proteins_from_hits(
        hits_df=hits_df,
        ctx_df=ctx_df,
        target_symbol="arsC",
        ref_seq="MK",
        faa_dir=faa_dir,
        fna_dir=fna_dir,
    )
    assert mdf_empty.empty and recs_empty == []

    mdf, recs = extract_gene_proteins_from_hits(
        hits_df=hits_df,
        ctx_df=ctx_df,
        target_symbol="merA",
        ref_seq="MTHLKITGMTC",
        faa_dir=faa_dir,
        fna_dir=fna_dir,
    )
    assert len(mdf) == 2 and len(recs) == 2
    assert set(mdf["extraction_source"]) == {"cds_faa", "fna_6frame_best"}

    # Mock MAFFT success & failure
    in_faa = tmp_path / "in.faa"
    out_aln = tmp_path / "aln.faa"
    write_fasta_records(recs, in_faa)

    class _FakeProc:
        def __init__(self, rc: int, stdout: str, stderr: str = "") -> None:
            self.returncode = rc
            self.stdout = stdout
            self.stderr = stderr

    def _fake_mafft(cmd: list[str], **kwargs: Any) -> _FakeProc:
        return _FakeProc(0, make_synthetic_alignment_helper(recs))

    monkeypatch.setattr("amrlib.phylo.subprocess.run", _fake_mafft)
    aligned = run_mafft_alignment(tmp_path / "mafft.bat", in_faa, out_aln)
    assert [r.seq_id for r in aligned] == [r.seq_id for r in recs]
    assert len(read_fasta_records(out_aln)) == 2

    def _fail_mafft(cmd: list[str], **kwargs: Any) -> _FakeProc:
        return _FakeProc(1, "", "boom")

    monkeypatch.setattr("amrlib.phylo.subprocess.run", _fail_mafft)
    with pytest.raises(RuntimeError):
        run_mafft_alignment(tmp_path / "mafft.bat", in_faa, out_aln)

    # Mock IQ-TREE2 success and midpoint fallback when outgroup absent
    iq_prefix = tmp_path / "iq"
    iq_nwk = Path(f"{iq_prefix}.nwk")

    def _fake_iqtree(cmd: list[str], **kwargs: Any) -> _FakeProc:
        Path(f"{iq_prefix}.treefile").write_text("((A:0.1,B:0.2):0.05,C:0.3);\n", encoding="utf-8")
        Path(f"{iq_prefix}.iqtree").write_text(
            "Best-fit model according to BIC: Q.pfam+R3\n", encoding="utf-8"
        )
        return _FakeProc(0, "ok")

    monkeypatch.setattr("amrlib.phylo.subprocess.run", _fake_iqtree)
    iq_meta = build_ml_or_nj_tree(
        out_aln, iq_nwk, outgroup_ids=["MISSING_OG"], iqtree2_exe=tmp_path / "iqtree2.exe"
    )
    assert iq_meta["method"] == "iqtree2"
    assert iq_meta["best_fit_model"] == "Q.pfam+R3"
    assert iq_meta["rooting"] == "midpoint"

    # Clade permutation edge cases: empty, too_few_unique_tips, mixed tie -> insufficient_clusters_or_groups
    assert (
        assign_clades_and_cluster_permutation_test(iq_nwk, pd.DataFrame())["status"]
        == "insufficient_data"
    )
    tiny_meta = pd.DataFrame(
        [
            {
                "seq_id": "A",
                "mob_primary_cluster_id": "C1",
                "isolation_group": "Group_A_Polluted_Aquatic_Wastewater",
            },
            {"seq_id": "B", "mob_primary_cluster_id": "C1", "isolation_group": "Group_B_Baseline"},
        ]
    )
    assert (
        assign_clades_and_cluster_permutation_test(iq_nwk, tiny_meta)["status"]
        == "too_few_unique_tips"
    )
    tie_meta = pd.DataFrame(
        [
            {
                "seq_id": "A",
                "mob_primary_cluster_id": "C1",
                "isolation_group": "Group_A_Polluted_Aquatic_Wastewater",
            },
            {"seq_id": "B", "mob_primary_cluster_id": "C1", "isolation_group": "Group_B_Baseline"},
            {"seq_id": "C", "mob_primary_cluster_id": "C2", "isolation_group": "Group_B_Baseline"},
        ]
    )
    assert (
        assign_clades_and_cluster_permutation_test(iq_nwk, tie_meta)["status"]
        == "insufficient_clusters_or_groups"
    )
