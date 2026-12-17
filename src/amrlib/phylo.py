"""Phylogenetic sequence extraction, motif verification, near-identical collapsing, and clade permutation tests."""

from __future__ import annotations

import logging
import subprocess
from collections.abc import Sequence
from dataclasses import dataclass
from io import StringIO
from pathlib import Path
from typing import Any, cast

import numpy as np
import pandas as pd
import requests
from Bio import Phylo, SeqIO
from Bio.Phylo.TreeConstruction import DistanceCalculator, DistanceTreeConstructor
from Bio.Seq import Seq
from numpy.typing import NDArray
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.spatial.distance import squareform
from sklearn.metrics import silhouette_score

logger = logging.getLogger("amrlib.phylo")


@dataclass(frozen=True)
class AlignedRecord:
    """FASTA alignment sequence container."""

    seq_id: str
    seq: str


def read_fasta_records(fasta_path: Path) -> list[AlignedRecord]:
    """Read FASTA records cleanly preserving sequence IDs and strings."""
    records: list[AlignedRecord] = []
    for rec in cast(Any, SeqIO).parse(str(fasta_path), "fasta"):
        records.append(AlignedRecord(seq_id=str(rec.id).strip(), seq=str(rec.seq).strip()))
    return records


def write_fasta_records(records: Sequence[AlignedRecord], out_path: Path) -> Path:
    """Write sequence records to FASTA cleanly using standard 70-char wrapping."""
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with out_path.open("w", encoding="utf-8", newline="\n") as fh:
        for r in records:
            fh.write(f">{r.seq_id}\n")
            s = r.seq
            for pos in range(0, len(s), 70):
                fh.write(f"{s[pos : pos + 70]}\n")
    return out_path


def fetch_uniprot_reference(
    accession: str,
    cache_dir: Path,
    timeout_sec: int = 30,
) -> dict[str, Any]:
    """Fetch and locally cache a UniProtKB protein sequence and annotated catalytic sites."""
    cache_dir.mkdir(parents=True, exist_ok=True)
    json_path = cache_dir / f"{accession}.json"
    fasta_path = cache_dir / f"{accession}.fasta"
    cached = json_path.exists() and fasta_path.exists()

    if cached:
        data = cast(dict[str, Any], pd.io.json.ujson_loads(json_path.read_text(encoding="utf-8")))
    else:
        url = f"https://rest.uniprot.org/uniprotkb/{accession}.json"
        resp = requests.get(url, timeout=timeout_sec)
        resp.raise_for_status()
        data = cast(dict[str, Any], resp.json())
        json_path.write_text(resp.text, encoding="utf-8")
        seq = str(data["sequence"]["value"]).strip()
        write_fasta_records([AlignedRecord(seq_id=accession, seq=seq)], fasta_path)

    seq_str = str(data["sequence"]["value"]).strip()
    org = str(data.get("organism", {}).get("scientificName", ""))
    pname = str(
        data.get("proteinDescription", {})
        .get("recommendedName", {})
        .get("fullName", {})
        .get("value", "")
    )
    pdbs = [
        str(x["id"]) for x in data.get("uniProtKBCrossReferences", []) if x.get("database") == "PDB"
    ]
    return {
        "accession": accession,
        "organism": org,
        "protein_name": pname,
        "length_aa": len(seq_str),
        "sequence": seq_str,
        "pdb_ids": pdbs,
        "fasta_path": fasta_path,
        "json_path": json_path,
        "cached": cached,
    }


def _extract_circular_dna(
    seq_upper: str, start_bp: int, end_bp: int, spans_origin: bool, strand: str
) -> str:
    """Slice circular plasmid DNA interval `[start_bp, end_bp)` and reverse-complement if `-`."""
    length_bp = len(seq_upper)
    if spans_origin or end_bp < start_bp:
        sub = seq_upper[start_bp:length_bp] + seq_upper[0:end_bp]
    else:
        sub = seq_upper[start_bp:end_bp]
    if strand == "-":
        return str(cast(Any, Seq(sub)).reverse_complement())
    return sub


def _translate_best_frame(dna: str, ref_seq: str) -> str:
    """Pick reading frame (0, 1, or 2) with fewest internal stops and best 4-mer match to ref."""
    ref_4mers = {ref_seq[i : i + 4] for i in range(max(0, len(ref_seq) - 3))}
    best_aa = ""
    best_score = (-1, -1, 0)
    for frame in (0, 1, 2):
        sub = dna[frame:]
        trim_len = (len(sub) // 3) * 3
        if trim_len < 3:
            continue
        raw_aa = str(cast(Any, Seq(sub[:trim_len])).translate(table=11, to_stop=False)).rstrip("*")
        n_stops = raw_aa.count("*")
        aa_clean = raw_aa.replace("*", "X")
        kmers = {aa_clean[i : i + 4] for i in range(max(0, len(aa_clean) - 3))}
        shared = len(kmers & ref_4mers)
        score = (shared, -n_stops, -frame)
        if score > best_score:
            best_score = score
            best_aa = aa_clean
    return best_aa


def extract_gene_proteins_from_hits(
    hits_df: pd.DataFrame,
    ctx_df: pd.DataFrame,
    target_symbol: str,
    ref_seq: str,
    faa_dir: Path,
    fna_dir: Path,
) -> tuple[pd.DataFrame, list[AlignedRecord]]:
    """Extract protein sequences and per-sequence metadata for all cohort hits matching `target_symbol`."""
    sub = hits_df[hits_df["gene_symbol"].astype(str) == target_symbol].copy()
    if sub.empty:
        return pd.DataFrame(), []

    ctx_map: dict[str, dict[str, Any]] = (
        ctx_df.set_index("plasmid_accession").to_dict(orient="index") if not ctx_df.empty else {}
    )

    # Cache loaded FASTA sequences per accession cleanly
    faa_cache: dict[str, dict[str, str]] = {}
    fna_cache: dict[str, str] = {}

    rows: list[dict[str, Any]] = []
    recs: list[AlignedRecord] = []
    sub = sub.sort_values(by=["plasmid_accession", "start_bp"]).reset_index(drop=True)

    for idx, r in sub.iterrows():
        acc = str(r["plasmid_accession"])
        safe_acc = acc.replace(".", "_")
        seq_id = f"{safe_acc}__{target_symbol}_{idx + 1}"
        tag = str(r.get("matched_locus_tag", "") or "").strip()
        if tag.lower() == "nan":
            tag = ""
        is_pseudo = bool(r.get("is_pseudogene", False))
        is_trunc = bool(r.get("is_truncated", False))

        if acc not in faa_cache:
            faa_map: dict[str, str] = {}
            fp = faa_dir / f"{acc}.faa"
            if fp.exists():
                for frec in cast(Any, SeqIO).parse(str(fp), "fasta"):
                    parts = str(frec.id).split("|")
                    if len(parts) >= 3:
                        faa_map[parts[2]] = str(frec.seq).strip().replace("*", "X")
            faa_cache[acc] = faa_map

        aa_seq = ""
        extraction_source = "cds_faa"
        if tag and (not is_pseudo) and tag in faa_cache[acc]:
            aa_seq = faa_cache[acc][tag]
        else:
            extraction_source = "fna_6frame_best"
            if acc not in fna_cache:
                fnp = fna_dir / f"{acc}.fna"
                if fnp.exists():
                    frec = next(cast(Any, SeqIO).parse(str(fnp), "fasta"))
                    fna_cache[acc] = str(frec.seq).upper()
                else:
                    fna_cache[acc] = ""
            dna_full = fna_cache[acc]
            if dna_full:
                dna_sub = _extract_circular_dna(
                    dna_full,
                    start_bp=int(r["start_bp"]),
                    end_bp=int(r["end_bp"]),
                    spans_origin=bool(r.get("spans_origin", False)),
                    strand=str(r.get("strand", "+")),
                )
                aa_seq = _translate_best_frame(dna_sub, ref_seq=ref_seq)

        if not aa_seq:
            continue

        cinfo = ctx_map.get(acc, {})
        rows.append(
            {
                "seq_id": seq_id,
                "plasmid_accession": acc,
                "mob_primary_cluster_id": str(cinfo.get("mob_primary_cluster_id", "unclustered")),
                "isolation_group": str(r["isolation_group"]),
                "country": str(r["country"]),
                "region": str(r["region"]),
                "host_family": str(r["host_family"]),
                "host_taxon": str(r.get("host_taxon", "")),
                "tn21_tn402_like_backbone": bool(cinfo.get("tn21_tn402_like_backbone", False)),
                "integron_class1_structure": str(cinfo.get("integron_class1_structure", "none")),
                "locus_flag": str(r.get("locus_flag", "annotated_cds")),
                "is_truncated": is_trunc,
                "is_pseudogene": is_pseudo,
                "spans_origin": bool(r.get("spans_origin", False)),
                "matched_locus_tag": tag,
                "extraction_source": extraction_source,
                "aa_length": len(aa_seq),
                "scov": float(r.get("scov", 0.0)),
                "pident": float(r.get("pident", 0.0)),
                "ref_id_hit": str(r.get("ref_id", "")),
            }
        )
        recs.append(AlignedRecord(seq_id=seq_id, seq=aa_seq))

    return pd.DataFrame(rows), recs


def run_mafft_alignment(
    mafft_exe: Path,
    input_faa: Path,
    output_aligned_faa: Path,
) -> list[AlignedRecord]:
    """Run `mafft --auto` cleanly and parse resulting aligned FASTA."""
    cmd = [str(mafft_exe), "--auto", "--quiet", str(input_faa)]
    proc = subprocess.run(
        cmd,
        stdin=subprocess.DEVNULL,
        capture_output=True,
        text=True,
        encoding="utf-8",
        errors="replace",
        check=False,
    )
    if proc.returncode != 0 or not proc.stdout.strip():
        raise RuntimeError(f"MAFFT failed ({proc.returncode}): {proc.stderr}")
    output_aligned_faa.parent.mkdir(parents=True, exist_ok=True)
    output_aligned_faa.write_text(proc.stdout, encoding="utf-8", newline="\n")
    return read_fasta_records(output_aligned_faa)


def build_ref_pos_to_col(aligned_ref_seq: str) -> dict[int, int]:
    """Map 1-based ungapped reference amino-acid position to 0-based MSA column index."""
    pos_map: dict[int, int] = {}
    aa_pos = 0
    for col_idx, ch in enumerate(aligned_ref_seq):
        if ch != "-":
            aa_pos += 1
            pos_map[aa_pos] = col_idx
    return pos_map


def _window_at_ref_span(seq: str, pos_map: dict[int, int], start_aa: int, end_aa: int) -> str:
    """Extract MSA substring corresponding to reference positions `[start_aa, end_aa]`."""
    c_start = pos_map.get(start_aa)
    c_end = pos_map.get(end_aa)
    if c_start is None or c_end is None:
        return ""
    return seq[c_start : c_end + 1].replace("-", "")


def inspect_mera_motifs(
    aligned_records: Sequence[AlignedRecord],
    ref_id: str = "P00392",
) -> pd.DataFrame:
    """Inspect MerA N-terminal HMA (Cys11/14), core redox (Cys136/141), and C-term vicinal (Cys558/559) motifs."""
    by_id = {r.seq_id: r.seq for r in aligned_records}
    if ref_id not in by_id:
        raise ValueError(f"Reference sequence {ref_id} missing from alignment")
    pos_map = build_ref_pos_to_col(by_id[ref_id])

    rows: list[dict[str, Any]] = []
    for r in aligned_records:
        s = r.seq
        c11 = s[pos_map[11]] if 11 in pos_map else "-"
        c14 = s[pos_map[14]] if 14 in pos_map else "-"
        c136 = s[pos_map[136]] if 136 in pos_map else "-"
        c141 = s[pos_map[141]] if 141 in pos_map else "-"
        c558 = s[pos_map[558]] if 558 in pos_map else "-"
        c559 = s[pos_map[559]] if 559 in pos_map else "-"

        hma_win = _window_at_ref_span(s, pos_map, 9, 15)
        core_win = _window_at_ref_span(s, pos_map, 134, 146)
        cterm_win = _window_at_ref_span(s, pos_map, 555, 561)

        rows.append(
            {
                "seq_id": r.seq_id,
                "ref_accession": ref_id,
                "hma_c11": c11,
                "hma_c14": c14,
                "hma_motif_9_15": hma_win,
                "intact_hma_cys11_cys14": bool(c11 == "C" and c14 == "C"),
                "core_c136": c136,
                "core_c141": c141,
                "core_motif_134_146": core_win,
                "intact_core_redox_cys136_cys141": bool(c136 == "C" and c141 == "C"),
                "cterm_c558": c558,
                "cterm_c559": c559,
                "cterm_motif_555_561": cterm_win,
                "intact_cterm_vicinal_cys558_cys559": bool(c558 == "C" and c559 == "C"),
                "all_catalytic_cys_intact": bool(
                    c136 == "C" and c141 == "C" and c558 == "C" and c559 == "C"
                ),
            }
        )
    return pd.DataFrame(rows)


def inspect_arsc_motifs(
    aligned_records: Sequence[AlignedRecord],
    ref_id: str = "P08692",
) -> pd.DataFrame:
    """Inspect ArsC catalytic motif relative to E. coli Grx-coupled ArsC (`P08692`, PDB `1I9D`)."""
    by_id = {r.seq_id: r.seq for r in aligned_records}
    if ref_id not in by_id:
        raise ValueError(f"Reference sequence {ref_id} missing from alignment")
    pos_map = build_ref_pos_to_col(by_id[ref_id])

    rows: list[dict[str, Any]] = []
    for r in aligned_records:
        s = r.seq
        h8 = s[pos_map[8]] if 8 in pos_map else "-"
        c12 = s[pos_map[12]] if 12 in pos_map else "-"
        r60 = s[pos_map[60]] if 60 in pos_map else "-"
        r94 = s[pos_map[94]] if 94 in pos_map else "-"
        r107 = s[pos_map[107]] if 107 in pos_map else "-"
        cat_win = _window_at_ref_span(s, pos_map, 8, 16)
        intact_grx = bool(h8 == "H" and c12 == "C" and r60 == "R" and r94 == "R" and r107 == "R")
        fam = (
            "Grx_GSH_type"
            if intact_grx
            else ("Trx_type_or_variant" if "NSCR" in s.replace("-", "") else "Variant")
        )
        rows.append(
            {
                "seq_id": r.seq_id,
                "ref_accession": ref_id,
                "his8": h8,
                "cys12": c12,
                "arg60": r60,
                "arg94": r94,
                "arg107": r107,
                "active_motif_8_16": cat_win,
                "intact_grx_catalytic_cys12_and_arg_triad": intact_grx,
                "arsc_family_call": fam,
            }
        )
    return pd.DataFrame(rows)


def _pairwise_ungapped_identity_pct(seq_a: str, seq_b: str) -> float:
    """Compute amino-acid percent identity over shared non-gap alignment columns."""
    valid = 0
    ident = 0
    for ca, cb in zip(seq_a, seq_b, strict=True):
        if ca == "-" or cb == "-":
            continue
        valid += 1
        if ca == cb:
            ident += 1
    return (100.0 * ident / valid) if valid > 0 else 0.0


def collapse_near_identical_sequences(
    aligned_cohort: Sequence[AlignedRecord],
    meta_df: pd.DataFrame,
    identity_threshold_pct: float = 99.5,
) -> tuple[list[AlignedRecord], pd.DataFrame, int]:
    """Collapse near-identical aligned cohort variants into 1 representative per component."""
    if not aligned_cohort or meta_df.empty:
        return list(aligned_cohort), pd.DataFrame(), 0

    by_id = {r.seq_id: r for r in aligned_cohort}
    meta_idx = meta_df.set_index("seq_id")
    ids = [r.seq_id for r in aligned_cohort]
    n = len(ids)

    adj: list[list[int]] = [[] for _ in range(n)]
    for i in range(n):
        for j in range(i + 1, n):
            if (
                _pairwise_ungapped_identity_pct(by_id[ids[i]].seq, by_id[ids[j]].seq)
                >= identity_threshold_pct
            ):
                adj[i].append(j)
                adj[j].append(i)

    visited = [False] * n
    reps: list[AlignedRecord] = []
    map_rows: list[dict[str, Any]] = []

    for root in range(n):
        if visited[root]:
            continue
        stack = [root]
        visited[root] = True
        comp: list[str] = []
        while stack:
            cur = stack.pop()
            comp.append(ids[cur])
            for nb in adj[cur]:
                if not visited[nb]:
                    visited[nb] = True
                    stack.append(nb)

        # Deterministic representative choice: intact non-truncated/pseudo -> longest -> alphabetical
        comp_sorted = sorted(
            comp,
            key=lambda sid: (
                bool(meta_idx.at[sid, "is_truncated"]) if sid in meta_idx.index else False,
                bool(meta_idx.at[sid, "is_pseudogene"]) if sid in meta_idx.index else False,
                -(int(meta_idx.at[sid, "aa_length"]) if sid in meta_idx.index else 0),
                sid,
            ),
        )
        rep_id = comp_sorted[0]
        reps.append(by_id[rep_id])
        sub_m = meta_df[meta_df["seq_id"].isin(comp_sorted)]
        n_grp_a = int((sub_m["isolation_group"] == "Group_A_Polluted_Aquatic_Wastewater").sum())
        n_grp_b = int((sub_m["isolation_group"] == "Group_B_Baseline").sum())
        map_rows.append(
            {
                "rep_seq_id": rep_id,
                "n_sequences_in_lineage": len(comp_sorted),
                "n_collapsed_duplicates": len(comp_sorted) - 1,
                "n_group_a": n_grp_a,
                "n_group_b": n_grp_b,
                "n_unique_mob_clusters": int(sub_m["mob_primary_cluster_id"].nunique()),
                "n_tn21_like": int(sub_m["tn21_tn402_like_backbone"].sum()),
                "member_seq_ids": ";".join(comp_sorted),
                "member_plasmid_accessions": ";".join(
                    sub_m["plasmid_accession"].astype(str).tolist()
                ),
                "member_mob_clusters": ";".join(
                    sorted(set(sub_m["mob_primary_cluster_id"].astype(str).tolist()))
                ),
            }
        )

    n_collapsed = n - len(reps)
    return reps, pd.DataFrame(map_rows), n_collapsed


def build_ml_or_nj_tree(
    aligned_faa: Path,
    out_nwk: Path,
    outgroup_ids: Sequence[str],
    iqtree2_exe: Path | None,
    bootstrap: int = 1000,
    sh_alrt: int = 1000,
    threads: int = 4,
    seed: int = 20250531,
) -> dict[str, Any]:
    """Infer phylogeny with IQ-TREE2 (MFP + UFBoot + SH-aLRT) with BioPython NJ fallback and root cleanly."""
    method_used = "iqtree2"
    model_selected: str | None = None
    prefix = out_nwk.with_suffix("")
    raw_tree_path = Path(f"{prefix}.treefile")

    if iqtree2_exe is not None:
        cmd = [
            str(iqtree2_exe),
            "-s",
            str(aligned_faa),
            "-m",
            "MFP",
            "-B",
            str(bootstrap),
            "-alrt",
            str(sh_alrt),
            "-T",
            str(threads),
            "-pre",
            str(prefix),
            "--seed",
            str(seed),
            "--redo",
        ]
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
        if proc.returncode != 0 or not raw_tree_path.exists():
            logger.warning("IQ-TREE2 failed (%s); falling back to BioPython NJ", proc.stdout[-400:])
            method_used = "biopython_nj_fallback"
        else:
            iq_log = Path(f"{prefix}.iqtree")
            if iq_log.exists():
                for line in iq_log.read_text(encoding="utf-8", errors="replace").splitlines():
                    if line.startswith("Best-fit model"):
                        model_selected = line.split(":", 1)[1].strip()
                        break
    else:
        method_used = "biopython_nj_fallback"

    phylo_mod = cast(Any, Phylo)
    if method_used == "biopython_nj_fallback":
        from Bio import AlignIO

        aln = cast(Any, AlignIO).read(str(aligned_faa), "fasta")
        calc = cast(Any, DistanceCalculator)("identity")
        dm = calc.get_distance(aln)
        tree_nj = cast(Any, DistanceTreeConstructor)().nj(dm)
        phylo_mod.write(tree_nj, str(raw_tree_path), "newick")

    tree = phylo_mod.read(str(raw_tree_path), "newick")
    term_names = {t.name for t in tree.get_terminals() if t.name}
    present_outgroups = [og for og in outgroup_ids if og in term_names]
    rooting_mode = "outgroup_monophyletic_or_first"
    if present_outgroups:
        try:
            tree.root_with_outgroup(*present_outgroups)
            rooting_mode = f"outgroup:{','.join(present_outgroups)}"
        except Exception:
            tree.root_at_midpoint()
            rooting_mode = "midpoint_fallback"
    else:
        tree.root_at_midpoint()
        rooting_mode = "midpoint"

    out_nwk.parent.mkdir(parents=True, exist_ok=True)
    phylo_mod.write(tree, str(out_nwk), "newick")
    return {
        "method": method_used,
        "best_fit_model": model_selected,
        "rooting": rooting_mode,
        "treefile_path": str(out_nwk),
    }


def assign_clades_and_cluster_permutation_test(
    tree_nwk: Path,
    cohort_meta_df: pd.DataFrame,
    collapsed_map_df: pd.DataFrame | None = None,
    n_permutations: int = 10000,
    seed: int = 20250531,
) -> dict[str, Any]:
    """Partition cohort tree tips into objective patristic clades and permute cluster group labels."""
    if cohort_meta_df.empty or not tree_nwk.exists():
        return {"status": "insufficient_data", "exploratory": True}

    tree = cast(Any, Phylo).read(str(tree_nwk), "newick")
    term_set = {t.name for t in tree.get_terminals() if t.name}

    # Map every cohort seq_id to its tip name in the tree (representative if collapsed)
    seq_to_tip: dict[str, str] = {}
    if collapsed_map_df is not None and not collapsed_map_df.empty:
        for _, r in collapsed_map_df.iterrows():
            rep = str(r["rep_seq_id"])
            for member in str(r["member_seq_ids"]).split(";"):
                if rep in term_set:
                    seq_to_tip[member] = rep
    for sid in cohort_meta_df["seq_id"].astype(str):
        if sid not in seq_to_tip and sid in term_set:
            seq_to_tip[sid] = sid

    unique_tips = sorted(set(seq_to_tip.values()))
    if len(unique_tips) < 3:
        return {
            "status": "too_few_unique_tips",
            "n_unique_cohort_tips": len(unique_tips),
            "exploratory": True,
        }

    # Compute patristic distance matrix ONLY using tree geometry (zero group labels read!)
    m = len(unique_tips)
    dist_mat = np.zeros((m, m), dtype=float)
    for i in range(m):
        for j in range(i + 1, m):
            d = float(tree.distance(unique_tips[i], unique_tips[j]))
            dist_mat[i, j] = d
            dist_mat[j, i] = d

    if float(np.max(dist_mat)) <= 0.0:
        return {"status": "zero_patristic_variance", "exploratory": True}

    z_link = linkage(squareform(dist_mat, checks=False), method="average")
    best_k = 2
    best_sil = -2.0
    for k_cand in (2, 3, 4):
        if k_cand >= m:
            continue
        labels_c = fcluster(z_link, k_cand, criterion="maxclust")
        if len(set(labels_c)) < 2 or len(set(labels_c)) >= m:
            continue
        sil = float(silhouette_score(dist_mat, labels_c, metric="precomputed"))
        if sil > best_sil:
            best_sil = sil
            best_k = k_cand

    tip_labels = fcluster(z_link, best_k, criterion="maxclust")
    tip_to_clade = {unique_tips[i]: f"Clade_{int(tip_labels[i])}" for i in range(m)}

    df_w = cohort_meta_df.copy()
    df_w["tree_tip_id"] = df_w["seq_id"].astype(str).map(seq_to_tip)
    df_w["clade"] = df_w["tree_tip_id"].map(tip_to_clade)
    df_w = df_w.dropna(subset=["clade"]).copy()

    # Collapse to plasmid-cluster unit (`mob_primary_cluster_id`) to eliminate outbreak clone pseudoreplication
    cluster_rows: list[dict[str, Any]] = []
    for clus_id, grp_df in df_w.groupby("mob_primary_cluster_id", sort=True):
        # Majority/deterministic clade and group per cluster
        vc_c = grp_df["clade"].value_counts()
        clade_call = sorted(vc_c.index.tolist(), key=lambda c: (-int(vc_c[c]), str(c)))[0]
        g_counts = grp_df["isolation_group"].value_counts()
        grp_call = (
            "Mixed"
            if len(g_counts) > 1 and (int(g_counts.iloc[0]) == int(g_counts.iloc[1]))
            else sorted(g_counts.index.tolist(), key=lambda g: (-int(g_counts[g]), str(g)))[0]
        )
        cluster_rows.append(
            {
                "mob_primary_cluster_id": str(clus_id),
                "clade": clade_call,
                "cluster_group": grp_call,
                "n_sequences": len(grp_df),
            }
        )

    clus_df = pd.DataFrame(cluster_rows)
    # Exclude pure "Mixed" ties only for 2-group permutation, logging counts cleanly
    pure_clus = clus_df[
        clus_df["cluster_group"].isin(["Group_A_Polluted_Aquatic_Wastewater", "Group_B_Baseline"])
    ].copy()
    if (
        len(pure_clus) < 4
        or pure_clus["clade"].nunique() < 2
        or pure_clus["cluster_group"].nunique() < 2
    ):
        return {
            "status": "insufficient_clusters_or_groups",
            "n_unique_clusters": len(clus_df),
            "exploratory": True,
            "tip_to_clade": tip_to_clade,
        }

    clade_arr = pure_clus["clade"].to_numpy()
    grp_arr = (pure_clus["cluster_group"] == "Group_A_Polluted_Aquatic_Wastewater").to_numpy(
        dtype=int
    )
    clades_uniq = sorted(set(clade_arr.tolist()))

    def _chi2_stat(g_vec: NDArray[np.int_]) -> float:
        tot = len(g_vec)
        tot_a = float(g_vec.sum())
        tot_b = float(tot - tot_a)
        if tot_a == 0 or tot_b == 0:
            return 0.0
        stat = 0.0
        for cl in clades_uniq:
            mask = clade_arr == cl
            nc = float(mask.sum())
            oa = float(g_vec[mask].sum())
            ob = nc - oa
            ea = nc * (tot_a / tot)
            eb = nc * (tot_b / tot)
            if ea > 0:
                stat += (oa - ea) ** 2 / ea
            if eb > 0:
                stat += (ob - eb) ** 2 / eb
        return stat

    obs_chi2 = _chi2_stat(grp_arr)
    rng = np.random.default_rng(np.random.PCG64(seed))
    k_ext = 0
    for _ in range(n_permutations):
        perm_g = rng.permutation(grp_arr)
        if _chi2_stat(perm_g) >= obs_chi2 - 1e-12:
            k_ext += 1
    p_perm = float((k_ext + 1) / (n_permutations + 1))

    ct = pd.crosstab(pure_clus["clade"], pure_clus["cluster_group"]).to_dict()
    return {
        "status": "ok",
        "exploratory": True,
        "unit_of_analysis": "unique_mob_primary_cluster_id",
        "n_sequences_total": len(df_w),
        "n_unique_clusters_total": len(clus_df),
        "n_clusters_in_permutation_test": len(pure_clus),
        "n_mixed_tie_clusters_excluded": len(clus_df) - len(pure_clus),
        "n_clades": best_k,
        "patristic_silhouette": round(best_sil, 4),
        "observed_chi2": round(obs_chi2, 4),
        "n_permutations": n_permutations,
        "permutation_pvalue": p_perm,
        "cluster_crosstab": ct,
        "tip_to_clade": tip_to_clade,
        "cluster_assignments": clus_df.to_dict(orient="records"),
    }


def make_synthetic_alignment_helper(records: Sequence[AlignedRecord]) -> str:
    """Serialize aligned records to FASTA string cleanly (helpful for testing/IO)."""
    buf = StringIO()
    for r in records:
        buf.write(f">{r.seq_id}\n{r.seq}\n")
    return buf.getvalue()
