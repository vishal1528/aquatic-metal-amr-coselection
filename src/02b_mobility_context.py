"""Phase 2b: Annotate plasmid replicon, relaxase/mobility, IS/transposase, and class 1 integron context."""

from __future__ import annotations

import argparse
import json
import logging
import re
import subprocess
import sys
from pathlib import Path
from typing import Any, cast

import pandas as pd
from Bio import SeqIO

from amrlib.config import (
    load_config,
    resolve_path,
    resolve_tool,
    sha256_file,
    update_run_metadata,
    utc_now_iso,
)
from amrlib.homology import deduplicate_circular_loci, parse_diamond_blastx_circular
from amrlib.stats_utils import circular_midpoint_distance_kb

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(name)s: %(message)s",
)
logger = logging.getLogger("02b_mobility_context")

TRANSPOSASE_PRODUCT_RE = re.compile(
    r"transposase|insertion\s+element|\bis\d+\b|resolvase|recombinase|integrase|\btnpa\b|\btnpb\b|\bistb\b",
    re.IGNORECASE,
)


def _circular_in_arc(pos: float, start_bp: float, end_bp: float, length_bp: int) -> bool:
    """Check if circular midpoint `pos` lies inside forward arc from `start_bp` to `end_bp`."""
    p = pos % length_bp
    s = start_bp % length_bp
    e = end_bp % length_bp
    if s <= e:
        return s <= p <= e
    return p >= s or p <= e


def _parse_isfinder_family(sseqid: str) -> str:
    """Extract clean IS element / family label from ISfinder_IS.faa header."""
    # Example header: html.2020//IS-LL6 ~~~html.2020//IS-LL6_unknown_unknown_ORF~~~Transposase~~~
    part = sseqid.split("~~~")[0].strip()
    if "//" in part:
        part = part.split("//")[-1].strip()
    return part or sseqid


def _derive_integron_and_tn21(
    acc: str,
    length_bp: int,
    hits_acc: pd.DataFrame,
    has_transposase_or_is: bool,
    integron_max_span_kb: float,
    integron_3cs_max_gap_kb: float,
    tn21_mer_max_dist_kb: float,
) -> dict[str, Any]:
    """Derive class 1 integron structure and Tn21/Tn402-like backbone flags from circular coordinates."""
    if hits_acc.empty:
        return {
            "integron_class1_structure": "none",
            "integron_span_kb": None,
            "integron_cassette_args": "",
            "integron_cassette_count": 0,
            "min_dist_inti1_qacE_kb": None,
            "min_dist_inti1_sul1_kb": None,
            "tn21_tn402_like_backbone": False,
        }

    inti1_hits = hits_acc[hits_acc["gene_class"] == "INTI1"]
    qac_hits = hits_acc[hits_acc["gene_symbol"].astype(str).str.lower().str.startswith("qace")]
    sul1_hits = hits_acc[hits_acc["gene_symbol"].astype(str).str.lower() == "sul1"]
    mer_hits = hits_acc[
        (hits_acc["gene_class"] == "MRG")
        & (hits_acc["gene_symbol"].astype(str).str.lower().str.startswith("mer"))
    ]
    arg_hits = hits_acc[
        (hits_acc["gene_class"] == "ARG")
        & (~hits_acc["gene_symbol"].astype(str).str.lower().isin({"qacedelta1", "qace", "sul1"}))
    ]

    has_inti1 = not inti1_hits.empty
    has_qac = not qac_hits.empty
    has_sul1 = not sul1_hits.empty

    if not has_inti1:
        struct = "3cs_only_no_intI1" if (has_qac or has_sul1) else "none"
        return {
            "integron_class1_structure": struct,
            "integron_span_kb": None,
            "integron_cassette_args": "",
            "integron_cassette_count": 0,
            "min_dist_inti1_qacE_kb": None,
            "min_dist_inti1_sul1_kb": None,
            "tn21_tn402_like_backbone": False,
        }

    # Evaluate closest intI1 -> qacE/qacEdelta1 -> sul1 configuration
    best_qac_d: float | None = None
    best_sul_d: float | None = None
    best_span: float | None = None
    cassette_genes: list[str] = []

    for _, ih in inti1_hits.iterrows():
        i_mid = float(ih["midpoint_bp"])
        if has_qac:
            dists_q = [
                circular_midpoint_distance_kb(i_mid, float(q["midpoint_bp"]), length_bp)
                for _, q in qac_hits.iterrows()
            ]
            mq = min(dists_q)
            best_qac_d = mq if best_qac_d is None else min(best_qac_d, mq)
        if has_sul1:
            dists_s = [
                circular_midpoint_distance_kb(i_mid, float(s["midpoint_bp"]), length_bp)
                for _, s in sul1_hits.iterrows()
            ]
            ms = min(dists_s)
            best_sul_d = ms if best_sul_d is None else min(best_sul_d, ms)

    # Check complete class 1 integron: intI1 + qacE/qacEdelta1 + sul1 within integron_max_span_kb
    found_complete = False
    found_partial = False
    for _, ih in inti1_hits.iterrows():
        i_mid = float(ih["midpoint_bp"])
        for _, qh in qac_hits.iterrows():
            q_mid = float(qh["midpoint_bp"])
            d_iq = circular_midpoint_distance_kb(i_mid, q_mid, length_bp)
            if d_iq > integron_max_span_kb:
                continue
            for _, sh in sul1_hits.iterrows():
                s_mid = float(sh["midpoint_bp"])
                d_qs = circular_midpoint_distance_kb(q_mid, s_mid, length_bp)
                d_is = circular_midpoint_distance_kb(i_mid, s_mid, length_bp)
                if d_qs <= integron_3cs_max_gap_kb and d_is <= integron_max_span_kb:
                    found_complete = True
                    span_kb = round(max(d_iq, d_is), 3)
                    best_span = span_kb if best_span is None else min(best_span, span_kb)
                    # Collect cassette ARGs lying along the shorter arc between i_mid and s_mid
                    cw_dist = (s_mid - i_mid) % length_bp
                    arc_start, arc_end = (
                        (i_mid, s_mid) if cw_dist <= length_bp / 2.0 else (s_mid, i_mid)
                    )
                    for _, ah in arg_hits.iterrows():
                        if _circular_in_arc(
                            float(ah["midpoint_bp"]), arc_start, arc_end, length_bp
                        ):
                            cassette_genes.append(str(ah["gene_symbol"]))

        if not found_complete:
            for _, th in pd.concat([qac_hits, sul1_hits]).iterrows():
                d_it = circular_midpoint_distance_kb(i_mid, float(th["midpoint_bp"]), length_bp)
                if d_it <= integron_max_span_kb:
                    found_partial = True
                    best_span = (
                        round(d_it, 3) if best_span is None else min(best_span, round(d_it, 3))
                    )

    if found_complete:
        struct = "complete_intI1_3cs"
    elif found_partial:
        struct = "partial_intI1_sul1_or_qac"
    else:
        struct = "intI1_only"

    # Tn21 / Tn402-like backbone: intI1 co-localized with mer operon (<= tn21_mer_max_dist_kb)
    # OR intI1 + 3'-CS + transposase/IS on the same plasmid
    has_proximal_mer = False
    if not mer_hits.empty:
        for _, ih in inti1_hits.iterrows():
            for _, mh in mer_hits.iterrows():
                if (
                    circular_midpoint_distance_kb(
                        float(ih["midpoint_bp"]), float(mh["midpoint_bp"]), length_bp
                    )
                    <= tn21_mer_max_dist_kb
                ):
                    has_proximal_mer = True
                    break
            if has_proximal_mer:
                break

    tn21_like = bool(has_proximal_mer or (found_complete and has_transposase_or_is))
    unique_cassettes = sorted(set(cassette_genes))
    return {
        "integron_class1_structure": struct,
        "integron_span_kb": best_span,
        "integron_cassette_args": ";".join(unique_cassettes),
        "integron_cassette_count": len(unique_cassettes),
        "min_dist_inti1_qacE_kb": round(best_qac_d, 3) if best_qac_d is not None else None,
        "min_dist_inti1_sul1_kb": round(best_sul_d, 3) if best_sul_d is not None else None,
        "tn21_tn402_like_backbone": tn21_like,
    }


def _count_gbk_transposase_cds(df_selected: pd.DataFrame) -> dict[str, int]:
    """Count annotated transposase/IS/resolvase CDS per plasmid from cached GenBank records."""
    counts: dict[str, int] = {}
    for _, row in df_selected.iterrows():
        acc = str(row["plasmid_accession"])
        gbk_path = resolve_path(str(row["gbk_path"]))
        rec = next(cast(Any, SeqIO).parse(str(gbk_path), "genbank"))
        n = 0
        for feat in rec.features:
            if feat.type != "CDS":
                continue
            prod = " ".join(feat.qualifiers.get("product", [])).strip()
            gene = " ".join(feat.qualifiers.get("gene", [])).strip()
            if TRANSPOSASE_PRODUCT_RE.search(f"{gene} {prod}"):
                n += 1
        counts[acc] = n
    return counts


def run_phase2b_context(config_path: Path) -> dict[str, Any]:
    """Build per-plasmid mobility, replicon, IS/transposase, and class 1 integron context table."""
    cfg = load_config(config_path)
    ctx_cfg = cfg["context"]
    paths_cfg = cfg["paths"]

    meta_dir = resolve_path(paths_cfg["data_metadata"])
    plsdb_dir = resolve_path(paths_cfg["data_raw_plsdb"])
    ref_dir = resolve_path(paths_cfg["data_ref"])
    results_dir = resolve_path(paths_cfg["results"])

    df_selected = pd.read_csv(meta_dir / "plasmids_selected.csv")
    hits_df = pd.read_csv(results_dir / "gene_hits.csv")
    if df_selected.empty:
        pd.DataFrame().to_csv(results_dir / "plasmid_context.csv", index=False)
        return {"status": "no_plasmids", "n_plasmids": 0}

    sel_set = set(df_selected["plasmid_accession"].astype(str))

    # 1. PLSDB typing.csv (MOB-suite + pMLST) and plasmidfinder.csv
    typing_df = pd.read_csv(
        plsdb_dir / str(cfg["plsdb"]["files"]["typing"]["filename"]), low_memory=False
    )
    typing_sub = typing_df[typing_df["NUCCORE_ACC"].isin(sel_set)].drop_duplicates(
        subset=["NUCCORE_ACC"], keep="first"
    )
    typing_map = typing_sub.set_index("NUCCORE_ACC").to_dict(orient="index")

    pf_df = pd.read_csv(
        plsdb_dir / str(cfg["plsdb"]["files"]["plasmidfinder"]["filename"]), low_memory=False
    )
    pf_sub = pf_df[pf_df["NUCCORE_ACC"].isin(sel_set)].copy()
    pf_map: dict[str, str] = {}
    if not pf_sub.empty:
        for acc, grp in pf_sub.groupby("NUCCORE_ACC"):
            pf_map[str(acc)] = ";".join(sorted(grp["typing"].dropna().astype(str).unique()))

    # 2. ISfinder DIAMOND blastx across circular-padded .fna
    diamond_exe = resolve_tool("diamond", cfg)
    isfinder_dmnd = ref_dir / "ISfinder_IS.dmnd"
    padded_fna = resolve_path("data/raw/combined_plasmids_circular.fna")
    is_method = "transposase_keyword_fallback"
    is_dedup = pd.DataFrame()

    if diamond_exe is not None and isfinder_dmnd.exists() and padded_fna.exists():
        is_method = "ISfinder_DIAMOND_blastx"
        is_tsv = results_dir / "diamond_isfinder_blastx.tsv"
        proc = subprocess.run(
            [
                str(diamond_exe),
                "blastx",
                "--db",
                str(isfinder_dmnd),
                "--query",
                str(padded_fna),
                "--out",
                str(is_tsv),
                "--very-sensitive",
                "--masking",
                "0",
                "--threads",
                str(int(cfg["screening"].get("diamond_threads", 4))),
                "--id",
                str(float(ctx_cfg["is_identity_min_pct"])),
                "--subject-cover",
                str(float(ctx_cfg["is_cov_min_pct"])),
                "--evalue",
                str(float(ctx_cfg["is_evalue_max"])),
                "--max-target-seqs",
                "0",
                "--max-hsps",
                "0",
                "--outfmt",
                "6",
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
                "qframe",
                "qcovhsp",
                "scovhsp",
            ],
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
            encoding="utf-8",
            errors="replace",
            check=False,
        )
        if proc.returncode != 0:
            raise RuntimeError(f"ISfinder DIAMOND blastx failed: {proc.stdout}")

        plasmid_lengths = dict(
            zip(df_selected["plasmid_accession"], df_selected["length_bp"], strict=True)
        )
        is_parsed = parse_diamond_blastx_circular(
            is_tsv,
            plasmid_lengths=plasmid_lengths,
            identity_min_pct=float(ctx_cfg["is_identity_min_pct"]),
            cov_min_pct=float(ctx_cfg["is_cov_min_pct"]),
            evalue_max=float(ctx_cfg["is_evalue_max"]),
        )
        is_dedup = deduplicate_circular_loci(
            is_parsed, overlap_frac=float(cfg["screening"].get("locus_overlap_dedup_frac", 0.50))
        )

    tnp_counts = _count_gbk_transposase_cds(df_selected)

    # 3. Assemble per-plasmid context rows
    rows: list[dict[str, Any]] = []
    for _, prow in df_selected.iterrows():
        acc = str(prow["plasmid_accession"])
        length_bp = int(prow["length_bp"])
        tinfo = typing_map.get(acc, {})

        def _clean_val(key: str, default: str = "", info: dict[str, Any] = tinfo) -> str:
            val = info.get(key, default)
            if pd.isna(val):
                return default
            return str(val).strip()

        is_acc = (
            is_dedup[is_dedup["plasmid_accession"] == acc] if not is_dedup.empty else pd.DataFrame()
        )
        is_fams = (
            sorted({_parse_isfinder_family(str(x)) for x in is_acc["sseqid"].tolist()})
            if not is_acc.empty
            else []
        )
        tnp_cds_n = int(tnp_counts.get(acc, 0))
        has_mob_is = (len(is_acc) > 0) or (tnp_cds_n > 0)

        hits_acc = hits_df[hits_df["plasmid_accession"] == acc]
        mrg_hits = hits_acc[hits_acc["gene_class"] == "MRG"]
        arg_hits = hits_acc[hits_acc["gene_class"] == "ARG"]
        inti1_hits = hits_acc[hits_acc["gene_class"] == "INTI1"]

        integ = _derive_integron_and_tn21(
            acc=acc,
            length_bp=length_bp,
            hits_acc=hits_acc,
            has_transposase_or_is=has_mob_is,
            integron_max_span_kb=float(ctx_cfg["integron_max_span_kb"]),
            integron_3cs_max_gap_kb=float(ctx_cfg["integron_3cs_max_gap_kb"]),
            tn21_mer_max_dist_kb=float(ctx_cfg["tn21_mer_max_dist_kb"]),
        )

        rows.append(
            {
                "plasmid_accession": acc,
                "isolation_group": str(prow["isolation_group"]),
                "host_family": str(prow["host_family"]),
                "country": str(prow["country"]),
                "region": str(prow["region"]),
                "length_bp": length_bp,
                "size_bin": str(prow["size_bin"]),
                "year_bin": str(prow["year_bin"]),
                "rep_types_mobsuite": _clean_val("rep_type(s)", "untyped"),
                "replicons_plasmidfinder": pf_map.get(acc, "none"),
                "relaxase_type": _clean_val("relaxase_type(s)", "none"),
                "mpf_type": _clean_val("mpf_type", "none"),
                "orit_type": _clean_val("orit_type(s)", "none"),
                "predicted_mobility": _clean_val("predicted_mobility", "Unknown"),
                "mob_primary_cluster_id": _clean_val("primary_cluster_id", "unclustered"),
                "mob_secondary_cluster_id": _clean_val("secondary_cluster_id", "unclustered"),
                "pmlst_scheme": _clean_val("PMLST_scheme", ""),
                "pmlst_st": _clean_val("PMLST_sequence_type", ""),
                "is_element_count_isfinder": len(is_acc),
                "is_elements_isfinder": ";".join(is_fams),
                "transposase_cds_count": tnp_cds_n,
                "mrg_hit_count": len(mrg_hits),
                "arg_hit_count": len(arg_hits),
                "inti1_hit_count": len(inti1_hits),
                "has_mrg": bool(len(mrg_hits) > 0),
                "has_arg": bool(len(arg_hits) > 0),
                "has_inti1": bool(len(inti1_hits) > 0),
                "has_dual_mrg_arg": bool((len(mrg_hits) > 0) and (len(arg_hits) > 0)),
                **integ,
            }
        )

    ctx_df = pd.DataFrame(rows)
    ctx_path = results_dir / "plasmid_context.csv"
    ctx_df.to_csv(ctx_path, index=False)

    summary: dict[str, Any] = {
        "generated_utc": utc_now_iso(),
        "is_annotation_method": is_method,
        "n_plasmids": len(ctx_df),
        "mobility_counts_by_group": (
            ctx_df.groupby(["isolation_group", "predicted_mobility"]).size().to_dict()
            if not ctx_df.empty
            else {}
        ),
        "integron_structure_counts": ctx_df["integron_class1_structure"].value_counts().to_dict(),
        "tn21_tn402_like_count": int(ctx_df["tn21_tn402_like_backbone"].sum()),
        "plasmids_with_isfinder_hits": int((ctx_df["is_element_count_isfinder"] > 0).sum()),
    }
    # Convert tuple keys in groupby dict to string for JSON serialization
    summary["mobility_counts_by_group"] = {
        f"{k[0]}::{k[1]}": int(v) for k, v in summary["mobility_counts_by_group"].items()
    }
    (results_dir / "phase2b_context_summary.json").write_text(
        json.dumps(summary, indent=2) + "\n", encoding="utf-8"
    )
    update_run_metadata(
        results_dir / "run_metadata.json",
        section="phase2b_context",
        payload={
            "timestamp_utc": utc_now_iso(),
            "is_annotation_method": is_method,
            "outputs": {
                "plasmid_context_csv": str(ctx_path),
                "plasmid_context_sha256": sha256_file(ctx_path),
            },
        },
    )
    return summary


def main() -> None:
    """CLI entrypoint for Phase 2b plasmid mobility and integron context annotation."""
    parser = argparse.ArgumentParser(
        description="Annotate plasmid replicons, mobility, IS elements, and class 1 integrons."
    )
    parser.add_argument(
        "--config",
        type=Path,
        default=Path("config/config.yaml"),
        help="Path to pipeline config.yaml",
    )
    args = parser.parse_args()
    summary = run_phase2b_context(args.config.resolve())
    sys.stdout.write(
        f"Phase 2b context annotation complete: {summary.get('n_plasmids', 0)} plasmids, "
        f"Tn21/Tn402-like={summary.get('tn21_tn402_like_count', 0)}.\n"
    )


if __name__ == "__main__":
    main()
