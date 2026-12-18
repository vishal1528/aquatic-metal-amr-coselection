"""Phase 2b: Annotate plasmid replicon, relaxase/mobility, IS/transposase, and class 1 integron context."""

from __future__ import annotations

import argparse
import json
import logging
import re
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
from amrlib.homology import (
    deduplicate_circular_loci,
    parse_diamond_blastx_circular,
    run_diamond_resumable_batches,
)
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
RELAXASE_PRODUCT_RE = re.compile(
    r"\brelaxase\b|relaxosome|\btrai\b|\bmob[a-z0-9]*\b|\bnikb\b|\bvird2\b",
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


def build_tn21_flag_breakdown(
    ctx_df: pd.DataFrame,
    hits_df: pd.DataFrame,
    tn21_mer_max_dist_kb: float = 25.0,
) -> pd.DataFrame:
    """Break down plasmids carrying the Tn21/Tn402-like heuristic flag by criterion and group."""
    cols = [
        "plasmid_accession",
        "isolation_group",
        "host_family",
        "length_bp",
        "integron_class1_structure",
        "min_dist_inti1_mer_kb",
        "mer_linked_le25kb",
        "complete_integron_plus_is",
        "flag_category",
    ]
    if ctx_df.empty:
        return pd.DataFrame(columns=cols)
    flagged = ctx_df[ctx_df["tn21_tn402_like_backbone"].astype(bool)].copy()
    if flagged.empty:
        return pd.DataFrame(columns=cols)

    out_rows: list[dict[str, Any]] = []
    for _, row in flagged.iterrows():
        acc = str(row["plasmid_accession"])
        length_bp = int(row["length_bp"])
        h_acc = hits_df[hits_df["plasmid_accession"] == acc]
        inti = h_acc[h_acc["gene_class"] == "INTI1"]
        mer = h_acc[
            (h_acc["gene_class"] == "MRG")
            & (h_acc["gene_symbol"].astype(str).str.lower().str.startswith("mer"))
        ]
        min_mer_d: float | None = None
        for _, ih in inti.iterrows():
            for _, mh in mer.iterrows():
                d_kb = circular_midpoint_distance_kb(
                    float(ih["midpoint_bp"]), float(mh["midpoint_bp"]), length_bp
                )
                min_mer_d = d_kb if min_mer_d is None else min(min_mer_d, d_kb)

        mer_linked = bool(min_mer_d is not None and min_mer_d <= tn21_mer_max_dist_kb)
        int_plus_is = bool(
            str(row["integron_class1_structure"]) == "complete_intI1_3cs"
            and (int(row["is_element_count_isfinder"]) > 0 or int(row["transposase_cds_count"]) > 0)
        )
        if mer_linked and int_plus_is:
            category = "both_mer_linked_and_complete_integron_is"
        elif mer_linked:
            category = "mer_linked_only"
        else:
            category = "complete_integron_plus_is_only"

        out_rows.append(
            {
                "plasmid_accession": acc,
                "isolation_group": str(row["isolation_group"]),
                "host_family": str(row["host_family"]),
                "length_bp": length_bp,
                "integron_class1_structure": str(row["integron_class1_structure"]),
                "min_dist_inti1_mer_kb": round(min_mer_d, 3) if min_mer_d is not None else None,
                "mer_linked_le25kb": mer_linked,
                "complete_integron_plus_is": int_plus_is,
                "flag_category": category,
            }
        )
    return pd.DataFrame(out_rows, columns=cols)


def _extract_gbk_synteny_features(
    df_selected: pd.DataFrame,
) -> tuple[dict[str, int], list[dict[str, Any]]]:
    """Count transposase CDS and extract relaxase/transposase coordinates from cached GenBank records.

    A CDS matching both ``RELAXASE_PRODUCT_RE`` and ``TRANSPOSASE_PRODUCT_RE`` is recorded under
    both feature classes in ``plasmid_synteny_features.csv`` so ``TRANSPOSASE`` counts remain
    consistent with ``transposase_cds_count`` without silently dropping dual-matching CDS.
    """
    counts: dict[str, int] = {}
    feat_rows: list[dict[str, Any]] = []
    for _, row in df_selected.iterrows():
        acc = str(row["plasmid_accession"])
        length_bp = int(row["length_bp"])
        gbk_path = resolve_path(str(row["gbk_path"]))
        rec = next(cast(Any, SeqIO).parse(str(gbk_path), "genbank"))
        n_tnp = 0
        for feat in rec.features:
            if feat.type != "CDS":
                continue
            prod = " ".join(feat.qualifiers.get("product", [])).strip()
            gene = " ".join(feat.qualifiers.get("gene", [])).strip()
            combined = f"{gene} {prod}".strip()
            is_relax = bool(RELAXASE_PRODUCT_RE.search(combined))
            is_tnp = bool(TRANSPOSASE_PRODUCT_RE.search(combined))
            if is_tnp:
                n_tnp += 1
            if not (is_relax or is_tnp):
                continue

            parts = list(getattr(feat.location, "parts", [feat.location]))
            starts = [int(p.start) for p in parts]
            ends = [int(p.end) for p in parts]
            spans_origin = len(parts) > 1 and (max(ends) - min(starts) > length_bp // 2)
            if spans_origin:
                start_bp = int(parts[0].start)
                end_bp = int(parts[-1].end)
                span_len = (length_bp - start_bp) + end_bp
                midpoint_bp = (start_bp + span_len / 2.0) % length_bp
            else:
                start_bp = min(starts)
                end_bp = max(ends)
                midpoint_bp = (start_bp + end_bp) / 2.0
            strand_val = "+" if getattr(feat.location, "strand", 1) != -1 else "-"
            label = gene if gene else prod[:36]
            for feat_cls, matched in (("RELAXASE", is_relax), ("TRANSPOSASE", is_tnp)):
                if not matched:
                    continue
                feat_rows.append(
                    {
                        "plasmid_accession": acc,
                        "plasmid_length_bp": length_bp,
                        "feature_class": feat_cls,
                        "feature_label": label,
                        "start_bp": start_bp,
                        "end_bp": end_bp,
                        "midpoint_bp": round(midpoint_bp, 1),
                        "strand": strand_val,
                        "spans_origin": spans_origin,
                        "source": "genbank_cds",
                    }
                )
        counts[acc] = n_tnp
    return counts, feat_rows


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

    is_run_meta: dict[str, Any] = {}
    if diamond_exe is not None and isfinder_dmnd.exists() and padded_fna.exists():
        is_method = "ISfinder_DIAMOND_blastx"
        is_tsv = results_dir / "diamond_isfinder_blastx.tsv"
        scr_cfg = cfg["screening"]
        sens_flag = str(scr_cfg.get("diamond_sensitivity", "--very-sensitive"))
        fs_pen = int(scr_cfg.get("diamond_frameshift_penalty", 15))
        max_tseqs = int(scr_cfg.get("diamond_max_target_seqs", 25))
        batch_sz = int(scr_cfg.get("diamond_batch_size", 25))
        is_args = [
            sens_flag,
            *(
                ["--range-culling", "-F", str(fs_pen)]
                if scr_cfg.get("diamond_range_culling", True)
                else []
            ),
            "--threads",
            str(int(scr_cfg.get("diamond_threads", 4))),
            "--id",
            str(float(ctx_cfg["is_identity_min_pct"])),
            "--subject-cover",
            str(float(ctx_cfg["is_cov_min_pct"])),
            "--evalue",
            str(float(ctx_cfg["is_evalue_max"])),
            "--max-target-seqs",
            str(max_tseqs),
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
        ]
        is_run_meta = run_diamond_resumable_batches(
            diamond_exe=diamond_exe,
            mode="blastx",
            db_dmnd=isfinder_dmnd,
            query_fasta=padded_fna,
            final_out_tsv=is_tsv,
            batch_dir=results_dir / "tmp" / "isfinder_batches",
            extra_args=is_args,
            batch_size=batch_sz,
        )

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
            is_parsed, overlap_frac=float(scr_cfg.get("locus_overlap_dedup_frac", 0.50))
        )

    tnp_counts, gbk_feat_rows = _extract_gbk_synteny_features(df_selected)
    synteny_rows: list[dict[str, Any]] = list(gbk_feat_rows)
    if not is_dedup.empty:
        len_lookup = dict(
            zip(df_selected["plasmid_accession"], df_selected["length_bp"], strict=True)
        )
        for _, is_r in is_dedup.iterrows():
            acc_i = str(is_r["plasmid_accession"])
            synteny_rows.append(
                {
                    "plasmid_accession": acc_i,
                    "plasmid_length_bp": int(len_lookup.get(acc_i, 0)),
                    "feature_class": "IS",
                    "feature_label": _parse_isfinder_family(str(is_r["sseqid"])),
                    "start_bp": int(is_r["start_bp"]),
                    "end_bp": int(is_r["end_bp"]),
                    "midpoint_bp": round(float(is_r["midpoint_bp"]), 1),
                    "strand": str(is_r["strand"]),
                    "spans_origin": bool(is_r["spans_origin"]),
                    "source": "isfinder_blastx",
                }
            )
    syn_path = results_dir / "plasmid_synteny_features.csv"
    syn_cols = [
        "plasmid_accession",
        "plasmid_length_bp",
        "feature_class",
        "feature_label",
        "start_bp",
        "end_bp",
        "midpoint_bp",
        "strand",
        "spans_origin",
        "source",
    ]
    pd.DataFrame(synteny_rows, columns=syn_cols).to_csv(syn_path, index=False)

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

    tn21_bd_df = build_tn21_flag_breakdown(
        ctx_df=ctx_df,
        hits_df=hits_df,
        tn21_mer_max_dist_kb=float(ctx_cfg["tn21_mer_max_dist_kb"]),
    )
    tn21_bd_path = results_dir / "tn21_flag_breakdown.csv"
    tn21_bd_df.to_csv(tn21_bd_path, index=False)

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
            "isfinder_command_template": is_run_meta.get("command_template", []),
            "outputs": {
                "plasmid_context_csv": str(ctx_path),
                "plasmid_context_sha256": sha256_file(ctx_path),
                "plasmid_synteny_features_csv": str(syn_path),
                "plasmid_synteny_features_sha256": sha256_file(syn_path),
                "tn21_flag_breakdown_csv": str(tn21_bd_path),
                "tn21_flag_breakdown_sha256": sha256_file(tn21_bd_path),
            },
        },
    )
    report_md = build_phase2_report(results_dir, ctx_df, hits_df)
    (results_dir / "phase2_report.md").write_text(report_md, encoding="utf-8")
    return summary


def build_phase2_report(
    results_dir: Path,
    ctx_df: pd.DataFrame,
    hits_df: pd.DataFrame,
) -> str:
    """Render concise descriptive Phase 2 report from results/ without running Phase 3 inference."""
    screen_sum_path = results_dir / "phase2_screen_summary.json"
    screen_sum: dict[str, Any] = (
        json.loads(screen_sum_path.read_text(encoding="utf-8")) if screen_sum_path.exists() else {}
    )
    group_map = {
        "Group_A_Polluted_Aquatic_Wastewater": "Wastewater-associated (Group A)",
        "Group_B_Baseline": "Baseline environmental (Group B)",
    }

    lines: list[str] = [
        "# Phase 2 Report: Resistance Gene Screening, Concordance, and Plasmid Mobility Context",
        "",
        f"- **Generated (UTC)**: {utc_now_iso()}",
        f"- **Primary screen**: {screen_sum.get('primary_screen', 'DIAMOND blastx')}",
        f"- **Sensitivity screen**: {screen_sum.get('sensitivity_screen', 'DIAMOND blastp')}",
        f"- **Total primary blastx hits**: {len(hits_df)} (blastp CDS sensitivity: {screen_sum.get('total_hits_blastp_cds', 0)})",
        "",
        "## 1. Plasmid-Level Carriage by Ecological Group (Descriptive Counts Only)",
        "",
        "| Group | n Plasmids | >=1 MRG | >=1 ARG | >=1 intI1 | Dual (MRG + ARG) | Triple (MRG + ARG + intI1) |",
        "|---|---:|---:|---:|---:|---:|---:|",
    ]
    if not ctx_df.empty:
        for grp_key, grp_df in ctx_df.groupby("isolation_group"):
            lbl = group_map.get(str(grp_key), str(grp_key))
            n_g = len(grp_df)
            n_mrg = int(grp_df["has_mrg"].sum())
            n_arg = int(grp_df["has_arg"].sum())
            n_int = int(grp_df["has_inti1"].sum())
            n_dual = int(grp_df["has_dual_mrg_arg"].sum())
            n_trip = int((grp_df["has_dual_mrg_arg"] & grp_df["has_inti1"]).sum())
            lines.append(
                f"| {lbl} | {n_g} | {n_mrg} ({100*n_mrg/n_g:.1f}%) | {n_arg} ({100*n_arg/n_g:.1f}%) | "
                f"{n_int} ({100*n_int/n_g:.1f}%) | {n_dual} ({100*n_dual/n_g:.1f}%) | {n_trip} ({100*n_trip/n_g:.1f}%) |"
            )
    lines.append("")

    if not hits_df.empty:
        lines.extend(["## 2. Hit Counts by Gene Class & Locus Flag", ""])
        lines.append("| Gene Class | Wastewater-associated Hits | Baseline Hits | Total Hits |")
        lines.append("|---|---:|---:|---:|")
        for gcls in sorted(hits_df["gene_class"].unique()):
            sub = hits_df[hits_df["gene_class"] == gcls]
            na = int((sub["isolation_group"] == "Group_A_Polluted_Aquatic_Wastewater").sum())
            nb = int((sub["isolation_group"] == "Group_B_Baseline").sum())
            lines.append(f"| {gcls} | {na} | {nb} | {len(sub)} |")
        lines.append("")

        lines.extend(["### Locus Annotation Flags", "", "| Locus Flag | Count |", "|---|---:|"])
        for flag, cnt in hits_df["locus_flag"].value_counts().items():
            lines.append(f"| {flag} | {int(cnt)} |")
        lines.append("")

        lines.extend(
            [
                "### Top Resistance Classes (Metal / Drug Class) by Group",
                "",
                "| Gene Class | Metal / Drug Class | Wastewater-associated | Baseline | Total |",
                "|---|---|---:|---:|---:|",
            ]
        )
        cls_tab = (
            hits_df.assign(
                grp_short=hits_df["isolation_group"].map(
                    lambda x: "Group_A" if x == "Group_A_Polluted_Aquatic_Wastewater" else "Group_B"
                )
            )
            .groupby(["gene_class", "metal_or_drug_class", "grp_short"])
            .size()
            .unstack(fill_value=0)
        )
        for col in ("Group_A", "Group_B"):
            if col not in cls_tab.columns:
                cls_tab[col] = 0
        cls_tab["Total"] = cls_tab["Group_A"] + cls_tab["Group_B"]
        for (gc, mdc), row in cls_tab.sort_values("Total", ascending=False).head(30).iterrows():
            lines.append(
                f"| {gc} | {mdc} | {int(row['Group_A'])} | {int(row['Group_B'])} | {int(row['Total'])} |"
            )
        lines.append("")

        lines.extend(
            [
                "### Top 25 Gene Symbols by Group",
                "",
                "| Gene Class | Gene Symbol | Wastewater-associated | Baseline | Total |",
                "|---|---|---:|---:|---:|",
            ]
        )
        sym_tab = (
            hits_df.assign(
                grp_short=hits_df["isolation_group"].map(
                    lambda x: "Group_A" if x == "Group_A_Polluted_Aquatic_Wastewater" else "Group_B"
                )
            )
            .groupby(["gene_class", "gene_symbol", "grp_short"])
            .size()
            .unstack(fill_value=0)
        )
        for col in ("Group_A", "Group_B"):
            if col not in sym_tab.columns:
                sym_tab[col] = 0
        sym_tab["Total"] = sym_tab["Group_A"] + sym_tab["Group_B"]
        for (gc, sym), row in sym_tab.sort_values("Total", ascending=False).head(25).iterrows():
            lines.append(
                f"| {gc} | {sym} | {int(row['Group_A'])} | {int(row['Group_B'])} | {int(row['Total'])} |"
            )
        lines.append("")

    # Concordance block
    conc = screen_sum.get("concordance_vs_plsdb_amrfinder", {})
    if conc:
        lines.extend(
            [
                "## 3. Concordance with PLSDB amr.tsv",
                "",
                f"- **Note**: {conc.get('label', 'ARG same-catalog / MRG cross-catalog concordance (DB version mismatch)')}",
                f"- **PLSDB AMRFinderPlus cutoffs**: {conc.get('plsdb_amrfinder_cutoffs', '')}",
                "",
                "| Comparison | Class | Concordance Scope | Both+ | Ours Only | PLSDB Only | Both- | Agreement | Cohen's kappa |",
                "|---|---|---|---:|---:|---:|---:|---:|---:|",
            ]
        )
        for mode_lbl, block in [
            ("Primary (80%/70%) vs PLSDB (95%/90%)", conc.get("per_class_primary_80_70", {})),
            (
                "Matched cutoff (95%/90%) vs PLSDB (95%/90%)",
                conc.get("per_class_matched_cutoff_95_90", {}),
            ),
        ]:
            for gcls, stats_d in block.items():
                scope = (
                    "Same-catalog (DB version mismatch)"
                    if gcls == "ARG"
                    else "Cross-catalog (BacMet2 vs AMRFinderPlus metal)"
                )
                lines.append(
                    f"| {mode_lbl} | {gcls} | {scope} | {stats_d['both_pos']} | {stats_d['b_only']} | "
                    f"{stats_d['a_only']} | {stats_d['both_neg']} | {stats_d['agreement']} | {stats_d['kappa']} |"
                )
        lines.append("")

    bx_bp = screen_sum.get("concordance_blastx_vs_blastp", {})
    if bx_bp:
        lines.extend(
            [
                "### Primary circular blastx vs. Annotated CDS blastp Sensitivity",
                "",
                "| Class | Both+ | blastx Only | blastp Only | Both- | Agreement | Cohen's kappa |",
                "|---|---:|---:|---:|---:|---:|---:|",
            ]
        )
        for gcls, stats_d in bx_bp.items():
            lines.append(
                f"| {gcls} | {stats_d['both_pos']} | {stats_d['a_only']} | "
                f"{stats_d['b_only']} | {stats_d['both_neg']} | {stats_d['agreement']} | {stats_d['kappa']} |"
            )
        lines.append("")

    # Mobility & Integron context summary
    if not ctx_df.empty:
        lines.extend(["## 4. Plasmid Mobility & Class 1 Integron Context", ""])
        lines.append("| Predicted Mobility | Wastewater-associated | Baseline |")
        lines.append("|---|---:|---:|")
        mob_tab = pd.crosstab(ctx_df["predicted_mobility"], ctx_df["isolation_group"])
        for mob, row in mob_tab.iterrows():
            na = int(row.get("Group_A_Polluted_Aquatic_Wastewater", 0))
            nb = int(row.get("Group_B_Baseline", 0))
            lines.append(f"| {mob} | {na} | {nb} |")
        lines.append("")

        lines.append("| Class 1 Integron Structure | Wastewater-associated | Baseline |")
        lines.append("|---|---:|---:|")
        int_tab = pd.crosstab(ctx_df["integron_class1_structure"], ctx_df["isolation_group"])
        for st, row in int_tab.iterrows():
            na = int(row.get("Group_A_Polluted_Aquatic_Wastewater", 0))
            nb = int(row.get("Group_B_Baseline", 0))
            lines.append(f"| {st} | {na} | {nb} |")
        lines.append("")
        lines.append(
            f"- **Tn21/Tn402-like backbones**: {int(ctx_df['tn21_tn402_like_backbone'].sum())} / {len(ctx_df)} plasmids"
        )
        lines.append(
            f"- **Plasmids with ISfinder hits (>=80% id, >=50% scov)**: {int((ctx_df['is_element_count_isfinder'] > 0).sum())} / {len(ctx_df)}"
        )
        lines.append("")

    supp = screen_sum.get("supplementary_zero_cds_pyrodigal", {})
    if supp:
        lines.extend(
            [
                "## 5. Supplementary Pyrodigal Check on Excluded 0-CDS Records (Kept OUT of Main Cohort)",
                "",
                f"- **Excluded 0-CDS plasmids checked**: {supp.get('n_zero_cds_plasmids', 0)}",
                f"- **Pyrodigal predicted ORFs**: {supp.get('n_predicted_orfs', 0)}",
                f"- **Resistance hits (`annotation_source='predicted'`)**: {supp.get('n_hits', 0)} across {supp.get('n_plasmids_with_hits', 0)} plasmids",
                "",
            ]
        )

    return "\n".join(lines)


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
