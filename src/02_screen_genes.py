"""Phase 2: Screen complete circular plasmids for MRGs, ARGs, and intI1 via DIAMOND."""

from __future__ import annotations

import argparse
import json
import logging
import subprocess
import sys
from pathlib import Path
from typing import Any, cast

import pandas as pd
import pyrodigal
from Bio import SeqIO

from amrlib.config import (
    collect_tool_versions,
    load_config,
    resolve_path,
    resolve_tool,
    sha256_file,
    update_run_metadata,
    utc_now_iso,
)
from amrlib.homology import (
    circular_arc_overlap_bp,
    compute_cohens_kappa,
    deduplicate_circular_loci,
    deduplicate_locus_hits,
    parse_diamond_blastx_circular,
    parse_tabular_hits,
    run_diamond_resumable_batches,
)
from amrlib.references import prepare_all_references

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(name)s: %(message)s",
)
logger = logging.getLogger("02_screen_genes")


def _run_diamond(args: list[str]) -> None:
    proc = subprocess.run(
        args,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
        encoding="utf-8",
        errors="replace",
        check=False,
    )
    if proc.returncode != 0:
        raise RuntimeError(
            f"DIAMOND command failed ({proc.returncode}): {' '.join(args)}\n{proc.stdout}"
        )


def _build_circular_padded_fna(
    df_selected: pd.DataFrame,
    out_fna: Path,
    pad_bp: int = 5000,
) -> dict[str, int]:
    """Concatenate plasmid .fna sequences with origin-wrap padding for circular blastx."""
    out_fna.parent.mkdir(parents=True, exist_ok=True)
    plasmid_lengths: dict[str, int] = {}

    with out_fna.open("w", encoding="utf-8", newline="\n") as out_h:
        for _, row in df_selected.iterrows():
            acc = str(row["plasmid_accession"])
            fna_path = resolve_path(str(row["fna_path"]))
            rec = next(cast(Any, SeqIO).parse(str(fna_path), "fasta"))
            seq_str = str(rec.seq).strip().upper()
            length_bp = len(seq_str)
            plasmid_lengths[acc] = length_bp
            tail_len = min(length_bp, pad_bp)
            padded = seq_str + seq_str[:tail_len]
            out_h.write(f">{acc}\n{padded}\n")
    return plasmid_lengths


def _build_combined_faa(df_selected: pd.DataFrame, out_faa: Path) -> Path:
    """Concatenate annotated CDS .faa sequences across all selected plasmids."""
    out_faa.parent.mkdir(parents=True, exist_ok=True)
    with out_faa.open("w", encoding="utf-8", newline="\n") as out_h:
        for _, row in df_selected.iterrows():
            faa_path = resolve_path(str(row["faa_path"]))
            out_h.write(faa_path.read_text(encoding="utf-8"))
    return out_faa


def _extract_gbk_cds_features(
    df_selected: pd.DataFrame,
) -> dict[str, list[dict[str, Any]]]:
    """Extract all CDS/pseudo feature intervals per plasmid from cached GenBank files."""
    per_plasmid: dict[str, list[dict[str, Any]]] = {}
    for _, row in df_selected.iterrows():
        acc = str(row["plasmid_accession"])
        gbk_path = resolve_path(str(row["gbk_path"]))
        rec = next(cast(Any, SeqIO).parse(str(gbk_path), "genbank"))
        if rec.seq is None:
            continue
        length_bp = len(rec.seq)
        feats: list[dict[str, Any]] = []
        for idx, feat in enumerate(rec.features, start=1):
            if feat.type != "CDS" or feat.location is None:
                continue
            parts = list(feat.location.parts)
            is_pseudo = ("pseudo" in feat.qualifiers) or ("pseudogene" in feat.qualifiers)
            locus_tag = str(
                (
                    feat.qualifiers.get("locus_tag")
                    or feat.qualifiers.get("protein_id")
                    or [f"CDS_{idx}"]
                )[0]
            )
            has_end_l = any(int(p.end) == length_bp for p in parts)
            has_start_0 = any(int(p.start) == 0 for p in parts)
            if len(parts) >= 2 and has_end_l and has_start_0:
                tail = [
                    p for p in parts if int(p.end) == length_bp or int(p.start) > int(parts[0].end)
                ]
                head = [p for p in parts if int(p.start) == 0]
                s_bp = min(int(p.start) for p in tail) if tail else int(parts[0].start)
                e_bp = max(int(p.end) for p in head) if head else int(parts[-1].end)
                spans = True
            else:
                s_bp = min(int(p.start) for p in parts)
                e_bp = max(int(p.end) for p in parts)
                spans = False
            cds_len = sum(int(p.end) - int(p.start) for p in parts)
            feats.append(
                {
                    "start_bp": s_bp,
                    "end_bp": e_bp,
                    "spans_origin": spans,
                    "cds_len_bp": max(1, cds_len),
                    "is_pseudo": is_pseudo,
                    "locus_tag": locus_tag,
                }
            )
        per_plasmid[acc] = feats
    return per_plasmid


def _annotate_blastx_hits(
    hits_df: pd.DataFrame,
    df_selected: pd.DataFrame,
    gbk_features: dict[str, list[dict[str, Any]]],
    truncated_cov_thresh: float = 90.0,
) -> pd.DataFrame:
    """Attach plasmid metadata, ref gene tags, CDS match qcov, and locus flags."""
    meta_cols = [
        "plasmid_accession",
        "plasmid_length_bp",
        "isolation_group",
        "country",
        "region",
        "host_taxon",
        "host_family",
        "gene_class",
        "gene_symbol",
        "metal_or_drug_class",
        "ref_id",
        "start_bp",
        "end_bp",
        "midpoint_bp",
        "strand",
        "pident",
        "qcov",
        "scov",
        "evalue",
        "bitscore",
        "spans_origin",
        "is_pseudogene",
        "is_truncated",
        "locus_flag",
        "matched_locus_tag",
    ]
    if hits_df.empty:
        return pd.DataFrame(columns=meta_cols)

    meta_map = df_selected.set_index("plasmid_accession").to_dict(orient="index")
    out_rows: list[dict[str, Any]] = []

    for _, h in hits_df.iterrows():
        acc = str(h["plasmid_accession"])
        length_bp = int(h["plasmid_length_bp"])
        s = int(h["start_bp"])
        e = int(h["end_bp"])
        sp = bool(h["spans_origin"])
        hlen = max(1, int(h["hit_length_bp"]))
        scov = float(h["scov"])

        ref_tokens = str(h["sseqid"]).split("|")
        gene_class = ref_tokens[0] if len(ref_tokens) >= 1 else "UNKNOWN"
        ref_id = ref_tokens[1] if len(ref_tokens) >= 2 else str(h["sseqid"])
        gene_symbol = ref_tokens[2] if len(ref_tokens) >= 3 else str(h["sseqid"])
        cls_detail = ref_tokens[3] if len(ref_tokens) >= 4 else "UNKNOWN"

        best_ov = 0
        best_feat: dict[str, Any] | None = None
        for feat in gbk_features.get(acc, []):
            ov = circular_arc_overlap_bp(
                s,
                e,
                sp,
                int(feat["start_bp"]),
                int(feat["end_bp"]),
                bool(feat["spans_origin"]),
                length_bp,
            )
            if ov > best_ov:
                best_ov = ov
                best_feat = feat

        has_cds_match = best_feat is not None and (best_ov / float(hlen)) >= 0.30
        is_pseudo = (
            bool(best_feat["is_pseudo"]) if (has_cds_match and best_feat is not None) else False
        )
        is_trunc = scov < truncated_cov_thresh
        matched_locus = (
            str(best_feat["locus_tag"]) if (has_cds_match and best_feat is not None) else ""
        )

        if has_cds_match and best_feat is not None:
            qcov = round(min(100.0, (best_ov / float(best_feat["cds_len_bp"])) * 100.0), 2)
        else:
            # Unannotated/intergenic blastx locus: report subject-aligned coverage proxy
            qcov = round(scov, 2)

        flags: list[str] = []
        if is_pseudo:
            flags.append("pseudogene")
        if sp:
            flags.append("origin_spanning")
        if is_trunc:
            flags.append("truncated")
        if not flags:
            flags.append("annotated_cds" if has_cds_match else "unannotated_locus")
        elif not has_cds_match:
            flags.append("unannotated_locus")

        pmeta = meta_map[acc]
        out_rows.append(
            {
                "plasmid_accession": acc,
                "plasmid_length_bp": length_bp,
                "isolation_group": str(pmeta["isolation_group"]),
                "country": str(pmeta["country"]),
                "region": str(pmeta["region"]),
                "host_taxon": str(pmeta["host_taxon"]),
                "host_family": str(pmeta["host_family"]),
                "gene_class": gene_class,
                "gene_symbol": gene_symbol,
                "metal_or_drug_class": cls_detail,
                "ref_id": ref_id,
                "start_bp": s,
                "end_bp": e,
                "midpoint_bp": float(h["midpoint_bp"]),
                "strand": str(h["strand"]),
                "pident": float(h["pident"]),
                "qcov": qcov,
                "scov": scov,
                "evalue": float(h["evalue"]),
                "bitscore": float(h["bitscore"]),
                "spans_origin": sp,
                "is_pseudogene": is_pseudo,
                "is_truncated": is_trunc,
                "locus_flag": ";".join(flags),
                "matched_locus_tag": matched_locus,
            }
        )

    return pd.DataFrame(out_rows, columns=meta_cols)


def _run_tn21_sanity_check(
    diamond_exe: Path,
    ref_dir: Path,
    combined_dmnd: Path,
    identity_min: float,
    cov_min: float,
    evalue_max: float,
) -> dict[str, Any]:
    """Verify DIAMOND blastx recovers canonical intI1, qacEdelta1, sul1, and merA on Tn21 (AF071413.3)."""
    tn21_fna = ref_dir / "inti1_gbk" / "AF071413.3.fna"
    out_tsv = ref_dir / "tn21_sanity_blastx.tsv"
    _run_diamond(
        [
            str(diamond_exe),
            "blastx",
            "--db",
            str(combined_dmnd),
            "--query",
            str(tn21_fna),
            "--out",
            str(out_tsv),
            "--very-sensitive",
            "--range-culling",
            "-F",
            "15",
            "--id",
            str(identity_min),
            "--subject-cover",
            str(cov_min),
            "--evalue",
            str(evalue_max),
            "--max-target-seqs",
            "25",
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
    )
    tn21_rec = next(cast(Any, SeqIO).parse(str(tn21_fna), "fasta"))
    if tn21_rec.seq is None:
        raise ValueError("Empty Tn21 sanity sequence")
    tn21_len = len(tn21_rec.seq)
    parsed = parse_diamond_blastx_circular(
        out_tsv,
        {"AF071413.3": tn21_len},
        identity_min_pct=identity_min,
        cov_min_pct=cov_min,
        evalue_max=evalue_max,
    )
    dedup = deduplicate_circular_loci(parsed)
    genes = [s.split("|")[2] if "|" in s else s for s in dedup["sseqid"].tolist()]
    expected_markers = {"intI1", "qacEdelta1", "sul1", "merA"}
    recovered = sorted(expected_markers & set(genes))
    if set(recovered) != expected_markers:
        raise RuntimeError(
            f"Tn21 positive-control sanity check failed: expected {sorted(expected_markers)}, got {genes}"
        )
    return {
        "control_accession": "AF071413.3",
        "total_hits_dedup": len(dedup),
        "recovered_canonical_genes": recovered,
        "all_genes": genes,
    }


def _compute_plsdb_concordance(
    df_selected: pd.DataFrame,
    hits_df: pd.DataFrame,
    plsdb_amr_path: Path,
    catalog_path: Path,
) -> dict[str, Any]:
    """Compute same-catalog Cohen's kappa comparing our DIAMOND blastx screen to PLSDB amr.tsv."""
    amr = pd.read_csv(plsdb_amr_path, sep="\t", low_memory=False)
    sel_accs = df_selected["plasmid_accession"].tolist()
    sel_set = set(sel_accs)
    amr_sub = amr[
        (amr["NUCCORE_ACC"].isin(sel_set)) & (amr["analysis_software_name"] == "amrfinderplus")
    ].copy()

    cat = pd.read_csv(catalog_path, sep="\t", low_memory=False)
    arg_fams = set(
        cat.loc[(cat["type"] == "AMR") & (cat["subtype"] == "AMR"), "gene_family"]
        .dropna()
        .astype(str)
        .str.lower()
    ) | set(
        cat.loc[(cat["type"] == "AMR") & (cat["subtype"] == "AMR"), "allele"]
        .dropna()
        .astype(str)
        .str.lower()
    )
    qac_fams = set(
        cat.loc[
            (cat["type"] == "STRESS")
            & (cat["subtype"] == "BIOCIDE")
            & (cat["gene_family"].fillna("").str.lower().str.startswith("qac")),
            "gene_family",
        ]
        .dropna()
        .astype(str)
        .str.lower()
    ) | {"qacedelta1", "qace"}
    metal_classes = {
        "ARSENIC",
        "CADMIUM",
        "CHROMATE",
        "COPPER",
        "COPPER/NICKEL",
        "COPPER/SILVER",
        "GOLD",
        "LEAD",
        "MERCURY",
        "NICKEL",
        "SILVER",
        "TELLURIUM",
        "ZINC",
    }

    def _classify_plsdb_row(r: pd.Series) -> str:
        dc = str(r.get("drug_class") or "").strip().upper()
        sym = str(r.get("gene_symbol") or "").strip().lower()
        sym2 = str(r.get("gene_symbol2") or "").strip().lower()
        if dc in metal_classes or any(
            m in dc
            for m in (
                "MERCURY",
                "ARSENIC",
                "COPPER",
                "SILVER",
                "TELLURIUM",
                "CADMIUM",
                "NICKEL",
                "CHROMATE",
            )
        ):
            return "MRG"
        if dc == "QUATERNARY AMMONIUM" or sym in qac_fams or sym2 in qac_fams:
            return "ARG"
        if sym in arg_fams or sym2 in arg_fams:
            return "ARG"
        if dc and dc != "NAN" and dc not in {"HEAT", "ACID"}:
            return "ARG"
        return "OTHER_STRESS_OR_VIR"

    amr_sub["mapped_class"] = amr_sub.apply(_classify_plsdb_row, axis=1)

    results: dict[str, Any] = {
        "label": "ARG: same-catalog (AMRFinderPlus DB 2026-10-29.1 vs PLSDB AMRFinderPlus v3.12.8 / DB 2024-01-31.1, version mismatch); MRG: cross-catalog (BacMet2 vs PLSDB AMRFinderPlus metal DB 2024-01-31.1)",
        "arg_concordance_type": "same-catalog concordance (DB version mismatch: 2026-10-29.1 vs 2024-01-31.1)",
        "mrg_concordance_type": "cross-catalog concordance (BacMet2_EXP vs AMRFinderPlus metal DB 2024-01-31.1)",
        "plsdb_amrfinder_cutoffs": "identity >= 95%, coverage >= 90%",
        "per_class_primary_80_70": {},
        "per_class_matched_cutoff_95_90": {},
    }

    for gcls in ("ARG", "MRG"):
        plsdb_pos = set(amr_sub.loc[amr_sub["mapped_class"] == gcls, "NUCCORE_ACC"].astype(str))
        ours_pos = set(hits_df.loc[hits_df["gene_class"] == gcls, "plasmid_accession"].astype(str))
        y_p = [acc in plsdb_pos for acc in sel_accs]
        y_o = [acc in ours_pos for acc in sel_accs]
        results["per_class_primary_80_70"][gcls] = compute_cohens_kappa(y_p, y_o)

        strict_hits = hits_df[
            (hits_df["gene_class"] == gcls)
            & (hits_df["pident"] >= 95.0)
            & (hits_df["scov"] >= 90.0)
        ]
        ours_strict = set(strict_hits["plasmid_accession"].astype(str))
        y_s = [acc in ours_strict for acc in sel_accs]
        results["per_class_matched_cutoff_95_90"][gcls] = compute_cohens_kappa(y_p, y_s)

    return results


def _run_pyrodigal_zero_cds_supplementary(
    excl_integrity_csv: Path,
    gbk_dir: Path,
    diamond_exe: Path,
    combined_dmnd: Path,
    out_dir: Path,
    identity_min: float,
    cov_min: float,
    evalue_max: float,
) -> dict[str, Any]:
    """Re-annotate excluded 0-CDS records with pyrodigal (strictly supplementary, kept out of main cohort)."""
    out_csv = out_dir / "supplementary_zero_cds_hits.csv"
    cols = [
        "plasmid_accession",
        "isolation_group",
        "host_family",
        "length_bp",
        "predicted_orf_id",
        "gene_class",
        "gene_symbol",
        "metal_or_drug_class",
        "ref_id",
        "pident",
        "qcov",
        "scov",
        "evalue",
        "bitscore",
        "annotation_source",
    ]
    if not excl_integrity_csv.exists():
        pd.DataFrame(columns=cols).to_csv(out_csv, index=False)
        return {"n_zero_cds_plasmids": 0, "n_predicted_orfs": 0, "n_hits": 0}

    excl = pd.read_csv(excl_integrity_csv)
    if excl.empty:
        pd.DataFrame(columns=cols).to_csv(out_csv, index=False)
        return {"n_zero_cds_plasmids": 0, "n_predicted_orfs": 0, "n_hits": 0}

    orf_finder = pyrodigal.GeneFinder(meta=True)
    pred_faa = out_dir / "zero_cds_pyrodigal_predicted.faa"
    total_orfs = 0
    meta_by_acc = excl.set_index("plasmid_accession").to_dict(orient="index")

    with pred_faa.open("w", encoding="utf-8", newline="\n") as faa_h:
        for _, row in excl.iterrows():
            acc = str(row["plasmid_accession"])
            gbk_path = gbk_dir / f"{acc}.gbk"
            if not gbk_path.exists():
                continue
            rec = next(cast(Any, SeqIO).parse(str(gbk_path), "genbank"))
            seq_str = str(rec.seq).upper()
            genes = orf_finder.find_genes(seq_str)
            for idx, g in enumerate(genes, start=1):
                aa = g.translate(include_stop=False)
                if len(aa) < 10:
                    continue
                total_orfs += 1
                orf_id = f"{acc}|pyrodigal_orf_{idx:04d}|{g.begin}..{g.end}|strand={g.strand}"
                faa_h.write(f">{orf_id}\n{aa}\n")

    raw_tsv = out_dir / "zero_cds_pyrodigal_blastp.tsv"
    if total_orfs == 0:
        pd.DataFrame(columns=cols).to_csv(out_csv, index=False)
        return {"n_zero_cds_plasmids": len(excl), "n_predicted_orfs": 0, "n_hits": 0}

    _run_diamond(
        [
            str(diamond_exe),
            "blastp",
            "--db",
            str(combined_dmnd),
            "--query",
            str(pred_faa),
            "--out",
            str(raw_tsv),
            "--very-sensitive",
            "--id",
            str(identity_min),
            "--query-cover",
            str(cov_min),
            "--evalue",
            str(evalue_max),
            "--max-target-seqs",
            "25",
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
        ]
    )
    parsed = parse_tabular_hits(
        raw_tsv, identity_min_pct=identity_min, qcov_min_pct=cov_min, evalue_max=evalue_max
    )
    dedup = deduplicate_locus_hits(parsed, locus_col="qseqid")
    out_rows: list[dict[str, Any]] = []
    for _, h in dedup.iterrows():
        qtoks = str(h["qseqid"]).split("|")
        acc = qtoks[0]
        rtoks = str(h["sseqid"]).split("|")
        pinfo = meta_by_acc.get(acc, {})
        out_rows.append(
            {
                "plasmid_accession": acc,
                "isolation_group": str(pinfo.get("isolation_group", "")),
                "host_family": str(pinfo.get("host_family", "")),
                "length_bp": int(pinfo.get("length_bp", 0)),
                "predicted_orf_id": str(h["qseqid"]),
                "gene_class": rtoks[0] if len(rtoks) >= 1 else "",
                "gene_symbol": rtoks[2] if len(rtoks) >= 3 else "",
                "metal_or_drug_class": rtoks[3] if len(rtoks) >= 4 else "",
                "ref_id": rtoks[1] if len(rtoks) >= 2 else "",
                "pident": float(h["pident"]),
                "qcov": float(h["qcov"]),
                "scov": float(h["scov"]),
                "evalue": float(h["evalue"]),
                "bitscore": float(h["bitscore"]),
                "annotation_source": "predicted",
            }
        )
    df_supp = pd.DataFrame(out_rows, columns=cols)
    df_supp.to_csv(out_csv, index=False)
    return {
        "n_zero_cds_plasmids": len(excl),
        "n_predicted_orfs": total_orfs,
        "n_hits": len(df_supp),
        "n_plasmids_with_hits": (
            int(df_supp["plasmid_accession"].nunique()) if not df_supp.empty else 0
        ),
        "output_csv": str(out_csv),
    }


def run_phase2_screening(config_path: Path) -> dict[str, Any]:
    """Execute Phase 2 reference preparation, DIAMOND blastx/blastp screening, and concordance checks."""
    cfg = load_config(config_path)
    scr_cfg = cfg["screening"]
    paths_cfg = cfg["paths"]

    meta_dir = resolve_path(paths_cfg["data_metadata"])
    ref_dir = resolve_path(paths_cfg["data_ref"])
    raw_gbk_dir = resolve_path(paths_cfg["data_raw_gbk"])
    raw_plsdb_dir = resolve_path(paths_cfg["data_raw_plsdb"])
    results_dir = resolve_path(paths_cfg["results"])
    results_dir.mkdir(parents=True, exist_ok=True)
    ref_dir.mkdir(parents=True, exist_ok=True)

    diamond_exe = resolve_tool("diamond", cfg)
    if diamond_exe is None:
        raise RuntimeError("DIAMOND executable not found. Install DIAMOND v2.2.9 before Phase 2.")

    df_selected = pd.read_csv(meta_dir / "plasmids_selected.csv")
    if df_selected.empty:
        empty_df = pd.DataFrame(
            columns=[
                "plasmid_accession",
                "plasmid_length_bp",
                "isolation_group",
                "country",
                "region",
                "host_taxon",
                "host_family",
                "gene_class",
                "gene_symbol",
                "metal_or_drug_class",
                "ref_id",
                "start_bp",
                "end_bp",
                "midpoint_bp",
                "strand",
                "pident",
                "qcov",
                "scov",
                "evalue",
                "bitscore",
                "spans_origin",
                "is_pseudogene",
                "is_truncated",
                "locus_flag",
                "matched_locus_tag",
            ]
        )
        empty_df.to_csv(results_dir / "gene_hits.csv", index=False)
        logger.warning("Empty plasmids_selected.csv; wrote empty gene_hits.csv.")
        return {"status": "no_plasmids", "n_plasmids": 0, "n_hits": 0}

    logger.info(
        "Preparing and indexing BacMet2 (metal-only), AMRFinderPlus, intI1, and ISfinder..."
    )
    ref_meta = prepare_all_references(cfg, ref_dir, diamond_exe)
    combined_dmnd = ref_dir / "combined_mrg_arg_inti1.dmnd"

    id_min = float(scr_cfg["identity_min_pct"])
    cov_min = float(scr_cfg["qcov_min_pct"])
    eval_max = float(scr_cfg["evalue_max"])
    trunc_thresh = float(scr_cfg.get("truncated_cov_threshold_pct", 90.0))
    pad_bp = int(scr_cfg.get("circular_wrap_pad_bp", 5000))
    overlap_frac = float(scr_cfg.get("locus_overlap_dedup_frac", 0.50))
    threads = int(scr_cfg.get("diamond_threads", 4))

    logger.info("Running Tn21 (AF071413.3) positive-control sanity check...")
    sanity = _run_tn21_sanity_check(diamond_exe, ref_dir, combined_dmnd, id_min, cov_min, eval_max)
    logger.info("Tn21 sanity passed: recovered %s", sanity["recovered_canonical_genes"])

    # Primary screen: resumable DIAMOND blastx on circular-padded .fna
    padded_fna = resolve_path("data/raw/combined_plasmids_circular.fna")
    plasmid_lengths = _build_circular_padded_fna(df_selected, padded_fna, pad_bp=pad_bp)

    raw_blastx_tsv = results_dir / "diamond_blastx_raw_70_50.tsv"
    min_sens_id = min(float(x) for x in scr_cfg["sensitivity_identities_pct"])
    min_sens_cov = min(float(x) for x in scr_cfg["sensitivity_qcovs_pct"])
    sens_flag = str(scr_cfg.get("diamond_sensitivity", "--very-sensitive"))
    max_tseqs = int(scr_cfg.get("diamond_max_target_seqs", 25))
    fs_pen = int(scr_cfg.get("diamond_frameshift_penalty", 15))
    batch_sz = int(scr_cfg.get("diamond_batch_size", 25))

    blastx_args: list[str] = [
        sens_flag,
        *(
            ["--range-culling", "-F", str(fs_pen)]
            if scr_cfg.get("diamond_range_culling", True)
            else []
        ),
        "--threads",
        str(threads),
        "--id",
        str(min_sens_id),
        "--subject-cover",
        str(min_sens_cov),
        "--evalue",
        str(eval_max),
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
    logger.info(
        "Running resumable DIAMOND blastx across %d circular plasmids (batch_size=%d, sweep floor id>=%.1f%%, scov>=%.1f%%)...",
        len(df_selected),
        batch_sz,
        min_sens_id,
        min_sens_cov,
    )
    blastx_run_meta = run_diamond_resumable_batches(
        diamond_exe=diamond_exe,
        mode="blastx",
        db_dmnd=combined_dmnd,
        query_fasta=padded_fna,
        final_out_tsv=raw_blastx_tsv,
        batch_dir=results_dir / "tmp" / "blastx_batches",
        extra_args=blastx_args,
        batch_size=batch_sz,
    )

    parsed_bx = parse_diamond_blastx_circular(
        raw_blastx_tsv,
        plasmid_lengths=plasmid_lengths,
        identity_min_pct=id_min,
        cov_min_pct=cov_min,
        evalue_max=eval_max,
    )
    dedup_bx = deduplicate_circular_loci(parsed_bx, overlap_frac=overlap_frac)
    gbk_feats = _extract_gbk_cds_features(df_selected)
    gene_hits_df = _annotate_blastx_hits(
        dedup_bx,
        df_selected=df_selected,
        gbk_features=gbk_feats,
        truncated_cov_thresh=trunc_thresh,
    )
    gene_hits_path = results_dir / "gene_hits.csv"
    gene_hits_df.to_csv(gene_hits_path, index=False)
    logger.info(
        "Saved primary gene_hits.csv: %d hits across %d plasmids",
        len(gene_hits_df),
        gene_hits_df["plasmid_accession"].nunique() if not gene_hits_df.empty else 0,
    )

    # Sensitivity screen: resumable DIAMOND blastp on annotated CDS .faa
    combined_faa = resolve_path("data/raw/combined_plasmids_cds.faa")
    _build_combined_faa(df_selected, combined_faa)
    raw_blastp_tsv = results_dir / "diamond_blastp_raw_70_50.tsv"
    blastp_args = [
        sens_flag,
        "--threads",
        str(threads),
        "--id",
        str(min_sens_id),
        "--query-cover",
        str(min_sens_cov),
        "--evalue",
        str(eval_max),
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
    ]
    blastp_run_meta = run_diamond_resumable_batches(
        diamond_exe=diamond_exe,
        mode="blastp",
        db_dmnd=combined_dmnd,
        query_fasta=combined_faa,
        final_out_tsv=raw_blastp_tsv,
        batch_dir=results_dir / "tmp" / "blastp_batches",
        extra_args=blastp_args,
        batch_size=4000,
    )
    parsed_bp = parse_tabular_hits(
        raw_blastp_tsv,
        identity_min_pct=id_min,
        qcov_min_pct=cov_min,
        evalue_max=eval_max,
    )
    dedup_bp = deduplicate_locus_hits(parsed_bp, locus_col="qseqid")
    if not dedup_bp.empty:
        dedup_bp["plasmid_accession"] = dedup_bp["qseqid"].astype(str).str.split("|").str[0]
        dedup_bp["gene_class"] = dedup_bp["sseqid"].astype(str).str.split("|").str[0]
        dedup_bp["gene_symbol"] = dedup_bp["sseqid"].astype(str).str.split("|").str[2]
        dedup_bp["metal_or_drug_class"] = dedup_bp["sseqid"].astype(str).str.split("|").str[3]
    blastp_csv = results_dir / "gene_hits_blastp_cds.csv"
    dedup_bp.to_csv(blastp_csv, index=False)

    # Concordance vs PLSDB amr.tsv (same-catalog) + vs annotated CDS blastp
    concordance = _compute_plsdb_concordance(
        df_selected=df_selected,
        hits_df=gene_hits_df,
        plsdb_amr_path=raw_plsdb_dir / str(cfg["plsdb"]["files"]["amr_tsv"]["filename"]),
        catalog_path=ref_dir / "ReferenceGeneCatalog.txt",
    )
    sel_accs = df_selected["plasmid_accession"].tolist()
    bx_vs_bp: dict[str, Any] = {}
    for gcls in ("MRG", "ARG", "INTI1"):
        bx_pos = set(
            gene_hits_df.loc[gene_hits_df["gene_class"] == gcls, "plasmid_accession"].astype(str)
        )
        bp_pos = (
            set(dedup_bp.loc[dedup_bp["gene_class"] == gcls, "plasmid_accession"].astype(str))
            if not dedup_bp.empty
            else set()
        )
        bx_vs_bp[gcls] = compute_cohens_kappa(
            [a in bx_pos for a in sel_accs],
            [a in bp_pos for a in sel_accs],
        )

    # Supplementary pyrodigal re-annotation on excluded 0-CDS records
    supp_pyro = _run_pyrodigal_zero_cds_supplementary(
        excl_integrity_csv=meta_dir / "excluded_integrity.csv",
        gbk_dir=raw_gbk_dir,
        diamond_exe=diamond_exe,
        combined_dmnd=combined_dmnd,
        out_dir=results_dir,
        identity_min=id_min,
        cov_min=cov_min,
        evalue_max=eval_max,
    )

    tool_versions = collect_tool_versions(cfg)
    summary: dict[str, Any] = {
        "generated_utc": utc_now_iso(),
        "primary_screen": "DIAMOND blastx on circular-padded .fna",
        "sensitivity_screen": "DIAMOND blastp on GenBank-annotated CDS .faa",
        "thresholds": {"identity_min_pct": id_min, "cov_min_pct": cov_min, "evalue_max": eval_max},
        "tn21_sanity_check": sanity,
        "diamond_blastx_execution": {
            **blastx_run_meta,
            "rationale": (
                "Positive-control benchmarking on AF071413.3 + U12338.3 verified 22/22 identical loci "
                "vs exhaustive search while reducing 10-plasmid runtime 31x (242.6s -> 7.8s)."
            ),
        },
        "diamond_blastp_execution": blastp_run_meta,
        "references": ref_meta,
        "total_hits_blastx": len(gene_hits_df),
        "total_hits_blastp_cds": len(dedup_bp),
        "hits_by_locus_flag": (
            gene_hits_df["locus_flag"].value_counts().to_dict() if not gene_hits_df.empty else {}
        ),
        "concordance_vs_plsdb_amrfinder": concordance,
        "concordance_blastx_vs_blastp": bx_vs_bp,
        "supplementary_zero_cds_pyrodigal": supp_pyro,
    }
    (results_dir / "phase2_screen_summary.json").write_text(
        json.dumps(summary, indent=2) + "\n", encoding="utf-8"
    )
    update_run_metadata(
        results_dir / "run_metadata.json",
        section="phase2_screening",
        payload={
            "timestamp_utc": utc_now_iso(),
            "tools": tool_versions["cli_tools"],
            "diamond_blastx_command_template": blastx_run_meta["command_template"],
            "diamond_blastx_rationale": (
                "Selected via Tn21 (AF071413.3) + Tn1696 (U12338.3) positive controls and neutral runtime only: "
                "--very-sensitive --range-culling -F 15 --max-target-seqs 25 with default tantan masking."
            ),
            "diamond_blastp_command_template": blastp_run_meta["command_template"],
            "references": ref_meta,
            "tn21_sanity_check": sanity,
            "outputs": {
                "gene_hits_csv": str(gene_hits_path),
                "gene_hits_sha256": sha256_file(gene_hits_path),
                "gene_hits_blastp_cds_csv": str(blastp_csv),
                "gene_hits_blastp_cds_sha256": sha256_file(blastp_csv),
            },
        },
    )
    return summary


def main() -> None:
    """CLI entrypoint for Phase 2 resistance-gene screening."""
    parser = argparse.ArgumentParser(description="Screen plasmids for MRGs, ARGs, and intI1.")
    parser.add_argument(
        "--config",
        type=Path,
        default=Path("config/config.yaml"),
        help="Path to pipeline config.yaml",
    )
    args = parser.parse_args()
    summary = run_phase2_screening(args.config.resolve())
    sys.stdout.write(
        f"Phase 2 screening complete: {summary.get('total_hits_blastx', 0)} blastx hits "
        f"({summary.get('total_hits_blastp_cds', 0)} blastp CDS sensitivity hits).\n"
    )


if __name__ == "__main__":
    main()
