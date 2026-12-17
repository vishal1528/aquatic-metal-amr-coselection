"""Phase 1: Fetch, filter, dereplicate, match, and verify complete circular plasmids."""

from __future__ import annotations

import argparse
import json
import logging
import os
import sys
import time
from pathlib import Path
from typing import Any, cast

import numpy as np
import pandas as pd
from Bio import Entrez

from amrlib.config import (
    collect_tool_versions,
    load_config,
    load_ontology,
    resolve_path,
    sha256_file,
    update_run_metadata,
    utc_now_iso,
)
from amrlib.derep import cluster_redundant_plasmids, compute_sourmash_redundant_pairs
from amrlib.genbank import process_cached_plasmid
from amrlib.matching import (
    assign_bins,
    build_balance_table,
    compute_min_detectable_or,
    matched_sample_groups,
)
from amrlib.metadata import (
    OntologyClassifier,
    build_isolation_audit,
    download_with_cache,
    extract_biosample_text_fields,
    normalize_country,
    parse_collection_year,
)

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(name)s: %(message)s",
)
logger = logging.getLogger("01_fetch_plasmids")


def _split_genbank_records(payload: str) -> list[str]:
    """Split a multi-record GenBank text response into individual record strings."""
    records: list[str] = []
    buf: list[str] = []
    for line in payload.splitlines(keepends=True):
        buf.append(line)
        if line.strip() == "//":
            rec_text = "".join(buf).lstrip()
            if rec_text.startswith("LOCUS"):
                records.append(rec_text)
            buf = []
    return records


def _extract_locus_version_from_gbk_text(rec_text: str) -> tuple[str | None, str | None]:
    """Extract VERSION (e.g. NZ_CP031107.1) and LOCUS name from raw GenBank text."""
    locus_acc: str | None = None
    version_acc: str | None = None
    for line in rec_text.splitlines():
        if line.startswith("LOCUS"):
            parts = line.split()
            if len(parts) >= 2:
                locus_acc = parts[1].strip()
        elif line.startswith("VERSION"):
            parts = line.split()
            if len(parts) >= 2:
                version_acc = parts[1].strip()
            break
    return version_acc, locus_acc


def fetch_genbank_batch(
    accessions: list[str],
    cache_dir: Path,
    entrez_cfg: dict[str, Any],
    batch_size: int = 10,
    force: bool = False,
) -> dict[str, Path]:
    """Fetch GenBank records via NCBI Entrez in batches with caching and exact verification."""
    cache_dir.mkdir(parents=True, exist_ok=True)
    entrez_any = cast(Any, Entrez)
    entrez_any.email = str(entrez_cfg["email"])
    entrez_any.tool = str(entrez_cfg["tool"])
    api_key = os.environ.get(str(entrez_cfg.get("api_key_env", "NCBI_API_KEY")), "").strip()
    if api_key:
        entrez_any.api_key = api_key
        rps = float(entrez_cfg.get("rate_limit_with_key_rps", 8.0))
    else:
        rps = float(entrez_cfg.get("rate_limit_no_key_rps", 2.5))

    min_interval = 1.0 / max(0.5, rps)
    max_retries = int(entrez_cfg.get("max_retries", 5))
    initial_backoff = float(entrez_cfg.get("initial_backoff_sec", 1.5))

    paths: dict[str, Path] = {}
    to_fetch: list[str] = []

    for acc in accessions:
        dest = cache_dir / f"{acc}.gbk"
        if dest.exists() and dest.stat().st_size > 0 and not force:
            head = dest.read_text(encoding="utf-8", errors="replace")[:150]
            if head.lstrip().startswith("LOCUS"):
                paths[acc] = dest
                continue
            dest.unlink(missing_ok=True)
        to_fetch.append(acc)

    logger.info(
        "Entrez cache: %d already cached, %d to fetch (batch_size=%d, rps=%.1f, api_key=%s)",
        len(paths),
        len(to_fetch),
        batch_size,
        rps,
        bool(api_key),
    )

    last_ts = 0.0

    def _rate_limit() -> None:
        nonlocal last_ts
        elapsed = time.monotonic() - last_ts
        if elapsed < min_interval:
            time.sleep(min_interval - elapsed)
        last_ts = time.monotonic()

    def _fetch_chunk(chunk: list[str]) -> list[str]:
        last_err: Exception | None = None
        for attempt in range(max_retries):
            _rate_limit()
            try:
                with cast(Any, Entrez).efetch(
                    db="nuccore",
                    id=",".join(chunk),
                    rettype="gbwithparts",
                    retmode="text",
                ) as handle:
                    raw_resp: str | bytes = handle.read()
                raw = (
                    raw_resp.decode("utf-8", errors="replace")
                    if isinstance(raw_resp, bytes)
                    else str(raw_resp)
                )
                recs = _split_genbank_records(raw)
                if not recs:
                    raise RuntimeError(
                        f"Empty GenBank payload from NCBI for chunk starting {chunk[0]}"
                    )
                return recs
            except Exception as exc:
                last_err = exc
                wait_s = initial_backoff * (2**attempt)
                logger.warning(
                    "Entrez batch (%d ids, first=%s) failed attempt %d/%d: %s; retrying in %.1fs",
                    len(chunk),
                    chunk[0],
                    attempt + 1,
                    max_retries,
                    exc,
                    wait_s,
                )
                time.sleep(wait_s)
        raise RuntimeError(
            f"NCBI Entrez download failed for accessions {chunk} after {max_retries} attempts: {last_err}"
        )

    for start in range(0, len(to_fetch), batch_size):
        chunk = to_fetch[start : start + batch_size]
        recs = _fetch_chunk(chunk)
        matched_in_chunk: dict[str, str] = {}
        chunk_bases = {acc.split(".")[0]: acc for acc in chunk}

        for rec_text in recs:
            ver_acc, locus_acc = _extract_locus_version_from_gbk_text(rec_text)
            matched_acc: str | None = None
            if ver_acc in chunk:
                matched_acc = ver_acc
            elif ver_acc and ver_acc.split(".")[0] in chunk_bases:
                matched_acc = chunk_bases[ver_acc.split(".")[0]]
            elif locus_acc and locus_acc.split(".")[0] in chunk_bases:
                matched_acc = chunk_bases[locus_acc.split(".")[0]]

            if matched_acc is not None:
                matched_in_chunk[matched_acc] = rec_text

        # Retry any missing record individually before raising
        missing = [acc for acc in chunk if acc not in matched_in_chunk]
        for miss_acc in missing:
            single_recs = _fetch_chunk([miss_acc])
            if len(single_recs) != 1:
                raise RuntimeError(f"NCBI Entrez did not return GenBank record for {miss_acc}")
            matched_in_chunk[miss_acc] = single_recs[0]

        for acc, rec_text in matched_in_chunk.items():
            dest = cache_dir / f"{acc}.gbk"
            tmp = dest.with_suffix(".gbk.part")
            tmp.write_text(rec_text, encoding="utf-8", newline="\n")
            tmp.replace(dest)
            paths[acc] = dest

        done = min(start + batch_size, len(to_fetch))
        if done % 50 == 0 or done == len(to_fetch):
            logger.info("Fetched %d / %d uncached GenBank records", done, len(to_fetch))

    return paths


def _load_plsdb_tables(
    cfg: dict[str, Any],
    plsdb_dir: Path,
    force_download: bool = False,
) -> tuple[dict[str, pd.DataFrame], list[tuple[str, str]], dict[str, Any]]:
    """Download/cache PLSDB 2024_05_31_v2 files, log SHA256s, and parse tables."""
    plsdb_cfg = cfg["plsdb"]
    file_records: dict[str, dict[str, Any]] = {}
    for key, spec in plsdb_cfg["files"].items():
        dest = plsdb_dir / str(spec["filename"])
        info = download_with_cache(
            url=str(spec["url"]),
            dest=dest,
            timeout_sec=180,
            force=force_download,
        )
        info["downloaded_utc"] = utc_now_iso()
        file_records[key] = info

    nuccore = pd.read_csv(plsdb_dir / plsdb_cfg["files"]["nuccore"]["filename"], low_memory=False)
    biosample = pd.read_csv(
        plsdb_dir / plsdb_cfg["files"]["biosample"]["filename"], low_memory=False
    )
    taxonomy = pd.read_csv(plsdb_dir / plsdb_cfg["files"]["taxonomy"]["filename"], low_memory=False)

    mash_path = plsdb_dir / plsdb_cfg["files"]["mash_sim"]["filename"]
    mash_edges: list[tuple[str, str]] = []
    with mash_path.open("r", encoding="utf-8") as handle:
        for line in handle:
            parts = line.rstrip("\r\n").split("\t")
            if len(parts) >= 2 and parts[0] and parts[1]:
                mash_edges.append((parts[0].strip(), parts[1].strip()))

    tables = {
        "nuccore": nuccore,
        "biosample": biosample,
        "taxonomy": taxonomy,
    }
    meta = {
        "release_version": plsdb_cfg["release_version"],
        "release_date": plsdb_cfg["release_date"],
        "portal_url": plsdb_cfg["portal_url"],
        "figshare_doi": plsdb_cfg["figshare_doi"],
        "files": file_records,
    }
    return tables, mash_edges, meta


def _format_count_table(series: pd.Series, title: str, max_rows: int = 25) -> list[str]:
    vc = series.fillna("Unknown").astype(str).value_counts()
    lines = [f"### {title}", "", "| Category | Count |", "|---|---:|"]
    for idx, (k, v) in enumerate(vc.items()):
        if idx >= max_rows:
            lines.append(f"| *(+{len(vc) - max_rows} more)* | {int(vc.iloc[max_rows:].sum())} |")
            break
        lines.append(f"| {k} | {int(v)} |")
    lines.append("")
    return lines


def build_phase1_report(
    summary: dict[str, Any],
    df_selected: pd.DataFrame,
    balance_df: pd.DataFrame,
    warnings_list: list[str],
) -> str:
    """Render concise Phase 1 report Markdown from verified result objects."""
    lines: list[str] = [
        "# Phase 1 Report: Plasmid Selection, Dereplication, and Covariate Balance",
        "",
        f"- **Generated (UTC)**: {summary['generated_utc']}",
        f"- **PLSDB Release**: {summary['plsdb_release_version']} (DOI: {summary['plsdb_figshare_doi']})",
        f"- **Random Seed**: {summary['random_seed']}",
        "",
        "## 1. Selection Funnel",
        "",
        "| Step | Remaining | Excluded | Reason |",
        "|---|---:|---:|---|",
    ]
    for step in summary["funnel"]:
        lines.append(
            f"| {step['step']} | {step['remaining']} | {step['excluded']} | {step['reason']} |"
        )
    lines.append("")

    lines.extend(
        [
            "## 2. Final Cohort Summary",
            "",
            f"- **Total selected & verified plasmids**: {summary['final_total']}",
            f"- **Group A (Polluted Aquatic / Wastewater)**: {summary['final_n_group_a']}",
            f"- **Group B (Baseline Environmental)**: {summary['final_n_group_b']}",
            f"- **Dereplicated clonal duplicates removed**: {summary['dereplication']['n_removed']} "
            f"(from {summary['dereplication']['n_input']} into {summary['dereplication']['n_clusters']} clusters; "
            f"max cluster size = {summary['dereplication']['max_cluster_size']})",
            f"- **Post-fetch sourmash check**: {summary['sourmash_postfetch_pairs_le_threshold']} pairs <= "
            f"{summary['sourmash_threshold']}",
            f"- **Total CDS proteins extracted**: {summary['cds_total_extracted']} "
            f"(pseudogenes skipped: {summary['pseudogenes_skipped']}; "
            f"origin-wrapping CDS: {summary['origin_wrapping_cds']})",
            "",
            "### Plasmid Length & CDS Distributions by Group",
            "",
            "| Group | n | Length Median bp (IQR) | CDS Median (IQR) |",
            "|---|---:|---|---|",
        ]
    )
    for grp, gstats in summary["group_distributions"].items():
        lines.append(
            f"| {grp} | {gstats['n']} | "
            f"{gstats['length_median_bp']:,.0f} ({gstats['length_q25_bp']:,.0f}-{gstats['length_q75_bp']:,.0f}) | "
            f"{gstats['cds_median']:.1f} ({gstats['cds_q25']:.1f}-{gstats['cds_q75']:.1f}) |"
        )
    lines.append("")

    if not df_selected.empty:
        lines.extend(_format_count_table(df_selected["host_family"], "Counts by Host Family"))
        lines.extend(_format_count_table(df_selected["region"], "Counts by Macro-Region"))
        lines.extend(_format_count_table(df_selected["country"], "Counts by Country", max_rows=30))
        lines.extend(
            _format_count_table(
                df_selected["isolation_group"] + " :: " + df_selected["ontology_category"],
                "Counts by Group & Isolation Ontology Category",
            )
        )
        lines.extend(
            _format_count_table(df_selected["year_bin"], "Counts by Collection/Record Year Bin")
        )

    lines.extend(["## 3. Covariate Balance (SMD After Matching)", ""])
    if not balance_df.empty:
        lines.append("| Covariate | Level | Group A | Group B | SMD | |SMD| |")
        lines.append("|---|---|---:|---:|---:|---:|")
        for _, row in balance_df.iterrows():
            lines.append(
                f"| {row['covariate']} | {row['level']} | {row['group_a_value']} | "
                f"{row['group_b_value']} | {row['smd']} | {row['abs_smd']} |"
            )
        lines.append("")

    lines.extend(["## 4. Achievable Statistical Power (80% Power, Two-Sided alpha=0.05)", ""])
    lines.append(
        "| Baseline Prevalence (p0) | Detectable Group A Prevalence (p1) | Min Detectable OR |"
    )
    lines.append("|---:|---:|---:|")
    for pwr in summary["power_analysis"]:
        lines.append(
            f"| {pwr['baseline_prevalence']:.2f} | {pwr['detectable_prevalence_group_a']} | {pwr['min_detectable_or']} |"
        )
    lines.append("")

    lines.extend(["## 5. Warnings & Representativeness Notes", ""])
    if warnings_list:
        for w in warnings_list:
            lines.append(f"- {w}")
    else:
        lines.append("- None.")
    lines.append("")
    return "\n".join(lines)


def run_phase1(
    config_path: Path,
    ontology_path: Path,
    force_download: bool = False,
) -> dict[str, Any]:
    """Execute full Phase 1 pipeline and write all metadata/result artifacts."""
    cfg = load_config(config_path)
    ontology = load_ontology(ontology_path)
    seed = int(cfg["project"]["random_seed"])

    paths_cfg = cfg["paths"]
    plsdb_dir = resolve_path(paths_cfg["data_raw_plsdb"])
    gbk_dir = resolve_path(paths_cfg["data_raw_gbk"])
    faa_dir = resolve_path(paths_cfg["data_raw_faa"])
    fna_dir = resolve_path(paths_cfg["data_raw_fna"])
    meta_dir = resolve_path(paths_cfg["data_metadata"])
    results_dir = resolve_path(paths_cfg["results"])

    for d in (plsdb_dir, gbk_dir, faa_dir, fna_dir, meta_dir, results_dir):
        d.mkdir(parents=True, exist_ok=True)

    logger.info("Collecting environment and tool versions...")
    tool_versions = collect_tool_versions(cfg)

    logger.info("Loading PLSDB release %s tables...", cfg["plsdb"]["release_version"])
    tables, mash_edges_raw, plsdb_meta = _load_plsdb_tables(
        cfg, plsdb_dir, force_download=force_download
    )

    nucc = tables["nuccore"].copy()
    bio = tables["biosample"].copy()
    tax = tables["taxonomy"].copy()

    funnel: list[dict[str, Any]] = []

    def _log_step(step_name: str, prev_n: int, curr_n: int, reason: str) -> int:
        funnel.append(
            {
                "step": step_name,
                "remaining": int(curr_n),
                "excluded": int(prev_n - curr_n),
                "reason": reason,
            }
        )
        logger.info("Funnel [%s]: remaining=%d (excluded=%d)", step_name, curr_n, prev_n - curr_n)
        return curr_n

    n_total = len(nucc)
    funnel.append(
        {
            "step": "0_raw_plsdb_nuccore",
            "remaining": int(n_total),
            "excluded": 0,
            "reason": f"Total records in PLSDB {cfg['plsdb']['release_version']} nuccore.csv",
        }
    )

    sel_cfg = cfg["selection"]
    excluded_statuses = {s.lower() for s in sel_cfg["excluded_statuses"]}

    # Step a1: Status & plasmid genome tag
    status_norm = nucc["STATUS"].fillna("").astype(str).str.strip().str.lower()
    genome_norm = nucc["NUCCORE_Genome"].fillna("").astype(str).str.strip().str.lower()
    is_valid_status = (~status_norm.isin(excluded_statuses)) & (genome_norm == "plasmid")
    excl_status = nucc[~is_valid_status].copy()
    excl_status["exclusion_reason"] = "Suppressed/withdrawn status or non-plasmid genome tag"
    excl_status[
        ["NUCCORE_ACC", "STATUS", "STATUS_note", "NUCCORE_Genome", "exclusion_reason"]
    ].to_csv(meta_dir / "excluded_status.csv", index=False)
    df = nucc[is_valid_status].copy()
    prev_n = _log_step(
        "1_active_plasmid_status",
        n_total,
        len(df),
        "Drop suppressed/withdrawn records and non-plasmid records",
    )

    # Step a2: Circular topology, complete sequence, valid length
    topo_norm = df["NUCCORE_Topology"].fillna("").astype(str).str.strip().str.lower()
    comp_norm = df["NUCCORE_Completeness"].fillna("").astype(str).str.strip().str.lower()
    len_num = pd.to_numeric(df["NUCCORE_Length"], errors="coerce").fillna(-1).astype(int)
    min_len = int(sel_cfg["min_length_bp"])
    max_len = int(sel_cfg["max_length_bp"])

    is_complete_circular = (
        (topo_norm == str(sel_cfg["required_topology"]).lower())
        & (comp_norm.str.contains(str(sel_cfg["required_completeness"]).lower(), na=False))
        & (len_num >= min_len)
        & (len_num <= max_len)
    )
    excl_comp = df[~is_complete_circular].copy()
    excl_comp["exclusion_reason"] = (
        f"Non-circular, incomplete/WGS, or length outside [{min_len}, {max_len}] bp"
    )
    excl_comp[
        [
            "NUCCORE_ACC",
            "NUCCORE_Topology",
            "NUCCORE_Completeness",
            "NUCCORE_Length",
            "exclusion_reason",
        ]
    ].to_csv(meta_dir / "excluded_incomplete.csv", index=False)
    df = df[is_complete_circular].copy()
    prev_n = _log_step(
        "2_complete_circular_length",
        prev_n,
        len(df),
        f"Require topology=circular, completeness=complete, length in [{min_len}, {max_len}] bp",
    )

    # Join BioSample and Taxonomy
    df["BIOSAMPLE_UID_key"] = pd.to_numeric(df["BIOSAMPLE_UID"], errors="coerce").astype("Int64")
    bio["BIOSAMPLE_UID_key"] = pd.to_numeric(bio["BIOSAMPLE_UID"], errors="coerce").astype("Int64")
    bio_prepped = extract_biosample_text_fields(bio)
    # Deduplicate bio_prepped on BIOSAMPLE_UID_key if any duplicates exist
    bio_prepped = bio_prepped.drop_duplicates(subset=["BIOSAMPLE_UID_key"], keep="first")

    df["TAXONOMY_UID_key"] = pd.to_numeric(df["TAXONOMY_UID"], errors="coerce").astype("Int64")
    tax["TAXONOMY_UID_key"] = pd.to_numeric(tax["TAXONOMY_UID"], errors="coerce").astype("Int64")
    tax_sub = tax[
        [
            "TAXONOMY_UID_key",
            "TAXONOMY_taxon_name",
            "TAXONOMY_family",
            "TAXONOMY_genus",
            "TAXONOMY_species",
        ]
    ].drop_duplicates(subset=["TAXONOMY_UID_key"], keep="first")

    df = df.merge(
        bio_prepped[
            [
                "BIOSAMPLE_UID_key",
                "BIOSAMPLE_ACC",
                "ECOSYSTEM_taxid",
                "isolation_text",
                "raw_location",
                "raw_collection_date",
            ]
        ],
        on="BIOSAMPLE_UID_key",
        how="left",
    ).merge(tax_sub, on="TAXONOMY_UID_key", how="left")

    # Step b: Explicit BioSample isolation source AND geographic country
    norm_geo = [normalize_country(x) for x in df["raw_location"].tolist()]
    df["country"] = [g[0] for g in norm_geo]
    df["country_iso3"] = [g[1] for g in norm_geo]
    df["region"] = [g[2] for g in norm_geo]
    df["isolation_text"] = df["isolation_text"].fillna("").astype(str).str.strip()

    has_meta = (
        df["BIOSAMPLE_UID_key"].notna()
        & (df["BIOSAMPLE_UID_key"] > 0)
        & (df["isolation_text"] != "")
        & df["country"].notna()
    )
    excl_meta = df[~has_meta].copy()
    excl_meta["exclusion_reason"] = (
        "Missing BioSample link, isolation_source/ecosystem, or valid country"
    )
    excl_meta[
        ["NUCCORE_ACC", "BIOSAMPLE_ACC", "isolation_text", "raw_location", "exclusion_reason"]
    ].to_csv(meta_dir / "excluded_missing_metadata.csv", index=False)
    df = df[has_meta].copy()
    prev_n = _log_step(
        "3_explicit_source_and_country",
        prev_n,
        len(df),
        "Require explicit BioSample isolation_source/ecosystem and pycountry-normalized country",
    )

    # Step c: Auditable ontology classification (Group A / Group B / Excluded)
    classifier = OntologyClassifier(ontology)
    classifications = [classifier.classify(txt) for txt in df["isolation_text"].tolist()]
    df["isolation_group"] = [c.group for c in classifications]
    df["ontology_category"] = [c.category for c in classifications]
    df["exclusion_reason"] = [c.reason for c in classifications]
    df["matched_pattern"] = [c.matched_pattern or "" for c in classifications]

    # Guard against human host taxid (9606) if missed by text patterns
    eco_taxid = pd.to_numeric(df["ECOSYSTEM_taxid"], errors="coerce").fillna(-1).astype(int)
    human_tax_mask = (eco_taxid == 9606) & (df["isolation_group"] != "Excluded")
    if human_tax_mask.any():
        df.loc[human_tax_mask, "isolation_group"] = "Excluded"
        df.loc[human_tax_mask, "ontology_category"] = "exclude_human_taxid"
        df.loc[human_tax_mask, "exclusion_reason"] = "PLSDB ECOSYSTEM_taxid == 9606 (Homo sapiens)"

    audit_df = build_isolation_audit(df)
    audit_df.to_csv(meta_dir / "isolation_audit.csv", index=False)

    excl_ambig = df[df["isolation_group"] == "Excluded"].copy()
    excl_ambig[
        [
            "NUCCORE_ACC",
            "BIOSAMPLE_ACC",
            "TAXONOMY_family",
            "country",
            "isolation_text",
            "ontology_category",
            "exclusion_reason",
            "matched_pattern",
        ]
    ].to_csv(meta_dir / "excluded_ambiguous.csv", index=False)

    grp_a_label = classifier.group_a_label
    grp_b_label = classifier.group_b_label
    df = df[df["isolation_group"].isin([grp_a_label, grp_b_label])].copy()
    prev_n = _log_step(
        "4_ontology_group_a_or_b",
        prev_n,
        len(df),
        f"Keep Group A ({grp_a_label}) or Group B ({grp_b_label}); exclude clinical/host/ambiguous",
    )

    # Step d: Target bacterial families (primary + justified fallback if matched/derep capacity < threshold)
    df["host_family"] = df["TAXONOMY_family"].fillna("Unknown").astype(str).str.strip()
    primary_fams = set(sel_cfg["primary_families"])
    fallback_fams = set(sel_cfg["fallback_families"])
    min_before_fb = int(sel_cfg["min_group_n_before_fallback"])

    df["plasmid_accession"] = df["NUCCORE_ACC"].astype(str).str.strip()
    df["length_bp"] = pd.to_numeric(df["NUCCORE_Length"], errors="coerce").astype(int)
    df["log10_length_bp"] = np.log10(df["length_bp"].clip(lower=1))
    df["gc_pct"] = pd.to_numeric(df["NUCCORE_GC"], errors="coerce") * 100.0
    df["raw_collection_date"] = (
        df["raw_collection_date"]
        .fillna("")
        .astype(str)
        .str.strip()
        .where(
            df["raw_collection_date"].fillna("").astype(str).str.strip() != "",
            df["NUCCORE_CreateDate"].fillna("").astype(str).str.strip(),
        )
    )
    df["collection_year"] = [parse_collection_year(d) for d in df["raw_collection_date"].tolist()]
    df["host_taxon"] = df["TAXONOMY_taxon_name"].fillna("Unknown").astype(str)
    df["biosample_accession"] = df["BIOSAMPLE_ACC"].fillna("").astype(str)

    mash_thresh = float(sel_cfg["dereplication"]["mash_distance_threshold"])
    match_cfg = sel_cfg["matching"]

    def _estimate_primary_matched_capacity(sub_df: pd.DataFrame) -> int:
        if sub_df.empty:
            return 0
        sub_clean = sub_df.drop_duplicates(subset=["plasmid_accession"]).copy()
        sub_ids = set(sub_clean["plasmid_accession"].tolist())
        sub_edges = [
            (a, b, mash_thresh) for a, b in mash_edges_raw if a in sub_ids and b in sub_ids
        ]
        dr = cluster_redundant_plasmids(
            df=sub_clean,
            id_col="plasmid_accession",
            edges=sub_edges,
            distance_threshold=mash_thresh,
        )
        kept = sub_clean[sub_clean["plasmid_accession"].isin(set(dr.kept_ids))].copy()
        kept["size_bin"] = assign_bins(
            kept["length_bp"],
            edges=match_cfg["size_bins_bp"],
            labels=match_cfg["size_bin_labels"],
        )
        kept["year_bin"] = assign_bins(
            pd.Series(kept["collection_year"], index=kept.index),
            edges=match_cfg["year_bins"],
            labels=match_cfg["year_bin_labels"],
        )
        _, info = matched_sample_groups(
            df=kept,
            group_col="isolation_group",
            group_a_label=grp_a_label,
            group_b_label=grp_b_label,
            target_per_group=int(match_cfg["target_per_group"]),
            seed=seed,
        )
        return int(str(info["achievable_matched_per_group"]))

    df_primary = df[df["host_family"].isin(primary_fams)].copy()
    prim_cap = _estimate_primary_matched_capacity(df_primary)

    warnings_list: list[str] = []
    used_fallback_families = False
    if prim_cap < min_before_fb:
        used_fallback_families = True
        allowed_fams = primary_fams | fallback_fams
        msg = (
            f"Primary families ({sorted(primary_fams)}) yielded achievable post-dereplication "
            f"matched capacity={prim_cap} per group (< min_group_n_before_fallback={min_before_fb}); "
            f"added pre-specified fallback families {sorted(fallback_fams)}."
        )
        logger.warning(msg)
        warnings_list.append(msg)
    else:
        allowed_fams = primary_fams

    excl_fam = df[~df["host_family"].isin(allowed_fams)].copy()
    excl_fam["exclusion_reason"] = "Host family outside pre-specified target families"
    excl_fam[
        [
            "NUCCORE_ACC",
            "TAXONOMY_taxon_name",
            "host_family",
            "isolation_group",
            "country",
            "exclusion_reason",
        ]
    ].to_csv(meta_dir / "excluded_nontarget_family.csv", index=False)

    df = df[df["host_family"].isin(allowed_fams)].copy()
    prev_n = _log_step(
        "5_target_host_families",
        prev_n,
        len(df),
        f"Restrict to target families {sorted(allowed_fams)} (fallback_used={used_fallback_families})",
    )

    # Drop any exact accession duplicates defensively
    df = df.drop_duplicates(subset=["plasmid_accession"], keep="first").reset_index(drop=True)

    # Step e-i: Dereplicate via PLSDB Mash + iterative sourmash verification + GenBank integrity
    candidate_ids = set(df["plasmid_accession"].tolist())
    filtered_edges: list[tuple[str, str, float]] = [
        (a, b, mash_thresh) for a, b in mash_edges_raw if a in candidate_ids and b in candidate_ids
    ]
    entrez_cfg = cfg["entrez"]
    sm_cfg = sel_cfg["dereplication"]
    min_cds = int(sel_cfg["min_cds_count"])
    invalid_integrity_rows: list[dict[str, Any]] = []
    invalid_accs: set[str] = set()
    sourmash_extra_edges: list[tuple[str, str, float]] = []
    df_final = pd.DataFrame()
    df_matched = pd.DataFrame()
    match_info: dict[str, object] = {}
    fna_seqs: dict[str, str] = {}
    sm_pairs: list[tuple[str, str, float]] = []
    derep_res = cluster_redundant_plasmids(
        df=df,
        id_col="plasmid_accession",
        edges=filtered_edges,
        distance_threshold=mash_thresh,
    )

    while True:
        all_edges = filtered_edges + sourmash_extra_edges
        derep_res = cluster_redundant_plasmids(
            df=df,
            id_col="plasmid_accession",
            edges=all_edges,
            distance_threshold=mash_thresh,
        )
        df_derep = (
            df[df["plasmid_accession"].isin(set(derep_res.kept_ids))].copy().reset_index(drop=True)
        )
        df_derep["mash_cluster_size"] = (
            df_derep["plasmid_accession"].map(derep_res.cluster_sizes).fillna(1).astype(int)
        )
        df_derep["size_bin"] = assign_bins(
            df_derep["length_bp"],
            edges=match_cfg["size_bins_bp"],
            labels=match_cfg["size_bin_labels"],
        )
        df_derep["year_bin"] = assign_bins(
            pd.Series(df_derep["collection_year"], index=df_derep.index),
            edges=match_cfg["year_bins"],
            labels=match_cfg["year_bin_labels"],
        )

        eligible_df = (
            df_derep[~df_derep["plasmid_accession"].isin(invalid_accs)]
            .copy()
            .reset_index(drop=True)
        )
        df_matched, match_info = matched_sample_groups(
            df=eligible_df,
            group_col="isolation_group",
            group_a_label=grp_a_label,
            group_b_label=grp_b_label,
            family_col="host_family",
            size_bin_col="size_bin",
            year_bin_col="year_bin",
            country_col="country",
            south_asia_countries=match_cfg["south_asia_countries"],
            include_south_asia_priority=bool(match_cfg["include_south_asia_priority"]),
            target_per_group=int(match_cfg["target_per_group"]),
            seed=seed,
        )
        selected_accs = df_matched["plasmid_accession"].tolist()
        if not selected_accs:
            break

        gbk_paths = fetch_genbank_batch(
            accessions=selected_accs,
            cache_dir=gbk_dir,
            entrez_cfg=entrez_cfg,
            batch_size=10,
            force=False,
        )

        parse_rows: list[dict[str, Any]] = []
        fna_seqs = {}
        newly_invalid: list[str] = []

        for _, row in df_matched.iterrows():
            acc = str(row["plasmid_accession"])
            exp_len = int(row["length_bp"])
            gbk_path = gbk_paths[acc]
            try:
                ps = process_cached_plasmid(
                    gbk_path=gbk_path,
                    accession=acc,
                    faa_dir=faa_dir,
                    fna_dir=fna_dir,
                    expected_length_bp=exp_len,
                    min_cds_count=min_cds,
                )
            except ValueError as exc:
                logger.warning("Excluding %s on integrity check: %s", acc, exc)
                invalid_integrity_rows.append(
                    {
                        "plasmid_accession": acc,
                        "isolation_group": row["isolation_group"],
                        "host_family": row["host_family"],
                        "length_bp": exp_len,
                        "reason": str(exc),
                    }
                )
                newly_invalid.append(acc)
                continue

            fna_lines = Path(ps.fna_path).read_text(encoding="utf-8").splitlines()[1:]
            fna_seqs[acc] = "".join(fna_lines)
            gbk_year = parse_collection_year(ps.gbk_collection_date)
            parse_rows.append(
                {
                    "plasmid_accession": acc,
                    "gbk_path": ps.gbk_path,
                    "faa_path": ps.faa_path,
                    "fna_path": ps.fna_path,
                    "gbk_sha256": ps.gbk_sha256,
                    "faa_sha256": sha256_file(Path(ps.faa_path)),
                    "fna_sha256": sha256_file(Path(ps.fna_path)),
                    "gbk_topology": ps.topology,
                    "cds_total_features": ps.cds_total_features,
                    "cds_extracted": ps.cds_extracted,
                    "pseudogenes_skipped": ps.pseudogenes_skipped,
                    "origin_wrapping_cds": ps.origin_wrapping_cds,
                    "gbk_collection_date": ps.gbk_collection_date,
                    "gbk_collection_year": gbk_year,
                }
            )

        if newly_invalid:
            invalid_accs.update(newly_invalid)
            continue

        sm_pairs = compute_sourmash_redundant_pairs(
            sequences=fna_seqs,
            ksize=int(sm_cfg["sourmash_ksize"]),
            scaled=int(sm_cfg["sourmash_scaled"]),
            mash_distance_threshold=float(sm_cfg["mash_distance_threshold"]),
        )
        new_sm = [
            (a, b, d)
            for a, b, d in sm_pairs
            if (a, b, d) not in sourmash_extra_edges and (b, a, d) not in sourmash_extra_edges
        ]
        if new_sm:
            logger.info(
                "Detected %d residual clonal pair(s) via sourmash (<= %s); folding into dereplication.",
                len(new_sm),
                sm_cfg["mash_distance_threshold"],
            )
            sourmash_extra_edges.extend(new_sm)
            continue

        df_parse = pd.DataFrame(parse_rows)
        df_final = df_matched.merge(df_parse, on="plasmid_accession", how="inner")
        # Prefer explicit GenBank /collection_date year when present, retaining NUCCORE_CreateDate fallback
        gbk_yr_series = pd.to_numeric(df_final["gbk_collection_year"], errors="coerce")
        df_final["collection_year"] = gbk_yr_series.where(
            gbk_yr_series.notna(), pd.to_numeric(df_final["collection_year"], errors="coerce")
        )
        df_final["year_bin"] = assign_bins(
            df_final["collection_year"],
            edges=match_cfg["year_bins"],
            labels=match_cfg["year_bin_labels"],
        )
        break

    derep_res.dropped_df.to_csv(meta_dir / "excluded_dereplicated.csv", index=False)
    prev_n = _log_step(
        "6_dereplicated_mash_sourmash",
        prev_n,
        derep_res.n_clusters,
        f"Dereplicate clonal clusters via PLSDB Mash + sourmash verification (dist <= {mash_thresh}); "
        f"removed {derep_res.n_removed} duplicates (including {len(sourmash_extra_edges)} sourmash edges)",
    )

    excl_int_df = (
        pd.DataFrame(invalid_integrity_rows)
        if invalid_integrity_rows
        else pd.DataFrame(
            columns=["plasmid_accession", "isolation_group", "host_family", "length_bp", "reason"]
        )
    )
    excl_int_df.to_csv(meta_dir / "excluded_integrity.csv", index=False)

    if len(df_final) < 2 * int(match_cfg["min_per_group_preferred"]):
        warnings_list.append(
            f"Final matched cohort has {len(df_final)} plasmids "
            f"(< preferred 2*{match_cfg['min_per_group_preferred']}); retained exact achievable matched pairs without padding."
        )
    if invalid_integrity_rows:
        warnings_list.append(
            f"Excluded {len(invalid_integrity_rows)} GenBank record(s) lacking valid CDS or failing length integrity (logged in excluded_integrity.csv) and rematched remaining pool."
        )

    prev_n = _log_step(
        "7_covariate_matched_sampling",
        prev_n,
        len(df_matched) + len(invalid_integrity_rows),
        f"Balanced matching on (host_family, size_bin) + year priority (seed={seed}); "
        f"achievable_per_group={match_info.get('achievable_matched_per_group', 0)}",
    )
    assert df_final["plasmid_accession"].is_unique, "Duplicate accessions in final cohort!"
    prev_n = _log_step(
        "8_genbank_fetched_verified",
        prev_n,
        len(df_final),
        f"NCBI Entrez .gbk download, SHA256, length match, and >=1 CDS checks passed "
        f"(excluded {len(invalid_integrity_rows)} integrity failures)",
    )

    # Save final selected cohort table
    output_cols = [
        "plasmid_accession",
        "biosample_accession",
        "isolation_group",
        "ontology_category",
        "isolation_text",
        "raw_location",
        "country",
        "country_iso3",
        "region",
        "host_taxon",
        "host_family",
        "length_bp",
        "log10_length_bp",
        "gc_pct",
        "size_bin",
        "collection_year",
        "year_bin",
        "mash_cluster_size",
        "gbk_topology",
        "cds_total_features",
        "cds_extracted",
        "pseudogenes_skipped",
        "origin_wrapping_cds",
        "gbk_sha256",
        "faa_sha256",
        "fna_sha256",
        "gbk_path",
        "faa_path",
        "fna_path",
    ]
    df_final[output_cols].to_csv(meta_dir / "plasmids_selected.csv", index=False)

    # Balance table & SMD check
    balance_df = build_balance_table(
        df_selected=df_final,
        group_col="isolation_group",
        group_a_label=grp_a_label,
        group_b_label=grp_b_label,
    )
    balance_df.to_csv(meta_dir / "balance_table.csv", index=False)
    balance_df.to_csv(results_dir / "balance_table.csv", index=False)

    max_smd_warn = float(match_cfg["max_smd_warning"])
    for _, brow in balance_df.iterrows():
        if float(brow["abs_smd"]) > max_smd_warn and brow["covariate"] in (
            "host_family",
            "size_bin",
            "log10_length_bp",
        ):
            warnings_list.append(
                f"Covariate imbalance note: {brow['covariate']} ({brow['level']}) has |SMD|={brow['abs_smd']} > {max_smd_warn}"
            )

    # Report region imbalance explicitly
    region_counts = df_final["region"].value_counts().to_dict()
    sa_count = int((df_final["region"] == "South Asia").sum())
    warnings_list.append(
        f"Geographic distribution is uneven across regions {region_counts} "
        f"(South Asia n={sa_count}); results are not globally representative."
    )

    n_a = int((df_final["isolation_group"] == grp_a_label).sum())
    n_b = int((df_final["isolation_group"] == grp_b_label).sum())
    power_rows = compute_min_detectable_or(
        n_a=n_a,
        n_b=n_b,
        power=float(cfg["statistics"]["power_target"]),
        alpha=float(cfg["statistics"]["alpha"]),
    )

    group_dists: dict[str, dict[str, float | int]] = {}
    for grp in (grp_a_label, grp_b_label):
        sub = df_final[df_final["isolation_group"] == grp]
        group_dists[grp] = {
            "n": len(sub),
            "length_median_bp": float(sub["length_bp"].median()) if not sub.empty else 0.0,
            "length_q25_bp": float(sub["length_bp"].quantile(0.25)) if not sub.empty else 0.0,
            "length_q75_bp": float(sub["length_bp"].quantile(0.75)) if not sub.empty else 0.0,
            "cds_median": float(sub["cds_extracted"].median()) if not sub.empty else 0.0,
            "cds_q25": float(sub["cds_extracted"].quantile(0.25)) if not sub.empty else 0.0,
            "cds_q75": float(sub["cds_extracted"].quantile(0.75)) if not sub.empty else 0.0,
        }

    region_group_counts: dict[str, int] = {}
    for reg in sorted(region_counts.keys()):
        for grp in (grp_a_label, grp_b_label):
            region_group_counts[f"{reg}::{grp}"] = int(
                ((df_final["region"] == reg) & (df_final["isolation_group"] == grp)).sum()
            )

    summary: dict[str, Any] = {
        "generated_utc": utc_now_iso(),
        "plsdb_release_version": cfg["plsdb"]["release_version"],
        "plsdb_figshare_doi": cfg["plsdb"]["figshare_doi"],
        "random_seed": seed,
        "used_fallback_families": used_fallback_families,
        "funnel": funnel,
        "dereplication": {
            "n_input": derep_res.n_input,
            "n_clusters": derep_res.n_clusters,
            "n_removed": derep_res.n_removed,
            "max_cluster_size": derep_res.max_cluster_size,
        },
        "sourmash_threshold": float(sm_cfg["mash_distance_threshold"]),
        "sourmash_postfetch_pairs_le_threshold": len(sm_pairs),
        "sourmash_postfetch_pairs": [
            {"acc_a": a, "acc_b": b, "dist_proxy": round(d, 6)} for a, b, d in sm_pairs
        ],
        "matching_info": match_info,
        "final_total": len(df_final),
        "final_n_group_a": n_a,
        "final_n_group_b": n_b,
        "cds_total_extracted": int(df_final["cds_extracted"].sum()),
        "pseudogenes_skipped": int(df_final["pseudogenes_skipped"].sum()),
        "origin_wrapping_cds": int(df_final["origin_wrapping_cds"].sum()),
        "group_distributions": group_dists,
        "counts_by_family": df_final["host_family"].value_counts().to_dict(),
        "counts_by_region": region_counts,
        "counts_by_region_and_group": region_group_counts,
        "counts_by_country": df_final["country"].value_counts().to_dict(),
        "counts_by_ontology_category": (
            df_final["isolation_group"] + "::" + df_final["ontology_category"]
        )
        .value_counts()
        .to_dict(),
        "counts_by_year_bin": df_final["year_bin"].value_counts().to_dict(),
        "power_analysis": power_rows,
        "warnings": warnings_list,
    }

    summary_path = results_dir / "phase1_summary.json"
    summary_path.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")

    report_md = build_phase1_report(summary, df_final, balance_df, warnings_list)
    report_path = results_dir / "phase1_report.md"
    report_path.write_text(report_md, encoding="utf-8")

    update_run_metadata(
        results_dir / "run_metadata.json",
        section="phase1",
        payload={
            "timestamp_utc": utc_now_iso(),
            "tools": tool_versions,
            "plsdb": plsdb_meta,
            "config_thresholds": {
                "selection": sel_cfg,
                "random_seed": seed,
                "ontology_version": classifier.version,
            },
            "funnel": funnel,
            "outputs": {
                "plasmids_selected": str(meta_dir / "plasmids_selected.csv"),
                "plasmids_selected_sha256": sha256_file(meta_dir / "plasmids_selected.csv"),
                "balance_table": str(meta_dir / "balance_table.csv"),
                "balance_table_results": str(results_dir / "balance_table.csv"),
                "isolation_audit": str(meta_dir / "isolation_audit.csv"),
                "phase1_summary": str(summary_path),
                "phase1_report": str(report_path),
            },
        },
    )
    return summary


def main() -> None:
    """CLI entrypoint for Phase 1 plasmid retrieval and curation."""
    parser = argparse.ArgumentParser(
        description="Fetch, filter, dereplicate, and match PLSDB/NCBI complete circular plasmids."
    )
    parser.add_argument(
        "--config",
        type=Path,
        default=Path("config/config.yaml"),
        help="Path to pipeline config.yaml",
    )
    parser.add_argument(
        "--ontology",
        type=Path,
        default=Path("config/isolation_ontology.yaml"),
        help="Path to isolation_ontology.yaml",
    )
    parser.add_argument(
        "--force-download",
        action="store_true",
        help="Re-download PLSDB metadata archives even if cached locally",
    )
    args = parser.parse_args()

    summary = run_phase1(
        config_path=args.config.resolve(),
        ontology_path=args.ontology.resolve(),
        force_download=args.force_download,
    )
    report_path = (
        resolve_path(load_config(args.config.resolve())["paths"]["results"]) / "phase1_report.md"
    )
    sys.stdout.write("\n" + report_path.read_text(encoding="utf-8") + "\n")
    logger.info("Phase 1 complete: %d verified plasmids ready.", summary["final_total"])


if __name__ == "__main__":
    main()
