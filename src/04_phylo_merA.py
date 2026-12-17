"""Phase 4: Phylogenetic and active-site motif analysis of merA (primary) and arsC (secondary)."""

from __future__ import annotations

import argparse
import json
import logging
from pathlib import Path
from typing import Any

import pandas as pd

from amrlib.config import (
    load_config,
    resolve_path,
    resolve_tool,
    sha256_file,
    update_run_metadata,
    utc_now_iso,
)
from amrlib.phylo import (
    AlignedRecord,
    assign_clades_and_cluster_permutation_test,
    build_ml_or_nj_tree,
    collapse_near_identical_sequences,
    extract_gene_proteins_from_hits,
    fetch_uniprot_reference,
    inspect_arsc_motifs,
    inspect_mera_motifs,
    read_fasta_records,
    run_mafft_alignment,
    write_fasta_records,
)

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(name)s: %(message)s",
)
logger = logging.getLogger("04_phylo_merA")


def _load_bacmet_context(
    bacmet_fasta: Path,
    gene_symbol: str,
) -> tuple[list[AlignedRecord], list[dict[str, Any]]]:
    """Load BacMet2 reference protein sequences matching `gene_symbol` for tree context."""
    recs: list[AlignedRecord] = []
    meta: list[dict[str, Any]] = []
    for rec in read_fasta_records(bacmet_fasta):
        parts = rec.seq_id.split("|")
        bac_id = parts[0] if parts else rec.seq_id
        sym = parts[1] if len(parts) > 1 else ""
        if sym == gene_symbol:
            clean_id = f"REF_{bac_id}_{gene_symbol}"
            recs.append(AlignedRecord(seq_id=clean_id, seq=rec.seq))
            meta.append(
                {
                    "seq_id": clean_id,
                    "ref_type": "BacMet2_EXP",
                    "bacmet_id": bac_id,
                    "source_header": rec.seq_id,
                    "aa_length": len(rec.seq),
                }
            )
    return recs, meta


def _run_gene_phylo_pipeline(
    gene_symbol: str,
    uniprot_acc: str,
    outgroup_bacmet_ids: list[str],
    hits_df: pd.DataFrame,
    ctx_df: pd.DataFrame,
    bacmet_fasta: Path,
    uniprot_dir: Path,
    faa_dir: Path,
    fna_dir: Path,
    results_dir: Path,
    mafft_exe: Path | None,
    iqtree2_exe: Path | None,
    collapse_id_pct: float,
    min_seqs: int,
    bootstrap: int,
    sh_alrt: int,
    threads: int,
    n_perm: int,
    seed: int,
) -> dict[str, Any]:
    """Run complete extraction, alignment, motif inspection, collapsing, ML tree, and clade test for one gene."""
    ref_info = fetch_uniprot_reference(uniprot_acc, cache_dir=uniprot_dir)
    ref_seq_id = f"UNIPROT_{uniprot_acc}"
    ref_rec = AlignedRecord(seq_id=ref_seq_id, seq=str(ref_info["sequence"]))

    cohort_meta, cohort_recs = extract_gene_proteins_from_hits(
        hits_df=hits_df,
        ctx_df=ctx_df,
        target_symbol=gene_symbol,
        ref_seq=ref_rec.seq,
        faa_dir=faa_dir,
        fna_dir=fna_dir,
    )
    seq_csv = results_dir / f"{gene_symbol}_sequences_motifs.csv"
    col_csv = results_dir / f"{gene_symbol}_collapsed_map.csv"
    ann_csv = results_dir / f"{gene_symbol}_tree_annotations.csv"
    out_nwk = results_dir / f"{gene_symbol}_phylogeny.nwk"

    if len(cohort_recs) < min_seqs:
        cohort_meta.to_csv(seq_csv, index=False)
        pd.DataFrame().to_csv(col_csv, index=False)
        pd.DataFrame().to_csv(ann_csv, index=False)
        return {
            "gene": gene_symbol,
            "status": f"fewer_than_{min_seqs}_sequences",
            "n_cohort_sequences": len(cohort_recs),
        }

    bac_recs, bac_meta = _load_bacmet_context(bacmet_fasta, gene_symbol=gene_symbol)
    unaligned_path = results_dir / f"{gene_symbol}_all_unaligned.faa"
    aligned_path = results_dir / f"{gene_symbol}_aligned.faa"
    write_fasta_records([ref_rec, *bac_recs, *cohort_recs], unaligned_path)

    if mafft_exe is None:
        raise RuntimeError(f"MAFFT executable not found for {gene_symbol} alignment.")
    aligned_all = run_mafft_alignment(mafft_exe, unaligned_path, aligned_path)

    motif_df = (
        inspect_mera_motifs(aligned_all, ref_id=ref_seq_id)
        if gene_symbol == "merA"
        else inspect_arsc_motifs(aligned_all, ref_id=ref_seq_id)
    )
    cohort_full = cohort_meta.merge(motif_df, on="seq_id", how="left")
    cohort_full.to_csv(seq_csv, index=False)

    # Collapse near-identical cohort sequences while keeping reference + BacMet context intact
    cohort_id_set = set(cohort_meta["seq_id"].astype(str))
    aligned_cohort = [r for r in aligned_all if r.seq_id in cohort_id_set]
    aligned_refs = [r for r in aligned_all if r.seq_id not in cohort_id_set]

    reps_cohort, collapsed_map_df, n_collapsed = collapse_near_identical_sequences(
        aligned_cohort, meta_df=cohort_meta, identity_threshold_pct=collapse_id_pct
    )
    collapsed_map_df.to_csv(col_csv, index=False)

    collapsed_faa = results_dir / f"{gene_symbol}_collapsed_aligned.faa"
    write_fasta_records([*aligned_refs, *reps_cohort], collapsed_faa)

    outgroup_tip_ids = [f"REF_{bid}_{gene_symbol}" for bid in outgroup_bacmet_ids]
    tree_meta = build_ml_or_nj_tree(
        aligned_faa=collapsed_faa,
        out_nwk=out_nwk,
        outgroup_ids=outgroup_tip_ids,
        iqtree2_exe=iqtree2_exe,
        bootstrap=bootstrap,
        sh_alrt=sh_alrt,
        threads=threads,
        seed=seed,
    )

    clade_test = assign_clades_and_cluster_permutation_test(
        tree_nwk=out_nwk,
        cohort_meta_df=cohort_full,
        collapsed_map_df=collapsed_map_df,
        n_permutations=n_perm,
        seed=seed + (0 if gene_symbol == "merA" else 17),
    )

    # Build tip-level annotation CSV for tree visualization (Phase 5 Figure 3)
    tip_to_clade = clade_test.get("tip_to_clade", {}) if isinstance(clade_test, dict) else {}
    ann_rows: list[dict[str, Any]] = []
    bac_lookup = {b["seq_id"]: b for b in bac_meta}
    for r in aligned_refs:
        if r.seq_id == ref_seq_id:
            ann_rows.append(
                {
                    "tip_id": r.seq_id,
                    "tip_type": "UniProt_Reference",
                    "display_label": f"{uniprot_acc} ({ref_info['organism']})",
                    "isolation_group": "Reference",
                    "n_sequences": 1,
                    "n_group_a": 0,
                    "n_group_b": 0,
                    "clade": "Reference",
                }
            )
        else:
            bm = bac_lookup.get(r.seq_id, {})
            is_og = r.seq_id in set(outgroup_tip_ids)
            ann_rows.append(
                {
                    "tip_id": r.seq_id,
                    "tip_type": "Outgroup" if is_og else "BacMet2_Context",
                    "display_label": str(bm.get("source_header", r.seq_id)),
                    "isolation_group": "Outgroup" if is_og else "Reference",
                    "n_sequences": 1,
                    "n_group_a": 0,
                    "n_group_b": 0,
                    "clade": "Outgroup" if is_og else "Reference",
                }
            )
    for _, cm in collapsed_map_df.iterrows():
        rep_id = str(cm["rep_seq_id"])
        rep_m = cohort_full[cohort_full["seq_id"] == rep_id].iloc[0]
        n_sq = int(cm["n_sequences_in_lineage"])
        ga, gb = int(cm["n_group_a"]), int(cm["n_group_b"])
        grp_lbl = "Group_A" if gb == 0 else ("Group_B" if ga == 0 else "Mixed_A_and_B")
        ann_rows.append(
            {
                "tip_id": rep_id,
                "tip_type": "Cohort_Representative",
                "display_label": f"{rep_m['plasmid_accession']} ({rep_m['host_family']}, n={n_sq}: A={ga}/B={gb})",
                "plasmid_accession": str(rep_m["plasmid_accession"]),
                "mob_primary_cluster_id": str(rep_m["mob_primary_cluster_id"]),
                "host_family": str(rep_m["host_family"]),
                "country": str(rep_m["country"]),
                "isolation_group": grp_lbl,
                "n_sequences": n_sq,
                "n_group_a": ga,
                "n_group_b": gb,
                "n_unique_mob_clusters": int(cm["n_unique_mob_clusters"]),
                "n_tn21_like": int(cm["n_tn21_like"]),
                "clade": tip_to_clade.get(rep_id, "Unassigned"),
            }
        )
    pd.DataFrame(ann_rows).to_csv(ann_csv, index=False)

    return {
        "gene": gene_symbol,
        "status": "ok",
        "uniprot_reference": {
            "accession": uniprot_acc,
            "organism": ref_info["organism"],
            "protein_name": ref_info["protein_name"],
            "length_aa": ref_info["length_aa"],
            "pdb_ids": ref_info["pdb_ids"],
            "fasta_sha256": sha256_file(Path(ref_info["fasta_path"])),
        },
        "n_cohort_sequences": len(cohort_full),
        "n_unique_mob_clusters": int(cohort_full["mob_primary_cluster_id"].nunique()),
        "n_truncated_or_pseudogene": int((cohort_full["locus_flag"] != "annotated_cds").sum()),
        "collapse_identity_threshold_pct": collapse_id_pct,
        "n_representative_tips": len(reps_cohort),
        "n_collapsed_near_identical": n_collapsed,
        "n_bacmet_context_refs": len(bac_recs),
        "tree": tree_meta,
        "motif_summary": (
            {
                "intact_hma_cys11_cys14": int(cohort_full["intact_hma_cys11_cys14"].sum()),
                "intact_core_redox_cys136_cys141": int(
                    cohort_full["intact_core_redox_cys136_cys141"].sum()
                ),
                "intact_cterm_vicinal_cys558_cys559": int(
                    cohort_full["intact_cterm_vicinal_cys558_cys559"].sum()
                ),
                "all_catalytic_cys_intact": int(cohort_full["all_catalytic_cys_intact"].sum()),
            }
            if gene_symbol == "merA"
            else {
                "intact_grx_catalytic_cys12_and_arg_triad": int(
                    cohort_full["intact_grx_catalytic_cys12_and_arg_triad"].sum()
                ),
                "family_counts": cohort_full["arsc_family_call"].value_counts().to_dict(),
            }
        ),
        "clade_permutation_exploratory": clade_test,
        "outputs": {
            "sequences_motifs_csv": str(seq_csv),
            "collapsed_map_csv": str(col_csv),
            "tree_annotations_csv": str(ann_csv),
            "tree_nwk": str(out_nwk),
            "tree_nwk_sha256": sha256_file(out_nwk),
        },
    }


def run_phase4_phylogeny(config_path: Path) -> dict[str, Any]:
    """Execute Phase 4 phylogenetic & catalytic motif analyses for merA and arsC."""
    cfg = load_config(config_path)
    paths_cfg = cfg["paths"]
    phy_cfg = cfg["phylogeny"]
    seed = int(cfg["project"]["random_seed"])

    results_dir = resolve_path(paths_cfg["results"])
    ref_dir = resolve_path(paths_cfg["data_ref"])
    faa_dir = resolve_path(paths_cfg["data_raw_faa"])
    fna_dir = resolve_path(paths_cfg["data_raw_fna"])

    hits_path = results_dir / "gene_hits.csv"
    ctx_path = results_dir / "plasmid_context.csv"
    bacmet_fasta = ref_dir / "BacMet2_EXP_database.fasta"
    hits_df = pd.read_csv(hits_path) if hits_path.exists() else pd.DataFrame()
    ctx_df = pd.read_csv(ctx_path) if ctx_path.exists() else pd.DataFrame()

    out_json = results_dir / "phase4_phylo_summary.json"
    out_md = results_dir / "phase4_report.md"

    if hits_df.empty or not bacmet_fasta.exists():
        empty_res: dict[str, Any] = {
            "generated_utc": utc_now_iso(),
            "status": "no_hits_or_ref",
        }
        out_json.write_text(json.dumps(empty_res, indent=2) + "\n", encoding="utf-8")
        out_md.write_text("# Phase 4 Report: Insufficient inputs\n", encoding="utf-8")
        return empty_res

    mafft_exe = resolve_tool("mafft", cfg)
    iqtree2_exe = resolve_tool("iqtree2", cfg)
    trimal_exe = resolve_tool("trimal", cfg)
    uniprot_dir = ref_dir / "uniprot_refs"

    mera_res = _run_gene_phylo_pipeline(
        gene_symbol=str(phy_cfg.get("primary_gene", "merA")),
        uniprot_acc=str(phy_cfg.get("merA_uniprot_accession", "P00392")),
        outgroup_bacmet_ids=[
            str(x) for x in phy_cfg.get("merA_outgroup_bacmet_ids", ["BAC0224", "BAC0651"])
        ],
        hits_df=hits_df,
        ctx_df=ctx_df,
        bacmet_fasta=bacmet_fasta,
        uniprot_dir=uniprot_dir,
        faa_dir=faa_dir,
        fna_dir=fna_dir,
        results_dir=results_dir,
        mafft_exe=mafft_exe,
        iqtree2_exe=iqtree2_exe,
        collapse_id_pct=float(phy_cfg.get("collapse_aa_identity_pct", 99.5)),
        min_seqs=int(phy_cfg.get("min_sequences_for_tree", 8)),
        bootstrap=int(phy_cfg.get("bootstrap_replicates", 1000)),
        sh_alrt=int(phy_cfg.get("sh_alrt_replicates", 1000)),
        threads=int(phy_cfg.get("iqtree_threads", 4)),
        n_perm=int(phy_cfg.get("clade_permutation_replicates", 10000)),
        seed=seed,
    )

    arsc_res = _run_gene_phylo_pipeline(
        gene_symbol=str(phy_cfg.get("fallback_gene", "arsC")),
        uniprot_acc=str(phy_cfg.get("arsC_uniprot_accession", "P08692")),
        outgroup_bacmet_ids=[
            str(x)
            for x in phy_cfg.get("arsC_outgroup_bacmet_ids", ["BAC0032", "BAC0580", "BAC0581"])
        ],
        hits_df=hits_df,
        ctx_df=ctx_df,
        bacmet_fasta=bacmet_fasta,
        uniprot_dir=uniprot_dir,
        faa_dir=faa_dir,
        fna_dir=fna_dir,
        results_dir=results_dir,
        mafft_exe=mafft_exe,
        iqtree2_exe=iqtree2_exe,
        collapse_id_pct=float(phy_cfg.get("collapse_aa_identity_pct", 99.5)),
        min_seqs=int(phy_cfg.get("min_sequences_for_tree", 8)),
        bootstrap=int(phy_cfg.get("bootstrap_replicates", 1000)),
        sh_alrt=int(phy_cfg.get("sh_alrt_replicates", 1000)),
        threads=int(phy_cfg.get("iqtree_threads", 4)),
        n_perm=int(phy_cfg.get("clade_permutation_replicates", 10000)),
        seed=seed + 100,
    )

    payload: dict[str, Any] = {
        "generated_utc": utc_now_iso(),
        "status": "ok",
        "tools": {
            "mafft": str(mafft_exe) if mafft_exe else None,
            "iqtree2": str(iqtree2_exe) if iqtree2_exe else None,
            "trimal": str(trimal_exe) if trimal_exe else None,
            "alignment_trimming_note": "trimAl not installed; full MAFFT --auto alignment used",
        },
        "merA_primary": mera_res,
        "arsC_secondary": arsc_res,
    }
    out_json.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")

    lines = [
        "# Phase 4 Report: Phylogenetic & Catalytic Motif Analysis (`merA` Primary, `arsC` Secondary)",
        "",
        f"- **Generated (UTC)**: {payload['generated_utc']}",
        f"- **Alignment**: MAFFT `--auto` ({payload['tools']['alignment_trimming_note']})",
        "",
    ]
    for label, gres in [("Primary: `merA`", mera_res), ("Secondary: `arsC`", arsc_res)]:
        if gres.get("status") != "ok":
            lines.append(f"## {label}: {gres.get('status')}")
            continue
        ur = gres["uniprot_reference"]
        tr = gres["tree"]
        cp = gres["clade_permutation_exploratory"]
        lines.extend(
            [
                f"## {label}",
                f"- **UniProt Reference**: `{ur['accession']}` ({ur['organism']}, {ur['length_aa']} aa, PDB {', '.join(ur['pdb_ids'][:4])})",
                f"- **Cohort Sequences**: `n = {gres['n_cohort_sequences']}` across `{gres['n_unique_mob_clusters']}` unique `mob_primary_cluster_id`s (`truncated/pseudogene = {gres['n_truncated_or_pseudogene']}`)",
                f"- **Near-identical collapse (`>={gres['collapse_identity_threshold_pct']}%` AA id)**: collapsed `{gres['n_collapsed_near_identical']}` sequences -> `{gres['n_representative_tips']}` cohort representative tips (+ `{gres['n_bacmet_context_refs']}` BacMet2 + `1` UniProt ref)",
                f"- **Tree Inference**: `{tr['method']}` (model: `{tr['best_fit_model']}`, rooting: `{tr['rooting']}`)",
                f"- **Motif Summary**: `{gres['motif_summary']}`",
                f"- **Exploratory Cluster-Level Clade Permutation (`N={cp.get('n_permutations', 0)}`)**: status=`{cp.get('status')}`, `n_clusters={cp.get('n_clusters_in_permutation_test', 0)}`, `n_clades={cp.get('n_clades', 0)}`, `chi2={cp.get('observed_chi2', 'NA')}`, **`p = {cp.get('permutation_pvalue', 'NA')}`**",
                "",
            ]
        )
    out_md.write_text("\n".join(lines), encoding="utf-8")

    update_run_metadata(
        results_dir / "run_metadata.json",
        section="phase4_phylogeny",
        payload={
            "timestamp_utc": utc_now_iso(),
            "tools": payload["tools"],
            "merA_uniprot": mera_res.get("uniprot_reference"),
            "arsC_uniprot": arsc_res.get("uniprot_reference"),
            "outputs": {
                "phase4_phylo_summary_json": str(out_json),
                "phase4_phylo_summary_sha256": sha256_file(out_json),
                "phase4_report_md": str(out_md),
                "merA_phylogeny_nwk": mera_res.get("outputs", {}).get("tree_nwk"),
                "merA_sequences_motifs_csv": mera_res.get("outputs", {}).get(
                    "sequences_motifs_csv"
                ),
                "arsC_phylogeny_nwk": arsc_res.get("outputs", {}).get("tree_nwk"),
                "arsC_sequences_motifs_csv": arsc_res.get("outputs", {}).get(
                    "sequences_motifs_csv"
                ),
            },
        },
    )
    logger.info("Phase 4 phylogenetic pipeline complete.")
    return payload


def main() -> None:
    """CLI entrypoint for Phase 4 phylogeny."""
    parser = argparse.ArgumentParser(description="Run Phase 4 merA and arsC phylogenetic analysis.")
    parser.add_argument("--config", type=Path, default=Path("config/config.yaml"))
    args = parser.parse_args()
    run_phase4_phylogeny(args.config)


if __name__ == "__main__":
    main()
