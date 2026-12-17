"""Reference database curation, filtering, and DIAMOND DB construction for Phase 2."""

from __future__ import annotations

import logging
import re
import subprocess
from pathlib import Path
from typing import Any, cast

import pandas as pd
from Bio import SeqIO

from amrlib.config import sha256_file, utc_now_iso
from amrlib.genbank import EntrezPlasmidFetcher
from amrlib.metadata import download_with_cache

logger = logging.getLogger(__name__)

# Ordered regex -> normalized element/metal symbol mapping for BacMet2 Compound strings
METAL_PATTERNS: list[tuple[re.Pattern[str], str]] = [
    (re.compile(r"\bmercury\b|\(hg\)|organo-mercury", re.I), "Hg"),
    (re.compile(r"\barsenic\b|\(as\)", re.I), "As"),
    (re.compile(r"\bcadmium\b|\(cd\)", re.I), "Cd"),
    (re.compile(r"\bcopper\b|\(cu\)", re.I), "Cu"),
    (re.compile(r"\bsilver\b|\(ag\)", re.I), "Ag"),
    (re.compile(r"\bchromium\b|\(cr\)", re.I), "Cr"),
    (re.compile(r"\bzinc\b|\(zn\)", re.I), "Zn"),
    (re.compile(r"\bcobalt\b|\(co\)", re.I), "Co"),
    (re.compile(r"\bnickel\b|\(ni\)", re.I), "Ni"),
    (re.compile(r"\blead\b|\(pb\)", re.I), "Pb"),
    (re.compile(r"\btellurium\b|\(te\)", re.I), "Te"),
    (re.compile(r"\bantimony\b|\(sb\)", re.I), "Sb"),
    (re.compile(r"\bbismuth\b|\(bi\)", re.I), "Bi"),
    (re.compile(r"\bselenium\b|\(se\)", re.I), "Se"),
    (re.compile(r"\bmanganese\b|\(mn\)", re.I), "Mn"),
    (re.compile(r"\biron\b|\(fe\)", re.I), "Fe"),
    (re.compile(r"\btungsten\b|\(w\)", re.I), "W"),
    (re.compile(r"\bvanadium\b|\(v\)", re.I), "V"),
    (re.compile(r"\balumini?um\b|\(al\)", re.I), "Al"),
    (re.compile(r"\bgallium\b|\(ga\)", re.I), "Ga"),
    (re.compile(r"\bgold\b|\(au\)", re.I), "Au"),
    (re.compile(r"\bmolybdenum\b|\(mo\)", re.I), "Mo"),
    (re.compile(r"\btin\b|\(sn\)|organo-tin", re.I), "Sn"),
]


def extract_metal_classes(compound_text: str | None) -> list[str]:
    """Return sorted unique metal symbols present in a BacMet2 Compound string."""
    txt = str(compound_text or "")
    found = [sym for pat, sym in METAL_PATTERNS if pat.search(txt)]
    return sorted(set(found))


def parse_bacmet2_metal_mapping(mapping_path: Path) -> dict[str, tuple[str, str]]:
    """Map metal-conferring BacMet2 IDs to `(gene_symbol, slash_joined_metal_class)`.

    Pure biocide-only entries (no metal element in `Compound`) are excluded.
    """
    df = pd.read_csv(mapping_path, sep="\t")
    mapping: dict[str, tuple[str, str]] = {}
    for _, row in df.iterrows():
        bid = str(row["BacMet_ID"]).strip()
        gene = str(row["Gene_name"]).strip()
        metals = extract_metal_classes(str(row.get("Compound", "")))
        if not metals:
            continue
        mapping[bid] = (gene, "/".join(metals))
    return mapping


def _sanitize_ref_token(val: str) -> str:
    return re.sub(r"[^A-Za-z0-9._+/-]", "_", str(val).strip()) or "UNKNOWN"


def build_bacmet2_metal_fasta(
    raw_fasta: Path,
    mapping_path: Path,
    out_fasta: Path,
) -> dict[str, Any]:
    """Filter BacMet2 FASTA to metal-resistance proteins only with standardized headers."""
    metal_map = parse_bacmet2_metal_mapping(mapping_path)
    out_fasta.parent.mkdir(parents=True, exist_ok=True)

    kept = 0
    dropped_biocide = 0
    with out_fasta.open("w", encoding="utf-8", newline="\n") as out_h:
        for rec in cast(Any, SeqIO).parse(str(raw_fasta), "fasta"):
            bid = rec.id.split("|")[0].strip()
            if bid not in metal_map:
                dropped_biocide += 1
                continue
            gene, metal_cls = metal_map[bid]
            header = f"MRG|{_sanitize_ref_token(bid)}|{_sanitize_ref_token(gene)}|{_sanitize_ref_token(metal_cls)}"
            seq_str = str(rec.seq).strip().upper()
            out_h.write(f">{header}\n{seq_str}\n")
            kept += 1

    return {
        "fasta_path": str(out_fasta),
        "sha256": sha256_file(out_fasta),
        "kept_metal_proteins": kept,
        "dropped_biocide_only": dropped_biocide,
    }


def build_amrfinder_arg_fasta(
    amrprot_fa: Path,
    catalog_tsv: Path,
    out_fasta: Path,
    include_qac_biocide: bool = True,
) -> dict[str, Any]:
    """Build acquired-ARG protein FASTA from AMRFinderPlus AMRProt.fa + ReferenceGeneCatalog.txt.

    Excludes VIRULENCE, POINT/POINT_DISRUPT, HEAT, ACID, METAL (covered by BacMet2),
    and AMR-SUSCEPTIBLE entries. Retains acquired `AMR` alleles plus `qac*` quaternary
    ammonium integron-cassette efflux alleles when `include_qac_biocide=True`.
    """
    cat = pd.read_csv(catalog_tsv, sep="\t", low_memory=False)
    is_amr = (cat["type"].fillna("") == "AMR") & (cat["subtype"].fillna("") == "AMR")
    is_qac = (
        (cat["type"].fillna("") == "STRESS")
        & (cat["subtype"].fillna("") == "BIOCIDE")
        & (cat["gene_family"].fillna("").str.lower().str.startswith("qac"))
    )
    eligible = cat[is_amr | (is_qac if include_qac_biocide else False)].copy()

    acc_lookup: dict[str, tuple[str, str]] = {}
    fam_lookup: dict[str, tuple[str, str]] = {}
    for _, row in eligible.iterrows():
        allele = str(row.get("allele") or "").strip()
        fam = str(row.get("gene_family") or "").strip()
        gene_sym = allele if allele and allele.lower() != "nan" else fam
        drug_cls = str(row.get("class") or row.get("subclass") or "OTHER_AMR").strip()
        if not drug_cls or drug_cls.lower() == "nan":
            drug_cls = "OTHER_AMR"
        for col in ("refseq_protein_accession", "genbank_protein_accession"):
            acc = str(row.get(col) or "").strip()
            if acc and acc.lower() != "nan":
                acc_lookup[acc] = (gene_sym, drug_cls)
        if gene_sym:
            fam_lookup.setdefault(gene_sym, (gene_sym, drug_cls))
        if fam:
            fam_lookup.setdefault(fam, (fam, drug_cls))

    out_fasta.parent.mkdir(parents=True, exist_ok=True)
    kept = 0
    skipped_non_arg = 0
    with out_fasta.open("w", encoding="utf-8", newline="\n") as out_h:
        for rec in cast(Any, SeqIO).parse(str(amrprot_fa), "fasta"):
            # AMRProt.fa header fields: acc|...|...|allele|gene_family|...|...|...|class|product
            parts = rec.id.split("|")
            acc = parts[0].strip()
            meta = acc_lookup.get(acc)
            if meta is None:
                # Try allele or gene_family token match ONLY if present in eligible AMR/qac set
                for idx in (3, 4):
                    if idx < len(parts) and parts[idx].strip() in fam_lookup:
                        meta = fam_lookup[parts[idx].strip()]
                        break
            if meta is None:
                skipped_non_arg += 1
                continue
            gene_sym, drug_cls = meta
            header = f"ARG|{_sanitize_ref_token(acc)}|{_sanitize_ref_token(gene_sym)}|{_sanitize_ref_token(drug_cls)}"
            seq_str = str(rec.seq).strip().upper()
            out_h.write(f">{header}\n{seq_str}\n")
            kept += 1

    return {
        "fasta_path": str(out_fasta),
        "sha256": sha256_file(out_fasta),
        "kept_arg_proteins": kept,
        "skipped_non_arg": skipped_non_arg,
    }


def build_curated_inti1_fasta(
    accessions: list[str],
    ref_dir: Path,
    entrez_cfg: dict[str, Any],
    out_fasta: Path,
) -> dict[str, Any]:
    """Fetch canonical GenBank records (Tn21/In2, R1033/Tn1696), extract intI1 proteins, log metadata."""
    fetcher = EntrezPlasmidFetcher(
        email=str(entrez_cfg["email"]),
        tool=str(entrez_cfg["tool"]),
        api_key_env=str(entrez_cfg.get("api_key_env", "NCBI_API_KEY")),
        rate_limit_no_key_rps=float(entrez_cfg.get("rate_limit_no_key_rps", 2.5)),
        rate_limit_with_key_rps=float(entrez_cfg.get("rate_limit_with_key_rps", 8.0)),
        max_retries=int(entrez_cfg.get("max_retries", 5)),
        initial_backoff_sec=float(entrez_cfg.get("initial_backoff_sec", 1.5)),
    )
    gbk_cache = ref_dir / "inti1_gbk"
    gbk_cache.mkdir(parents=True, exist_ok=True)
    out_fasta.parent.mkdir(parents=True, exist_ok=True)
    records_meta: list[dict[str, Any]] = []
    seen_seqs: set[str] = set()

    with out_fasta.open("w", encoding="utf-8", newline="\n") as out_h:
        for acc in accessions:
            gbk_path = fetcher.fetch_genbank(acc, gbk_cache)
            gbk_sha = sha256_file(gbk_path)
            rec = next(cast(Any, SeqIO).parse(str(gbk_path), "genbank"))
            # Save nucleotide sequence for positive-control sanity check
            fna_ctrl = gbk_cache / f"{acc}.fna"
            if not fna_ctrl.exists():
                fna_ctrl.write_text(f">{acc}\n{str(rec.seq).upper()}\n", encoding="utf-8")

            found_cds = False
            for feat in rec.features:
                if feat.type != "CDS":
                    continue
                gene = str((feat.qualifiers.get("gene") or [""])[0]).strip()
                if gene.lower() != "inti1":
                    continue
                pid = str((feat.qualifiers.get("protein_id") or [f"{acc}_intI1"])[0]).strip()
                aa = str((feat.qualifiers.get("translation") or [""])[0]).strip().upper()
                if not aa:
                    continue
                found_cds = True
                records_meta.append(
                    {
                        "nuccore_accession": acc,
                        "protein_id": pid,
                        "gene": gene,
                        "aa_length": len(aa),
                        "gbk_sha256": gbk_sha,
                    }
                )
                if aa not in seen_seqs:
                    seen_seqs.add(aa)
                    out_h.write(f">INTI1|{_sanitize_ref_token(pid)}|intI1|CLASS_1_INTEGRON\n{aa}\n")
            if not found_cds:
                raise ValueError(f"No intI1 CDS found in GenBank record {acc}")

    return {
        "fasta_path": str(out_fasta),
        "sha256": sha256_file(out_fasta),
        "sources": records_meta,
        "unique_inti1_proteins": len(seen_seqs),
    }


def make_diamond_db(diamond_exe: Path, fasta_path: Path, db_prefix: Path) -> Path:
    """Build a DIAMOND `.dmnd` database from a protein FASTA."""
    db_prefix.parent.mkdir(parents=True, exist_ok=True)
    dmnd_path = db_prefix.with_suffix(".dmnd")
    cmd = [
        str(diamond_exe),
        "makedb",
        "--in",
        str(fasta_path),
        "-d",
        str(db_prefix),
    ]
    proc = subprocess.run(
        cmd,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
        encoding="utf-8",
        errors="replace",
        check=False,
    )
    if proc.returncode != 0 or not dmnd_path.exists():
        raise RuntimeError(f"diamond makedb failed ({proc.returncode}): {proc.stdout}")
    return dmnd_path


def prepare_all_references(cfg: dict[str, Any], ref_dir: Path, diamond_exe: Path) -> dict[str, Any]:
    """Download/cache all Phase 2 reference databases, filter, merge, and index with DIAMOND."""
    scr_cfg = cfg["screening"]
    refs_cfg = scr_cfg["references"]
    amr_base = str(refs_cfg["amrfinder_base_url"]).rstrip("/")

    downloads: dict[str, dict[str, Any]] = {}
    dl_specs = {
        "bacmet2_fasta": (
            str(refs_cfg["bacmet2_fasta_url"]),
            ref_dir / "BacMet2_EXP_database.fasta",
        ),
        "bacmet2_mapping": (
            str(refs_cfg["bacmet2_mapping_url"]),
            ref_dir / "BacMet2_EXP.753.mapping.txt",
        ),
        "amrfinder_amrprot": (f"{amr_base}/AMRProt.fa", ref_dir / "AMRProt.fa"),
        "amrfinder_catalog": (
            f"{amr_base}/ReferenceGeneCatalog.txt",
            ref_dir / "ReferenceGeneCatalog.txt",
        ),
        "amrfinder_version": (f"{amr_base}/version.txt", ref_dir / "amrfinder_version.txt"),
        "isfinder_faa": (str(refs_cfg["isfinder_faa_url"]), ref_dir / "ISfinder_IS.faa"),
    }
    for key, (url, dest) in dl_specs.items():
        info = download_with_cache(url=url, dest=dest, timeout_sec=180)
        info["downloaded_utc"] = utc_now_iso()
        downloads[key] = info

    bacmet_info = build_bacmet2_metal_fasta(
        raw_fasta=ref_dir / "BacMet2_EXP_database.fasta",
        mapping_path=ref_dir / "BacMet2_EXP.753.mapping.txt",
        out_fasta=ref_dir / "bacmet2_metal_only.faa",
    )
    amr_info = build_amrfinder_arg_fasta(
        amrprot_fa=ref_dir / "AMRProt.fa",
        catalog_tsv=ref_dir / "ReferenceGeneCatalog.txt",
        out_fasta=ref_dir / "amrfinder_arg_only.faa",
        include_qac_biocide=True,
    )
    inti1_info = build_curated_inti1_fasta(
        accessions=list(refs_cfg["curated_inti1_accessions"]),
        ref_dir=ref_dir,
        entrez_cfg=cfg["entrez"],
        out_fasta=ref_dir / "inti1_curated.faa",
    )

    combined_faa = ref_dir / "combined_mrg_arg_inti1.faa"
    combined_faa.write_text(
        Path(bacmet_info["fasta_path"]).read_text(encoding="utf-8")
        + Path(amr_info["fasta_path"]).read_text(encoding="utf-8")
        + Path(inti1_info["fasta_path"]).read_text(encoding="utf-8"),
        encoding="utf-8",
    )
    combined_dmnd = make_diamond_db(diamond_exe, combined_faa, ref_dir / "combined_mrg_arg_inti1")
    isfinder_dmnd = make_diamond_db(
        diamond_exe, ref_dir / "ISfinder_IS.faa", ref_dir / "ISfinder_IS"
    )

    amrfinder_ver = (ref_dir / "amrfinder_version.txt").read_text(encoding="utf-8").strip()
    return {
        "amrfinder_db_version": amrfinder_ver,
        "bacmet2_version": "BacMet2_EXP (753 experimentally confirmed)",
        "isfinder_source": str(refs_cfg["isfinder_faa_url"]),
        "downloads": downloads,
        "bacmet2_metal_only": bacmet_info,
        "amrfinder_arg_only": amr_info,
        "inti1_curated": inti1_info,
        "combined_fasta_sha256": sha256_file(combined_faa),
        "combined_dmnd_sha256": sha256_file(combined_dmnd),
        "isfinder_dmnd_sha256": sha256_file(isfinder_dmnd),
    }
