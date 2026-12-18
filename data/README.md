# Data Directory & Re-Fetching Guide

This repository **does not redistribute** upstream raw plasmid sequences, PLSDB archives, BacMet2 FASTAs, AMRFinderPlus catalogs, or ISfinder sequence dumps. All large downloads and compiled DIAMOND indices under `data/raw/` and `data/ref/` are excluded via [`.gitignore`](../.gitignore).

Tracked files under `data/metadata/` contain only derived curation tables (`plasmids_selected.csv`, `balance_table.csv`, `isolation_audit.csv`, and deterministic exclusion logs).

---

## Re-Fetching Raw Data from Scratch

```bash
# Optional: set an NCBI API key to raise Entrez throughput from 2.5 to 8.0 req/s
export NCBI_API_KEY="<your-ncbi-api-key>"

# Step 1: Download PLSDB 2024_05_31_v2 tables, curate cohort (n = 500),
# and fetch/verify all 500 complete circular GenBank records into data/raw/
python src/01_fetch_plasmids.py \
  --config config/config.yaml \
  --ontology config/isolation_ontology.yaml \
  --force-download

# Step 2: Download BacMet2, AMRFinderPlus, ISfinder, and curated intI1 controls
# into data/ref/, build DIAMOND databases, and screen all plasmids
python src/02_screen_genes.py --config config/config.yaml

# Alternatively, run the complete workflow from scratch with Snakemake:
snakemake -c4 --forceall
```

> **AMRFinderPlus version pinning note**: `config/config.yaml` points `screening.references.amrfinder_base_url` at NCBI's rolling `latest/` directory, which resolved to release **`2026-10-29.1`** during the validated release run. Because NCBI periodically updates `latest/`, set `amrfinder_base_url` to `https://ftp.ncbi.nlm.nih.gov/pathogen/Antimicrobial_resistance/AMRFinderPlus/database/2026-10-29.1` if you need bit-for-bit identical AMRFinderPlus SHA256 hashes after newer releases publish.

---

## Expected Upstream Checksums (64-Hex-Char SHA256)

All 51 SHA256 digests recorded in `results/run_metadata.json` are verified 64-character lowercase hexadecimal digests.

### 1. PLSDB Release `2024_05_31_v2` (`data/raw/plsdb/`)

Portal: <https://ccb-microbe.cs.uni-saarland.de/plsdb2025/download> | Figshare DOI: `10.6084/m9.figshare.27252609.v2`

| File | URL | Bytes | SHA256 |
|---|---|---:|---|
| `README.md` | <https://ndownloader.figshare.com/files/51520847> | 12,312 | `cf70d546f6f7ebf5e3cfdd8f7979c0f726a1865ec8dbde06f2876ce23f07b789` |
| `nuccore.csv` | <https://ndownloader.figshare.com/files/49859742> | 16,972,243 | `79125ce87e9802e9fdd2d0ed3017fd9f8fda5b6d871e630dd0736a2982873a70` |
| `biosample.csv` | <https://ndownloader.figshare.com/files/49859712> | 11,700,408 | `3ef01dfc2d3d4d00be74982d6ab4d9b3bedf6519199c3c27f2f3fe68c59d890b` |
| `taxonomy.csv` | <https://ndownloader.figshare.com/files/49859727> | 2,365,027 | `92cc8c0288198d61523860ed512e78c5d9a5afe4dcfca368caec2f0b81c1c6f3` |
| `assembly.csv` | <https://ndownloader.figshare.com/files/49859715> | 3,186,926 | `67cb906ad273c278b70606d332d0edcb5c4cbfe8cab027f2887de4c45241dd83` |
| `nucc_identical.csv` | <https://ndownloader.figshare.com/files/49859718> | 793,612 | `d1aab0ffe99b8f0ee338a252effd6ab743ede850659a19d0395da391747f7bc1` |
| `plsdb_mashdb_sim.tsv` | <https://ndownloader.figshare.com/files/49859730> | 13,731,287 | `e5aba1955e25d730bf4957e66dd8f281ef006e5fa9f05c30e7f19c136457d3e0` |
| `typing.csv` | <https://ndownloader.figshare.com/files/49859745> | 23,096,978 | `ba1abfff21ca383b1e5967b81a713f01445393aef87d1da4f87f1d0973829164` |
| `plasmidfinder.csv` | <https://ndownloader.figshare.com/files/51520805> | 15,688,465 | `079ce6cca5acfe1d3f51abeb7c4ab16e82263298caa848812824e806df7d2b04` |
| `amr.tsv` | <https://ndownloader.figshare.com/files/49859748> | 37,967,165 | `dea80560f0b6305b425f870437f2e8cd5adda577952500159196b9593a19a841` |
| `ecopaths.csv` | <https://ndownloader.figshare.com/files/49859736> | 4,926 | `c9889420bcaab2b384cc76c63b1b9b7bcb96a4af66eb2c41206d800c7f250388` |

### 2. Screening Reference Databases & Controls (`data/ref/`)

| File / Control | Source | Bytes | SHA256 |
|---|---|---:|---|
| `BacMet2_EXP_database.fasta` | <http://bacmet.biomedicine.gu.se/download/BacMet2_EXP_database.fasta> | 390,211 | `e62756aafc1c653cdd1408fdbf558fd396ce1ef7ad99f2af50b0a6b67d00dd45` |
| `BacMet2_EXP.753.mapping.txt` | <http://bacmet.biomedicine.gu.se/download/BacMet2_EXP.753.mapping.txt> | 117,790 | `d7f18a9a2b9bb5ae12a906dd37bef43147158e8ec43ecbe300f2c6776f374f8e` |
| `AMRProt.fa` (`2026-10-29.1`) | <https://ftp.ncbi.nlm.nih.gov/pathogen/Antimicrobial_resistance/AMRFinderPlus/database/latest/AMRProt.fa> | 4,732,322 | `c60040cddf242e012601cc50beb295bcb4e721d290b8d9fe9e1992034902319f` |
| `ReferenceGeneCatalog.txt` | <https://ftp.ncbi.nlm.nih.gov/pathogen/Antimicrobial_resistance/AMRFinderPlus/database/latest/ReferenceGeneCatalog.txt> | 2,350,805 | `396ccc7b02ad9e56219abed6da513648b5f08259878ab3f8fdc3a6558ad55592` |
| `amrfinder_version.txt` | <https://ftp.ncbi.nlm.nih.gov/pathogen/Antimicrobial_resistance/AMRFinderPlus/database/latest/version.txt> | 13 | `c1a62817c6022142cdeb7c2e746759059f24538795e29609af3e718ec02de8f0` |
| `ISfinder_IS.faa` | <https://raw.githubusercontent.com/thanhleviet/ISfinder-sequences/master/IS.faa> | 3,324,545 | `7672fecd114c962c2d8640b70324e10b9a2f111c9ad6d40112800fdb65213b12` |
| `inti1_gbk/AF071413.3.gbk` | NCBI `nuccore` (`AF071413.3`, Tn*21*) | — | `30d6db60153b0023a5bb7c85383bc0724e783efa56fa24906d4014047a859fb5` |
| `inti1_gbk/U12338.3.gbk` | NCBI `nuccore` (`U12338.3`, R1033/Tn*1696*) | — | `fc48f6b476f3caa989a08acae3311e557e17e0dbcc8829901ebd8ddefeb23d24` |

### 3. Derived Reference FASTAs, DIAMOND DBs, Cohort Manifest & Phylogeny Outgroups

| Artifact | SHA256 |
|---|---|
| `data/ref/bacmet2_metal_only.faa` | `60ab8c633498a967f9885d97f20cce2a405d33fc2ff4704684f99dbaa2e34325` |
| `data/ref/amrfinder_arg_only.faa` | `1ab77a1fbbbda348b0d3b045e81d063a9837dd6eb2be874a58a67ee491ac917a` |
| `data/ref/inti1_curated.faa` | `8aa24283bfd2a2bd44a46b683f04ad91cc40690d9d94d487c21ba808f55aac02` |
| `data/ref/combined_mrg_arg_inti1.faa` | `a75dde4a88b44d99ab2d8df6b80b44802b7a4fa2ba0255d137bd2ded7f30de65` |
| `data/ref/combined_mrg_arg_inti1.dmnd` | `89f42afd218e32f10ca3e8db16b62200ba0db49f5fb8b307d319be1db6c3ca9e` |
| `data/ref/ISfinder_IS.dmnd` | `b3ca5b21628c6fdb8db3e9b6a243ca95d9f49f9572748911e9a483d33caca2f5` |
| `data/metadata/plasmids_selected.csv` | `43209f67c737d6d61fdbcc7e5aea53416faacd2da89e37992e771c79b3c2f6ac` |
| UniProt `P00392` (`merA` reference FASTA) | `76e9c60dd107c04d75d07c2f06aa6142399d6d0fcf4e675fddf96de4d91e6438` |
| UniProt `P08692` (`arsC` reference FASTA) | `aefa1f55467971c4641bce9dba108580330faaa2490663a5c2eabc7557c15697` |

Individual GenBank file checksums (`gbk_sha256`) for all `500` plasmids downloaded into `data/raw/gbk/` are stored per accession in [`data/metadata/plasmids_selected.csv`](metadata/plasmids_selected.csv).
