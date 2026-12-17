# aquatic-metal-amr-coselection

[![CI](https://github.com/example/aquatic-metal-amr-coselection/actions/workflows/ci.yml/badge.svg)](https://github.com/example/aquatic-metal-amr-coselection/actions/workflows/ci.yml)
[![License: MIT / CC-BY-4.0](https://img.shields.io/badge/License-MIT%20%2F%20CC--BY--4.0-blue.svg)](LICENSE)

Reproducible computational genomics pipeline investigating whether heavy-metal resistance genes (MRGs), antibiotic resistance genes (ARGs), and the class 1 integron integrase marker (`intI1`) are genetically co-selected and spatially clustered on complete circular bacterial plasmids from wastewater-associated environments (Group A; 88% WWTP/sewage/sludge, 12% river/aquatic sediment) relative to matched baseline non-wastewater environmental plasmids (Group B).

## Pre-registered Hypotheses

1. **H1**: Plasmid-borne MRG presence is positively associated with ARG presence after controlling for host bacterial family, plasmid size, collection-year bin, and geographic region.
2. **H2 (exploratory)**: Whether the MRG-ARG association differs in wastewater-associated plasmids (Group A) relative to matched environmental baseline plasmids (Group B), tested via the `ARG * isolation_group` interaction term.
3. **H3**: `intI1` carriage is associated with dual MRG+ARG carriage.
4. **H4**: Among dual MRG+ARG plasmids, MRG-ARG pairs exhibit shorter circular physical distances than expected under gene-length-aware and CDS-position-constrained permutation nulls, with enrichment inside `<10 kb` co-selection windows.

## Quickstart

```bash
# Option A: Reproducible Conda/Bioconda environment (Linux/macOS/WSL)
conda env create -f environment.yml
conda activate aquatic-metal-amr-coselection
snakemake -c4

# Option B: Local Python virtual environment + Phase 1 execution
python -m venv .venv
source .venv/bin/activate  # Windows: .venv\Scripts\Activate.ps1
pip install -r requirements.txt
pytest -v --cov=src/amrlib
python src/01_fetch_plasmids.py --config config/config.yaml
```

## Pipeline DAG

`01_fetch_plasmids.py` → `02_screen_genes.py` & `02b_mobility_context.py` → `03_coselection.py` & `04_phylo_merA.py` → `05_make_figures.py` → `06_build_report.py`

*(DAG diagram `results/pipeline_dag.png` generated in Phase 5.)*

## Scientific Integrity & Limitations

All analyses follow pre-registered statistical plans ([docs/ANALYSIS_PLAN.md](docs/ANALYSIS_PLAN.md)), preserve negative/null findings alongside positive associations, and distinguish **statistical co-occurrence / homology-based sequence prediction** from **phenotypic MIC resistance or causal experimental selection**.

**Key Limitations (mandatory context for interpretation):**
1. **NCBI/PLSDB sampling & geographic bias**: Public plasmid repositories disproportionately represent high-income countries and clinical/outbreak surveillance rather than systematic environmental monitoring.
2. **Noisy free-text `isolation_source` metadata**: BioSample environmental descriptors vary in granularity, completeness, and reporting standards.
3. **Proxy exposure vs. chemical measurement**: Wastewater/river/sediment labels serve as ecological proxies and do not prove measured heavy-metal or antibiotic concentrations at the sampling site.
4. **Homology prediction vs. phenotype**: Sequence alignment against BacMet2 and AMRFinderPlus predicts genetic determinants, not expression levels or phenotypic minimum inhibitory concentrations (MICs).
5. **Taxonomic enrichment in complete plasmids**: Long-read/hybrid circular assemblies enrich for well-studied Gammaproteobacteria (*Enterobacteriaceae*, *Pseudomonadaceae*, *Aeromonadaceae*).
6. **Assembly/annotation artifacts**: Public complete plasmid assemblies may still harbor occasional chimeric joins, collapsed repeats, or truncated pseudogenes.
7. **Database curation bias**: BacMet2 (experimentally confirmed metal resistance proteins) and AMRFinderPlus reflect historically studied determinants and may under-detect uncharacterized resistance families.

## Citation

See [CITATION.cff](CITATION.cff). Dual licensed: code under MIT, documentation/results under CC-BY-4.0 ([LICENSE](LICENSE)).
