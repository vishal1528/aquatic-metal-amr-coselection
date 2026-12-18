# Phase 4 Report: Phylogenetic & Catalytic Motif Analysis (`merA` Primary, `arsC` Secondary)

- **Generated (UTC)**: 2026-12-18T16:04:56Z
- **Alignment**: MAFFT `--auto` (trimAl not installed; full MAFFT --auto alignment used)

## Primary: `merA`
- **UniProt Reference**: `P00392` (Pseudomonas aeruginosa, 561 aa, PDB 1ZK7, 1ZX9, 2KT2, 2KT3)
- **Cohort Sequences**: `n = 35` across `26` unique `mob_primary_cluster_id`s (`truncated/pseudogene = 1`)
- **Near-identical collapse (`>=99.5%` AA id)**: collapsed `23` sequences -> `12` cohort representative tips (+ `7` BacMet2 + `1` UniProt ref)
- **Tree Inference**: `iqtree2` (model: `Q.pfam+R3`, rooting: `outgroup:REF_BAC0224_merA,REF_BAC0651_merA`)
- **Motif Summary**: `{'intact_hma_cys11_cys14': 35, 'intact_core_redox_cys136_cys141': 35, 'intact_cterm_vicinal_cys558_cys559': 34, 'all_catalytic_cys_intact': 34}`
- **Exploratory Cluster-Level Clade Permutation (`N=10000`)**: status=`ok`, `n_clusters=25`, `n_clades=2`, `chi2=1.7081`, **`p = 0.48365163483651635`**

## Secondary: `arsC`
- **UniProt Reference**: `P08692` (Escherichia coli, 141 aa, PDB 1I9D, 1J9B, 1JZW, 1S3C)
- **Cohort Sequences**: `n = 36` across `23` unique `mob_primary_cluster_id`s (`truncated/pseudogene = 0`)
- **Near-identical collapse (`>=99.5%` AA id)**: collapsed `14` sequences -> `22` cohort representative tips (+ `8` BacMet2 + `1` UniProt ref)
- **Tree Inference**: `iqtree2` (model: `JTT+R2`, rooting: `outgroup:REF_BAC0032_arsC,REF_BAC0580_arsC,REF_BAC0581_arsC`)
- **Motif Summary**: `{'intact_grx_catalytic_cys12_and_arg_triad': 36, 'family_counts': {'Grx_GSH_type': 36}}`
- **Exploratory Cluster-Level Clade Permutation (`N=10000`)**: status=`ok`, `n_clusters=21`, `n_clades=3`, `chi2=0.3216`, **`p = 0.8298170182981702`**
