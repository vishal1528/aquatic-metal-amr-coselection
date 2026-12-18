import sys

configfile: "config/config.yaml"

PYTHON = sys.executable

FIG_STEMS = [
    "fig1_metal_arg_matrix",
    "fig2_h4_spatial_proximity",
    "fig3_phylogeny_motifs",
    "fig4_cohort_overview",
    "fig5_h1_ladder_group_effects",
    "fig6_plasmid_synteny_maps",
    "figS1_sensitivity_forest",
    "figS2_covariate_balance",
    "figS3_per_gene_hits",
    "figS4_concordance",
    "figS7_arsC_phylogeny",
]


rule all:
    input:
        "results/phase1_summary.json",
        "results/balance_table.csv",
        "results/phase1_report.md",
        "results/gene_hits.csv",
        "results/gene_hits_blastp_cds.csv",
        "results/phase2_screen_summary.json",
        "results/plasmid_context.csv",
        "results/plasmid_synteny_features.csv",
        "results/tn21_flag_breakdown.csv",
        "results/phase2b_context_summary.json",
        "results/phase2_report.md",
        "results/coselection_stats.json",
        "results/sensitivity.csv",
        "results/metal_arg_matrix.csv",
        "results/h4_dual_carrier_distances.csv",
        "results/phase3_report.md",
        "results/phase3b_exploratory.json",
        "results/phase3b_h1_ladder.csv",
        "results/phase3b_matrix_robustness.csv",
        "results/phase3b_report.md",
        "results/merA_phylogeny.nwk",
        "results/arsC_phylogeny.nwk",
        "results/phase4_phylo_summary.json",
        "results/phase4_report.md",
        "results/pipeline_dag.png",
        expand("results/figures/{stem}.{ext}", stem=FIG_STEMS, ext=["png", "svg", "pdf"]),
        "docs/index.html",
        "paper/macros.tex",
        "paper/technical_note.pdf",


rule fetch_plasmids:
    input:
        config="config/config.yaml",
        ontology="config/isolation_ontology.yaml",
    output:
        selected="data/metadata/plasmids_selected.csv",
        audit="data/metadata/isolation_audit.csv",
        balance="results/balance_table.csv",
        summary="results/phase1_summary.json",
        report="results/phase1_report.md",
    shell:
        '"{PYTHON}" src/01_fetch_plasmids.py --config {input.config} --ontology {input.ontology}'


rule screen_genes:
    input:
        selected="data/metadata/plasmids_selected.csv",
        config="config/config.yaml",
    output:
        hits="results/gene_hits.csv",
        hits_bp="results/gene_hits_blastp_cds.csv",
        summary="results/phase2_screen_summary.json",
    shell:
        '"{PYTHON}" src/02_screen_genes.py --config {input.config}'


rule mobility_context:
    input:
        selected="data/metadata/plasmids_selected.csv",
        hits="results/gene_hits.csv",
        summary2="results/phase2_screen_summary.json",
        config="config/config.yaml",
    output:
        context="results/plasmid_context.csv",
        synteny="results/plasmid_synteny_features.csv",
        tn21="results/tn21_flag_breakdown.csv",
        summary2b="results/phase2b_context_summary.json",
        report="results/phase2_report.md",
    shell:
        '"{PYTHON}" src/02b_mobility_context.py --config {input.config}'


rule coselection_stats:
    input:
        plan="docs/ANALYSIS_PLAN.md",
        selected="data/metadata/plasmids_selected.csv",
        hits="results/gene_hits.csv",
        hits_bp="results/gene_hits_blastp_cds.csv",
        context="results/plasmid_context.csv",
        config="config/config.yaml",
    output:
        stats="results/coselection_stats.json",
        sensitivity="results/sensitivity.csv",
        matrix="results/metal_arg_matrix.csv",
        h4="results/h4_dual_carrier_distances.csv",
        report="results/phase3_report.md",
    shell:
        '"{PYTHON}" src/03_coselection.py --config {input.config}'


rule exploratory_stats:
    input:
        stats="results/coselection_stats.json",
        matrix="results/metal_arg_matrix.csv",
        hits="results/gene_hits.csv",
        context="results/plasmid_context.csv",
        config="config/config.yaml",
    output:
        summary="results/phase3b_exploratory.json",
        ladder="results/phase3b_h1_ladder.csv",
        matrix_rob="results/phase3b_matrix_robustness.csv",
        report="results/phase3b_report.md",
    shell:
        '"{PYTHON}" src/03b_exploratory.py --config {input.config}'


rule phylo_mera:
    input:
        selected="data/metadata/plasmids_selected.csv",
        hits="results/gene_hits.csv",
        context="results/plasmid_context.csv",
        config="config/config.yaml",
    output:
        tree_mera="results/merA_phylogeny.nwk",
        tree_arsc="results/arsC_phylogeny.nwk",
        summary="results/phase4_phylo_summary.json",
        report="results/phase4_report.md",
        mera_motifs="results/merA_sequences_motifs.csv",
        arsc_motifs="results/arsC_sequences_motifs.csv",
        mera_ann="results/merA_tree_annotations.csv",
        arsc_ann="results/arsC_tree_annotations.csv",
    shell:
        '"{PYTHON}" src/04_phylo_merA.py --config {input.config}'


rule make_figures:
    input:
        p1="results/phase1_summary.json",
        p2="results/phase2_screen_summary.json",
        p2b="results/phase2b_context_summary.json",
        stats="results/coselection_stats.json",
        p3b="results/phase3b_exploratory.json",
        p4="results/phase4_phylo_summary.json",
        bal="results/balance_table.csv",
        ladder="results/phase3b_h1_ladder.csv",
        mr="results/phase3b_matrix_robustness.csv",
        mat="results/metal_arg_matrix.csv",
        h4="results/h4_dual_carrier_distances.csv",
        sens="results/sensitivity.csv",
        tn21="results/tn21_flag_breakdown.csv",
        hits="results/gene_hits.csv",
        ctx="results/plasmid_context.csv",
        synteny="results/plasmid_synteny_features.csv",
        tree_mera="results/merA_phylogeny.nwk",
        tree_arsc="results/arsC_phylogeny.nwk",
        config="config/config.yaml",
    output:
        figs=expand("results/figures/{stem}.{ext}", stem=FIG_STEMS, ext=["png", "svg", "pdf"]),
        dag="results/pipeline_dag.png",
    shell:
        '"{PYTHON}" src/05_make_figures.py --config {input.config}'


rule build_report:
    input:
        p1="results/phase1_summary.json",
        p2="results/phase2_screen_summary.json",
        p2b="results/phase2b_context_summary.json",
        stats="results/coselection_stats.json",
        p3b="results/phase3b_exploratory.json",
        p4="results/phase4_phylo_summary.json",
        svgs=expand("results/figures/{stem}.svg", stem=FIG_STEMS),
        config="config/config.yaml",
    output:
        html="docs/index.html",
    shell:
        '"{PYTHON}" src/06_build_report.py --config {input.config}'


rule build_paper:
    input:
        p1="results/phase1_summary.json",
        p2="results/phase2_screen_summary.json",
        p2b="results/phase2b_context_summary.json",
        stats="results/coselection_stats.json",
        p3b="results/phase3b_exploratory.json",
        p4="results/phase4_phylo_summary.json",
        bal="results/balance_table.csv",
        ladder="results/phase3b_h1_ladder.csv",
        mr="results/phase3b_matrix_robustness.csv",
        sens="results/sensitivity.csv",
        tn21="results/tn21_flag_breakdown.csv",
        pdfs=[
            "results/figures/fig4_cohort_overview.pdf",
            "results/figures/fig5_h1_ladder_group_effects.pdf",
            "results/figures/fig2_h4_spatial_proximity.pdf",
            "results/figures/fig3_phylogeny_motifs.pdf",
        ],
        tex="paper/technical_note.tex",
        bib="paper/refs.bib",
        config="config/config.yaml",
    output:
        macros="paper/macros.tex",
        pdf="paper/technical_note.pdf",
    shell:
        '"{PYTHON}" src/07_build_paper.py --config {input.config}'
