configfile: "config/config.yaml"

rule all:
    input:
        "results/phase1_summary.json",
        "results/phase1_report.md",
        "results/gene_hits.csv",
        "results/plasmid_context.csv",
        "results/coselection_stats.json",
        "results/sensitivity.csv",
        "results/merA_phylogeny.nwk",
        "docs/index.html",
        "paper/technical_note.pdf",

rule fetch_plasmids:
    input:
        config="config/config.yaml",
        ontology="config/isolation_ontology.yaml",
    output:
        selected="data/metadata/plasmids_selected.csv",
        audit="data/metadata/isolation_audit.csv",
        balance="data/metadata/balance_table.csv",
        summary="results/phase1_summary.json",
        report="results/phase1_report.md",
    shell:
        "python src/01_fetch_plasmids.py --config {input.config} --ontology {input.ontology}"

rule screen_genes:
    input:
        selected="data/metadata/plasmids_selected.csv",
        config="config/config.yaml",
    output:
        hits="results/gene_hits.csv",
    shell:
        "python src/02_screen_genes.py --config {input.config}"

rule mobility_context:
    input:
        selected="data/metadata/plasmids_selected.csv",
        hits="results/gene_hits.csv",
        config="config/config.yaml",
    output:
        context="results/plasmid_context.csv",
    shell:
        "python src/02b_mobility_context.py --config {input.config}"

rule coselection_stats:
    input:
        plan="docs/ANALYSIS_PLAN.md",
        selected="data/metadata/plasmids_selected.csv",
        hits="results/gene_hits.csv",
        context="results/plasmid_context.csv",
        config="config/config.yaml",
    output:
        stats="results/coselection_stats.json",
        sensitivity="results/sensitivity.csv",
    shell:
        "python src/03_coselection.py --config {input.config}"

rule phylo_mera:
    input:
        selected="data/metadata/plasmids_selected.csv",
        hits="results/gene_hits.csv",
        config="config/config.yaml",
    output:
        tree="results/merA_phylogeny.nwk",
    shell:
        "python src/04_phylo_merA.py --config {input.config}"

rule make_figures:
    input:
        stats="results/coselection_stats.json",
        sensitivity="results/sensitivity.csv",
        hits="results/gene_hits.csv",
        context="results/plasmid_context.csv",
        tree="results/merA_phylogeny.nwk",
        config="config/config.yaml",
    output:
        fig1="results/fig1_coselection_heatmap.png",
        fig2="results/fig2_circular_distance_null.png",
        fig3="results/fig3_phylo_motifs.png",
        fig4="results/fig4_cohort_overview.png",
        fig5="results/fig5_synteny_cassettes.png",
    shell:
        "python src/05_make_figures.py --config {input.config}"

rule build_report_and_paper:
    input:
        summary="results/phase1_summary.json",
        stats="results/coselection_stats.json",
        fig1="results/fig1_coselection_heatmap.png",
        config="config/config.yaml",
    output:
        html="docs/index.html",
        pdf="paper/technical_note.pdf",
    shell:
        "python src/06_build_report.py --config {input.config}"
