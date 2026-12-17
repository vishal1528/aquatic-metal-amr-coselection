FROM mambaorg/micromamba:2.0.5

LABEL org.opencontainers.image.title="aquatic-metal-amr-coselection" \
      org.opencontainers.image.description="Reproducible pipeline for plasmid-borne MRG-ARG-intI1 co-selection analysis" \
      org.opencontainers.image.licenses="MIT"

WORKDIR /workspace
COPY --chown=$MAMBA_USER:$MAMBA_USER environment.yml /workspace/environment.yml

RUN micromamba install -y -n base -f /workspace/environment.yml && \
    micromamba clean --all --yes

ENV PATH="/opt/conda/bin:$PATH"
COPY --chown=$MAMBA_USER:$MAMBA_USER . /workspace

CMD ["snakemake", "-c4", "--printshellcmds"]
