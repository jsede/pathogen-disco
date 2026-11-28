# syntax=docker/dockerfile:1.7
FROM --platform=linux/amd64 mambaorg/micromamba:2-debian12-slim

LABEL org.opencontainers.image.source="https://github.com/jsede/Pathogen-Disco" \
      org.opencontainers.image.title="pathogen-disco-kmer" \
      org.opencontainers.image.version="2.0.0" \
      org.opencontainers.image.description="Pre-assembly k-mer cardinality gating (ntCard), Kraken2/Bracken profiling, Krona reporting, and vsearch dereplication for pathogen-disco v2.0"

USER root

ARG DEBIAN_FRONTEND=noninteractive

ENV PATH="/opt/conda/bin:$PATH" \
    PYTHONNOUSERSITE=1 \
    LC_ALL=C.UTF-8 \
    LANG=C.UTF-8

RUN apt-get update && \
    apt-get install -y --no-install-recommends \
        procps \
        ca-certificates \
        gawk && \
    rm -rf /var/lib/apt/lists/*

RUN micromamba install -y -n base --strict-channel-priority \
        -c conda-forge \
        -c bioconda \
        ntcard \
        "kraken2>=2.1.3" \
        bracken \
        "krona>=2.8.1" \
        vsearch \
        "seqtk>=1.5" \
        seqkit \
        "pigz>=2.8" && \
    micromamba clean --all --yes && \
    rm -rf /root/.cache /tmp/* && \
    chmod -R a+rX /opt/conda

RUN ps --version >/dev/null && \
    gawk --version >/dev/null && \
    ntcard --version && \
    kraken2 --version >/dev/null && \
    bracken -v && \
    command -v ktImportTaxonomy >/dev/null && \
    vsearch --version >/dev/null && \
    command -v seqtk >/dev/null && \
    seqkit version && \
    pigz --version

USER $MAMBA_USER
WORKDIR /tmp
