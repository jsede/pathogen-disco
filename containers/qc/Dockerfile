# syntax=docker/dockerfile:1.7
FROM --platform=linux/amd64 mambaorg/micromamba:2-debian12-slim

LABEL org.opencontainers.image.source="https://github.com/jsede/Pathogen-Disco" \
      org.opencontainers.image.title="pathogen-disco-qc" \
      org.opencontainers.image.version="2.0.0" \
      org.opencontainers.image.description="Read QC, spike-in screening, SortMeRNA v4.3 fallback, MetaCOXI profiling, Hostile/Bowtie2 host depletion, and rDNA tagging for pathogen-disco v2.0"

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

RUN micromamba install -y -n base --channel-priority flexible \
        -c conda-forge \
        -c bioconda \
        python=3.11 \
        "fastp>=0.23.4" \
        "bbmap>=39.01" \
        "hostile>=1.1.0" \
        "bowtie2>=2.5.4" \
        "minimap2>=2.28" \
        "samtools>=1.19" \
        "bedtools>=2.31.1" \
        "sortmerna>=4.3.6,<4.4" \
        barrnap \
        hmmer \
        "seqtk>=1.5" \
        seqkit \
        "pigz>=2.8" && \
    micromamba clean --all --yes && \
    rm -rf /root/.cache /tmp/* && \
    chmod -R a+rX /opt/conda

RUN ps --version >/dev/null && \
    gawk --version >/dev/null && \
    fastp --version && \
    bbduk.sh --version >/dev/null 2>&1 && \
    hostile --version && \
    bowtie2 --version >/dev/null && \
    minimap2 --version && \
    samtools --version >/dev/null && \
    bedtools --version && \
    sortmerna --version && \
    barrnap --version && \
    hmmsearch -h >/dev/null && \
    command -v seqtk >/dev/null && \
    seqkit version && \
    pigz --version

USER $MAMBA_USER
WORKDIR /tmp
