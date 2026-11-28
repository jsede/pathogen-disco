# syntax=docker/dockerfile:1.7
FROM --platform=linux/amd64 mambaorg/micromamba:2-debian12-slim

LABEL org.opencontainers.image.source="https://github.com/jsede/Pathogen-Disco" \
      org.opencontainers.image.title="pathogen-disco-assemble" \
      org.opencontainers.image.version="2.0.0" \
      org.opencontainers.image.description="De novo assembly (rnaviralSPAdes, metaSPAdes, MEGAHIT), Salmon/Bowtie2 quantification, and unassembled read recovery for pathogen-disco v2.0"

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
        python=3.11 \
        "spades>=3.15.5" \
        "megahit>=1.2.9" \
        salmon \
        "bowtie2>=2.5.4" \
        "samtools>=1.19" \
        "bbmap>=39.01" \
        "bedtools>=2.31.1" \
        "seqtk>=1.5" \
        seqkit \
        "pigz>=2.8" && \
    micromamba clean --all --yes && \
    rm -rf /root/.cache /tmp/* && \
    chmod -R a+rX /opt/conda

RUN ps --version >/dev/null && \
    gawk --version >/dev/null && \
    rnaviralspades.py --version && \
    metaspades.py --version && \
    megahit --version && \
    salmon --version && \
    bowtie2 --version >/dev/null && \
    samtools --version >/dev/null && \
    command -v pileup.sh >/dev/null && \
    bedtools --version && \
    command -v seqtk >/dev/null && \
    seqkit version && \
    pigz --version

USER $MAMBA_USER
WORKDIR /tmp
