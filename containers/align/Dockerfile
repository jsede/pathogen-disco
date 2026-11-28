# syntax=docker/dockerfile:1.7
FROM --platform=linux/amd64 mambaorg/micromamba:2-debian12-slim

LABEL org.opencontainers.image.source="https://github.com/jsede/Pathogen-Disco" \
      org.opencontainers.image.title="pathogen-disco-align" \
      org.opencontainers.image.version="2.0.0" \
      org.opencontainers.image.description="BLAST+, DIAMOND, AMRFinderPlus, HMMER, Pyrodigal-gv, seqkit, TaxonKit, and minimap2 alignment container for pathogen-disco v2.0"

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
        "blast>=2.15" \
        "diamond>=2.1.13" \
        "ncbi-amrfinderplus>=4.0.3,<5" \
        "hmmer>=3.3" \
        pyrodigal-gv \
        seqkit \
        "taxonkit>=0.20.0" \
        "minimap2>=2.28" \
        "pigz>=2.8" && \
    micromamba clean --all --yes && \
    rm -rf /root/.cache /tmp/* && \
    chmod -R a+rX /opt/conda

RUN ps --version >/dev/null && \
    gawk --version >/dev/null && \
    blastn -version >/dev/null && \
    rpsblast -version >/dev/null && \
    diamond --version && \
    amrfinder --version && \
    hmmsearch -h >/dev/null && \
    pyrodigal-gv --version && \
    seqkit version && \
    taxonkit version && \
    minimap2 --version && \
    pigz --version

USER $MAMBA_USER
WORKDIR /tmp
