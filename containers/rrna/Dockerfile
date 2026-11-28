# syntax=docker/dockerfile:1.7
FROM --platform=linux/amd64 mambaorg/micromamba:2-debian12-slim

LABEL org.opencontainers.image.source="https://github.com/jsede/Pathogen-Disco" \
      org.opencontainers.image.title="pathogen-disco-rrna" \
      org.opencontainers.image.version="2.0.0" \
      org.opencontainers.image.description="CPU-only ONNX RiboDetector rRNA depletion container for pathogen-disco v2.0"

USER root

ARG DEBIAN_FRONTEND=noninteractive

ENV PATH="/opt/conda/bin:$PATH" \
    CONDA_OVERRIDE_CUDA="" \
    PYTHONNOUSERSITE=1 \
    LC_ALL=C.UTF-8 \
    LANG=C.UTF-8

RUN apt-get update && \
    apt-get install -y --no-install-recommends \
        procps \
        ca-certificates \
        gawk && \
    rm -rf /var/lib/apt/lists/*

RUN CONDA_OVERRIDE_CUDA="" micromamba install -y -n base --strict-channel-priority \
        -c conda-forge \
        -c bioconda \
        python=3.10 \
        "pytorch=*=*cpu*" \
        onnxruntime \
        ribodetector \
        "seqtk>=1.5" \
        "pigz>=2.8" && \
    micromamba clean --all --yes && \
    rm -rf /root/.cache /tmp/* && \
    chmod -R a+rX /opt/conda

RUN ps --version >/dev/null && \
    gawk --version >/dev/null && \
    ribodetector_cpu --help >/dev/null && \
    command -v seqtk >/dev/null && \
    pigz --version && \
    python -c "import pathlib, onnxruntime, ribodetector, torch; assert not torch.cuda.is_available(), 'CUDA must not be available in CPU container'; pkg_dir = pathlib.Path(ribodetector.__file__).parent; onnx_weights = list(pkg_dir.rglob('*.onnx')); assert onnx_weights, f'No bundled .onnx weights found under {pkg_dir}'; print('RiboDetector CPU ONNX OK:', onnxruntime.__version__, len(onnx_weights))"

USER $MAMBA_USER
WORKDIR /tmp
