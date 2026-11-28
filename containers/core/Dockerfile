# syntax=docker/dockerfile:1.7
# Build with repository root (.) as build context:
#   docker build -f containers/core/Dockerfile -t ghcr.io/jsede/pathogen-disco-core:2.0.0 .

FROM --platform=linux/amd64 python:3.12-slim-bookworm AS builder

COPY --from=ghcr.io/astral-sh/uv:0.6 /uv /uvx /usr/local/bin/

ENV UV_COMPILE_BYTECODE=1 \
    UV_LINK_MODE=copy \
    UV_PYTHON=/usr/local/bin/python3 \
    UV_PYTHON_DOWNLOADS=never

WORKDIR /app

COPY packages/pathogen-disco-core/pyproject.toml packages/pathogen-disco-core/uv.lock ./
RUN uv sync --frozen --no-dev --no-install-project

COPY packages/pathogen-disco-core/src ./src
RUN uv sync --frozen --no-dev --no-editable && \
    rm -rf /root/.cache/uv

FROM --platform=linux/amd64 python:3.12-slim-bookworm AS runtime

LABEL org.opencontainers.image.source="https://github.com/jsede/Pathogen-Disco" \
      org.opencontainers.image.title="pathogen-disco-core" \
      org.opencontainers.image.version="2.0.0" \
      org.opencontainers.image.description="pathogen-disco v2.0 core Python CLI (preflight, qc-host, build-orf-map, consensus, batch-qc, report, accounting, shadow-audit)"

ARG DEBIAN_FRONTEND=noninteractive

ENV PATH="/app/.venv/bin:$PATH" \
    PYTHONNOUSERSITE=1 \
    PYTHONDONTWRITEBYTECODE=1 \
    PYTHONUNBUFFERED=1 \
    LC_ALL=C.UTF-8 \
    LANG=C.UTF-8

RUN apt-get update && \
    apt-get install -y --no-install-recommends \
        procps \
        ca-certificates && \
    rm -rf /var/lib/apt/lists/*

COPY --from=builder /app/.venv /app/.venv

RUN chmod -R a+rX /app/.venv && \
    ps --version >/dev/null && \
    pathogen-disco --help >/dev/null

WORKDIR /tmp
