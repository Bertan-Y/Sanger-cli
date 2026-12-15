FROM rust:1-slim AS builder
RUN apt-get update && apt-get install -y --no-install-recommends python3 python3-pip python3-venv \
    && rm -rf /var/lib/apt/lists/*
WORKDIR /app
COPY pyproject.toml build_backend.py Cargo.toml Cargo.lock README.md LICENSE ./
COPY crates ./crates
COPY sanger_cli ./sanger_cli
RUN pip3 wheel --no-cache-dir --no-deps --wheel-dir /wheels .

FROM python:3.12-slim
LABEL org.opencontainers.image.source="https://github.com/Bertan-Y/Sanger-cli" \
      org.opencontainers.image.description="Sanger-CLI: Sanger/FASTQ QC, base re-calling, BLAST Excel reports" \
      org.opencontainers.image.licenses="MIT"
COPY --from=builder /wheels/*.whl /tmp/wheels/
RUN pip install --no-cache-dir /tmp/wheels/*.whl \
    && rm -rf /tmp/wheels \
    && useradd -m sanger
USER sanger
WORKDIR /data
ENTRYPOINT ["sanger-cli"]
