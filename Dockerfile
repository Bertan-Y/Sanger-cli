FROM python:3.12-slim
LABEL org.opencontainers.image.source="https://github.com/Bertan-Y/Sanger-cli" \
      org.opencontainers.image.description="Sanger-CLI: Sanger/FASTQ QC, base re-calling, BLAST Excel reports" \
      org.opencontainers.image.licenses="MIT"
WORKDIR /app
COPY pyproject.toml README.md LICENSE ./
COPY sanger_cli ./sanger_cli
RUN pip install --no-cache-dir . && useradd -m sanger
USER sanger
WORKDIR /data
ENTRYPOINT ["sanger-cli"]
