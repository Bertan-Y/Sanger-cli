#!/usr/bin/env bash
set -euo pipefail

TARGET_DIR="${1:-$PWD}"
PYTHONPATH="/home/bertanyurteri/.gemini/antigravity/scratch/sanger-cli${PYTHONPATH:+:$PYTHONPATH}" \
  exec /usr/bin/python3 -m sanger_cli "$TARGET_DIR" "${@:2}"
