"""Artifact provenance and streaming SHA-256 helpers for sanger-cli."""

from __future__ import annotations

import hashlib
from pathlib import Path
from typing import Any, Dict, Iterable, List, Optional, Tuple, Union

_CHUNK_SIZE = 65536  # 64 KiB

_EXT_KIND_MAP: Dict[str, str] = {
    ".xlsx": "xlsx",
    ".html": "html",
    ".htm": "html",
    ".vcf": "vcf",
    ".tsv": "tsv",
    ".csv": "csv",
    ".fasta": "fasta",
    ".fas": "fasta",
    ".fa": "fasta",
    ".fna": "fasta",
    ".fastq": "fastq",
    ".fq": "fastq",
    ".ab1": "ab1",
    ".json": "json",
    ".txt": "txt",
}


def sha256_file(path: Union[str, Path]) -> str:
    """Compute the lowercase hex SHA-256 digest of a file using 64 KB chunks."""
    digest = hashlib.sha256()
    with Path(path).open("rb") as fh:
        while True:
            chunk = fh.read(_CHUNK_SIZE)
            if not chunk:
                break
            digest.update(chunk)
    return digest.hexdigest()


def infer_artifact_kind(path: Union[str, Path]) -> str:
    """Infer a normalized artifact kind string from a file path extension."""
    suffix = Path(path).suffix.lower()
    if suffix == ".gz":
        # Support double-suffix compressed formats like .fastq.gz / .vcf.gz
        inner = Path(Path(path).stem).suffix.lower()
        if inner in _EXT_KIND_MAP:
            return _EXT_KIND_MAP[inner]
    return _EXT_KIND_MAP.get(suffix, "other")


def build_artifact_record(path: Union[str, Path], kind: Optional[str] = None) -> Dict[str, Any]:
    """Build a provenance record for an existing file artifact."""
    p = Path(path)
    return {
        "path": str(p),
        "kind": kind if kind is not None else infer_artifact_kind(p),
        "bytes": int(p.stat().st_size),
        "sha256": sha256_file(p),
    }


def collect_artifacts(
    items: Iterable[Union[str, Path, Tuple[Union[str, Path], Optional[str]], None]],
) -> List[Dict[str, Any]]:
    """Collect provenance records for existing artifacts, skipping missing entries safely."""
    records: List[Dict[str, Any]] = []
    for item in items:
        if item is None:
            continue
        if isinstance(item, tuple):
            raw_path, kind = item[0], (item[1] if len(item) > 1 else None)
            if raw_path is None:
                continue
        else:
            raw_path, kind = item, None
        p = Path(raw_path)
        if not p.is_file():
            continue
        try:
            records.append(build_artifact_record(p, kind=kind))
        except OSError:
            continue
    return records
