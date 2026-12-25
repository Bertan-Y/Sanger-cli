"""Multi-database BLAST providers (NCBI, BOLD, EMBL-EBI, DDBJ, UNITE, SILVA, GTDB, EzBioCloud, custom DBs)."""

from __future__ import annotations

import contextlib
import difflib
import gzip
import hashlib
import json
import os
import re
import shutil
import sqlite3
import subprocess
import tempfile
import threading
import time
import xml.etree.ElementTree as ET
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Any, Callable, Dict, Iterable, List, Optional, Sequence, Tuple

import requests

from . import _backend
from . import blast_excel as _blast_excel

from .blast_excel import (
    SUPPORTED_DATABASES,
    BlastHit,
    _parse_blast_xml,
    blast_sequence,
    clean_dna_sequence,
    parse_species_and_strain,
)
from .i18n import get_config_dir, load_config, save_config, t

BOLD_API_URL = "https://v4.boldsystems.org/index.php/API_Public/sequence"
EBI_BLAST_BASE_URL = "https://www.ebi.ac.uk/Tools/services/rest/ncbiblast"
DDBJ_BLAST_URL = "https://blast.ddbj.nig.ac.jp/api/blast"
RNACENTRAL_SEARCH_URL = "https://sequence-search.rnacentral.org/api"
EZBIOCLOUD_API_URL = "https://api.ezbiocloud.net/v1/identify"
DEFAULT_BLAST_EMAIL = "sanger-cli@example.org"

LOCAL_PROVIDERS = frozenset({"unite", "silva", "gtdb"})
REMOTE_PROVIDERS = frozenset({"ncbi", "bold", "ebi", "rnacentral", "ezbiocloud"})

_COMPLEMENT = str.maketrans(
    "ACGTUacgtuNnRrYySsWwKkMmBbVvDdHh",
    "TGCAAtgcaaNnYyRrSsWwMmKkVvBbHhDd",
)
_BLAST_DB_EXTS = (".nin", ".nhr", ".nsq", ".nal", ".00.nin", ".ndb")
_TR_ASCII = str.maketrans("ğĞüÜşŞıİöÖçÇ", "gGuUsSiIoOcC")

_RUST_INDEX_CACHE: Dict[Tuple[str, int, int], Any] = {}
_RUST_INDEX_LOCK = threading.Lock()

_ORIG_REQUESTS_GET = requests.get
_ORIG_REQUESTS_POST = requests.post
_HTTP_SESSION_LOCAL = threading.local()

_EBI_SUBMIT_LOCK = threading.Lock()
_EBI_LAST_SUBMIT_TS: float = 0.0


class EbiRateLimitError(RuntimeError):
    """Raised when EMBL-EBI BLAST rejects requests due to rate-limiting or fair-use policy."""


def _get_http_session() -> requests.Session:
    """Return a per-thread requests.Session for thread-safe connection pooling."""
    session = getattr(_HTTP_SESSION_LOCAL, "session", None)
    if session is None:
        session = requests.Session()
        _HTTP_SESSION_LOCAL.session = session
    return session


def _http_get(url: str, **kwargs: Any) -> requests.Response:
    """Perform HTTP GET via Session, respecting monkeypatched requests.get in tests."""
    if requests.get is not _ORIG_REQUESTS_GET:
        return requests.get(url, **kwargs)
    return _get_http_session().get(url, **kwargs)


def _http_post(url: str, **kwargs: Any) -> requests.Response:
    """Perform HTTP POST via Session, respecting monkeypatched requests.post in tests."""
    if requests.post is not _ORIG_REQUESTS_POST:
        return requests.post(url, **kwargs)
    return _get_http_session().post(url, **kwargs)


def _is_cache_disabled() -> bool:
    """Return True when SANGER_CLI_NO_CACHE disables the SQLite BLAST cache."""
    return os.environ.get("SANGER_CLI_NO_CACHE", "").strip().lower() in ("1", "true", "yes", "on")


def _get_blast_cache_path() -> Path:
    """Return path to the SQLite BLAST cache database."""
    return get_config_dir() / "blast_cache.sqlite"


def _ensure_cache_table(conn: sqlite3.Connection) -> None:
    conn.execute(
        """
        CREATE TABLE IF NOT EXISTS blast_cache (
            cache_key TEXT PRIMARY KEY,
            provider TEXT NOT NULL,
            database TEXT NOT NULL,
            hits_json TEXT NOT NULL,
            created_at REAL NOT NULL
        )
        """
    )


def _make_cache_key(
    provider: str,
    database: str,
    clean_seq: str,
    hitlist_size: int,
    entrez_query: Optional[str] = None,
) -> str:
    raw = (
        f"{provider}|{database}|{hitlist_size}|{(entrez_query or '').strip()}|{clean_seq}"
    ).encode("utf-8")
    return hashlib.sha256(raw).hexdigest()


def _cache_get(cache_key: str) -> Optional[List[BlastHit]]:
    """Fetch cached BlastHit list from SQLite, or return None on miss/disabled."""
    if _is_cache_disabled():
        return None
    db_path = _get_blast_cache_path()
    if not db_path.exists():
        return None
    try:
        with contextlib.closing(sqlite3.connect(str(db_path), timeout=10.0)) as conn:
            with conn:
                _ensure_cache_table(conn)
                row = conn.execute(
                    "SELECT hits_json FROM blast_cache WHERE cache_key = ?",
                    (cache_key,),
                ).fetchone()
        if not row:
            return None
        items = json.loads(row[0])
        return [BlastHit(**item) for item in items]
    except Exception:
        return None


def _cache_put(cache_key: str, provider: str, database: str, hits: Sequence[BlastHit]) -> None:
    """Store BlastHit list in the SQLite BLAST cache."""
    if _is_cache_disabled():
        return
    db_path = _get_blast_cache_path()
    try:
        db_path.parent.mkdir(parents=True, exist_ok=True)
        payload = json.dumps([asdict(h) for h in hits], ensure_ascii=False)
        with contextlib.closing(sqlite3.connect(str(db_path), timeout=10.0)) as conn:
            with conn:
                _ensure_cache_table(conn)
                conn.execute(
                    """
                    INSERT OR REPLACE INTO blast_cache
                        (cache_key, provider, database, hits_json, created_at)
                    VALUES (?, ?, ?, ?, ?)
                    """,
                    (cache_key, provider, database, payload, time.time()),
                )
                conn.commit()
    except Exception:
        pass


def clear_blast_cache() -> int:
    """Delete all cached BLAST entries from blast_cache.sqlite and return removed count."""
    db_path = _get_blast_cache_path()
    if not db_path.exists():
        return 0
    with contextlib.closing(sqlite3.connect(str(db_path), timeout=10.0)) as conn:
        with conn:
            _ensure_cache_table(conn)
            cur = conn.execute("DELETE FROM blast_cache")
            conn.commit()
            return cur.rowcount if cur.rowcount is not None and cur.rowcount >= 0 else 0


@dataclass(frozen=True)
class ProviderSpec:
    """Metadata for a supported BLAST/identification provider."""

    key: str
    default_db: str
    sub_dbs: Tuple[str, ...]
    is_local: bool
    name_key: str
    desc_key: str
    is_custom: bool = False
    display_name: str = ""
    display_desc: str = ""
    db_path: str = ""
    api_url: str = ""


PROVIDERS: Tuple[ProviderSpec, ...] = (
    ProviderSpec(
        key="ncbi",
        default_db="nt",
        sub_dbs=tuple(SUPPORTED_DATABASES.keys()),
        is_local=False,
        name_key="blast.prov.ncbi.name",
        desc_key="blast.prov.ncbi.desc",
    ),
    ProviderSpec(
        key="bold",
        default_db="COX1",
        sub_dbs=("COX1", "COX1_SPECIES", "COX1_SPECIES_PUBLIC", "ITS", "RBCL", "MATK"),
        is_local=False,
        name_key="blast.prov.bold.name",
        desc_key="blast.prov.bold.desc",
    ),
    ProviderSpec(
        key="ebi",
        default_db="em_ncr_std_pro",
        sub_dbs=(
            "em_ncr_std_pro",
            "em_std_pro",
            "em_ncr_std_fun",
            "em_std_fun",
            "em_std_pln",
            "em_all",
        ),
        is_local=False,
        name_key="blast.prov.ebi.name",
        desc_key="blast.prov.ebi.desc",
    ),
    ProviderSpec(
        key="rnacentral",
        default_db="whitelist-rrna-0",
        sub_dbs=("whitelist-rrna-0", "all"),
        is_local=False,
        name_key="blast.prov.rnacentral.name",
        desc_key="blast.prov.rnacentral.desc",
    ),
    ProviderSpec(
        key="unite",
        default_db="unite_its",
        sub_dbs=(),
        is_local=True,
        name_key="blast.prov.unite.name",
        desc_key="blast.prov.unite.desc",
    ),
    ProviderSpec(
        key="silva",
        default_db="silva_rrna",
        sub_dbs=(),
        is_local=True,
        name_key="blast.prov.silva.name",
        desc_key="blast.prov.silva.desc",
    ),
    ProviderSpec(
        key="gtdb",
        default_db="gtdb_ssu",
        sub_dbs=(),
        is_local=True,
        name_key="blast.prov.gtdb.name",
        desc_key="blast.prov.gtdb.desc",
    ),
    ProviderSpec(
        key="ezbiocloud",
        default_db="16S",
        sub_dbs=("16S",),
        is_local=False,
        name_key="blast.prov.ezbiocloud.name",
        desc_key="blast.prov.ezbiocloud.desc",
    ),
)

PROVIDER_MAP: Dict[str, ProviderSpec] = {spec.key: spec for spec in PROVIDERS}
PROVIDER_KEYS: Tuple[str, ...] = tuple(spec.key for spec in PROVIDERS)


def _slugify_custom_id(name: str, existing_ids: set[str]) -> str:
    ascii_name = name.translate(_TR_ASCII).lower()
    slug = re.sub(r"[^a-z0-9]+", "_", ascii_name).strip("_") or "db"
    base = slug if slug.startswith("custom_") else f"custom_{slug}"
    candidate = base
    suffix = 2
    while candidate in existing_ids or candidate in PROVIDER_MAP:
        candidate = f"{base}_{suffix}"
        suffix += 1
    return candidate


def load_custom_databases() -> List[Dict[str, str]]:
    """Load user-added custom BLAST databases from config.json."""
    cfg = load_config()
    raw = cfg.get("custom_blast_dbs", [])
    if not isinstance(raw, list):
        return []
    out: List[Dict[str, str]] = []
    for item in raw:
        if not isinstance(item, dict):
            continue
        db_id = str(item.get("id", "")).strip()
        name = str(item.get("name", "")).strip()
        if not db_id or not name:
            continue
        out.append(
            {
                "id": db_id,
                "name": name,
                "description": str(item.get("description", "")).strip(),
                "db_path": str(item.get("db_path", "")).strip(),
                "api_url": str(item.get("api_url", "")).strip(),
            }
        )
    return out


def add_custom_database(
    name: str,
    description: str = "",
    db_path: str = "",
    api_url: str = "",
) -> Dict[str, str]:
    """Persist a new custom BLAST database to config.json and return its metadata."""
    clean_name = (name or "").strip()
    if not clean_name:
        raise ValueError("Database name cannot be empty.")
    clean_path = (db_path or "").strip()
    clean_url = (api_url or "").strip()
    if not clean_path and not clean_url:
        raise ValueError("Either db_path or api_url must be provided.")

    existing = load_custom_databases()
    existing_ids = {d["id"] for d in existing}
    db_id = _slugify_custom_id(clean_name, existing_ids)
    entry = {
        "id": db_id,
        "name": clean_name,
        "description": (description or "").strip(),
        "db_path": clean_path,
        "api_url": clean_url,
    }
    cfg = load_config()
    cfg["custom_blast_dbs"] = [*existing, entry]
    save_config(cfg)
    return entry


def remove_custom_database(db_id: str) -> bool:
    """Remove a saved custom BLAST database by id from config.json."""
    target = (db_id or "").strip()
    if not target:
        return False
    existing = load_custom_databases()
    filtered = [d for d in existing if d["id"] != target]
    if len(filtered) == len(existing):
        return False
    cfg = load_config()
    cfg["custom_blast_dbs"] = filtered
    save_config(cfg)
    return True


def get_all_providers() -> Tuple[ProviderSpec, ...]:
    """Return the 8 built-in providers followed by any user-added custom databases."""
    custom_specs = [
        ProviderSpec(
            key=d["id"],
            default_db=d["id"],
            sub_dbs=(),
            is_local=bool(d["db_path"]) and not bool(d["api_url"]),
            name_key="",
            desc_key="",
            is_custom=True,
            display_name=d["name"],
            display_desc=d["description"],
            db_path=d["db_path"],
            api_url=d["api_url"],
        )
        for d in load_custom_databases()
    ]
    return (*PROVIDERS, *custom_specs)


def get_provider_spec(provider: str) -> Optional[ProviderSpec]:
    """Look up a built-in or custom ProviderSpec by key."""
    key = (provider or "").strip().lower()
    if key in PROVIDER_MAP:
        return PROVIDER_MAP[key]
    for spec in get_all_providers():
        if spec.key.lower() == key:
            return spec
    return None


def get_provider_label(provider: str) -> str:
    """Return localized display name for a provider key."""
    spec = get_provider_spec(provider)
    if not spec:
        return provider
    if spec.is_custom:
        return spec.display_name or spec.key
    return t(spec.name_key)


def get_provider_description(provider: str) -> str:
    """Return localized parenthetical description for a provider key."""
    spec = get_provider_spec(provider)
    if not spec:
        return ""
    if spec.is_custom:
        if spec.display_desc:
            return spec.display_desc
        return t("blast.custom.desc_remote") if spec.api_url and not spec.db_path else t("blast.custom.desc_local")
    return t(spec.desc_key)


def compute_workers(
    provider: str,
    num_samples: int,
    workers: Optional[int] = None,
) -> int:
    """Compute concurrent worker count based on provider type and CPU cores."""
    if num_samples <= 1:
        return 1
    if workers is not None and workers > 0:
        return max(1, min(num_samples, workers))
    cpu = os.cpu_count() or 2
    spec = get_provider_spec(provider)
    if provider in LOCAL_PROVIDERS or (spec is not None and spec.is_local):
        return min(num_samples, max(1, cpu))
    if provider == "ebi":
        return 1
    if provider == "rnacentral":
        return min(num_samples, 2)
    if provider == "ncbi":
        return min(num_samples, max(2, min(4, cpu)))
    return min(num_samples, max(2, min(8, cpu)))


def get_saved_db_path(provider: str) -> Optional[str]:
    """Return saved DB path from env var SANGER_CLI_DB_<PROVIDER> or config.json."""
    env_val = os.environ.get(f"SANGER_CLI_DB_{provider.upper()}", "").strip()
    if env_val:
        return env_val
    cfg = load_config()
    paths = cfg.get("blast_db_paths", {})
    if isinstance(paths, dict):
        val = str(paths.get(provider, "")).strip()
        if val:
            return val
    return None


def save_db_path(provider: str, db_path: str) -> Path:
    """Persist local DB path for a provider into config.json."""
    cfg = load_config()
    paths = cfg.get("blast_db_paths")
    if not isinstance(paths, dict):
        paths = {}
    paths[provider] = str(db_path)
    cfg["blast_db_paths"] = paths
    return save_config(cfg)


def get_ncbi_api_key() -> Optional[str]:
    """Return NCBI API key from NCBI_API_KEY env var or config.json."""
    env_key = os.environ.get("NCBI_API_KEY", "").strip()
    if env_key:
        return env_key
    cfg = load_config()
    direct = str(cfg.get("ncbi_api_key", "")).strip()
    if direct:
        return direct
    keys = cfg.get("api_keys", {})
    if isinstance(keys, dict):
        nested = str(keys.get("ncbi", "")).strip()
        if nested:
            return nested
    return None


def get_saved_api_key(provider: str = "ezbiocloud") -> Optional[str]:
    """Return saved API key from env var or config.json."""
    if provider == "ezbiocloud":
        env_key = os.environ.get("EZBIOCLOUD_API_KEY", "").strip()
        if env_key:
            return env_key
    env_generic = os.environ.get(f"SANGER_CLI_API_KEY_{provider.upper()}", "").strip()
    if env_generic:
        return env_generic
    cfg = load_config()
    keys = cfg.get("api_keys", {})
    if isinstance(keys, dict):
        val = str(keys.get(provider, "")).strip()
        if val:
            return val
    return None


def save_api_key(provider: str, api_key: str) -> Path:
    """Persist API key for a provider into config.json."""
    cfg = load_config()
    keys = cfg.get("api_keys")
    if not isinstance(keys, dict):
        keys = {}
    keys[provider] = api_key.strip()
    cfg["api_keys"] = keys
    return save_config(cfg)


def get_saved_email() -> str:
    """Return configured BLAST contact email or DEFAULT_BLAST_EMAIL."""
    env_val = os.environ.get("SANGER_CLI_EMAIL", "").strip()
    if env_val:
        return env_val
    cfg = load_config()
    val = str(cfg.get("blast_email", "")).strip()
    return val or DEFAULT_BLAST_EMAIL


def has_custom_email() -> bool:
    """Return True if a custom BLAST email is set via env var or config.json."""
    if os.environ.get("SANGER_CLI_EMAIL", "").strip():
        return True
    return bool(str(load_config().get("blast_email", "")).strip())


def save_email(email: str) -> str:
    """Persist custom BLAST email or reset to DEFAULT_BLAST_EMAIL on empty/'auto'."""
    cleaned = (email or "").strip()
    cfg = load_config()
    if not cleaned or cleaned.lower() in ("auto", "otomatik"):
        cfg.pop("blast_email", None)
        save_config(cfg)
        return DEFAULT_BLAST_EMAIL
    if "@" not in cleaned or "." not in cleaned:
        raise ValueError("Geçersiz e-posta adresi formatı.")
    cfg["blast_email"] = cleaned
    save_config(cfg)
    return cleaned


def _clean_sequence(sequence: str) -> str:
    clean_seq = clean_dna_sequence(sequence)
    if len(clean_seq) < 20:
        raise ValueError("BLAST sorgusu için dizi en az 20 baz uzunluğunda olmalıdır.")
    return clean_seq


def _reverse_complement(seq: str) -> str:
    return seq.translate(_COMPLEMENT)[::-1]


def parse_fasta_header(header: str, provider: str = "local") -> Tuple[str, str, str, str]:
    """Parse a FASTA header into (accession, species, strain, hit_def)."""
    raw = header.lstrip(">").strip()
    if not raw:
        return "-", "-", "-", "-"

    if provider == "unite":
        # e.g. SH1144123.09FU_KY101733_reps|k__Fungi;...;s__Aspergillus_niger
        # or Aspergillus_niger|KY101733|SH1144123.09FU|reps|k__Fungi;...;s__Aspergillus_niger
        parts = raw.split("|")
        acc = "-"
        for part in parts:
            if part.startswith("SH") or re.match(r"^[A-Z]{1,4}\d{5,}", part):
                acc = part
                break
        if acc == "-":
            acc = parts[0].split()[0]

        lineage = parts[-1] if ";" in parts[-1] else raw
        species = "-"
        m_sp = re.search(r"(?:^|;)s__([^;|]+)", lineage)
        if m_sp and m_sp.group(1).lower() not in ("unidentified", "sp", "incertae_sedis"):
            species = m_sp.group(1).replace("_", " ").strip()
        else:
            m_g = re.search(r"(?:^|;)g__([^;|]+)", lineage)
            if m_g:
                species = f"{m_g.group(1).replace('_', ' ').strip()} sp."
        if species == "-":
            species, _ = parse_species_and_strain(raw.replace("|", " ").replace("_", " "))
        _, strain = parse_species_and_strain(raw.replace("|", " "))
        return acc, species or "-", strain, raw

    if provider == "silva":
        # e.g. AB001724.1.1500 Bacteria;Proteobacteria;...;Escherichia-Shigella;Escherichia coli
        tokens = raw.split(None, 1)
        acc = tokens[0]
        rest = tokens[1] if len(tokens) > 1 else ""
        if ";" in rest:
            taxa = [seg.strip() for seg in rest.split(";") if seg.strip()]
            species = taxa[-1] if taxa else "-"
        else:
            species, _ = parse_species_and_strain(rest)
        _, strain = parse_species_and_strain(rest)
        return acc, species or "-", strain, raw

    if provider == "gtdb":
        # e.g. RS_GCF_000005845.2 d__Bacteria;...;g__Escherichia;s__Escherichia coli
        tokens = raw.split(None, 1)
        acc = tokens[0]
        rest = tokens[1] if len(tokens) > 1 else ""
        species = "-"
        m_sp = re.search(r"(?:^|;)s__([^;]+)", rest)
        if m_sp:
            species = m_sp.group(1).replace("_", " ").strip()
        else:
            m_g = re.search(r"(?:^|;)g__([^;]+)", rest)
            if m_g:
                species = f"{m_g.group(1).replace('_', ' ').strip()} sp."
        if species == "-":
            species, _ = parse_species_and_strain(rest)
        _, strain = parse_species_and_strain(rest)
        return acc, species or "-", strain, raw

    # Generic / local / ezbiocloud FASTA
    tokens = raw.split(None, 1)
    acc = tokens[0]
    rest = tokens[1] if len(tokens) > 1 else acc
    species, strain = parse_species_and_strain(rest)
    return acc, species, strain, raw


def _iter_fasta(fasta_path: Path) -> Iterable[Tuple[str, str]]:
    """Yield (header, sequence) pairs from a plain or gzipped FASTA file."""
    opener = gzip.open if fasta_path.suffix.lower() == ".gz" else open
    header: Optional[str] = None
    chunks: List[str] = []
    with opener(fasta_path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    yield header, "".join(chunks).upper()
                header = line[1:].strip()
                chunks = []
            else:
                chunks.append(line)
        if header is not None:
            yield header, "".join(chunks).upper()


def _kmer_set(seq: str, k: int = 8) -> set[str]:
    if len(seq) < k:
        return {seq} if seq else set()
    return {seq[i : i + k] for i in range(len(seq) - k + 1)}


def _match_fasta_python(
    clean_seq: str,
    fasta_path: Path,
    provider: str = "local",
    hitlist_size: int = 10,
) -> List[BlastHit]:
    """Pure-Python k-mer prefilter + SequenceMatcher alignment against a local FASTA."""
    k = 8 if len(clean_seq) >= 24 else 5
    q_kmers = _kmer_set(clean_seq, k)
    rc_seq = _reverse_complement(clean_seq)
    rc_kmers = _kmer_set(rc_seq, k)

    scored_candidates: List[Tuple[int, str, str, bool]] = []
    for header, ref_seq in _iter_fasta(fasta_path):
        clean_ref = clean_dna_sequence(ref_seq)
        if not clean_ref:
            continue
        r_kmers = _kmer_set(clean_ref, k)
        fwd_shared = len(q_kmers & r_kmers)
        rev_shared = len(rc_kmers & r_kmers)
        use_rc = rev_shared > fwd_shared
        best_shared = rev_shared if use_rc else fwd_shared
        scored_candidates.append((best_shared, header, clean_ref, use_rc))

    if not scored_candidates:
        return []

    scored_candidates.sort(key=lambda item: item[0], reverse=True)
    top_pool = scored_candidates[: max(25, hitlist_size * 5)]

    raw_hits: List[Tuple[float, float, BlastHit]] = []
    qlen = len(clean_seq)
    for _shared, header, ref_seq, use_rc in top_pool:
        q_target = rc_seq if use_rc else clean_seq
        sm = difflib.SequenceMatcher(None, q_target, ref_seq, autojunk=False)
        blocks = sm.get_matching_blocks()
        matched_bases = sum(b.size for b in blocks if b.size > 0)
        if matched_bases == 0:
            continue

        # Approximate alignment span on query
        non_zero = [b for b in blocks if b.size > 0]
        q_span = (non_zero[-1].a + non_zero[-1].size) - non_zero[0].a
        r_span = (non_zero[-1].b + non_zero[-1].size) - non_zero[0].b
        align_len = max(matched_bases, q_span, r_span, 1)

        identity_pct = round((matched_bases / align_len) * 100.0, 2)
        query_cover_pct = round(min(100.0, (q_span / max(1, qlen)) * 100.0), 2)
        mismatches = max(0, min(q_span, r_span) - matched_bases)
        gaps = max(0, abs(q_span - r_span))
        bit_score = round(matched_bases * 2.0 - mismatches * 3.0 - gaps * 2.0, 1)
        bit_score = max(0.0, bit_score)
        evalue = "0.0" if identity_pct >= 98.0 and matched_bases >= 100 else f"{max(1e-180, 10.0 ** (-bit_score / 10.0)):.2e}"

        acc, species, strain, hit_def = parse_fasta_header(header, provider=provider)
        hit = BlastHit(
            rank=0,
            accession=acc,
            species=species,
            strain=strain,
            identity_pct=identity_pct,
            query_cover_pct=query_cover_pct,
            evalue=evalue,
            bit_score=bit_score,
            align_len=align_len,
            mismatches=mismatches,
            gaps=gaps,
            hit_def=hit_def,
        )
        raw_hits.append((identity_pct, bit_score, hit))

    raw_hits.sort(key=lambda item: (item[0], item[1]), reverse=True)
    results: List[BlastHit] = []
    for idx, (_, _, hit) in enumerate(raw_hits[:hitlist_size], 1):
        hit.rank = idx
        results.append(hit)
    return results


def _get_rust_fasta_index(fasta_path: Path) -> Any:
    """Return a cached Rust ``PyLocalFastaIndex`` keyed by ``(resolved_path, mtime_ns, size)``."""
    core = _backend.get_core_module()
    if core is None:
        raise RuntimeError("Rust core module is not active.")
    resolved = fasta_path.expanduser().resolve()
    st = resolved.stat()
    cache_key = (str(resolved), st.st_mtime_ns, st.st_size)
    with _RUST_INDEX_LOCK:
        cached = _RUST_INDEX_CACHE.get(cache_key)
        if cached is not None:
            return cached
        idx = core.PyLocalFastaIndex.from_file(str(resolved))
        _RUST_INDEX_CACHE[cache_key] = idx
        return idx


def _raw_hits_to_blast_hits(
    raw_hits: Sequence[Dict[str, Any]],
    provider: str,
    hitlist_size: int,
) -> List[BlastHit]:
    results: List[BlastHit] = []
    for rank_idx, item in enumerate(raw_hits[:hitlist_size], 1):
        header = str(item.get("header", ""))
        acc, species, strain, hit_def = parse_fasta_header(header, provider=provider)
        results.append(
            BlastHit(
                rank=rank_idx,
                accession=acc,
                species=species,
                strain=strain,
                identity_pct=float(item.get("identity_pct", 0.0)),
                query_cover_pct=float(item.get("query_cover_pct", 0.0)),
                evalue=str(item.get("evalue", "1.0")),
                bit_score=float(item.get("bit_score", 0.0)),
                align_len=int(item.get("align_len", 0)),
                mismatches=int(item.get("mismatches", 0)),
                gaps=int(item.get("gaps", 0)),
                hit_def=hit_def,
            )
        )
    return results


def _match_fasta_rust(
    clean_seq: str,
    fasta_path: Path,
    provider: str = "local",
    hitlist_size: int = 10,
) -> List[BlastHit]:
    """Rust 2-bit k-mer + affine-gap Banded Smith-Waterman search against a local FASTA."""
    idx = _get_rust_fasta_index(fasta_path)
    raw_hits = idx.search(clean_seq, hitlist_size=hitlist_size)
    return _raw_hits_to_blast_hits(raw_hits, provider=provider, hitlist_size=hitlist_size)


def match_fasta_batch(
    sequences: Sequence[str],
    fasta_path: Path,
    provider: str = "local",
    hitlist_size: int = 10,
) -> List[List[BlastHit]]:
    """Batch local FASTA search using Rust rayon index when active, else pure Python."""
    cleaned = [_clean_sequence(s) for s in sequences]
    if _backend.is_rust_active():
        idx = _get_rust_fasta_index(fasta_path)
        batch_raw = idx.search_batch(cleaned, hitlist_size=hitlist_size)
        return [
            _raw_hits_to_blast_hits(raw_hits, provider=provider, hitlist_size=hitlist_size)
            for raw_hits in batch_raw
        ]
    return [
        _match_fasta_python(seq, fasta_path, provider=provider, hitlist_size=hitlist_size)
        for seq in cleaned
    ]


def _is_blast_db(db_path: str) -> bool:
    return any(Path(f"{db_path}{ext}").exists() for ext in _BLAST_DB_EXTS)


def _parse_blast6_tsv(
    tsv_text: str,
    provider: str,
    max_hits: int,
    query_len: Optional[int] = None,
) -> List[BlastHit]:
    hits: List[BlastHit] = []
    for idx, line in enumerate(tsv_text.splitlines(), 1):
        if idx > max_hits or not line.strip():
            break
        cols = line.split("\t")
        if len(cols) < 12:
            continue
        sseqid = cols[1]
        pident = round(float(cols[2]), 2)
        align_len = max(1, int(float(cols[3])))
        mismatches = int(float(cols[4]))
        gaps = int(float(cols[5]))
        qstart = int(float(cols[6]))
        qend = int(float(cols[7]))
        evalue = cols[10].strip()
        bit_score = round(float(cols[11]), 1)
        denom = max(1, query_len if query_len is not None and query_len > 0 else align_len)
        qcov = round(min(100.0, (abs(qend - qstart) + 1) / denom * 100.0), 2)
        acc, species, strain, hit_def = parse_fasta_header(sseqid, provider=provider)
        hits.append(
            BlastHit(
                rank=idx,
                accession=acc,
                species=species,
                strain=strain,
                identity_pct=pident,
                query_cover_pct=qcov,
                evalue=evalue,
                bit_score=bit_score,
                align_len=align_len,
                mismatches=mismatches,
                gaps=gaps,
                hit_def=hit_def,
            )
        )
    return hits


def query_local_db(
    sequence: str,
    provider: str = "local",
    db_path: Optional[str] = None,
    hitlist_size: int = 10,
) -> List[BlastHit]:
    """Query a local FASTA or BLAST+ database using blastn, vsearch, or pure-Python fallback."""
    clean_seq = _clean_sequence(sequence)
    resolved_str = (db_path or get_saved_db_path(provider) or "").strip()
    if not resolved_str:
        raise ValueError(
            f"Lokal veritabanı yolu belirtilmedi ({provider}). "
            f"--db-path veya SANGER_CLI_DB_{provider.upper()} kullanın."
        )

    p = Path(resolved_str).expanduser()
    is_bdb = _is_blast_db(str(p))
    if not is_bdb and not p.is_file():
        raise FileNotFoundError(f"Veritabanı dosyası bulunamadı: {p}")

    blastn_bin = shutil.which("blastn")
    if blastn_bin and (is_bdb or p.is_file()):
        with tempfile.TemporaryDirectory() as tmpdir:
            q_fa = Path(tmpdir) / "query.fasta"
            q_fa.write_text(f">query\n{clean_seq}\n", encoding="utf-8")
            cmd = [
                blastn_bin,
                "-query",
                str(q_fa),
                "-db" if is_bdb else "-subject",
                str(p),
                "-outfmt",
                "5",
                "-max_target_seqs",
                str(hitlist_size),
            ]
            proc = subprocess.run(cmd, capture_output=True, text=True, check=False)
            if proc.returncode == 0 and "<BlastOutput>" in proc.stdout:
                hits = _parse_blast_xml(proc.stdout, max_hits=hitlist_size)
                if provider in LOCAL_PROVIDERS:
                    for hit in hits:
                        header_src = hit.hit_def or hit.accession
                        acc, species, strain, hit_def = parse_fasta_header(
                            header_src, provider=provider
                        )
                        hit.accession = acc
                        hit.species = species
                        hit.strain = strain
                        hit.hit_def = hit_def
                return hits

    vsearch_bin = shutil.which("vsearch")
    if vsearch_bin and p.is_file():
        with tempfile.TemporaryDirectory() as tmpdir:
            q_fa = Path(tmpdir) / "query.fasta"
            out_tsv = Path(tmpdir) / "out.tsv"
            q_fa.write_text(f">query\n{clean_seq}\n", encoding="utf-8")
            cmd = [
                vsearch_bin,
                "--usearch_global",
                str(q_fa),
                "--db",
                str(p),
                "--id",
                "0.7",
                "--strand",
                "both",
                "--maxhits",
                str(hitlist_size),
                "--blast6out",
                str(out_tsv),
                "--quiet",
            ]
            proc = subprocess.run(cmd, capture_output=True, text=True, check=False)
            if proc.returncode == 0 and out_tsv.is_file():
                return _parse_blast6_tsv(
                    out_tsv.read_text(encoding="utf-8", errors="replace"),
                    provider=provider,
                    max_hits=hitlist_size,
                    query_len=len(clean_seq),
                )

    if not p.is_file():
        raise RuntimeError(
            f"blastn ikili dosyası bulunamadı ve '{p}' düz FASTA dosyası değil."
        )
    if _backend.is_rust_active():
        return _match_fasta_rust(clean_seq, p, provider=provider, hitlist_size=hitlist_size)
    return _match_fasta_python(clean_seq, p, provider=provider, hitlist_size=hitlist_size)


def query_bold(
    sequence: str,
    database: str = "COX1",
    hitlist_size: int = 10,
    timeout: int = 45,
) -> List[BlastHit]:
    """Query BOLD Systems Identification Engine API and return BlastHit list."""
    clean_seq = _clean_sequence(sequence)
    resp = _http_get(
        BOLD_API_URL,
        params={"db": database or "COX1", "sequence": clean_seq},
        timeout=timeout,
    )
    resp.raise_for_status()
    body = resp.text.strip()
    if not body:
        return []

    lower_body = body.lower()
    if (
        "bold public offline" in lower_body
        or lower_body.startswith("<!doctype html")
        or lower_body.startswith("<html")
        or "<html" in lower_body[:200]
    ):
        raise RuntimeError(
            "BOLD Systems Public Identification API is currently offline (v4->v5 migration)."
        )

    hits: List[BlastHit] = []
    if body.startswith("{") or body.startswith("["):
        data = resp.json()
        records = data if isinstance(data, list) else data.get("top_matched_records", data.get("records", []))
        for idx, rec in enumerate(records[:hitlist_size], 1):
            if not isinstance(rec, dict):
                continue
            acc = str(rec.get("ID") or rec.get("processid") or rec.get("accession") or "-")
            tax = str(rec.get("taxonomicidentification") or rec.get("species") or "-")
            sim_raw = float(rec.get("similarity") or rec.get("identity") or 0.0)
            id_pct = round(sim_raw * 100.0 if sim_raw <= 1.0 else sim_raw, 2)
            strain = str(rec.get("catalognum") or rec.get("voucher") or "-")
            title = str(rec.get("sequencedescription") or f"{tax} [{acc}]").strip()
            hits.append(
                BlastHit(
                    rank=idx,
                    accession=acc,
                    species=tax or "-",
                    strain=strain or "-",
                    identity_pct=id_pct,
                    query_cover_pct=100.0,
                    evalue="0.0",
                    bit_score=round(id_pct * len(clean_seq) / 100.0, 1),
                    align_len=len(clean_seq),
                    mismatches=max(0, int(round(len(clean_seq) * (1.0 - id_pct / 100.0)))),
                    gaps=0,
                    hit_def=title,
                )
            )
        return hits

    # XML response (<bold_records><record>...)
    root = ET.fromstring(body)
    for idx, rec_el in enumerate(root.findall(".//record")[:hitlist_size], 1):
        acc = (rec_el.findtext("ID") or rec_el.findtext("processid") or "-").strip()
        tax = (rec_el.findtext("taxonomicidentification") or "-").strip()
        sim_txt = (rec_el.findtext("similarity") or "0").strip()
        try:
            sim_raw = float(sim_txt)
        except ValueError:
            sim_raw = 0.0
        id_pct = round(sim_raw * 100.0 if sim_raw <= 1.0 else sim_raw, 2)
        strain = (
            rec_el.findtext(".//specimen/catalognum")
            or rec_el.findtext(".//specimen/voucher")
            or "-"
        ).strip()
        seq_desc = (rec_el.findtext("sequencedescription") or "").strip()
        title = f"{tax} {seq_desc}".strip() or acc
        hits.append(
            BlastHit(
                rank=idx,
                accession=acc,
                species=tax or "-",
                strain=strain or "-",
                identity_pct=id_pct,
                query_cover_pct=100.0,
                evalue="0.0",
                bit_score=round(id_pct * len(clean_seq) / 100.0, 1),
                align_len=len(clean_seq),
                mismatches=max(0, int(round(len(clean_seq) * (1.0 - id_pct / 100.0)))),
                gaps=0,
                hit_def=title,
            )
        )
    return hits


_EBI_DB_ALIASES: Dict[str, str] = {
    "ena_sequence": "em_all",
    "ena_rRNA": "em_ncr_std",
    "em_rel_std": "em_all",
}
_EBI_LIMIT_VALUES: Tuple[int, ...] = (0, 5, 10, 20, 50, 100, 150, 200, 250, 500, 750, 1000)
_EBI_TRANSIENT_STATUS_CODES = frozenset({500, 502, 503, 504})
_EBI_TRANSIENT_BACKOFFS: Tuple[float, ...] = (3.0, 6.0, 12.0)


def _snap_ebi_limit(n: int) -> str:
    """Snap hitlist limit to the smallest discrete EBI ncbiblast value >= n."""
    if n <= 5:
        return "5"
    for val in _EBI_LIMIT_VALUES:
        if val >= n:
            return str(val)
    return "1000"


def _extract_ebi_error(text_or_resp: Any) -> str:
    """Extract <description> text from an EMBL-EBI XML error response or return clean HTML error."""
    raw_val = text_or_resp if isinstance(text_or_resp, str) else getattr(text_or_resp, "text", "")
    raw = (raw_val or "").strip()
    if not raw:
        return "Unknown error"
    try:
        root = ET.fromstring(raw)
        for elem in root.iter():
            tag = elem.tag.split("}", 1)[-1]
            if tag == "description" and elem.text and elem.text.strip():
                return elem.text.strip()
    except ET.ParseError:
        pass
    match = re.search(r"<description[^>]*>(.*?)</description>", raw, re.DOTALL | re.IGNORECASE)
    if match and match.group(1).strip():
        return match.group(1).strip()
    lower_raw = raw.lower()
    if lower_raw.startswith("<!doctype html") or lower_raw.startswith("<html"):
        return "EMBL-EBI sunucusu geçici hata verdi / temporary server error (HTML response)"
    return raw[:300]


def _parse_ebi_xml(xml_text: str, query_len: int, max_hits: int = 10) -> List[BlastHit]:
    """Parse EMBL-EBI <EBIApplicationResult> XML into a list of BlastHit objects."""
    if not xml_text or not xml_text.strip() or max_hits <= 0:
        return []
    root = ET.fromstring(xml_text)
    hit_elements = [el for el in root.iter() if el.tag.split("}", 1)[-1] == "hit"]

    hits: List[BlastHit] = []
    for hit_el in hit_elements:
        if len(hits) >= max_hits:
            break
        alignment_el = next(
            (el for el in hit_el.iter() if el.tag.split("}", 1)[-1] == "alignment"),
            None,
        )
        if alignment_el is None:
            continue

        accession = (hit_el.attrib.get("ac") or hit_el.attrib.get("id") or "-").strip() or "-"
        hit_def = (hit_el.attrib.get("description") or accession).strip() or accession
        species, strain = parse_species_and_strain(hit_def)

        fields = {child.tag.split("}", 1)[-1]: child for child in alignment_el}

        def _field_text(name: str, default: str) -> str:
            el = fields.get(name)
            if el is None or el.text is None:
                return default
            val = el.text.strip()
            return val if val else default

        try:
            identity_pct = round(float(_field_text("identity", "0")), 2)
        except ValueError:
            identity_pct = 0.0
        try:
            bit_score = round(float(_field_text("bits", "0")), 1)
        except ValueError:
            bit_score = 0.0
        evalue = _field_text("expectation", "0.0")
        try:
            gaps = int(float(_field_text("gaps", "0")))
        except ValueError:
            gaps = 0

        query_seq_el = fields.get("querySeq")
        query_seq_text = (
            "".join((query_seq_el.text or "").split()) if query_seq_el is not None else ""
        )
        q_start = 0
        q_end = 0
        if query_seq_el is not None:
            try:
                q_start = int(query_seq_el.attrib.get("start", "0"))
                q_end = int(query_seq_el.attrib.get("end", "0"))
            except ValueError:
                q_start, q_end = 0, 0
        q_span = abs(q_end - q_start) + 1 if (q_start or q_end) else len(query_seq_text)
        align_len = len(query_seq_text) or q_span
        query_cover_pct = round(min(100.0, (q_span / max(1, query_len)) * 100.0), 2)
        mismatches = max(0, int(round(align_len * (1.0 - identity_pct / 100.0))) - gaps)

        hits.append(
            BlastHit(
                rank=len(hits) + 1,
                accession=accession,
                species=species,
                strain=strain,
                identity_pct=identity_pct,
                query_cover_pct=query_cover_pct,
                evalue=evalue,
                bit_score=bit_score,
                align_len=align_len,
                mismatches=mismatches,
                gaps=gaps,
                hit_def=hit_def,
            )
        )
    return hits


def _get_ebi_submit_delay(submit_delay: Optional[float]) -> float:
    """Return effective minimum delay (seconds) between EBI /run submissions."""
    if submit_delay is not None:
        return max(0.0, float(submit_delay))
    raw = os.environ.get("SANGER_CLI_EBI_DELAY", "3.0").strip()
    try:
        return max(0.0, float(raw))
    except ValueError:
        return 3.0


def _wait_ebi_submit_slot(delay: float) -> None:
    """Serialize EBI /run submissions so consecutive attempts are spaced by at least delay."""
    global _EBI_LAST_SUBMIT_TS
    with _EBI_SUBMIT_LOCK:
        if delay > 0.0 and _EBI_LAST_SUBMIT_TS > 0.0:
            elapsed = time.monotonic() - _EBI_LAST_SUBMIT_TS
            if elapsed < delay:
                time.sleep(delay - elapsed)
        _EBI_LAST_SUBMIT_TS = time.monotonic()


def _touch_ebi_submit_ts() -> None:
    """Record the timestamp of an EBI /run submission attempt."""
    global _EBI_LAST_SUBMIT_TS
    with _EBI_SUBMIT_LOCK:
        _EBI_LAST_SUBMIT_TS = time.monotonic()


def _is_ebi_rate_limit(status_code: int, text: str) -> bool:
    """Return True when an EBI response indicates HTTP 429 or a fair-use temporary block."""
    if status_code == 429:
        return True
    if status_code == 400:
        lower = (text or "").lower()
        return "temporarily blocked" in lower or "fair-use-policy" in lower
    return False


def _format_ebi_rate_limit_message(desc: str, status_code: int) -> str:
    """Build an actionable fair-use / rate-limit error message for EMBL-EBI BLAST."""
    email_note = (
        f" (currently using default {DEFAULT_BLAST_EMAIL})"
        if not has_custom_email()
        else ""
    )
    return (
        f"EMBL-EBI BLAST HTTP {status_code} (fair-use / rate-limit block): {desc}. "
        f"Please wait before retrying and set a real contact email via SANGER_CLI_EMAIL"
        f"{email_note} to comply with EMBL-EBI Fair-Use Policy."
    )


def _raise_for_ebi_status(resp: Any) -> None:
    """Raise a clear RuntimeError (or EbiRateLimitError) with XML error description on EBI 4xx/5xx."""
    status_code = getattr(resp, "status_code", 200)
    if status_code >= 400:
        raw_text = getattr(resp, "text", "")
        desc = _extract_ebi_error(raw_text)
        if _is_ebi_rate_limit(status_code, f"{raw_text}\n{desc}"):
            raise EbiRateLimitError(_format_ebi_rate_limit_message(desc, status_code))
        raise RuntimeError(f"EMBL-EBI BLAST HTTP {status_code}: {desc}")
    resp.raise_for_status()


def _ebi_get_with_retry(url: str, timeout: int) -> Any:
    """Perform an EBI GET request with exponential backoff retries on transient HTTP 5xx."""
    for transient_attempt in range(len(_EBI_TRANSIENT_BACKOFFS) + 1):
        resp = _http_get(url, timeout=timeout)
        status_code = getattr(resp, "status_code", 200)
        if (
            status_code in _EBI_TRANSIENT_STATUS_CODES
            and transient_attempt < len(_EBI_TRANSIENT_BACKOFFS)
        ):
            time.sleep(_EBI_TRANSIENT_BACKOFFS[transient_attempt])
            continue
        _raise_for_ebi_status(resp)
        return resp
    raise RuntimeError("EMBL-EBI BLAST HTTP request failed after retries.")


def query_ebi(
    sequence: str,
    database: str = "em_ncr_std_pro",
    hitlist_size: int = 10,
    email: Optional[str] = None,
    poll_interval: int = 5,
    max_wait_seconds: int = 600,
    timeout: int = 60,
    submit_delay: Optional[float] = None,
    max_retries: int = 2,
    retry_delay: Optional[float] = None,
) -> List[BlastHit]:
    """Submit sequence to EMBL-EBI NCBI BLAST REST API, poll status, and parse XML."""
    clean_seq = _clean_sequence(sequence)
    db_key = (database or "em_ncr_std_pro").strip()
    resolved_db = _EBI_DB_ALIASES.get(db_key, db_key)
    limit_str = _snap_ebi_limit(hitlist_size)
    resolved_email = (email or "").strip() or get_saved_email()

    effective_submit_delay = _get_ebi_submit_delay(submit_delay)
    effective_retry_delay = 20.0 if retry_delay is None else max(0.0, float(retry_delay))
    max_rate_limit_retries = max(0, int(max_retries))
    max_transient_retries = len(_EBI_TRANSIENT_BACKOFFS)
    rate_limit_retries = 0
    transient_retries = 0

    run_resp: Any = None
    while True:
        _wait_ebi_submit_slot(effective_submit_delay)
        run_resp = _http_post(
            f"{EBI_BLAST_BASE_URL}/run",
            data={
                "email": resolved_email,
                "program": "blastn",
                "task": "megablast",
                "stype": "dna",
                "sequence": clean_seq,
                "database": resolved_db,
                "alignments": limit_str,
                "scores": limit_str,
            },
            timeout=timeout,
        )
        _touch_ebi_submit_ts()

        status_code = getattr(run_resp, "status_code", 200)
        if status_code >= 400:
            raw_text = getattr(run_resp, "text", "")
            desc = _extract_ebi_error(raw_text)
            if _is_ebi_rate_limit(status_code, f"{raw_text}\n{desc}"):
                if rate_limit_retries < max_rate_limit_retries:
                    rate_limit_retries += 1
                    backoff = effective_retry_delay * rate_limit_retries
                    if backoff > 0.0:
                        time.sleep(backoff)
                    continue
                raise EbiRateLimitError(_format_ebi_rate_limit_message(desc, status_code))
            if (
                status_code in _EBI_TRANSIENT_STATUS_CODES
                and transient_retries < max_transient_retries
            ):
                backoff = _EBI_TRANSIENT_BACKOFFS[transient_retries]
                transient_retries += 1
                time.sleep(backoff)
                continue
            raise RuntimeError(f"EMBL-EBI BLAST HTTP {status_code}: {desc}")
        run_resp.raise_for_status()
        break

    job_id = run_resp.text.strip()
    if not job_id:
        raise RuntimeError("EMBL-EBI BLAST job ID alınamadı.")

    elapsed = 0
    consecutive_poll_errors = 0
    max_consecutive_poll_errors = 3
    while elapsed <= max_wait_seconds:
        try:
            st_resp = _ebi_get_with_retry(
                f"{EBI_BLAST_BASE_URL}/status/{job_id}",
                timeout=timeout,
            )
            consecutive_poll_errors = 0
        except requests.exceptions.RequestException:
            consecutive_poll_errors += 1
            if consecutive_poll_errors > max_consecutive_poll_errors:
                raise
            time.sleep(poll_interval)
            elapsed += poll_interval
            continue
        status = st_resp.text.strip().upper()
        if status == "FINISHED":
            xml_resp = _ebi_get_with_retry(
                f"{EBI_BLAST_BASE_URL}/result/{job_id}/xml",
                timeout=timeout,
            )
            if "<EBIApplicationResult" in xml_resp.text:
                return _parse_ebi_xml(
                    xml_resp.text,
                    query_len=len(clean_seq),
                    max_hits=hitlist_size,
                )
            return _parse_blast_xml(xml_resp.text, max_hits=hitlist_size)
        if status in ("FAILURE", "ERROR", "NOT_FOUND"):
            raise RuntimeError(f"EMBL-EBI BLAST başarısız oldu (status={status}, job={job_id}).")
        time.sleep(poll_interval)
        elapsed += poll_interval

    raise TimeoutError(f"EMBL-EBI BLAST zaman aşımı ({max_wait_seconds}s, job={job_id}).")


def _parse_json_hits(records: Sequence[Dict[str, Any]], qlen: int, hitlist_size: int) -> List[BlastHit]:
    hits: List[BlastHit] = []
    for idx, rec in enumerate(records[:hitlist_size], 1):
        acc = str(rec.get("accession") or rec.get("id") or "-")
        title = str(rec.get("title") or rec.get("description") or rec.get("taxon_name") or acc)
        species_raw = str(rec.get("species") or rec.get("taxon_name") or "").strip()
        strain_raw = str(rec.get("strain") or "").strip()
        if not species_raw:
            species_raw, parsed_strain = parse_species_and_strain(title)
            if not strain_raw:
                strain_raw = parsed_strain
        id_pct = round(float(rec.get("identity_pct") or rec.get("similarity") or rec.get("identity") or 0.0), 2)
        raw_cov = rec.get("query_cover_pct")
        if raw_cov is None:
            raw_cov = rec.get("coverage")
        cov_pct = round(float(raw_cov if raw_cov is not None else 100.0), 2)
        evalue = str(rec.get("evalue") or "0.0")
        bit_score = round(float(rec.get("bit_score") or rec.get("bitscore") or 0.0), 1)
        align_len = int(rec.get("align_len") or qlen)
        mismatches = int(rec.get("mismatches") or 0)
        gaps = int(rec.get("gaps") or 0)
        hits.append(
            BlastHit(
                rank=idx,
                accession=acc,
                species=species_raw or "-",
                strain=strain_raw or "-",
                identity_pct=id_pct,
                query_cover_pct=cov_pct,
                evalue=evalue,
                bit_score=bit_score,
                align_len=align_len,
                mismatches=mismatches,
                gaps=gaps,
                hit_def=title,
            )
        )
    return hits


def _ddbj_request(method: str, url: str, **kwargs: Any) -> requests.Response:
    """Execute an HTTP request against DDBJ BLAST API with clear network/SSL errors."""
    fn = _http_post if method.upper() == "POST" else _http_get
    try:
        resp = fn(url, **kwargs)
        resp.raise_for_status()
        return resp
    except requests.exceptions.SSLError as exc:
        raise RuntimeError(
            f"DDBJ BLAST API is currently unreachable from this network/endpoint (SSL error: {exc})."
        ) from exc
    except requests.exceptions.RequestException as exc:
        raise RuntimeError(
            f"DDBJ BLAST API is currently unreachable from this network/endpoint: {exc}"
        ) from exc


def query_ddbj(
    sequence: str,
    database: str = "ddbjall",
    hitlist_size: int = 10,
    poll_interval: int = 5,
    max_wait_seconds: int = 300,
    timeout: int = 30,
) -> List[BlastHit]:
    """Query DDBJ BLAST web API and return BlastHit list."""
    clean_seq = _clean_sequence(sequence)
    resp = _ddbj_request(
        "POST",
        DDBJ_BLAST_URL,
        json={
            "program": "blastn",
            "database": database or "ddbjall",
            "query": clean_seq,
            "format": "XML",
            "hitlist_size": hitlist_size,
        },
        timeout=timeout,
    )
    body = resp.text.strip()

    if body.lstrip().startswith("<?xml") or "<BlastOutput>" in body:
        return _parse_blast_xml(body, max_hits=hitlist_size)

    data = resp.json()
    if isinstance(data, dict) and "hits" in data:
        return _parse_json_hits(data["hits"], len(clean_seq), hitlist_size)

    job_id = None
    if isinstance(data, dict):
        job_id = data.get("requestId") or data.get("jobId") or data.get("rid")
    if not job_id:
        raise RuntimeError("DDBJ BLAST yanıtı çözümlenemedi.")

    elapsed = 0
    while elapsed <= max_wait_seconds:
        st_resp = _ddbj_request("GET", f"{DDBJ_BLAST_URL}/{job_id}", timeout=timeout)
        st_text = st_resp.text.strip()
        if st_text.lstrip().startswith("<?xml") or "<BlastOutput>" in st_text:
            return _parse_blast_xml(st_text, max_hits=hitlist_size)
        st_json = st_resp.json()
        status = str(st_json.get("status", "")).upper()
        if status in ("FINISHED", "DONE", "COMPLETED"):
            if "xml" in st_json:
                return _parse_blast_xml(str(st_json["xml"]), max_hits=hitlist_size)
            return _parse_json_hits(st_json.get("hits", []), len(clean_seq), hitlist_size)
        if status in ("FAILED", "ERROR"):
            raise RuntimeError(f"DDBJ BLAST başarısız oldu (job={job_id}).")
        time.sleep(poll_interval)
        elapsed += poll_interval

    raise TimeoutError(f"DDBJ BLAST zaman aşımı ({max_wait_seconds}s, job={job_id}).")


def _rnacentral_request(method: str, url: str, **kwargs: Any) -> requests.Response:
    """Execute an HTTP request against RNAcentral Sequence Search API."""
    fn = _http_post if method.upper() == "POST" else _http_get
    try:
        resp = fn(url, **kwargs)
    except requests.exceptions.RequestException as exc:
        raise RuntimeError(f"RNAcentral Sequence Search API unreachable: {exc}") from exc
    if resp.status_code == 429:
        raise RuntimeError(
            "RNAcentral Sequence Search rate limit exceeded (HTTP 429). Please retry later."
        )
    try:
        resp.raise_for_status()
    except requests.exceptions.RequestException as exc:
        raise RuntimeError(f"RNAcentral Sequence Search HTTP error: {exc}") from exc
    return resp


def query_rnacentral(
    sequence: str,
    database: str = "whitelist-rrna-0",
    hitlist_size: int = 10,
    poll_interval: int = 3,
    max_wait_seconds: int = 300,
    timeout: int = 30,
) -> List[BlastHit]:
    """Query RNAcentral Sequence Search REST API and return BlastHit list."""
    clean_seq = _clean_sequence(sequence)
    db = (database or "whitelist-rrna-0").strip()
    submit_payload: Dict[str, Any] = {
        "sequence": clean_seq,
        "databases": [] if db == "all" else [db],
        "rna_type_routing": True,
    }
    resp = _rnacentral_request(
        "POST",
        f"{RNACENTRAL_SEARCH_URL}/submit-job",
        json=submit_payload,
        timeout=timeout,
    )
    submit_data = resp.json()
    job_id = submit_data.get("job_id") if isinstance(submit_data, dict) else None
    if not job_id:
        raise RuntimeError("RNAcentral Sequence Search response missing job_id.")

    elapsed = 0
    step = poll_interval if poll_interval > 0 else 1
    while elapsed <= max_wait_seconds:
        st_resp = _rnacentral_request(
            "GET",
            f"{RNACENTRAL_SEARCH_URL}/job-status/{job_id}",
            timeout=timeout,
        )
        st_json = st_resp.json()
        status = str(st_json.get("status", "")).lower() if isinstance(st_json, dict) else ""
        if status in ("success", "partial_success"):
            break
        if status in ("error", "failed"):
            raise RuntimeError(
                f"RNAcentral Sequence Search job failed (status={status}, job={job_id})."
            )
        if poll_interval > 0:
            time.sleep(poll_interval)
        elapsed += step
    else:
        raise RuntimeError(
            f"RNAcentral Sequence Search timed out after {max_wait_seconds}s (job={job_id})."
        )

    res_resp = _rnacentral_request(
        "GET",
        f"{RNACENTRAL_SEARCH_URL}/job-results/{job_id}?size={hitlist_size}",
        timeout=timeout,
    )
    res_json = res_resp.json()
    entries = res_json.get("entries", []) if isinstance(res_json, dict) else []

    hits: List[BlastHit] = []
    for idx, entry in enumerate(entries[:hitlist_size], 1):
        acc = str(entry.get("rnacentral_id") or "-").strip() or "-"
        desc = str(entry.get("description") or "").strip()
        species, strain = parse_species_and_strain(desc)
        if species == "-" and desc:
            tokens = desc.split()
            species = " ".join(tokens[:2]) if len(tokens) >= 2 else tokens[0]

        raw_id = float(entry.get("identity") or 0.0)
        id_pct = round(raw_id * 100.0 if raw_id <= 1.0 else raw_id, 2)

        raw_cov = entry.get("query_coverage")
        qcov_val = float(raw_cov) if raw_cov is not None else 0.0
        cov_pct = round(qcov_val * 100.0 if qcov_val <= 1.0 else qcov_val, 2)

        raw_eval = entry.get("e_value")
        evalue = str(raw_eval) if raw_eval is not None else "0.0"
        bit_score = round(float(entry.get("score") or 0.0), 1)
        align_len = int(entry.get("alignment_length") or 0)
        gaps = int(entry.get("gap_count") or 0)
        match_count = entry.get("match_count")
        mismatches = (
            max(0, align_len - int(match_count) - gaps)
            if (align_len > 0 and match_count is not None)
            else 0
        )

        hits.append(
            BlastHit(
                rank=idx,
                accession=acc,
                species=species or "-",
                strain=strain or "-",
                identity_pct=id_pct,
                query_cover_pct=cov_pct,
                evalue=evalue,
                bit_score=bit_score,
                align_len=align_len,
                mismatches=mismatches,
                gaps=gaps,
                hit_def=desc or acc,
            )
        )
    return hits


def query_ezbiocloud(
    sequence: str,
    database: str = "16S",
    api_key: Optional[str] = None,
    db_path: Optional[str] = None,
    hitlist_size: int = 10,
    timeout: int = 30,
) -> List[BlastHit]:
    """Query EzBioCloud 16S identification API or fall back to a local 16S FASTA DB."""
    clean_seq = _clean_sequence(sequence)
    resolved_key = (api_key or get_saved_api_key("ezbiocloud") or "").strip()
    if resolved_key:
        resp = _http_post(
            EZBIOCLOUD_API_URL,
            headers={
                "Authorization": f"Bearer {resolved_key}",
                "x-api-key": resolved_key,
            },
            json={
                "sequence": clean_seq,
                "database": database or "16S",
                "max_hits": hitlist_size,
            },
            timeout=timeout,
        )
        resp.raise_for_status()
        data = resp.json()
        raw_hits = data if isinstance(data, list) else data.get("hits", data.get("results", []))
        return _parse_json_hits(raw_hits, len(clean_seq), hitlist_size)

    resolved_db = (db_path or get_saved_db_path("ezbiocloud") or "").strip()
    if resolved_db:
        return query_local_db(
            clean_seq,
            provider="ezbiocloud",
            db_path=resolved_db,
            hitlist_size=hitlist_size,
        )

    raise ValueError(
        "EzBioCloud için API anahtarı (EZBIOCLOUD_API_KEY / --api-key) "
        "veya lokal 16S FASTA yolu (--db-path) gereklidir."
    )


def query_custom_api(
    sequence: str,
    api_url: str,
    hitlist_size: int = 10,
    timeout: int = 45,
) -> List[BlastHit]:
    """Query a user-configured custom BLAST REST API endpoint."""
    clean_seq = _clean_sequence(sequence)
    resp = _http_post(
        api_url,
        json={"sequence": clean_seq, "hitlist_size": hitlist_size},
        timeout=timeout,
    )
    resp.raise_for_status()
    text = (resp.text or "").strip()
    if "<BlastOutput" in text:
        return _parse_blast_xml(text, max_hits=hitlist_size)
    data = resp.json()
    raw_hits = data.get("hits") if isinstance(data, dict) else data
    if not isinstance(raw_hits, list):
        return []
    hits: List[BlastHit] = []
    for idx, item in enumerate(raw_hits[:hitlist_size], 1):
        if not isinstance(item, dict):
            continue
        species = str(item.get("species") or item.get("taxon_name") or "").strip()
        strain = str(item.get("strain") or "").strip()
        hit_def = str(item.get("hit_def") or species or item.get("accession") or "").strip()
        if not species and hit_def:
            species, parsed_strain = parse_species_and_strain(hit_def)
            strain = strain or parsed_strain
        hits.append(
            BlastHit(
                rank=idx,
                accession=str(item.get("accession") or item.get("id") or f"CUSTOM_{idx}"),
                species=species,
                strain=strain,
                identity_pct=round(float(item.get("identity_pct", item.get("similarity", 0.0))), 2),
                query_cover_pct=round(float(item.get("query_cover_pct", item.get("coverage", 100.0))), 2),
                evalue=str(item.get("evalue", "0.0")),
                bit_score=round(float(item.get("bit_score", 0.0)), 1),
                align_len=int(item.get("align_len", len(clean_seq))),
                mismatches=int(item.get("mismatches", 0)),
                gaps=int(item.get("gaps", 0)),
                hit_def=hit_def,
            )
        )
    return hits


def query_provider(
    sequence: str,
    provider: str = "ncbi",
    database: Optional[str] = None,
    entrez_query: Optional[str] = None,
    hitlist_size: int = 10,
    db_path: Optional[str] = None,
    api_key: Optional[str] = None,
    email: Optional[str] = None,
    status_cb: Optional[Callable[[str], None]] = None,
) -> List[BlastHit]:
    """Dispatch a sequence query to the selected BLAST/identification provider."""
    prov = (provider or "ncbi").strip().lower()
    spec = get_provider_spec(prov)
    if spec is None:
        raise ValueError(f"Desteklenmeyen BLAST sağlayıcısı: {provider}")

    db = database or spec.default_db
    clean_seq = _clean_sequence(sequence)
    cache_db = (db_path or spec.db_path or "").strip() if spec.is_custom and (db_path or spec.db_path) else db
    cache_key = _make_cache_key(
        prov,
        cache_db,
        clean_seq,
        hitlist_size,
        entrez_query=entrez_query,
    )

    cached = _cache_get(cache_key)
    if cached is not None:
        return cached

    if spec.is_custom:
        resolved_path = (db_path or spec.db_path or "").strip()
        if resolved_path:
            hits = query_local_db(
                sequence,
                provider=prov,
                db_path=resolved_path,
                hitlist_size=hitlist_size,
            )
            _cache_put(cache_key, prov, cache_db, hits)
            return hits
        if spec.api_url:
            hits = query_custom_api(
                sequence,
                api_url=spec.api_url,
                hitlist_size=hitlist_size,
            )
            _cache_put(cache_key, prov, cache_db, hits)
            return hits
        raise ValueError(f"Özel veritabanı için yol veya API URL tanımlı değil: {provider}")

    if prov == "ncbi":
        ncbi_kwargs: Dict[str, Any] = {
            "database": db,
            "entrez_query": entrez_query,
            "hitlist_size": hitlist_size,
            "email": email,
            "api_key": api_key,
        }
        if status_cb is not None:
            ncbi_kwargs["status_cb"] = status_cb
        hits = _blast_excel.blast_sequence(sequence, **ncbi_kwargs)
    elif prov == "bold":
        hits = query_bold(sequence, database=db, hitlist_size=hitlist_size)
    elif prov == "ebi":
        hits = query_ebi(sequence, database=db, hitlist_size=hitlist_size, email=email)
    elif prov == "rnacentral":
        hits = query_rnacentral(sequence, database=db, hitlist_size=hitlist_size)
    elif prov == "ddbj":
        hits = query_ddbj(sequence, database=db, hitlist_size=hitlist_size)
    elif prov == "ezbiocloud":
        hits = query_ezbiocloud(
            sequence,
            database=db,
            api_key=api_key,
            db_path=db_path,
            hitlist_size=hitlist_size,
        )
    else:
        # Local providers: unite, silva, gtdb
        hits = query_local_db(
            sequence,
            provider=prov,
            db_path=db_path,
            hitlist_size=hitlist_size,
        )

    _cache_put(cache_key, prov, cache_db, hits)
    return hits
