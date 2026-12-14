"""ABIF (.ab1) binary I/O and Sanger format conversions (FASTA / FASTQ)."""

from __future__ import annotations

import struct
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Dict, Iterable, List, Optional, Sequence, Tuple, Union

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

# ABIF binary constants
ABIF_MAGIC = b"ABIF"
HEADER_SIZE = 34
DIR_ENTRY_FMT = ">4sI2H4I"
DIR_ENTRY_SIZE = 28
FASTA_EXTENSIONS: Tuple[str, ...] = (".fasta", ".fas", ".fa", ".fna")

# ABIF element types
ETYPE_BYTE = 1
ETYPE_CHAR = 2
ETYPE_WORD = 3
ETYPE_SHORT = 4
ETYPE_LONG = 5
ETYPE_FLOAT = 7
ETYPE_DOUBLE = 8
ETYPE_PSTRING = 18
ETYPE_CSTRING = 19

_STRUCT_MAP: Dict[int, str] = {
    ETYPE_BYTE: "B",
    ETYPE_CHAR: "c",
    ETYPE_WORD: "H",
    ETYPE_SHORT: "h",
    ETYPE_LONG: "i",
    ETYPE_FLOAT: "f",
    ETYPE_DOUBLE: "d",
}


@dataclass
class DirEntry:
    """Represents a single 28-byte ABIF directory entry."""

    tag_name: str
    tag_num: int
    element_type: int
    element_size: int
    num_elements: int
    data_size: int
    data_offset: int
    data_handle: int = 0

    @property
    def key(self) -> str:
        return f"{self.tag_name}{self.tag_num}"

    def pack(self) -> bytes:
        tag_bytes = self.tag_name.encode("ascii")[:4].ljust(4, b" ")
        return struct.pack(
            DIR_ENTRY_FMT,
            tag_bytes,
            self.tag_num,
            self.element_type,
            self.element_size,
            self.num_elements,
            self.data_size,
            self.data_offset,
            self.data_handle,
        )


@dataclass
class AbifRecord:
    """Parsed representation of an AB1/ABIF chromatogram file."""

    path: Path
    sample_id: str
    version: int
    fwo: str
    sequence: str
    qualities: List[int]
    peak_locations: List[int]
    traces: Dict[str, List[int]]  # keys: 'G', 'A', 'T', 'C'
    raw_traces: List[List[int]]  # DATA9, DATA10, DATA11, DATA12
    p1am: List[int] = field(default_factory=list)
    p2am: List[int] = field(default_factory=list)
    p2ba: str = ""
    p1rl: List[int] = field(default_factory=list)
    p1wd: List[int] = field(default_factory=list)
    p2rl: List[int] = field(default_factory=list)
    spac1: float = 0.0
    spac3: float = 0.0
    sn_ratio: Tuple[int, ...] = ()
    noise: Tuple[float, ...] = ()
    b1pt: int = 0
    aspt: int = 0
    tags: Dict[str, Any] = field(default_factory=dict)


def _decode_entry_data(raw_bytes: bytes, entry: DirEntry) -> Any:
    """Decode raw ABIF bytes for a given DirEntry."""
    if entry.data_size <= 4:
        # Data is stored inline in the 4-byte data_offset field (big-endian)
        payload = struct.pack(">I", entry.data_offset)[: entry.data_size]
    else:
        payload = raw_bytes[entry.data_offset : entry.data_offset + entry.data_size]

    etype = entry.element_type
    nelem = entry.num_elements

    if etype == ETYPE_CHAR:
        return payload
    if etype == ETYPE_BYTE:
        return list(payload)
    if etype == ETYPE_PSTRING:
        if not payload:
            return ""
        plen = payload[0]
        return payload[1 : 1 + plen].decode("latin-1", errors="replace")
    if etype == ETYPE_CSTRING:
        return payload.split(b"\x00", 1)[0].decode("latin-1", errors="replace")

    fmt_char = _STRUCT_MAP.get(etype)
    if fmt_char:
        fmt = f">{nelem}{fmt_char}"
        expected = struct.calcsize(fmt)
        if len(payload) >= expected:
            vals = struct.unpack(fmt, payload[:expected])
            return vals[0] if nelem == 1 else list(vals)

    return payload


def _parse_directory(raw_bytes: bytes) -> Tuple[int, List[DirEntry]]:
    """Parse ABIF header and directory entries."""
    if len(raw_bytes) < HEADER_SIZE or raw_bytes[:4] != ABIF_MAGIC:
        raise ValueError("Geçerli bir ABIF (.ab1) dosyası değil.")

    version = struct.unpack(">H", raw_bytes[4:6])[0]
    (
        _tdir_tag,
        _tdir_num,
        _tdir_etype,
        _tdir_esize,
        num_entries,
        _dir_size,
        dir_offset,
        _handle,
    ) = struct.unpack(DIR_ENTRY_FMT, raw_bytes[6:34])

    entries: List[DirEntry] = []
    for idx in range(num_entries):
        start = dir_offset + idx * DIR_ENTRY_SIZE
        end = start + DIR_ENTRY_SIZE
        if end > len(raw_bytes):
            break
        tag_b, num, etype, esize, nelem, dsize, doff, dhandle = struct.unpack(
            DIR_ENTRY_FMT, raw_bytes[start:end]
        )
        entries.append(
            DirEntry(
                tag_name=tag_b.decode("ascii", errors="replace"),
                tag_num=num,
                element_type=etype,
                element_size=esize,
                num_elements=nelem,
                data_size=dsize,
                data_offset=doff,
                data_handle=dhandle,
            )
        )
    return version, entries


def read_ab1(ab1_path: Union[str, Path]) -> AbifRecord:
    """Read an .ab1 file using struct ABIF parsing and return an AbifRecord."""
    path = Path(ab1_path)
    raw_bytes = path.read_bytes()
    version, entries = _parse_directory(raw_bytes)

    tags: Dict[str, Any] = {}
    for entry in entries:
        tags[entry.key] = _decode_entry_data(raw_bytes, entry)

    # Filter order (FWO_1), default GATC
    fwo_raw = tags.get("FWO_1", b"GATC")
    if isinstance(fwo_raw, bytes):
        fwo = fwo_raw.decode("ascii", errors="replace").strip() or "GATC"
    else:
        fwo = str(fwo_raw).strip() or "GATC"
    if len(fwo) < 4:
        fwo = "GATC"

    # Base calls (prefer PBAS2, fallback PBAS1)
    pbas_raw = tags.get("PBAS2") or tags.get("PBAS1") or b""
    if isinstance(pbas_raw, bytes):
        sequence = pbas_raw.decode("ascii", errors="replace")
    else:
        sequence = str(pbas_raw)

    # Quality values (prefer PCON2, fallback PCON1)
    pcon_raw = tags.get("PCON2")
    if pcon_raw is None:
        pcon_raw = tags.get("PCON1", b"")
    if isinstance(pcon_raw, bytes):
        qualities = list(pcon_raw)
    elif isinstance(pcon_raw, list):
        qualities = [int(x) for x in pcon_raw]
    else:
        qualities = []

    # Peak locations (prefer PLOC2, fallback PLOC1)
    ploc_raw = tags.get("PLOC2") or tags.get("PLOC1") or []
    peak_locations = [int(x) for x in ploc_raw] if isinstance(ploc_raw, list) else []

    # Raw chromatogram traces DATA9..DATA12
    raw_traces: List[List[int]] = []
    for ch_idx in (9, 10, 11, 12):
        arr = tags.get(f"DATA{ch_idx}", [])
        raw_traces.append([int(x) for x in arr] if isinstance(arr, list) else [])

    traces: Dict[str, List[int]] = {}
    for i, base in enumerate(fwo[:4]):
        traces[base] = raw_traces[i] if i < len(raw_traces) else []

    def _int_list(key: str) -> List[int]:
        val = tags.get(key, [])
        return [int(x) for x in val] if isinstance(val, list) else []

    p2ba_raw = tags.get("P2BA1", b"")
    p2ba = p2ba_raw.decode("ascii", errors="replace") if isinstance(p2ba_raw, bytes) else str(p2ba_raw)

    sn_raw = tags.get("S/N%1", ())
    sn_tuple = tuple(int(x) for x in sn_raw) if isinstance(sn_raw, (list, tuple)) else ()

    nois_raw = tags.get("NOIS1", ())
    nois_tuple = tuple(float(x) for x in nois_raw) if isinstance(nois_raw, (list, tuple)) else ()

    sample_id = str(tags.get("SMPL1") or path.stem).strip() or path.stem

    return AbifRecord(
        path=path,
        sample_id=sample_id,
        version=version,
        fwo=fwo[:4],
        sequence=sequence,
        qualities=qualities,
        peak_locations=peak_locations,
        traces=traces,
        raw_traces=raw_traces,
        p1am=_int_list("P1AM1"),
        p2am=_int_list("P2AM1"),
        p2ba=p2ba,
        p1rl=_int_list("P1RL1"),
        p1wd=_int_list("P1WD1"),
        p2rl=_int_list("P2RL1"),
        spac1=float(tags.get("SPAC1", 0.0) or 0.0),
        spac3=float(tags.get("SPAC3", 0.0) or 0.0),
        sn_ratio=sn_tuple,
        noise=nois_tuple,
        b1pt=int(tags.get("B1Pt1", 0) or 0),
        aspt=int(tags.get("ASPt1", 0) or 0),
        tags=tags,
    )


def _encode_tag_payload(etype: int, value: Any) -> Tuple[int, int, bytes]:
    """Encode a Python value into (element_size, num_elements, payload_bytes)."""
    if etype == ETYPE_CHAR:
        if isinstance(value, str):
            data = value.encode("ascii", errors="replace")
        elif isinstance(value, (bytes, bytearray)):
            data = bytes(value)
        elif isinstance(value, Sequence):
            data = bytes(int(max(0, min(255, x))) for x in value)
        else:
            data = bytes(value)
        return 1, len(data), data

    if etype == ETYPE_BYTE:
        data = bytes(int(max(0, min(255, x))) for x in value)
        return 1, len(data), data

    if etype in _STRUCT_MAP:
        fmt_char = _STRUCT_MAP[etype]
        esize = struct.calcsize(f">{fmt_char}")
        seq = value if isinstance(value, (list, tuple)) else [value]
        if etype == ETYPE_SHORT:
            seq = [max(-32768, min(32767, int(x))) for x in seq]
        elif etype == ETYPE_WORD:
            seq = [max(0, min(65535, int(x))) for x in seq]
        elif etype == ETYPE_LONG:
            seq = [int(x) for x in seq]
        elif etype in (ETYPE_FLOAT, ETYPE_DOUBLE):
            seq = [float(x) for x in seq]
        data = struct.pack(f">{len(seq)}{fmt_char}", *seq)
        return esize, len(seq), data

    raise ValueError(f"Desteklenmeyen ABIF element tipi: {etype}")


def write_updated_ab1(
    src_path: Union[str, Path],
    dst_path: Union[str, Path],
    updates: Dict[Tuple[str, int], Tuple[int, Any]],
) -> Path:
    """Write a valid ABIF .ab1 file based on src_path with updated tags.

    `updates` maps `(tag_name, tag_num)` -> `(element_type, value)`.
    Appends new payloads and a rebuilt directory cleanly at EOF, then updates the
    ABIF header's directory pointer so Bio.SeqIO.read(..., 'abi') reads cleanly.
    """
    src = Path(src_path)
    dst = Path(dst_path)
    raw = bytearray(src.read_bytes())
    _version, entries = _parse_directory(bytes(raw))

    entry_map: Dict[Tuple[str, int], DirEntry] = {
        (e.tag_name, e.tag_num): e for e in entries
    }

    for (tag_name, tag_num), (etype, value) in updates.items():
        esize, nelem, payload = _encode_tag_payload(etype, value)
        dsize = len(payload)

        if dsize <= 4:
            padded = payload.ljust(4, b"\x00")
            doff = struct.unpack(">I", padded)[0]
        else:
            doff = len(raw)
            raw.extend(payload)
            if len(payload) % 2 == 1:
                raw.append(0)

        key = (tag_name, tag_num)
        if key in entry_map:
            e = entry_map[key]
            e.element_type = etype
            e.element_size = esize
            e.num_elements = nelem
            e.data_size = dsize
            e.data_offset = doff
        else:
            new_entry = DirEntry(
                tag_name=tag_name,
                tag_num=tag_num,
                element_type=etype,
                element_size=esize,
                num_elements=nelem,
                data_size=dsize,
                data_offset=doff,
            )
            entries.append(new_entry)
            entry_map[key] = new_entry

    # Write rebuilt directory at EOF
    dir_offset = len(raw)
    for e in entries:
        raw.extend(e.pack())

    # Update root 'tdir' header entry (bytes 6..34)
    num_entries = len(entries)
    dir_size = num_entries * DIR_ENTRY_SIZE
    tdir_entry = struct.pack(
        DIR_ENTRY_FMT,
        b"tdir",
        1,
        1023,
        DIR_ENTRY_SIZE,
        num_entries,
        dir_size,
        dir_offset,
        0,
    )
    raw[6:34] = tdir_entry

    dst.parent.mkdir(parents=True, exist_ok=True)
    dst.write_bytes(bytes(raw))
    return dst


def _trim_by_quality(seq: str, quals: List[int], min_q: int) -> Tuple[str, List[int]]:
    """Trim leading and trailing bases with quality < min_q."""
    if min_q <= 0 or not seq or not quals or len(seq) != len(quals):
        return seq, quals

    start = 0
    end = len(seq)
    while start < end and quals[start] < min_q:
        start += 1
    while end > start and quals[end - 1] < min_q:
        end -= 1
    return seq[start:end], quals[start:end]


def ab1_to_fasta(
    ab1_path: Union[str, Path],
    out_path: Optional[Union[str, Path]] = None,
    min_q: int = 0,
) -> Path:
    """Convert a single .ab1 file to FASTA, optionally trimming ends with Q < min_q.

    When ``out_path`` is not provided, writes ``<stem>.fasta`` into a ``fasta/``
    subfolder inside the input file's directory.
    """
    src = Path(ab1_path)
    dst = Path(out_path) if out_path else src.parent / "fasta" / f"{src.stem}.fasta"

    rec = SeqIO.read(str(src), "abi")
    seq_str = str(rec.seq)
    quals = list(rec.letter_annotations.get("phred_quality", []))

    if min_q > 0 and quals:
        seq_str, _ = _trim_by_quality(seq_str, quals, min_q)

    out_rec = SeqRecord(Seq(seq_str), id=rec.id or src.stem, description="")
    dst.parent.mkdir(parents=True, exist_ok=True)
    SeqIO.write(out_rec, str(dst), "fasta")
    return dst


def ab1_to_fastq(
    ab1_path: Union[str, Path],
    out_path: Optional[Union[str, Path]] = None,
) -> Path:
    """Convert a single .ab1 file to FASTQ with real Phred+33 scores from PCON.

    When ``out_path`` is not provided, writes ``<stem>.fastq`` into a ``fastq/``
    subfolder inside the input file's directory.
    """
    src = Path(ab1_path)
    dst = Path(out_path) if out_path else src.parent / "fastq" / f"{src.stem}.fastq"

    rec = SeqIO.read(str(src), "abi")
    seq_str = str(rec.seq)
    quals = list(rec.letter_annotations.get("phred_quality", []))
    if len(quals) != len(seq_str):
        abif = read_ab1(src)
        quals = abif.qualities[: len(seq_str)]
        if len(quals) < len(seq_str):
            quals.extend([2] * (len(seq_str) - len(quals)))

    quals = [max(0, min(93, int(q))) for q in quals]
    qual_str = "".join(chr(q + 33) for q in quals)
    header = rec.id or src.stem

    dst.parent.mkdir(parents=True, exist_ok=True)
    dst.write_text(f"@{header}\n{seq_str}\n+\n{qual_str}\n", encoding="utf-8")
    return dst


def fasta_to_fastq(
    fasta_path: Union[str, Path],
    out_path: Optional[Union[str, Path]] = None,
    default_q: int = 40,
) -> Path:
    """Convert single or multi-FASTA to FASTQ with Phred+33 chr(default_q + 33).

    When ``out_path`` is not provided, writes ``<stem>.fastq`` into a ``fastq/``
    subfolder. If ``fasta_path`` resides inside a folder named ``fasta``,
    ``fastq/`` is created as a sibling folder in its parent directory.
    """
    src = Path(fasta_path)
    if out_path:
        dst = Path(out_path)
    else:
        base_dir = src.parent.parent if src.parent.name == "fasta" else src.parent
        dst = base_dir / "fastq" / f"{src.stem}.fastq"
    q_val = max(0, min(93, int(default_q)))
    q_char = chr(q_val + 33)

    lines: List[str] = []
    for rec in SeqIO.parse(str(src), "fasta"):
        seq_str = str(rec.seq)
        header = rec.description if rec.description else rec.id
        qual_str = q_char * len(seq_str)
        lines.append(f"@{header}\n{seq_str}\n+\n{qual_str}\n")

    dst.parent.mkdir(parents=True, exist_ok=True)
    dst.write_text("".join(lines), encoding="utf-8")
    return dst


def _list_files(folder: Union[str, Path], suffixes: Tuple[str, ...], exclude_recalled: bool = False) -> List[Path]:
    root = Path(folder)
    files = [
        p
        for p in sorted(root.iterdir())
        if p.is_file() and p.suffix.lower() in suffixes
    ]
    if exclude_recalled:
        files = [p for p in files if not p.stem.endswith("_recalled")]
    return files


def batch_ab1_to_fasta(
    folder: Union[str, Path],
    out_dir: Optional[Union[str, Path]] = None,
    min_q: int = 0,
    exclude_recalled: bool = False,
) -> List[Path]:
    """Convert all .ab1 files in a folder to .fasta (defaulting to ``folder/fasta/``)."""
    target_dir = Path(out_dir) if out_dir else Path(folder) / "fasta"
    outputs: List[Path] = []
    for ab1 in _list_files(folder, (".ab1",), exclude_recalled=exclude_recalled):
        out_path = target_dir / f"{ab1.stem}.fasta"
        outputs.append(ab1_to_fasta(ab1, out_path=out_path, min_q=min_q))
    return outputs


def batch_ab1_to_fastq(
    folder: Union[str, Path],
    out_dir: Optional[Union[str, Path]] = None,
    exclude_recalled: bool = False,
) -> List[Path]:
    """Convert all .ab1 files in a folder to .fastq (defaulting to ``folder/fastq/``)."""
    target_dir = Path(out_dir) if out_dir else Path(folder) / "fastq"
    outputs: List[Path] = []
    for ab1 in _list_files(folder, (".ab1",), exclude_recalled=exclude_recalled):
        out_path = target_dir / f"{ab1.stem}.fastq"
        outputs.append(ab1_to_fastq(ab1, out_path=out_path))
    return outputs


def batch_fasta_to_fastq(
    folder: Union[str, Path],
    out_dir: Optional[Union[str, Path]] = None,
    default_q: int = 40,
) -> List[Path]:
    """Convert all .fasta/.fas/.fa/.fna files in a folder (or ``folder/fasta/``) to .fastq."""
    root = Path(folder)
    target_dir = Path(out_dir) if out_dir else root / "fastq"
    fa_files = _list_files(root, FASTA_EXTENSIONS)
    if not fa_files:
        fasta_sub = root / "fasta"
        if fasta_sub.is_dir():
            fa_files = _list_files(fasta_sub, FASTA_EXTENSIONS)
    outputs: List[Path] = []
    for fa in fa_files:
        out_path = target_dir / f"{fa.stem}.fastq"
        outputs.append(fasta_to_fastq(fa, out_path=out_path, default_q=default_q))
    return outputs
