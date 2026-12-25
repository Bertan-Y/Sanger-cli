"""ABIF (.ab1) binary I/O and Sanger format conversions (FASTA / FASTQ)."""

from __future__ import annotations

import struct
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Dict, Iterable, List, Optional, Sequence, Tuple, Union

from . import _backend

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
    """Read an .ab1 file via Rust core (when active) or pure Python struct ABIF parsing."""
    path = Path(ab1_path)
    core = _backend.get_core_module()
    if core is not None and hasattr(core, "read_ab1_py"):
        data = core.read_ab1_py(str(path))
        return AbifRecord(
            path=path,
            sample_id=str(data["sample_id"]),
            version=int(data["version"]),
            fwo=str(data["fwo"]),
            sequence=str(data["sequence"]),
            qualities=[int(x) for x in data["qualities"]],
            peak_locations=[int(x) for x in data["peak_locations"]],
            traces={str(k): [int(x) for x in v] for k, v in data["traces"].items()},
            raw_traces=[[int(x) for x in ch] for ch in data["raw_traces"]],
            p1am=[int(x) for x in data["p1am"]],
            p2am=[int(x) for x in data["p2am"]],
            p2ba=str(data["p2ba"]),
            p1rl=[int(x) for x in data["p1rl"]],
            p1wd=[int(x) for x in data["p1wd"]],
            p2rl=[int(x) for x in data["p2rl"]],
            spac1=float(data["spac1"]),
            spac3=float(data["spac3"]),
            sn_ratio=tuple(int(x) for x in data["sn_ratio"]),
            noise=tuple(float(x) for x in data["nois1"]),
            b1pt=int(data["b1pt"]),
            aspt=int(data["aspt"]),
            tags={},
        )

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


DEFAULT_BARCODE_PRIMERS: Tuple[Tuple[str, str], ...] = (
    ("27F", "AGAGTTTGATCMTGGCTCAG"),
    ("1492R", "TACGGYTACCTTGTTACGACTT"),
    ("ITS1", "TCCGTAGGTGAACCTGCGG"),
    ("ITS4", "TCCTCCGCTTATTGATATGC"),
    ("M13F", "TGTAAAACGACGGCCAGT"),
    ("M13R", "CAGGAAACAGCTATGACC"),
    ("COI-LCO1490", "GGTCAACAAATCATAAAGATATTGG"),
    ("COI-HCO2198", "TAAACTTCAGGGTGACCAAAAAATCA"),
)

_IUPAC_COMPLEMENT = {
    "A": "T", "T": "A", "U": "A", "C": "G", "G": "C",
    "R": "Y", "Y": "R", "S": "S", "W": "W", "K": "M", "M": "K",
    "B": "V", "V": "B", "D": "H", "H": "D", "N": "N",
}

_IUPAC_MASKS = {
    "A": 0b0001, "C": 0b0010, "G": 0b0100, "T": 0b1000, "U": 0b1000,
    "R": 0b0101, "Y": 0b1010, "S": 0b0110, "W": 0b1001, "K": 0b1100,
    "M": 0b0011, "B": 0b1110, "D": 0b1101, "H": 0b1011, "V": 0b0111,
    "N": 0b1111,
}


def parse_fasta(text: str) -> List[Tuple[str, str, str]]:
    """Parse single or multi-FASTA text into ``[(id, description, sequence)]``."""
    records: List[Tuple[str, str, str]] = []
    cur_id: Optional[str] = None
    cur_desc = ""
    seq_parts: List[str] = []

    for line in text.splitlines():
        s = line.strip()
        if not s:
            continue
        if s.startswith(">"):
            if cur_id is not None:
                records.append((cur_id, cur_desc, "".join(seq_parts)))
            header = s[1:].strip()
            cur_id = header.split(None, 1)[0] if header else ""
            cur_desc = header
            seq_parts = []
        elif cur_id is not None:
            seq_parts.append(s)

    if cur_id is not None:
        records.append((cur_id, cur_desc, "".join(seq_parts)))
    return records


def parse_fastq(text: str) -> List[Tuple[str, str, List[int]]]:
    """Parse FASTQ text into ``[(id, sequence, qualities)]``."""
    records: List[Tuple[str, str, List[int]]] = []
    lines = text.splitlines()
    idx = 0
    n = len(lines)

    while idx < n:
        header_line = lines[idx].strip()
        idx += 1
        if not header_line or not header_line.startswith("@"):
            continue
        header = header_line[1:].strip()
        rec_id = header.split(None, 1)[0] if header else ""

        seq_parts: List[str] = []
        while idx < n:
            line = lines[idx].strip()
            idx += 1
            if line.startswith("+"):
                break
            seq_parts.append(line)
        seq = "".join(seq_parts)

        qual_parts: List[str] = []
        qual_len = 0
        while idx < n and qual_len < len(seq):
            qline = lines[idx].strip()
            idx += 1
            qual_parts.append(qline)
            qual_len += len(qline)
        qual_str = "".join(qual_parts)[: len(seq)]
        quals = [max(0, ord(ch) - 33) for ch in qual_str]
        records.append((rec_id, seq, quals))

    return records


def format_fasta(seq_id: str, seq: str, width: int = 60) -> str:
    """Format a FASTA record with standard line wrapping."""
    if not seq:
        return f">{seq_id}\n\n"
    wrapped = "\n".join(seq[i : i + width] for i in range(0, len(seq), width))
    return f">{seq_id}\n{wrapped}\n"


def format_fastq(seq_id: str, seq: str, quals: Sequence[int]) -> str:
    """Format a FASTQ record with Phred+33 quality scores."""
    q_chars = "".join(
        chr(max(0, min(93, int(quals[i] if i < len(quals) else 2))) + 33)
        for i in range(len(seq))
    )
    return f"@{seq_id}\n{seq}\n+\n{q_chars}\n"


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


def mott_trim(
    seq: str,
    quals: Sequence[int],
    cutoff: float = 0.05,
) -> Tuple[str, List[int]]:
    """Modified Mott quality trimming (routes to Rust core when active)."""
    core = _backend.get_core_module()
    if core is not None and hasattr(core, "mott_trim_py"):
        ts, tq = core.mott_trim_py(seq, [int(q) for q in quals], float(cutoff))
        return str(ts), [int(q) for q in tq]

    n = min(len(seq), len(quals))
    if n == 0:
        return "", []

    best_sum = 0.0
    best_start = 0
    best_end = 0
    cur_sum = 0.0
    cur_start = 0

    for i in range(n):
        p_err = 10.0 ** (-float(quals[i]) / 10.0)
        cur_sum += cutoff - p_err
        if cur_sum <= 0.0:
            cur_sum = 0.0
            cur_start = i + 1
        elif cur_sum > best_sum:
            best_sum = cur_sum
            best_start = cur_start
            best_end = i + 1

    if best_sum <= 0.0 or best_start >= best_end:
        return "", []
    return seq[best_start:best_end], [int(q) for q in quals[best_start:best_end]]


def _revcomp(seq: str) -> str:
    return "".join(_IUPAC_COMPLEMENT.get(ch.upper(), "N") for ch in reversed(seq))


def _count_iupac_mismatches(window: str, primer: str) -> int:
    mm = 0
    for s_ch, p_ch in zip(window, primer):
        sm = _IUPAC_MASKS.get(s_ch.upper(), 0)
        pm = _IUPAC_MASKS.get(p_ch.upper(), 0)
        if (sm & pm) == 0:
            mm += 1
    return mm


def trim_primers(
    seq: str,
    quals: Sequence[int],
    primers: Optional[Sequence[Tuple[str, str]]] = None,
    max_mismatches: int = 2,
) -> Tuple[str, List[int]]:
    """Automatically trim common Sanger barcode primers from 5' and 3' ends."""
    core = _backend.get_core_module()
    if core is not None and hasattr(core, "trim_primers_py"):
        q_ints = [int(q) for q in quals]
        if primers is None:
            ts, tq = core.trim_primers_py(seq, q_ints, int(max_mismatches))
            return str(ts), [int(q) for q in tq]
        try:
            custom_arg = [(str(name), str(p)) for name, p in primers]
            ts, tq = core.trim_primers_py(seq, q_ints, int(max_mismatches), custom_arg)
            return str(ts), [int(q) for q in tq]
        except TypeError:
            # Older compiled _core without custom_primers argument -> fall back to Python
            pass

    n = len(seq)
    if n == 0:
        return "", []

    primer_list = primers if primers is not None else DEFAULT_BARCODE_PRIMERS
    start = 0
    end = n

    best_5p_end = 0
    best_5p_mm = max_mismatches + 1
    for _name, p in primer_list:
        plen = len(p)
        if plen == 0 or plen > n:
            continue
        max_off = min(15, n - plen)
        for off in range(max_off + 1):
            mm = _count_iupac_mismatches(seq[off : off + plen], p)
            if mm <= max_mismatches and (mm < best_5p_mm or (mm == best_5p_mm and off + plen > best_5p_end)):
                best_5p_mm = mm
                best_5p_end = off + plen
    if best_5p_mm <= max_mismatches:
        start = best_5p_end

    best_3p_start = end
    best_3p_mm = max_mismatches + 1
    for _name, p in primer_list:
        rc = _revcomp(p)
        rlen = len(rc)
        if rlen == 0 or rlen > (end - start):
            continue
        min_pos = max(start, end - rlen - 15)
        max_pos = end - rlen
        for pos in range(min_pos, max_pos + 1):
            mm = _count_iupac_mismatches(seq[pos : pos + rlen], rc)
            if mm <= max_mismatches and (mm < best_3p_mm or (mm == best_3p_mm and pos < best_3p_start)):
                best_3p_mm = mm
                best_3p_start = pos
    if best_3p_mm <= max_mismatches and best_3p_start >= start:
        end = best_3p_start

    q_list = [int(q) for q in quals]
    trimmed_q = q_list[start:end] if len(q_list) >= end else []
    return seq[start:end], trimmed_q


def _apply_trimming(
    seq: str,
    quals: List[int],
    min_q: int,
    trim_method: str,
    do_trim_primers: bool,
) -> Tuple[str, List[int]]:
    if len(quals) < len(seq):
        quals = quals + [2] * (len(seq) - len(quals))
    elif len(quals) > len(seq):
        quals = quals[: len(seq)]

    if do_trim_primers:
        seq, quals = trim_primers(seq, quals)

    method = (trim_method or "none").lower()
    if method == "mott":
        seq, quals = mott_trim(seq, quals, cutoff=0.05)
    elif method == "edge" and min_q > 0 and quals:
        seq, quals = _trim_by_quality(seq, quals, min_q)
    return seq, quals


def ab1_to_fasta(
    ab1_path: Union[str, Path],
    out_path: Optional[Union[str, Path]] = None,
    min_q: int = 0,
    trim_method: str = "edge",
    trim_primers: bool = False,
) -> Path:
    """Convert a single .ab1 file to FASTA, optionally trimming ends or primers."""
    src = Path(ab1_path)
    dst = Path(out_path) if out_path else src.parent / "fasta" / f"{src.stem}.fasta"

    core = _backend.get_core_module()
    if core is not None and hasattr(core, "ab1_to_fasta_py"):
        clamped_q = max(0, min(int(min_q), 255))
        core.ab1_to_fasta_py(str(src), str(dst), clamped_q, trim_method, bool(trim_primers))
        return dst

    rec = read_ab1(src)
    seq_str, _ = _apply_trimming(rec.sequence, list(rec.qualities), min_q, trim_method, trim_primers)
    header = rec.sample_id or src.stem
    dst.parent.mkdir(parents=True, exist_ok=True)
    dst.write_text(format_fasta(header, seq_str), encoding="utf-8")
    return dst


def ab1_to_fastq(
    ab1_path: Union[str, Path],
    out_path: Optional[Union[str, Path]] = None,
    trim_method: str = "none",
    trim_primers: bool = False,
) -> Path:
    """Convert a single .ab1 file to FASTQ with real Phred+33 scores from PCON."""
    src = Path(ab1_path)
    dst = Path(out_path) if out_path else src.parent / "fastq" / f"{src.stem}.fastq"

    core = _backend.get_core_module()
    if core is not None and hasattr(core, "ab1_to_fastq_py"):
        core.ab1_to_fastq_py(str(src), str(dst), trim_method, bool(trim_primers))
        return dst

    rec = read_ab1(src)
    seq_str, quals = _apply_trimming(rec.sequence, list(rec.qualities), 20, trim_method, trim_primers)
    header = rec.sample_id or src.stem
    dst.parent.mkdir(parents=True, exist_ok=True)
    dst.write_text(format_fastq(header, seq_str, quals), encoding="utf-8")
    return dst


def fasta_to_fastq(
    fasta_path: Union[str, Path],
    out_path: Optional[Union[str, Path]] = None,
    default_q: int = 40,
) -> Path:
    """Convert single or multi-FASTA to FASTQ with Phred+33 chr(default_q + 33)."""
    src = Path(fasta_path)
    if out_path:
        dst = Path(out_path)
    else:
        base_dir = src.parent.parent if src.parent.name == "fasta" else src.parent
        dst = base_dir / "fastq" / f"{src.stem}.fastq"

    core = _backend.get_core_module()
    if core is not None and hasattr(core, "fasta_to_fastq_py"):
        core.fasta_to_fastq_py(str(src), str(dst), int(max(0, min(93, int(default_q)))))
        return dst

    q_val = max(0, min(93, int(default_q)))
    records = parse_fasta(src.read_text(encoding="utf-8"))
    chunks: List[str] = []
    for rec_id, desc, seq_str in records:
        header = desc if desc else rec_id
        chunks.append(format_fastq(header, seq_str, [q_val] * len(seq_str)))

    dst.parent.mkdir(parents=True, exist_ok=True)
    dst.write_text("".join(chunks), encoding="utf-8")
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
    trim_method: str = "edge",
    trim_primers: bool = False,
) -> List[Path]:
    """Convert all .ab1 files in a folder to .fasta (defaulting to ``folder/fasta/``)."""
    target_dir = Path(out_dir) if out_dir else Path(folder) / "fasta"
    files = _list_files(folder, (".ab1",), exclude_recalled=exclude_recalled)
    out_paths = [target_dir / f"{ab1.stem}.fasta" for ab1 in files]

    core = _backend.get_core_module()
    if (
        core is not None
        and hasattr(core, "batch_ab1_to_fasta_py")
        and files
    ):
        clamped_q = max(0, min(int(min_q), 255))
        core.batch_ab1_to_fasta_py(
            [str(p) for p in files],
            [str(p) for p in out_paths],
            clamped_q,
            trim_method=trim_method,
            trim_primers=trim_primers,
        )
        return out_paths

    outputs: List[Path] = []
    for ab1, out_path in zip(files, out_paths):
        outputs.append(
            ab1_to_fasta(
                ab1,
                out_path=out_path,
                min_q=min_q,
                trim_method=trim_method,
                trim_primers=trim_primers,
            )
        )
    return outputs


def batch_ab1_to_fastq(
    folder: Union[str, Path],
    out_dir: Optional[Union[str, Path]] = None,
    exclude_recalled: bool = False,
    trim_method: str = "none",
    trim_primers: bool = False,
) -> List[Path]:
    """Convert all .ab1 files in a folder to .fastq (defaulting to ``folder/fastq/``)."""
    target_dir = Path(out_dir) if out_dir else Path(folder) / "fastq"
    files = _list_files(folder, (".ab1",), exclude_recalled=exclude_recalled)
    out_paths = [target_dir / f"{ab1.stem}.fastq" for ab1 in files]

    core = _backend.get_core_module()
    if (
        core is not None
        and hasattr(core, "batch_ab1_to_fastq_py")
        and files
    ):
        core.batch_ab1_to_fastq_py(
            [str(p) for p in files],
            [str(p) for p in out_paths],
            trim_method=trim_method,
            trim_primers=trim_primers,
        )
        return out_paths

    outputs: List[Path] = []
    for ab1, out_path in zip(files, out_paths):
        outputs.append(
            ab1_to_fastq(
                ab1,
                out_path=out_path,
                trim_method=trim_method,
                trim_primers=trim_primers,
            )
        )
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
