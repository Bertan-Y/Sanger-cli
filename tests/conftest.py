"""Shared pytest fixtures and deterministic synthetic ABIF (.ab1) generator."""

from __future__ import annotations

import math
import random
import struct
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import pytest

from sanger_cli.ab1_io import (
    ABIF_MAGIC,
    DIR_ENTRY_FMT,
    DIR_ENTRY_SIZE,
    ETYPE_BYTE,
    ETYPE_CHAR,
    ETYPE_FLOAT,
    ETYPE_PSTRING,
    ETYPE_SHORT,
    HEADER_SIZE,
    DirEntry,
)

_DNA_BASES = ("G", "A", "T", "C")


def _encode_abif_tag(etype: int, value: Any) -> Tuple[int, int, bytes]:
    """Encode a Python value into (element_size, num_elements, payload_bytes) for ABIF."""
    if etype == ETYPE_CHAR:
        data = value.encode("ascii", errors="replace") if isinstance(value, str) else bytes(value)
        return 1, len(data), data

    if etype == ETYPE_BYTE:
        data = bytes(max(0, min(255, int(x))) for x in value)
        return 1, len(data), data

    if etype == ETYPE_PSTRING:
        raw = str(value).encode("latin-1", errors="replace")[:255]
        data = bytes([len(raw)]) + raw
        return 1, len(data), data

    if etype == ETYPE_SHORT:
        seq = value if isinstance(value, (list, tuple)) else [value]
        clamped = [max(-32768, min(32767, int(x))) for x in seq]
        return 2, len(clamped), struct.pack(f">{len(clamped)}h", *clamped)

    if etype == ETYPE_FLOAT:
        seq = value if isinstance(value, (list, tuple)) else [value]
        floats = [float(x) for x in seq]
        return 4, len(floats), struct.pack(f">{len(floats)}f", *floats)

    raise ValueError(f"Unsupported synthetic ABIF element type: {etype}")


def write_synthetic_ab1(
    path: Path,
    *,
    sample_id: str = "SYNTH_SAMPLE",
    sequence: Optional[str] = None,
    length: int = 700,
    qualities: Optional[Sequence[int]] = None,
    spacing: float = 11.5,
    start_point: int = 100,
    tail_bases: int = 120,
    secondary_peak_indices: Optional[Sequence[int]] = None,
    secondary_ratio: float = 0.55,
    primary_amp: int = 1200,
    noise_level: int = 15,
    tail_noise_level: int = 30,
    tail_amp: int = 350,
    sn_ratio: Sequence[int] = (45, 48, 42, 46),
    seed: int = 42,
    fwo: str = "GATC",
    version: int = 101,
) -> Path:
    """Create a deterministic, valid ABIF (.ab1) binary file.

    The generated file is compatible with both ``sanger_cli.ab1_io.read_ab1()``
    and ``Bio.SeqIO.read(..., "abi")``.
    """
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    rng = random.Random(seed)

    fwo_clean = (fwo.upper() + "GATC")[:4]
    if sequence is None:
        seq = "".join(rng.choice(_DNA_BASES) for _ in range(length))
    else:
        seq = sequence.upper()
    n_bases = len(seq)

    if qualities is None:
        quals = [30 + ((i * 7 + rng.randint(0, 5)) % 16) for i in range(n_bases)]
    else:
        quals = [max(0, min(93, int(q))) for q in qualities[:n_bases]]
        if len(quals) < n_bases:
            quals.extend([20] * (n_bases - len(quals)))

    ploc = [int(round(start_point + i * spacing)) for i in range(n_bases)]
    b1pt = ploc[0] if ploc else start_point
    aspt = ploc[-1] if ploc else start_point

    total_trace_bases = n_bases + max(0, tail_bases)
    trace_len = max(start_point + 200, int(round(start_point + total_trace_bases * spacing + 120)))

    # Initialize 4 chromatogram channels with deterministic baseline + noise
    raw_traces: List[List[int]] = []
    tail_start_t = (ploc[-1] + int(round(spacing * 0.5))) if ploc else start_point
    for _ch in range(4):
        ch_trace = [
            max(0, rng.randint(2, noise_level if t < tail_start_t else tail_noise_level))
            for t in range(trace_len)
        ]
        raw_traces.append(ch_trace)

    sec_set = set(secondary_peak_indices or ())
    sigma = 2.2
    half_win = 10

    def _add_gaussian(ch_idx: int, center: int, amplitude: int) -> None:
        t_lo = max(0, center - half_win)
        t_hi = min(trace_len - 1, center + half_win)
        tr = raw_traces[ch_idx]
        for t in range(t_lo, t_hi + 1):
            val = int(round(amplitude * math.exp(-0.5 * ((t - center) / sigma) ** 2)))
            tr[t] = min(32000, tr[t] + val)

    # Add primary (and optional secondary) Gaussian peaks for called bases
    for i, base in enumerate(seq):
        ch_prim = fwo_clean.index(base) if base in fwo_clean else 0
        center = ploc[i]
        _add_gaussian(ch_prim, center, primary_amp)
        if i in sec_set:
            ch_sec = (ch_prim + 1) % 4
            _add_gaussian(ch_sec, center, int(round(primary_amp * secondary_ratio)))

    # Add uncalled tail peaks so recall_ab1(start_mode="after_last_called") can rescue bases
    for j in range(max(0, tail_bases)):
        center = int(round(start_point + (n_bases + j) * spacing))
        if center >= trace_len - 5:
            break
        ch_tail = (n_bases + j) % 4
        _add_gaussian(ch_tail, center, tail_amp)

    # Compute P1AM1, P2AM1, P2BA1 at each PLOC position
    p1am: List[int] = []
    p2am: List[int] = []
    p2ba_chars: List[str] = []
    for loc in ploc:
        idx = max(0, min(trace_len - 1, loc))
        amps_with_ch = sorted(
            ((raw_traces[c][idx], c) for c in range(4)),
            key=lambda item: item[0],
            reverse=True,
        )
        p1am.append(amps_with_ch[0][0])
        p2am.append(amps_with_ch[1][0])
        p2ba_chars.append(fwo_clean[amps_with_ch[1][1]])

    p2ba = "".join(p2ba_chars)

    tag_specs: List[Tuple[str, int, int, Any]] = [
        ("ASPt", 1, ETYPE_SHORT, [aspt]),
        ("B1Pt", 1, ETYPE_SHORT, [b1pt]),
        ("DATA", 9, ETYPE_SHORT, raw_traces[0]),
        ("DATA", 10, ETYPE_SHORT, raw_traces[1]),
        ("DATA", 11, ETYPE_SHORT, raw_traces[2]),
        ("DATA", 12, ETYPE_SHORT, raw_traces[3]),
        ("FWO_", 1, ETYPE_CHAR, fwo_clean),
        ("NOIS", 1, ETYPE_FLOAT, [float(noise_level)] * 4),
        ("P1AM", 1, ETYPE_SHORT, p1am),
        ("P1RL", 1, ETYPE_SHORT, ploc),
        ("P1WD", 1, ETYPE_SHORT, [6] * n_bases),
        ("P2AM", 1, ETYPE_SHORT, p2am),
        ("P2BA", 1, ETYPE_CHAR, p2ba),
        ("P2RL", 1, ETYPE_SHORT, ploc),
        ("PBAS", 1, ETYPE_CHAR, seq),
        ("PBAS", 2, ETYPE_CHAR, seq),
        ("PCON", 1, ETYPE_CHAR, bytes(quals)),
        ("PCON", 2, ETYPE_CHAR, bytes(quals)),
        ("PLOC", 1, ETYPE_SHORT, ploc),
        ("PLOC", 2, ETYPE_SHORT, ploc),
        ("S/N%", 1, ETYPE_SHORT, list(sn_ratio)),
        ("SMPL", 1, ETYPE_PSTRING, sample_id),
        ("SPAC", 1, ETYPE_FLOAT, [float(spacing)]),
        ("SPAC", 3, ETYPE_FLOAT, [float(spacing)]),
    ]

    data_chunks = bytearray()
    entries: List[DirEntry] = []
    cur_offset = HEADER_SIZE

    for tag_name, tag_num, etype, value in sorted(tag_specs, key=lambda x: (x[0], x[1])):
        esize, nelem, payload = _encode_abif_tag(etype, value)
        dsize = len(payload)
        if dsize <= 4:
            inline_offset = struct.unpack(">I", payload.ljust(4, b"\x00"))[0]
            entries.append(
                DirEntry(
                    tag_name=tag_name,
                    tag_num=tag_num,
                    element_type=etype,
                    element_size=esize,
                    num_elements=nelem,
                    data_size=dsize,
                    data_offset=inline_offset,
                )
            )
        else:
            entries.append(
                DirEntry(
                    tag_name=tag_name,
                    tag_num=tag_num,
                    element_type=etype,
                    element_size=esize,
                    num_elements=nelem,
                    data_size=dsize,
                    data_offset=cur_offset,
                )
            )
            data_chunks.extend(payload)
            cur_offset += dsize

    dir_offset = HEADER_SIZE + len(data_chunks)
    tdir_entry = struct.pack(
        DIR_ENTRY_FMT,
        b"tdir",
        1,
        1023,
        DIR_ENTRY_SIZE,
        len(entries),
        len(entries) * DIR_ENTRY_SIZE,
        dir_offset,
        0,
    )

    out = bytearray()
    out.extend(ABIF_MAGIC)
    out.extend(struct.pack(">H", version))
    out.extend(tdir_entry)
    out.extend(data_chunks)
    for entry in entries:
        out.extend(entry.pack())

    path.write_bytes(bytes(out))
    return path


def create_synthetic_pair(target_dir: Path) -> Dict[str, Path]:
    """Create deterministic high-quality (E12, PASS) and low-quality (B12, FAIL) .ab1 files."""
    target_dir.mkdir(parents=True, exist_ok=True)

    # E12: High-quality ~700 bp trace (Q30-Q45, clean Gaussian peaks, recoverable tail)
    e12_path = target_dir / "E12+57-27F.ab1"
    write_synthetic_ab1(
        e12_path,
        sample_id="E12+57-27F",
        length=700,
        qualities=[32 + ((i * 5) % 14) for i in range(700)],  # Q32..Q45
        spacing=11.5,
        tail_bases=100,
        secondary_peak_indices=[10, 250, 500],  # 99.6% clean peaks
        secondary_ratio=0.35,
        primary_amp=1400,
        noise_level=12,
        tail_noise_level=20,
        tail_amp=420,
        sn_ratio=(55, 58, 52, 54),
        seed=101,
    )

    # B12: Low-quality / noisy-tail trace (some Q>=20 prefix so min_q=20 > 0, then Q4..Q14 fail)
    b12_length = 420
    b12_quals = [24 if i < 60 else (6 + (i % 9)) for i in range(b12_length)]
    b12_sec_indices = list(range(60, b12_length, 2))  # frequent secondary peaks in noisy region
    b12_path = target_dir / "B12+35-27F.ab1"
    write_synthetic_ab1(
        b12_path,
        sample_id="B12+35-27F",
        length=b12_length,
        qualities=b12_quals,
        spacing=11.5,
        tail_bases=60,
        secondary_peak_indices=b12_sec_indices,
        secondary_ratio=0.70,
        primary_amp=700,
        noise_level=45,
        tail_noise_level=90,
        tail_amp=120,
        sn_ratio=(12, 14, 10, 11),
        seed=202,
    )

    return {"E12": e12_path, "B12": b12_path, "dir": target_dir}


@pytest.fixture(autouse=True)
def _isolate_global_cli_state(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    """Isolate global CLI config, language, and UI mode state per test."""
    from sanger_cli import i18n
    from sanger_cli.ui import config as ui_config

    monkeypatch.setenv("SANGER_CLI_CONFIG_DIR", str(tmp_path / "_isolated_cfg"))
    monkeypatch.delenv("SANGER_CLI_LANG", raising=False)
    monkeypatch.delenv("SANGER_CLI_UI_MODE", raising=False)
    i18n._current_lang = None
    ui_config._current_ui_mode = None
    try:
        yield
    finally:
        i18n._current_lang = None
        ui_config._current_ui_mode = None


@pytest.fixture
def ab1_copies(tmp_path: Path) -> Dict[str, Path]:
    """Provide deterministic synthetic high-quality (E12) and low-quality (B12) .ab1 files."""
    return create_synthetic_pair(tmp_path)
