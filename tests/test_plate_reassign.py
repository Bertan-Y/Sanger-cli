"""Tests for zero-Braille alignment, v3.0.0 UI layout, and interactive 96-well reassignment."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Iterator, List

import pytest

from sanger_cli import i18n
from sanger_cli.qc import QCThresholds, SampleQC, evaluate_sample
from sanger_cli.ui import (
    init_ui_mode,
    render_qc_screen,
    run_qc_inspector,
    strip_ansi,
)
from sanger_cli.ui.plate_view import (
    PLATE_MAP_FILENAME,
    delete_plate_map,
    load_plate_map,
    move_sample_to_well,
    normalize_well_id,
    resolve_sample_wells,
    save_plate_map,
)
from tests.conftest import write_synthetic_ab1


@pytest.fixture(autouse=True)
def _isolate_ui_and_i18n(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> Iterator[None]:
    monkeypatch.setenv("SANGER_CLI_CONFIG_DIR", str(tmp_path / "cfg"))
    monkeypatch.delenv("SANGER_CLI_UI_MODE", raising=False)
    monkeypatch.delenv("SANGER_CLI_LANG", raising=False)
    monkeypatch.delenv("SANGER_CLI_NO_LIVE_TUI", raising=False)
    monkeypatch.delenv("NO_COLOR", raising=False)
    monkeypatch.delenv("SANGER_CLI_COLOR", raising=False)
    i18n._current_lang = "en"
    init_ui_mode(None)
    yield
    i18n._current_lang = None
    init_ui_mode(None)


def _make_sample(name: str, *, length: int = 500, mean_qv: float = 35.0, passed: bool = True) -> SampleQC:
    q20_pct = 92.0 if passed else 40.0
    q20_bp = int(round(length * q20_pct / 100.0))
    return SampleQC(
        filename=name,
        sample_id=name.rsplit(".", 1)[0],
        path=Path(name),
        is_recalled=False,
        length=length,
        mean_qv=mean_qv,
        median_qv=mean_qv,
        q20_bp=q20_bp,
        q20_pct=q20_pct,
        q30_bp=int(round(length * (0.75 if passed else 0.1))),
        q30_pct=75.0 if passed else 10.0,
        crl20=420 if passed else 80,
        gc_pct=50.0,
        n_count=0,
        clean_peak_pct=90.0 if passed else 55.0,
        spac=11.0,
        sn_min=20 if passed else 4,
        passed=passed,
        fail_reasons=[] if passed else ["low_qv"],
    )


def _make_ab1_results(tmp_path: Path) -> List[SampleQC]:
    s1 = write_synthetic_ab1(
        tmp_path / "sample_alpha.ab1",
        sample_id="ALPHA",
        length=600,
        qualities=[38] * 600,
        seed=11,
    )
    s2 = write_synthetic_ab1(
        tmp_path / "sample_beta.ab1",
        sample_id="BETA",
        length=520,
        qualities=[24] * 520,
        seed=12,
    )
    s3 = write_synthetic_ab1(
        tmp_path / "sample_gamma.ab1",
        sample_id="GAMMA",
        length=300,
        qualities=[25 if i < 30 else 10 for i in range(300)],
        secondary_peak_indices=list(range(30, 300, 2)),
        seed=13,
    )
    th = QCThresholds()
    return [evaluate_sample(p, th) for p in (s1, s2, s3)]


class _FakeTTY:
    """Minimal stdin/stdout wrapper reporting isatty() == True."""

    def __init__(self) -> None:
        self.chunks: List[str] = []

    def isatty(self) -> bool:
        return True

    def write(self, data: str) -> int:
        self.chunks.append(data)
        return len(data)

    def flush(self) -> None:
        pass

    @property
    def text(self) -> str:
        return "".join(self.chunks)


def test_normalize_well_id_valid_and_invalid() -> None:
    assert normalize_well_id("a1") == "A01"
    assert normalize_well_id("A01") == "A01"
    assert normalize_well_id(" b9 ") == "B09"
    assert normalize_well_id("H12") == "H12"
    assert normalize_well_id("h12") == "H12"

    for bad in ("I01", "A00", "A13", "", "   ", "ZZ", "A123", "1A", "G99"):
        assert normalize_well_id(bad) is None, f"expected None for {bad!r}"


def test_plate_map_round_trip_utf8_and_error_handling(tmp_path: Path) -> None:
    # Missing directory / None returns empty dict
    assert load_plate_map(None) == {}
    assert load_plate_map(tmp_path) == {}
    assert delete_plate_map(tmp_path) is False

    # Round-trip UTF-8 filenames, normalizing wells and dropping invalid entries
    overrides = {
        "örnek_şğüıöç.ab1": "a1",
        "日本語_read.ab1": "h12",
        "invalid_well.ab1": "Z99",
    }
    saved = save_plate_map(tmp_path, overrides)
    assert saved == tmp_path / PLATE_MAP_FILENAME
    assert saved.is_file()

    loaded = load_plate_map(tmp_path)
    assert loaded == {
        "örnek_şğüıöç.ab1": "A01",
        "日本語_read.ab1": "H12",
    }

    # Corrupt JSON returns {}
    saved.write_text("{not valid json", encoding="utf-8")
    assert load_plate_map(tmp_path) == {}

    # Non-dict JSON returns {}
    saved.write_text(json.dumps(["A01", "B02"]), encoding="utf-8")
    assert load_plate_map(tmp_path) == {}

    # Invalid wells inside valid JSON are skipped
    saved.write_text(
        json.dumps({"ok.ab1": "c3", "bad1.ab1": "I01", "bad2.ab1": "A13", "bad3.ab1": 123}),
        encoding="utf-8",
    )
    assert load_plate_map(tmp_path) == {"ok.ab1": "C03"}

    # Delete removes file cleanly
    assert delete_plate_map(tmp_path) is True
    assert not saved.exists()
    assert delete_plate_map(tmp_path) is False


def test_move_sample_to_well_empty_swap_and_invalid() -> None:
    samples = [_make_sample("s1.ab1"), _make_sample("s2.ab1"), _make_sample("s3.ab1")]
    current = ["A01", "B01", "C01"]

    # Move to empty well
    ov_empty, swapped_empty = move_sample_to_well(samples, current, 0, "h12")
    assert swapped_empty is None
    assert ov_empty["s1.ab1"] == "H12"
    resolved_empty = resolve_sample_wells(samples, wells=current, well_overrides=ov_empty)
    assert resolved_empty == ["H12", "B01", "C01"]
    assert len(set(resolved_empty)) == len(resolved_empty)

    # Move to occupied well swaps both cleanly
    ov_swap, swapped_name = move_sample_to_well(samples, resolved_empty, 0, "b01", overrides=ov_empty)
    assert swapped_name == "s2.ab1"
    resolved_swap = resolve_sample_wells(samples, wells=current, well_overrides=ov_swap)
    assert resolved_swap == ["B01", "H12", "C01"]
    assert len(set(resolved_swap)) == len(resolved_swap)

    # Invalid target raises ValueError
    with pytest.raises(ValueError):
        move_sample_to_well(samples, current, 0, "I01")
    with pytest.raises(ValueError):
        move_sample_to_well(samples, current, 0, "A00")

    # Out-of-range index raises IndexError
    with pytest.raises(IndexError):
        move_sample_to_well(samples, current, 99, "D04")


def test_resolve_sample_wells_collision_handling() -> None:
    samples = [_make_sample("s1.ab1"), _make_sample("s2.ab1"), _make_sample("s3.ab1")]
    base = ["A01", "A02", "A03"]

    # s3 is manually overridden to A01; s1 loses A01 and gets the first free well (A03, vacated by s3)
    resolved = resolve_sample_wells(samples, wells=base, well_overrides={"s3.ab1": "a1"})
    assert resolved[2] == "A01"
    assert resolved[1] == "A02"
    assert resolved[0] != "A01"
    assert resolved[0] == "A03"
    assert len(set(resolved)) == len(resolved)


@pytest.mark.parametrize("mode", ["basic", "complex"])
@pytest.mark.parametrize("term_w", [100, 80])
def test_render_qc_screen_zero_braille_width_and_version(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    mode: str,
    term_w: int,
) -> None:
    results = _make_ab1_results(tmp_path)
    th = QCThresholds()
    monkeypatch.setattr("sanger_cli.ui.views.get_terminal_width", lambda: term_w)

    rendered = render_qc_screen(
        results,
        th,
        selected_idx=2,
        ui_mode=mode,
        interactive_hints=True,
        use_color=False,
        work_dir=tmp_path,
        backend_name="python",
        well_overrides={results[2].filename: "H12"},
    )
    plain = strip_ansi(rendered)

    # Zero Braille characters anywhere in output
    braille_chars = [ch for ch in plain if 0x2800 <= ord(ch) <= 0x28FF]
    assert braille_chars == [], f"Found Braille chars in {mode} mode (term_w={term_w}): {braille_chars!r}"

    # Version 3.0.0 appears in header/banner
    assert "3.0.0" in plain

    # No line exceeds terminal width
    for lineno, line in enumerate(plain.splitlines(), start=1):
        assert len(line) <= term_w, (
            f"Line {lineno} in {mode} mode exceeds term_w={term_w} (len={len(line)}): {line!r}"
        )

    # Complex mode detail card updates to overridden well H12
    if mode == "complex":
        assert "H12" in plain
        assert "Selected Sample: H12" in plain
        assert "Selected: H12" in plain


def test_run_qc_inspector_interactive_well_reassignment_flow(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    results = _make_ab1_results(tmp_path)
    th = QCThresholds()
    fake_in = _FakeTTY()
    fake_out = _FakeTTY()

    monkeypatch.setattr("sys.stdin", fake_in)
    monkeypatch.setattr("sys.stdout", fake_out)
    monkeypatch.setattr("sanger_cli.ui.views.get_terminal_width", lambda: 100)

    # First failed sample is index 2 (sample_gamma.ab1).
    # Flow:
    #   1) 'w' -> invalid well 'Z99' (no file written)
    #   2) 'w' -> move to empty 'H12' (writes .sanger_plate_map.json)
    #   3) 'w' -> swap onto sample_alpha.ab1's well 'A01' (updates map)
    #   4) 'w' -> 'reset' (deletes .sanger_plate_map.json)
    #   5) 'q' -> exit
    keys = iter(["w", "w", "w", "w", "q"])
    inputs = iter(["Z99", "h12", "A01", "reset"])
    monkeypatch.setattr("sanger_cli.ui.views.read_keypress", lambda: next(keys))

    map_path = tmp_path / PLATE_MAP_FILENAME
    snapshots = {}

    def _fake_input(_prompt: str = "") -> str:
        val = next(inputs)
        if val == "A01":
            # Before swap, verify previous move to H12 was persisted
            assert map_path.is_file()
            snapshots["after_move"] = json.loads(map_path.read_text(encoding="utf-8"))
        elif val == "reset":
            # Before reset, verify swap was persisted
            assert map_path.is_file()
            snapshots["after_swap"] = json.loads(map_path.read_text(encoding="utf-8"))
        return val

    monkeypatch.setattr("builtins.input", _fake_input)

    outcome = run_qc_inspector(results, th, initial_mode="complex", work_dir=tmp_path)
    assert outcome["action"] == "exit"
    assert outcome["selected_idx"] == 2

    # Move persisted H12 for sample_gamma.ab1
    assert snapshots["after_move"][results[2].filename] == "H12"

    # Swap placed sample_gamma.ab1 in A01 and moved sample_alpha.ab1 to H12
    assert snapshots["after_swap"][results[2].filename] == "A01"
    assert snapshots["after_swap"][results[0].filename] == "H12"

    # Reset deleted the plate map file
    assert not map_path.exists()

    # Check status messages in output
    out_plain = strip_ansi(fake_out.text)
    assert "Invalid well" in out_plain
    assert "H12" in out_plain
    assert "Swapped" in out_plain
    assert "reset" in out_plain.lower()
