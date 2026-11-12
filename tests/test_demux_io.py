"""Resilience of the demultiplexer's file access: flaky or cloud-synced drives, and OneDrive placeholders.

A real run was killed by `OSError: [Errno 22] Invalid argument` on a plain read() in a prefetch thread, in a run
folder inside OneDrive. One failed read killed a worker and, with it, hours of work.
"""
from __future__ import annotations

import os
from types import SimpleNamespace

import pytest
from test_demux import _make_run

from genosuv import demux, paths


class Flaky:
    """A file whose reads fail a set number of times (shared counter), then work."""

    def __init__(self, f, state):
        self.f, self.state = f, state

    def seek(self, *a):
        return self.f.seek(*a)

    def read(self, n=-1):
        self.state["reads"] += 1
        if self.state["fail"] > 0:
            self.state["fail"] -= 1
            raise OSError(22, "Invalid argument")
        return self.f.read(n)

    def fileno(self):
        return self.f.fileno()

    def close(self):
        self.f.close()


@pytest.fixture
def cycle(tmp_path, monkeypatch):
    root = tmp_path / "run"
    _make_run(root, False)
    path = root / "Data/Intensities/BaseCalls/L001/0001.bcl.bgzf"
    monkeypatch.setattr(demux.time, "sleep", lambda s: None)          # no real waiting in the tests
    want = demux.BgzfCycle(path).read(0, 50).tolist()
    return root, path, want


def _flaky_open(monkeypatch, state):
    real = open
    monkeypatch.setattr(demux, "open", lambda p, *a, **k: Flaky(real(p, *a, **k), state), raising=False)


def test_a_failed_read_is_retried_and_gives_the_same_data(cycle, monkeypatch):
    """Was: one OSError in a read killed the worker."""
    _, path, want = cycle
    state = {"fail": 3, "reads": 0}
    _flaky_open(monkeypatch, state)
    got = demux.BgzfCycle(path).read(0, 50).tolist()
    assert got == want and state["fail"] == 0 and state["reads"] > 3


def test_a_persistent_failure_ends_with_a_message_that_says_what_to_do(cycle, monkeypatch):
    _, path, _ = cycle
    state = {"fail": 10**6, "reads": 0}
    _flaky_open(monkeypatch, state)
    with pytest.raises(OSError) as ei:
        demux.BgzfCycle(path).read(0, 50)
    msg = str(ei.value)
    assert path.name in msg and "OneDrive" in msg and "Always keep on this device" in msg and "resume" in msg
    assert state["reads"] == demux.IO_RETRIES + 1, "it tried the stated number of times, no more"


def test_a_failed_open_is_retried_too(cycle, monkeypatch):
    _, path, want = cycle
    calls = {"n": 0}
    real = open

    def flaky_open(p, *a, **k):
        calls["n"] += 1
        if calls["n"] <= 2:
            raise OSError(22, "Invalid argument")
        return real(p, *a, **k)

    monkeypatch.setattr(demux, "open", flaky_open, raising=False)
    assert demux.BgzfCycle(path).read(0, 50).tolist() == want and calls["n"] == 3


def test_the_pass_filter_remaps_after_a_failed_page_read(tmp_path, monkeypatch):
    import struct
    import numpy as np
    monkeypatch.setattr(demux.time, "sleep", lambda s: None)
    f = tmp_path / "s_1.filter"
    f.write_bytes(struct.pack("<3I", 0, 3, 6) + bytes([1, 0, 1, 1, 0, 1]))
    pf = demux.read_filter(f)
    good = pf._m
    state = {"fail": 2, "remaps": 0}

    class Bad:
        def __getitem__(self, k):
            if state["fail"] > 0:
                state["fail"] -= 1
                raise OSError(22, "Invalid argument")
            return good[k]

    pf._m = Bad()
    real_remap = pf._remap
    pf._remap = lambda: (state.__setitem__("remaps", state["remaps"] + 1), setattr(pf, "_m", Bad()))[0]
    assert list(pf[:]) == [1, 0, 1, 1, 0, 1] and state["remaps"] == 2


# ---------------------------------------------------------------- OneDrive placeholders
def test_online_only_files_are_refused_before_the_run_not_hours_into_it(tmp_path, monkeypatch):
    root = tmp_path / "run"
    _make_run(root, False)
    monkeypatch.setattr(paths, "is_online_only", lambda p: str(p).endswith(".bcl.bgzf"))
    with pytest.raises(RuntimeError) as ei:
        demux.demux(root, root / "sheet.csv", tmp_path / "out", workers=1, log=lambda *_: None)
    msg = str(ei.value)
    assert "online-only" in msg and "Always keep on this device" in msg and "--allow-online-only" in msg
    assert "of" in msg and ".bcl.bgzf" in msg
    assert not (tmp_path / "out" / "S0_R1.fastq.gz").exists(), "nothing was started"


def test_the_override_lets_it_run_anyway(tmp_path, monkeypatch):
    root = tmp_path / "run"
    _make_run(root, False)
    monkeypatch.setattr(paths, "is_online_only", lambda p: True)
    r = demux.demux(root, root / "sheet.csv", tmp_path / "out", workers=1, log=lambda *_: None, allow_online_only=True)
    assert r["pf"] > 0 and (tmp_path / "out" / "S0_R1.fastq.gz").exists()


@pytest.mark.skipif(os.name != "nt", reason="file attributes are Windows-only")
def test_windows_recall_attributes_mean_online_only(monkeypatch):
    def fake(attrs):
        return lambda p: SimpleNamespace(st_file_attributes=attrs)

    for attrs, expect in ((0x400000, True), (0x40000, True), (0x1000, True), (0x20, False), (0x20 | 0x80000, False), (0x20 | 0x100000, False)):
        monkeypatch.setattr(paths.os, "stat", fake(attrs))
        assert paths.is_online_only("x") is expect, hex(attrs)
    monkeypatch.undo()
    assert paths.is_online_only(__file__) is False and paths.is_online_only(r"C:\definitely\not\here") is False


def test_online_only_summary_counts_and_samples():
    import tempfile
    from pathlib import Path
    d = Path(tempfile.mkdtemp())
    files = []
    for i in range(6):
        (d / f"f{i}").write_text("x")
        files.append(d / f"f{i}")
    real = paths.is_online_only
    paths.is_online_only = lambda p: Path(p).name in ("f1", "f3", "f5")
    try:
        rep = paths.online_only(files, examples=2)
    finally:
        paths.is_online_only = real
    assert rep["total"] == 6 and rep["count"] == 3 and len(rep["examples"]) == 2
