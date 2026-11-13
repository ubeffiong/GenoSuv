"""Tests for the shared modules (paths, proc, util) that replaced per-module copies."""
from __future__ import annotations

import json
import os
import sys

import pytest

from genosuv import paths, proc, util, wizard, workspace


# ---------------------------------------------------------------- paths.translate
@pytest.mark.parametrize("raw,expected", [
    (r"C:\a b\c", "/mnt/c/a b/c"),
    (r"F:\IRCE Project Drive\a b\c.csv", "/mnt/f/IRCE Project Drive/a b/c.csv"),
    ("C:/x/y", "/mnt/c/x/y"),
    ("C:\\", "/mnt/c"),
    ("C:", "/mnt/c"),
    (r"\\?\C:\x", "/mnt/c/x"),                                  # extended-length prefix
    (r"\\wsl$\Ubuntu\home\u", "/home/u"),                       # inside the distribution
    (r"\\wsl.localhost\Ubuntu\home\u", "/home/u"),
    ("/already/posix", "/already/posix"),
])
def test_translate_known_forms(raw, expected):
    assert paths.translate(raw) == expected


def test_translate_refuses_what_wsl_cannot_reach():
    """Was: a UNC share became '//server/share' (wizard.win_to_wsl), which WSL cannot open, and the
    pipeline wrote its output to a directory nobody was watching."""
    unc = r"\\server\share\dir"
    assert paths.translate(unc) is None
    with pytest.raises(ValueError, match="network share"):
        paths.translate(unc, strict=True)
    assert paths.translate(r"\\?\UNC\server\share\dir") is None
    assert paths.translate("C:foo") is None                    # relative to a drive's cwd: ambiguous
    with pytest.raises(ValueError):
        paths.translate("C:foo", strict=True)
    assert paths.translate(r"rel\path") is None
    assert paths.translate(r"rel\path", allow_relative=True) == "rel/path"


def test_wizard_and_workspace_use_the_one_translator():
    """Was: three implementations that disagreed."""
    assert wizard.win_to_wsl(r"E:\My Data\runs") == "/mnt/e/My Data/runs"
    assert wizard.win_to_wsl("/already/posix") == "/already/posix"
    with pytest.raises(ValueError):
        wizard.win_to_wsl(r"\\server\share\x")
    if os.name == "nt":
        assert workspace.wsl_path(r"E:\My Data\runs") == "/mnt/e/My Data/runs"
        assert workspace.wsl_path(r"\\server\share") is None
    import inspect
    assert "paths.translate" in inspect.getsource(wizard.win_to_wsl)
    assert "paths.to_wsl" in inspect.getsource(workspace.wsl_path)


def test_inside_is_not_fooled_by_a_shared_prefix(tmp_path):
    (tmp_path / "runs").mkdir()
    (tmp_path / "runs-evil").mkdir()
    assert paths.inside(tmp_path / "runs" / "x", tmp_path / "runs")
    assert not paths.inside(tmp_path / "runs-evil", tmp_path / "runs")


# ---------------------------------------------------------------- proc
def test_proc_run_decodes_utf8_and_reports_failures(tmp_path):
    """Was: text=True alone decoded with the locale codec (cp1252 on Windows), mangling UTF-8."""
    code = "import sys; sys.stdout.buffer.write('caf\\u00e9 \\u00b5 \\u2713'.encode('utf-8'))"
    rc, out = proc.run([sys.executable, "-c", code])
    assert rc == 0 and out == "caf\u00e9 \u00b5 \u2713"
    rc, out = proc.run(["definitely-not-a-program-xyz"])
    assert rc == 127
    rc, out = proc.run([sys.executable, "-c", "import time; time.sleep(5)"], timeout=0.5)
    assert rc == 124


def test_proc_redacts_credentials():
    assert "ghp_abc123" not in proc.redact("remote: https://x:ghp_abc123@github.com failed")
    assert "hunter2" not in proc.redact("password=hunter2")


# ---------------------------------------------------------------- util
def test_atomic_write_json_replaces_without_a_partial_file(tmp_path):
    p = tmp_path / "state.json"
    util.atomic_write_json(p, {"a": 1})
    util.atomic_write_json(p, {"a": 2, "b": [1, 2]})
    assert json.loads(p.read_text(encoding="utf-8")) == {"a": 2, "b": [1, 2]}
    assert [x.name for x in tmp_path.iterdir()] == ["state.json"], "no temp file left behind"


def test_atomic_write_text_is_utf8(tmp_path):
    p = tmp_path / "t.txt"
    util.atomic_write(p, "caf\u00e9\n")
    assert p.read_bytes() == "caf\u00e9\n".encode("utf-8")


# ---------------------------------------------------------------- no stray copies
def test_no_module_defines_its_own_wsl_regex_translator():
    """The three-way duplicate must not creep back: only paths.py may build /mnt/<drive> paths."""
    import re
    from pathlib import Path
    root = Path(__file__).resolve().parent.parent / "genosuv"
    offenders = []
    for f in root.glob("*.py"):
        if f.name == "paths.py":
            continue
        for n, line in enumerate(f.read_text(encoding="utf-8").splitlines(), 1):
            if re.search(r'f?"/mnt/\{', line) or "'/mnt/' +" in line or '"/mnt/" +' in line:
                offenders.append(f"{f.name}:{n}")
    assert not offenders, offenders


def test_runinfo_and_revcomp_have_one_implementation():
    """RunInfo.xml was parsed by a regex in demux, ElementTree in samplesheet and three inline
    regexes; reverse-complement lived in demux, demuxcompare and seqio."""
    import re
    from pathlib import Path
    from genosuv import demux, demuxcompare, samplesheet, seqio
    root = Path(__file__).resolve().parent.parent / "genosuv"
    inline = [f.name for f in root.glob("*.py")
              if f.name != "samplesheet.py" and "<Run Id=" in f.read_text(encoding="utf-8")
              and re.search(r"re\.(search|findall)\(r?['\"]<Run", f.read_text(encoding="utf-8"))]
    assert not inline, inline
    assert demux.revcomp is seqio.revcomp
    assert demuxcompare._rc("acgtn") == "NACGT"
    assert "def revcomp" not in (root / "demux.py").read_text(encoding="utf-8")


def test_run_id_of_is_tolerant(tmp_path):
    from genosuv import samplesheet
    assert samplesheet.run_id_of(tmp_path) is None
    (tmp_path / "RunInfo.xml").write_text("<broken")
    assert samplesheet.run_id_of(tmp_path) is None
    (tmp_path / "RunInfo.xml").write_text('<RunInfo><Run Id="R1" Number="7"><Flowcell>F</Flowcell><Instrument>I</Instrument>'
                                          '<Reads><Read Number="1" NumCycles="5" IsIndexedRead="N"/></Reads></Run></RunInfo>')
    assert samplesheet.run_id_of(tmp_path) == "R1"
    assert samplesheet.read_run_info(tmp_path / "RunInfo.xml")["run_number"] == "7"


def test_a_short_reference_is_not_over_credited_in_region_calls():
    """A reference covering a tenth of the window used to score about 1.0 (containment over the smaller set)."""
    import random
    from genosuv import lineagecall
    rnd = random.Random(3)
    full = "".join(rnd.choice("ACGT") for _ in range(700))
    other = "".join(rnd.choice("ACGT") for _ in range(700))
    refs = {"r1|full|S": full, "r2|short|S": full[:70], "r3|other|S": other}
    info = lineagecall._ref_index(refs, 13)
    got = lineagecall._call_region(full, "S", info, 13, 0, 600)
    assert got["label"] == "full" and got["containment"] > 0.95
    short_only = {k: v for k, v in info.items() if k.startswith("r2")}
    low = lineagecall._call_region(full, "S", short_only, 13, 0, 600)
    assert low["containment"] < 0.2
