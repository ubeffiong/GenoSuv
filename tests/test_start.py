"""Starting GenoSuv: the desktop icon, the launcher, finding a window that is already open, and the start-up checks."""
import json
import shutil
import struct
import subprocess
import threading
from http.server import ThreadingHTTPServer
from pathlib import Path

import pytest

from genosuv import desktop, web

ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture
def home(tmp_path, monkeypatch):
    monkeypatch.setenv("GENOSUV_HOME", str(tmp_path / "home"))
    return tmp_path / "home"


def test_the_icon_is_a_valid_png_ico_and_icns_with_a_transparent_corner_and_a_drawn_centre():
    png = desktop.png_bytes(64)
    assert png[:8] == b"\x89PNG\r\n\x1a\n" and struct.unpack(">II", png[16:24]) == (64, 64)
    raw = desktop.icon_rgba(64)
    assert raw[3] == 0                                                   # the top-left pixel is outside the rounded tile
    centre = raw[(32 * 64 + 32) * 4:(32 * 64 + 32) * 4 + 4]
    assert centre[3] == 255
    px = [raw[i:i + 3] for i in range(0, len(raw), 4) if raw[i + 3] == 255]
    assert len({bytes(p) for p in px}) > 3                               # tile, strands and rungs, not a flat square
    ico = desktop.ico_bytes()
    assert ico[:4] == b"\x00\x00\x01\x00" and struct.unpack("<H", ico[4:6])[0] == 2
    assert desktop.icns_bytes()[:4] == b"icns"


def test_the_linux_entry_runs_the_launcher_and_install_and_remove_leave_nothing_behind(home, tmp_path, monkeypatch):
    monkeypatch.setenv("XDG_DATA_HOME", str(tmp_path / "share"))
    monkeypatch.setenv("HOME", str(tmp_path))
    monkeypatch.setattr(Path, "home", classmethod(lambda cls: tmp_path))
    monkeypatch.setattr(desktop, "linux_desktop_dir", lambda: tmp_path / "Desktop")
    (tmp_path / "Desktop").mkdir()
    icons = {"png": tmp_path / "i.png", "ico": tmp_path / "i.ico", "icns": tmp_path / "i.icns"}
    made = desktop.install_linux(ROOT, icons, desktop=True)
    entry = (tmp_path / "share" / "applications" / "genosuv.desktop").read_text()
    assert "Name=GenoSuv" in entry and "genosuv_launcher.sh" in entry and "Terminal=false" in entry and len(made) == 2
    assert (tmp_path / "Desktop" / "genosuv.desktop").exists()
    removed = desktop.remove()
    assert any("genosuv.desktop" in r for r in removed)
    assert not (tmp_path / "Desktop" / "genosuv.desktop").exists() and not (tmp_path / "share" / "applications" / "genosuv.desktop").exists()


def test_the_native_windows_launcher_starts_the_window_from_the_genosuv_folder(tmp_path, monkeypatch):
    monkeypatch.setenv("LOCALAPPDATA", str(tmp_path / "local"))
    seen = {}
    monkeypatch.setattr(desktop, "_make_shortcuts", lambda target, args, workdir, icon, desk: seen.update(target=target, workdir=workdir) or ["x.lnk"])
    icons = {"png": tmp_path / "i.png", "ico": tmp_path / "i.ico", "icns": tmp_path / "i.icns"}
    (tmp_path / "i.ico").write_bytes(b"ico")
    out = desktop.install_windows_native(ROOT, icons, True)
    cmd = (tmp_path / "local" / "GenoSuv" / "GenoSuv.cmd").read_text()
    assert "-m genosuv serve" in cmd and str(ROOT.resolve()) in cmd and seen["target"].endswith("GenoSuv.cmd") and out[-1] == "x.lnk"


def test_the_launcher_script_is_valid_shell_and_checks_python_and_the_package_before_starting():
    sh = (ROOT / "scripts" / "genosuv_launcher.sh").read_text(encoding="utf-8")
    for needle in ("sys.version_info < (3, 10)", "import genosuv", "genosuv doctor", "exec \"$PY\" -m genosuv serve", "launcher.log"):
        assert needle in sh, needle
    if shutil.which("bash"):
        assert subprocess.run(["bash", "-n"], input=sh.replace(chr(13), "").encode(), capture_output=True).returncode == 0


def test_a_second_start_finds_the_window_that_is_already_open(home, tmp_path):
    srv = ThreadingHTTPServer(("127.0.0.1", 0), web.make_handler(tmp_path))
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    try:
        port = srv.server_address[1]
        home.mkdir(parents=True, exist_ok=True)
        rec = {"url": f"http://127.0.0.1:{port}/?t=k", "port": port, "pid": 1, "root": str(tmp_path.resolve())}
        (home / "server.json").write_text(json.dumps(rec))
        assert web.running_instance(tmp_path) == rec["url"]
        other = tmp_path / "other"
        other.mkdir()
        assert web.running_instance(other) is None                         # a window for another folder is not this one
    finally:
        srv.shutdown()
    assert web.running_instance(tmp_path) is None                          # the window is gone: a stale record is ignored


def test_no_record_or_a_broken_one_means_nothing_is_running(home, tmp_path):
    assert web.running_instance(tmp_path) is None
    home.mkdir(parents=True, exist_ok=True)
    (home / "server.json").write_text("{not json")
    assert web.running_instance(tmp_path) is None


def test_the_health_check_answers_without_a_key_and_reveals_nothing(tmp_path):
    import urllib.request
    srv = ThreadingHTTPServer(("127.0.0.1", 0), web.make_handler(tmp_path))
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    try:
        r = urllib.request.urlopen(f"http://127.0.0.1:{srv.server_address[1]}/healthz")
        assert r.status == 200 and r.read() == b"ok"
    finally:
        srv.shutdown()


def test_startup_checks_are_lines_and_never_raise(monkeypatch):
    lines = web.startup_checks()
    assert lines and all(isinstance(x, str) for x in lines) and any(x.startswith("NCBI key") for x in lines)
    from genosuv import envinfo

    def boom(*a, **k):
        raise RuntimeError("no")
    monkeypatch.setattr(envinfo, "detect", boom)
    assert any("could not run" in x for x in web.startup_checks())


def test_the_commands_exist():
    out = subprocess.run(["python", "-m", "genosuv", "desktop-icon", "--help"], capture_output=True, text=True, cwd=ROOT)
    assert out.returncode == 0 and "--remove" in out.stdout
    out = subprocess.run(["python", "-m", "genosuv", "serve", "--help"], capture_output=True, text=True, cwd=ROOT)
    assert "--new-instance" in out.stdout
