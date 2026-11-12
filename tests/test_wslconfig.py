import pytest

from genosuv import wslconfig as W

LIM = {"ram_gb": 15.4, "cpus": 12, "mem_min": 2, "mem_max": 12, "swap_max": 32}
ORIG = "# my note\n[wsl2]\nmemory=8GB\nprocessors=6\nswap=4GB\n\n[boot]\nsystemd=true\n"


def test_existing_file_keeps_comments_and_other_sections(tmp_path, monkeypatch):
    monkeypatch.setattr(W, "limits", lambda: LIM)
    p = tmp_path / ".wslconfig"
    p.write_text(ORIG)
    r = W.write({"memory": "6GB", "autoMemoryReclaim": "gradual"}, p)
    t = p.read_text()
    assert r["changed"] and "memory=6GB" in t and "processors=6" in t and "# my note" in t and "[boot]\nsystemd=true" in t
    assert "[experimental]\nautoMemoryReclaim=gradual" in t
    assert (tmp_path / ".wslconfig.bak-genosuv").read_text() == ORIG            # the user's original is kept
    assert W.read(p)["values"]["memory"] == "6GB"


def test_blank_removes_a_key_and_no_change_writes_nothing(tmp_path, monkeypatch):
    monkeypatch.setattr(W, "limits", lambda: LIM)
    p = tmp_path / ".wslconfig"
    p.write_text(ORIG)
    W.write({"swap": ""}, p)
    assert "swap" not in p.read_text()
    assert W.write({"memory": "8GB"}, p)["changed"] is False


def test_new_file_and_validation(tmp_path, monkeypatch):
    monkeypatch.setattr(W, "limits", lambda: LIM)
    p = tmp_path / ".wslconfig"
    W.write({"memory": "8", "processors": "4"}, p)
    assert p.read_text() == "\n[wsl2]\nmemory=8GB\nprocessors=4\n".lstrip("\n") or "memory=8GB" in p.read_text()
    for bad in ({"memory": "1GB"}, {"memory": "15GB"}, {"processors": "40"}, {"swap": "abc"}, {"autoMemoryReclaim": "x"}, {"kernel": "C:\evil"}):
        with pytest.raises(ValueError):
            W.validate(bad, LIM)


def test_shutdown_refused_while_a_job_runs():
    with pytest.raises(ValueError, match="in progress"):
        W.shutdown(True)


def test_shutdown_refused_when_wsl_is_busy_even_if_this_server_has_no_job(monkeypatch):
    monkeypatch.setattr(W, "IS_WIN", True)
    called = []
    monkeypatch.setattr(W.subprocess, "run", lambda *a, **k: called.append(a))
    with pytest.raises(ValueError, match="not restarting WSL"):
        W.shutdown(False, busy=lambda: "3 analysis process(es) and 1 container(s) are running inside WSL")
    with pytest.raises(ValueError, match="not restarting WSL"):
        W.shutdown(False, busy=lambda: "could not check what is running inside WSL")
    assert not called                                  # wsl --shutdown was never run
