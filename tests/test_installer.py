import io
from pathlib import Path

import pytest

from genosuv import installer as I


def machine(ok_ids, manual=()):
    """A synthetic status list: items in ok_ids are installed; items in `manual` cannot be automated."""
    st = []
    for it in I.ITEMS:
        d = dict(it)
        d.update(ok=it["id"] in ok_ids, detail="", blocked_by=[], auto=it["id"] not in manual and it["id"] != "python", manual="do it by hand" if it["id"] in manual else "")
        st.append(d)
    return st


def ids(plan):
    return [s["title"] for s in plan["steps"]]


def test_fresh_windows_pc_installs_in_order_and_stops_at_restart():
    st = machine({"python"})
    p = I.plan([i["id"] for i in I.ITEMS], st)
    t = ids(p)
    assert "numpy" in t[0] and "WSL2" in t[1]                       # numpy first, then WSL
    assert any("Git" in x for x in t) and any("GitHub CLI" in x for x in t) and any("BaseSpace" in x for x in t)
    assert not any("Docker" in x for x in t) and not any("Nextflow" in x for x in t) and not any("container image" in x for x in t)
    assert p["needs_restart"] is True
    reasons = {s["id"]: s["reason"] for s in p["skipped"]}
    assert all("after restart" in reasons[k] for k in ("docker", "nextflow", "image"))        # the user is told what is left
    assert reasons["python"] == "already installed"


def test_after_wsl_only_docker_needs_a_restart_next():
    st = machine({"python", "numpy", "wsl"})
    p = I.plan(["docker", "nextflow", "image"], st)
    assert any("Docker" in x for x in ids(p)) and any("Nextflow" in x for x in ids(p))        # nextflow only needs WSL: no restart wait
    assert not any("container image" in x for x in ids(p)) and p["needs_restart"]
    st = machine({"python", "numpy", "wsl", "docker", "nextflow"})
    p = I.plan(["image"], st)
    assert ids(p) == ["Build the GenoSuv container image (about 10 minutes)"] and not p["needs_restart"]


def test_dependencies_are_explained_not_silently_added():
    p = I.plan(["image"], machine({"python", "numpy", "wsl"}))                                # docker missing and not selected
    assert p["steps"] == [] and "select it too" in p["skipped"][0]["reason"]
    p = I.plan(["docker", "image"], machine({"python", "wsl"}))                               # selected together: docker now, image after restart
    assert len(p["steps"]) == 1 and "after restart" in p["skipped"][0]["reason"]


def test_ready_machine_and_manual_items():
    p = I.plan([i["id"] for i in I.ITEMS], machine({i["id"] for i in I.ITEMS}))
    assert p["steps"] == [] and not p["needs_restart"] and {s["reason"] for s in p["skipped"]} == {"already installed"}
    p = I.plan(["git"], machine({"python"}, manual={"git"}))
    assert p["steps"] == [] and p["skipped"][0]["reason"] == "do it by hand"
    with pytest.raises(ValueError, match="unknown item"):
        I.plan(["rm -rf"], machine(set()))


def test_steps_are_argument_lists_with_fixed_package_ids(monkeypatch, tmp_path):
    monkeypatch.setenv("GENOSUV_HOME", str(tmp_path))
    g = I.step_for("git")["argv"]
    assert g[:3] == ["winget", "install", "--id"] and g[3] == "Git.Git" and "--accept-package-agreements" in g
    assert I.step_for("docker")["argv"][3] == "Docker.DockerDesktop" and I.step_for("gh")["argv"][3] == "GitHub.cli"
    assert I.step_for("numpy")["argv"][-3:] == ["install", "--upgrade", "numpy"]
    assert all(isinstance(a, str) for k in ("git", "gh", "docker", "numpy", "wsl", "basespace") for a in I.step_for(k)["argv"])
    assert "RunAs" in I.step_for("wsl")["argv"][-1]                                          # the OS shows its own admin prompt
    for k in ("nextflow", "image"):
        argv = I.step_for(k)["argv"]
        script = Path(argv[-1].replace("/mnt/", "").split("/", 1)[-1]) if False else None
    assert (tmp_path / "setup" / "setup_nextflow.sh").read_text().startswith("#!/usr/bin/env bash")
    assert "docker build" in (tmp_path / "setup" / "build_image.sh").read_text()
    with pytest.raises(ValueError):
        I.step_for("python")


def test_basespace_download_rejects_error_pages_and_installs_real_programs(tmp_path):
    class R(io.BytesIO):
        def __enter__(self): return self
        def __exit__(self, *a): return False

    html = b"<?xml version='1.0'?><Error><Code>NoSuchKey</Code></Error>"
    with pytest.raises(RuntimeError, match="not a BaseSpace CLI"):
        I.download_bs(tmp_path, log=lambda *_: None, opener=lambda u, timeout=0: R(html))
    assert not list(tmp_path.glob("bs*"))                                                      # nothing half-installed is left behind
    fake = (b"MZ" if I.IS_WIN else b"\x7fELF") + b"\0" * 5_100_000
    out = I.download_bs(tmp_path, log=lambda *_: None, opener=lambda u, timeout=0: R(fake))
    assert out.exists() and out.name in ("bs.exe", "bs") and out.stat().st_size > 5_000_000
    from genosuv import basespace
    import os
    os.environ["GENOSUV_HOME"] = str(tmp_path.parent)                                          # find_bs also looks in ~/.genosuv/bin
    (Path(tmp_path.parent) / "bin").mkdir(exist_ok=True)
    (Path(tmp_path.parent) / "bin" / out.name).write_bytes(fake)
    assert basespace.find_bs("") is not None


def test_status_shape_on_this_machine():
    st = I.status(env=[{"id": "wsl", "ok": False, "detail": "x"}, {"id": "docker", "ok": False, "detail": "x"},
                       {"id": "nextflow", "ok": False, "detail": "x"}, {"id": "image", "ok": False, "detail": "x"}])
    by = {s["id"]: s for s in st}
    assert set(by) == set(I.ORDER) and by["docker"]["blocked_by"] == (["wsl"] if I.IS_WIN else []) and by["numpy"]["group"] == "required"
    assert by["git"]["group"] == "optional" and by["python"]["auto"] is False and "python.org" in by["python"]["manual"]
