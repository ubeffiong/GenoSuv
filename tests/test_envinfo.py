"""Environment detection and the per-platform recommendation (simulated Linux, macOS, WSL, Windows)."""
import copy

from genosuv import envinfo, installer, wizard


def base(os_kind, **kw):
    i = envinfo.detect(fast=True)
    i = copy.deepcopy(i)
    i.update(os=os_kind, wsl=False, pipeline_host="wsl" if os_kind == "windows" else "native", tools={}, docker_running=False, tools_env_ready=False)
    i.update(kw)
    return i


def test_windows_recommends_wsl_route():
    r = envinfo.recommend(base("windows"))
    assert r["mode"] in ("docker", "conda") and "WSL" in " ".join(r["steps"] + [r["summary"]])


def test_macos_has_no_wsl_and_mentions_conda_or_docker():
    r = envinfo.recommend(base("macos", arch="arm64"))
    text = " ".join(r["steps"] + r["alternatives"] + [r["summary"]])
    assert "WSL" not in " ".join(r["steps"]) and ("conda" in text.lower() or "docker" in text.lower())


def test_linux_without_docker_prefers_conda():
    r = envinfo.recommend(base("linux", tools={"docker": False, "curl": True, "bash": True}))
    assert r["mode"] == "conda"


def test_report_renders_everywhere():
    for k in ("windows", "linux", "macos"):
        assert "Recommended" in envinfo.report(base(k))


def test_exec_mode_param_and_conda_script(monkeypatch, tmp_path):
    P = wizard.validate_params({"exec_mode": "conda"})
    run = tmp_path / "r"
    s = wizard.nextflow_script({"input_type": "fastq", "refs": "x.fa", "_P": P, "mode": "full"}, run)
    assert "-profile local" in s and "genosuv-tools/bin" in s
    P = wizard.validate_params({"exec_mode": "docker"})
    s = wizard.nextflow_script({"input_type": "fastq", "refs": "x.fa", "_P": P, "mode": "full"}, run)
    assert "-profile docker" in s


def test_installer_conda_item_is_optional_in_docker_mode(monkeypatch):
    monkeypatch.setattr(envinfo, "effective_mode", lambda info=None: "docker")
    assert {i["id"]: i for i in installer.status(env=[])}["tools_env"]["group"] == "optional"
    monkeypatch.setattr(envinfo, "effective_mode", lambda info=None: "conda")
    st = {i["id"]: i for i in installer.status(env=[])}
    assert st["tools_env"]["group"] == "required" and st["docker"]["group"] == "optional"


def test_the_launch_script_makes_sure_the_image_matches_before_nextflow_starts(tmp_path):
    """A stale image used to fail the pre-flight check minutes into the run. The script now compares a source
    fingerprint with the one stored in the image, rebuilds when they differ, and then does not resume."""
    P = wizard.validate_params({}, None)
    cfg = {"input_type": "fastq", "refs": "x.fa", "_P": P, "mode": "full"}
    s = wizard.nextflow_script(cfg, tmp_path / "run")
    assert s.index("docker build") < s.index("nextflow run")
    assert wizard.source_stamp() in s and "org.genosuv.src" in s
    assert 'NF_RESUME=""' in s and "$NF_RESUME" in s
    assert "docker info" in s                                                    # a stopped Docker is named, not a mystery
    assert "-resume" not in wizard.nextflow_script(dict(cfg, fresh=True), tmp_path / "run").replace("NF_RESUME", "")
    assert wizard.pipeline_image() == "genosuv:0.1.0"


def test_the_image_fingerprint_follows_pipeline_code_but_not_the_desktop_app(tmp_path, monkeypatch):
    import shutil
    (tmp_path / "genosuv").mkdir()
    (tmp_path / "containers").mkdir()
    (tmp_path / "genosuv" / "cli.py").write_text("a = 1\n")
    (tmp_path / "genosuv" / "wizard.html").write_text("<p>1</p>")
    (tmp_path / "pyproject.toml").write_text("[project]\n")
    monkeypatch.setattr(wizard, "REPO", tmp_path)
    monkeypatch.setattr(wizard, "PKG", tmp_path / "genosuv")
    base = wizard.source_stamp()
    (tmp_path / "genosuv" / "wizard.html").write_text("<p>2</p>")
    assert wizard.source_stamp() == base                                         # UI-only edit: no rebuild
    (tmp_path / "genosuv" / "cli.py").write_text("a = 2\n")
    assert wizard.source_stamp() != base                                         # pipeline code changed: rebuild
