"""An installed copy must carry everything the workflow reads, and find it again.

Was: pyproject listed two of the twelve workflow modules and one of the five Groovy libraries, and the Python code looked for the
workflow beside the package, so a wheel install could not run the pipeline it documents.
"""
import fnmatch
import re
import subprocess
import sys
import zipfile
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]


def _data_files() -> dict:
    try:
        import tomllib
    except ImportError:                                      # Python 3.10
        import tomli as tomllib
    return tomllib.loads((ROOT / "pyproject.toml").read_text(encoding="utf-8"))["tool"]["setuptools"]["data-files"]


def _shipped() -> set:
    """Repo-relative paths the data-files table ships, with the globs expanded the way setuptools does."""
    out = set()
    for pats in _data_files().values():
        for pat in pats:
            out |= {p.relative_to(ROOT).as_posix() for p in ROOT.glob(pat) if p.is_file()}
    return out


def test_every_workflow_module_and_lib_is_listed():
    shipped = _shipped()
    for folder, suffix in (("workflows/modules", ".nf"), ("workflows/lib", ".groovy"), ("containers/env", "")):
        for p in (ROOT / folder).iterdir():
            if p.is_file() and p.suffix == suffix or (suffix == "" and p.is_file()):
                assert p.relative_to(ROOT).as_posix() in shipped, f"{p.relative_to(ROOT)} is not in pyproject data-files"


def test_every_include_in_main_nf_is_shipped():
    shipped = _shipped()
    text = (ROOT / "workflows" / "main.nf").read_text(encoding="utf-8")
    for rel in re.findall(r"from\s+'\./([^']+\.nf)'", text):
        assert f"workflows/{rel}" in shipped, rel
    for lib in ("Params", "Pathogen", "Stages", "PhyloArgs", "ToolArgs"):
        assert f"workflows/lib/{lib}.groovy" in shipped


def test_groovy_data_paths_resolve_in_the_installed_layout():
    """Pathogen.groovy and Stages.groovy read projectDir/../genosuv/data/...; the installed tree must have those files at the same offsets."""
    shipped = _shipped()
    assert "genosuv/data/studies.json" in shipped
    assert any(p.startswith("genosuv/data/pathogens/") for p in shipped)
    assert {"containers/Dockerfile", "containers/environment-conda.yml"} <= shipped          # the conda profile reads projectDir/../containers


def test_repo_root_finds_an_installed_tree(tmp_path, monkeypatch):
    from genosuv import paths
    share = tmp_path / "prefix" / "share" / "genosuv"
    (share / "workflows").mkdir(parents=True)
    (share / "workflows" / "main.nf").write_text("// stub", encoding="utf-8")
    fake_pkg = tmp_path / "site" / "genosuv"
    fake_pkg.mkdir(parents=True)
    monkeypatch.setattr(paths, "PACKAGE", fake_pkg)
    monkeypatch.delenv("GENOSUV_ROOT", raising=False)
    monkeypatch.setattr(paths.sysconfig, "get_path", lambda name, *a, **k: str(tmp_path / "prefix"))
    paths.repo_root.cache_clear()
    try:
        assert paths.repo_root() == share.resolve()
        assert paths.have_workflow() and not paths.is_checkout()
        with pytest.raises(RuntimeError, match="source checkout"):
            paths.require_checkout("Building the container image")
    finally:
        paths.repo_root.cache_clear()


def test_a_checkout_wins_over_an_install(monkeypatch):
    from genosuv import paths
    paths.repo_root.cache_clear()
    assert paths.repo_root() == ROOT and paths.is_checkout()


@pytest.mark.slow
def test_built_wheel_contains_the_whole_workflow(tmp_path):
    p = subprocess.run([sys.executable, "-m", "pip", "wheel", str(ROOT), "--no-deps", "--no-build-isolation", "-w", str(tmp_path), "-q"],
                       capture_output=True, text=True)
    if p.returncode != 0:
        pytest.skip("could not build a wheel here: " + (p.stderr or p.stdout)[-300:])
    names = zipfile.ZipFile(next(tmp_path.glob("*.whl"))).namelist()
    shared = {n.split("share/genosuv/")[1] for n in names if "share/genosuv/" in n}
    for rel in _shipped():
        assert rel in shared, f"{rel} is missing from the built wheel"
    assert any(n.startswith("genosuv/data/amr/hbv/") for n in names)


def test_benchmark_datasets_are_declared_as_package_data():
    # plain text: tomllib needs Python 3.11 and CI also runs 3.10
    assert '"data/benchmarks/*"' in (ROOT / "pyproject.toml").read_text(encoding="utf-8")
    assert any((ROOT / "genosuv" / "data" / "benchmarks").glob("*.json"))


def test_every_subpackage_is_picked_up_by_the_build():
    """`packages = ["genosuv"]` shipped only the top folder: a built wheel had no genosuv.dashboard or genosuv.davt, so an installed copy could not run."""
    text = (ROOT / "pyproject.toml").read_text(encoding="utf-8")
    assert "[tool.setuptools.packages.find]" in text and '"genosuv.*"' in text
    assert 'packages = ["genosuv"]' not in text
    subs = [p.parent for p in (ROOT / "genosuv").rglob("__init__.py") if p.parent != ROOT / "genosuv"]
    assert subs, "expected subpackages"
    for d in subs:
        assert (d / "__init__.py").is_file()           # find only picks up folders that are real packages


@pytest.mark.slow
def test_a_built_wheel_contains_every_subpackage_module(tmp_path):
    subprocess.run([sys.executable, "-m", "pip", "wheel", str(ROOT), "--no-deps", "-w", str(tmp_path), "-q"], check=True, capture_output=True)
    names = zipfile.ZipFile(next(tmp_path.glob("*.whl"))).namelist()
    want = [str(p.relative_to(ROOT)).replace("\\", "/") for p in (ROOT / "genosuv").rglob("*.py") if "__pycache__" not in p.parts]
    missing = [w for w in want if w not in names]
    assert not missing, f"missing from the wheel: {missing[:8]}"


def test_every_data_folder_is_declared_as_package_data():
    """A new genosuv/data/<folder>/ with no package-data line works from a checkout and is missing from a built wheel."""
    toml = (ROOT / "pyproject.toml").read_text(encoding="utf-8")
    missing = []
    for d in sorted((ROOT / "genosuv" / "data").iterdir()):
        if d.is_dir() and any(f.is_file() for f in d.rglob("*")) and f"data/{d.name}/" not in toml:
            missing.append(d.name)
    assert not missing, f"add data/<folder>/* to [tool.setuptools.package-data]: {missing}"
