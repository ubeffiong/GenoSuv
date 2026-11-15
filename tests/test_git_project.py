"""The Git repository is tied to the project directory (the working folder): a different project means a different repository."""
import json
import subprocess
import threading
import urllib.request
from http.server import ThreadingHTTPServer
from pathlib import Path

import pytest

from genosuv import web, workspace


def _git(*a, cwd):
    subprocess.run(["git", *a], cwd=cwd, check=True, capture_output=True)


@pytest.fixture
def two_projects(tmp_path, monkeypatch):
    monkeypatch.setenv("GENOSUV_HOME", str(tmp_path / "home"))           # never touch the real user configuration
    a, b = tmp_path / "projA", tmp_path / "projB"
    for p in (a, b):
        (p / "runs").mkdir(parents=True)
    srv = ThreadingHTTPServer(("127.0.0.1", 0), web.make_handler(tmp_path, workdir=str(a)))
    srv.no_token = True
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    yield a, b, f"http://127.0.0.1:{srv.server_address[1]}"
    srv.shutdown()


def _get(base, path):
    return json.loads(urllib.request.urlopen(base + path).read())


def _post(base, path, body):
    req = urllib.request.Request(base + path, data=json.dumps(body).encode(), method="POST", headers={"Content-Type": "application/json"})
    return json.loads(urllib.request.urlopen(req).read())


def test_status_names_the_project_it_belongs_to(two_projects):
    a, b, base = two_projects
    st = _get(base, "/api/git/status")
    assert Path(st["project"]).resolve() == a.resolve()


def test_changing_the_project_forgets_the_old_repository_and_follows_the_new_project(two_projects):
    a, b, base = two_projects
    run = a / "runs" / "r1"
    run.mkdir()
    _post(base, "/api/git/op", {"op": "repo_set", "repo": str(run)})
    assert workspace.load_config().get("git_repo") == str(run.resolve()) or Path(workspace.load_config()["git_repo"]).resolve() == run.resolve()
    assert Path(_get(base, "/api/git/status")["repo"]).resolve() == run.resolve()
    _post(base, "/api/workspace/set", {"path": str(b), "create": True})
    assert "git_repo" not in workspace.load_config()                                   # the old project's repository is forgotten
    st = _get(base, "/api/git/status")
    assert Path(st["project"]).resolve() == b.resolve()
    assert Path(st["repo"]).resolve().is_relative_to(b.resolve()), st["repo"]          # the repository is now inside the new project


def test_the_page_follows_the_project_and_shows_it():
    html = (Path(web.__file__).parent / "data" / "wizard.html").read_text(encoding="utf-8")
    assert "function gitProjectChanged" in html and "inf.project" in html and "gproj" in html
    assert 'id="g_repo"' not in html and 'id="g_browse"' not in html and 'id="g_use"' not in html      # no folder field, no Browse, no Open: the project directory decides
