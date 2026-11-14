import json
import subprocess
import threading
import time
import urllib.error
import urllib.parse
import urllib.request
from http.server import ThreadingHTTPServer

import pytest

from genosuv import gitops, web

pytestmark = pytest.mark.skipif(not gitops.find_git(), reason="git not installed")


def _start(tmp_path):
    srv = ThreadingHTTPServer(("127.0.0.1", 0), web.make_handler(tmp_path))
    srv.no_token = True        # the session token is exercised in test_web.test_session_token
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    return srv, f"http://127.0.0.1:{srv.server_address[1]}"


def call(base, path, body=None):
    req = urllib.request.Request(base + path, data=None if body is None else json.dumps(body).encode(),
                                 method="GET" if body is None else "POST", headers={"Content-Type": "application/json"})
    try:
        r = urllib.request.urlopen(req)
        return r.status, json.loads(r.read())
    except urllib.error.HTTPError as e:
        return e.code, json.loads(e.read())


def wait(base, jid, secs=60):
    for _ in range(secs * 2):
        code, j = call(base, "/api/job/" + urllib.parse.quote(jid))
        if j["state"] != "running":
            return j
        time.sleep(0.5)
    raise AssertionError("job did not finish")


def test_git_workflow_through_the_api(tmp_path, monkeypatch):
    empty = tmp_path / "empty.gitconfig"
    empty.write_text("")
    monkeypatch.setenv("GIT_CONFIG_GLOBAL", str(empty))          # no global identity: the test must not depend on this PC's git settings
    monkeypatch.setenv("GIT_CONFIG_NOSYSTEM", "1")
    # git now operates INSIDE the working folder (runs/): a run session folder is what a user
    # puts under version control, and an arbitrary directory is refused.
    repo = tmp_path / "runs" / "proj"
    repo.mkdir(parents=True)
    (repo / "a.py").write_text("x = 1\n")
    bare = tmp_path / "remote.git"
    subprocess.run(["git", "init", "--bare", "-b", "main", str(bare)], check=True, capture_output=True)
    srv, base = _start(tmp_path)
    try:
        R = str(repo)
        q = "?repo=" + urllib.parse.quote(R)
        assert call(base, "/api/git/status" + q)[1]["is_repo"] is False
        code, r = call(base, "/api/git/op", {"op": "init", "repo": R, "branch": "main"})
        assert code == 200 and r["initialised"] and r["gitignore_updated"]
        assert call(base, "/api/git/op", {"op": "init", "repo": R})[0] == 400                      # already a repository
        # committing without a name is refused in plain language, then works after saving the identity
        call(base, "/api/git/op", {"op": "stage", "repo": R})
        code, e = call(base, "/api/git/op", {"op": "commit", "repo": R, "message": "first"})
        assert code == 400 and not e["error"].startswith("GitError")
        assert call(base, "/api/git/op", {"op": "identity", "repo": R, "name": "T U", "email": "t@example.org"})[0] == 200
        code, r = call(base, "/api/git/op", {"op": "commit", "repo": R, "message": "first"})
        assert code == 200 and r["committed"]
        # track changes: the status lists the edit, the diff shows it, the history shows the commit
        (repo / "a.py").write_text("x = 2\n")
        st = call(base, "/api/git/status" + q)[1]
        assert st["branch"] == "main" and [f["path"] for f in st["files"]] == ["a.py"]
        assert "+x = 2" in call(base, "/api/git/diff" + q + "&path=a.py")[1]["diff"]
        assert call(base, "/api/git/diff" + q + "&path=../../x")[0] == 400
        lg = call(base, "/api/git/log" + q)[1]["log"]
        assert lg[0]["subject"] == "first" and "x = 1" in call(base, "/api/git/show" + q + "&rev=" + lg[0]["short"])[1]["text"]
        # remote + push: needs explicit confirmation, runs as a job, upstream gets set
        assert call(base, "/api/git/op", {"op": "remote_set", "repo": R, "name": "origin", "url": str(bare)})[0] == 200
        assert call(base, "/api/git/op", {"op": "remote_set", "repo": R, "url": "https://u:ghp_abcdefghijklmnopqrstuvwxyz0123456789@github.com/o/r.git"})[0] == 400
        code, e = call(base, "/api/git/op", {"op": "push", "repo": R})
        assert code == 400 and "confirm the push" in e["error"] and str(bare) in e["error"]
        code, j = call(base, "/api/git/op", {"op": "push", "repo": R, "confirm": True})
        assert code == 200
        assert wait(base, j["id"])["state"] == "done"
        st = call(base, "/api/git/status" + q)[1]
        assert st["upstream"] == "origin/main" and st["ahead"] == 0
        assert subprocess.run(["git", "-C", str(bare), "log", "--oneline"], capture_output=True, text=True).stdout.count("first") == 1
        # branches
        assert call(base, "/api/git/op", {"op": "branch_create", "repo": R, "name": "feature/a"})[0] == 200
        assert [b["name"] for b in call(base, "/api/git/branches" + q)[1]["branches"] if b["current"]] == ["feature/a"]
        assert call(base, "/api/git/op", {"op": "branch_create", "repo": R, "name": "bad..name"})[0] == 400
        # git does not need the working folder, and refuses unknown actions
        assert call(base, "/api/git/op", {"op": "format_c", "repo": R})[0] == 400
    finally:
        srv.shutdown()


def test_blocked_commit_reports_files_and_override_needs_the_sentence(tmp_path, monkeypatch):
    empty = tmp_path / "empty.gitconfig"
    empty.write_text("")
    monkeypatch.setenv("GIT_CONFIG_GLOBAL", str(empty))
    monkeypatch.setenv("GIT_CONFIG_NOSYSTEM", "1")
    repo = tmp_path / "runs" / "p"
    repo.mkdir(parents=True)
    srv, base = _start(tmp_path)
    try:
        R = str(repo)
        call(base, "/api/git/op", {"op": "init", "repo": R})
        call(base, "/api/git/op", {"op": "identity", "repo": R, "name": "T U", "email": "t@example.org"})
        (repo / "reads.fastq.gz").write_bytes(b"x")
        subprocess.run(["git", "-C", R, "add", "-f", "reads.fastq.gz"], check=True)
        scan = call(base, "/api/git/scan?repo=" + urllib.parse.quote(R))[1]["findings"]
        assert scan and scan[0]["level"] == "block" and scan[0]["kind"] == "data"
        code, e = call(base, "/api/git/op", {"op": "commit", "repo": R, "message": "m"})
        assert code == 400 and "patient data" in e["error"] and "reads.fastq.gz" in e["error"]
        assert call(base, "/api/git/op", {"op": "commit", "repo": R, "message": "m", "override": gitops.OVERRIDE_SENTENCE})[0] == 200
    finally:
        srv.shutdown()


def test_setup_endpoints(tmp_path):
    srv, base = _start(tmp_path)
    try:
        code, s = call(base, "/api/setup")
        assert code == 200 and {i["id"] for i in s["items"]} >= {"numpy", "wsl", "docker", "nextflow", "image", "git", "gh", "basespace"}
        assert s["required_total"] == 6 and 0 <= s["required_ok"] <= 6
        code, r = call(base, "/api/setup/install", {"ids": [i["id"] for i in s["items"] if i["ok"]]})
        assert code == 200 and r["id"] is None and all(x["reason"] == "already installed" for x in r["skipped"])   # nothing to do, no job
        assert call(base, "/api/setup/install", {"ids": ["rm -rf /"]})[0] == 400
        assert call(base, "/api/workspace")[0] == 200
    finally:
        srv.shutdown()


def test_git_is_confined_to_the_working_folder(tmp_path):
    """The Git panel used to default to the GenoSuv source checkout, so Initialise acted on the
    program's own code instead of the user's run. Anything outside the working folder is now
    refused: opening an arbitrary directory as a repository means reading a .git/config
    somebody else may have written."""
    outside = tmp_path / "somewhere_else"
    outside.mkdir()
    srv, base = _start(tmp_path)
    try:
        code, j = call(base, "/api/git/status?repo=" + urllib.parse.quote(str(outside)))
        assert code >= 400 and "working folder" in j.get("error", "")
    finally:
        srv.shutdown()


def test_git_defaults_to_the_newest_run_session(tmp_path):
    """With no repo given, the panel acts on the run the user most recently produced."""
    runs = tmp_path / "runs"
    older = runs / "r1_20260101-000000"
    newer = runs / "r1_20260202-000000"
    for d in (older, newer):
        d.mkdir(parents=True)
        (d / "run_state.json").write_text("{}", encoding="utf-8")
    import os
    os.utime(older, (1, 1))
    srv, base = _start(tmp_path)
    try:
        code, j = call(base, "/api/git/status")
        assert code == 200
        assert j["repo"].endswith(newer.name), j["repo"]
    finally:
        srv.shutdown()


def test_the_commit_files_and_state_endpoints(tmp_path):
    srv, base = _start(tmp_path)
    try:
        repo = tmp_path / "runs" / "r"                       # git works inside the working folder only
        repo.mkdir(parents=True)
        (repo / "a.txt").write_text("a\n")
        gitops.init(repo, "main")
        gitops.set_identity(repo, "T", "t@example.org", "local")
        gitops.stage(repo, ["a.txt"])
        gitops.commit(repo, "one")
        q = "repo=" + urllib.parse.quote(str(repo))
        code, log = call(base, f"/api/git/log?{q}&n=5")
        assert code == 200 and log["log"][0]["head"] is True
        code, c = call(base, f"/api/git/commit?{q}&rev={log['log'][0]['hash']}")
        assert code == 200 and c["subject"] == "one" and c["files"][0]["path"] == "a.txt"
        assert call(base, f"/api/git/commit?{q}&rev=nope")[0] == 400
        code, f = call(base, f"/api/git/files?{q}")
        assert code == 200 and f["files"] == [".gitignore", "a.txt"] or "a.txt" in f["files"]
        assert call(base, f"/api/git/filestate?{q}&path=a.txt")[1]["changed"] is False
        assert call(base, f"/api/git/filestate?{q}&path=../x")[0] == 400
    finally:
        srv.shutdown()
