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
        code, r = call(base, "/api/git/op", {"op": "init", "repo": R, "branch": "main", "kind": "program"})     # (a run folder gets the runs rules by default: see below)
        assert code == 200 and r["initialised"] and r["gitignore_updated"] and r["kind"] == "program"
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


def test_setup_says_per_item_whether_it_can_be_removed(tmp_path):
    srv, base = _start(tmp_path)
    try:
        code, s = call(base, "/api/setup")
        assert code == 200
        by = {i["id"]: i for i in s["items"]}
        for iid in ("python", "numpy", "wsl", "docker", "tools_env"):
            assert "removable" in by[iid] and "remove_reason" in by[iid], iid
        # The page draws a Remove button from this flag, so the two that must never be removed have to say
        # so here rather than relying on the page to know.
        assert by["python"]["removable"] is False and by["python"]["remove_reason"]
        assert by["numpy"]["removable"] is False and by["numpy"]["remove_reason"]
    finally:
        srv.shutdown()


def test_removing_previews_before_it_deletes_anything(tmp_path):
    """Without `confirm` the endpoint answers with what WOULD go, from the code that does the going."""
    srv, base = _start(tmp_path)
    try:
        code, r = call(base, "/api/setup/uninstall", {"ids": ["tools_env"]})
        assert code == 200
        assert r["id"] is None                                   # no job was started
        assert r.get("preview") is True
        assert "deletes" in r and "skipped" in r
    finally:
        srv.shutdown()


def test_removing_what_is_not_installed_starts_no_job(tmp_path):
    srv, base = _start(tmp_path)
    try:
        code, s = call(base, "/api/setup")
        absent = [i["id"] for i in s["items"] if not i["ok"] and i["removable"]]
        if not absent:
            pytest.skip("everything removable is installed on this machine")
        code, r = call(base, "/api/setup/uninstall", {"ids": absent, "confirm": True})
        assert code == 200 and r["id"] is None
        assert all(x["reason"] == "not installed" for x in r["skipped"]), r["skipped"]
    finally:
        srv.shutdown()


def test_updating_what_is_not_installed_starts_no_job(tmp_path):
    srv, base = _start(tmp_path)
    try:
        code, s = call(base, "/api/setup")
        absent = [i["id"] for i in s["items"] if not i["ok"]]
        if not absent:
            pytest.skip("everything is installed on this machine")
        code, r = call(base, "/api/setup/update", {"ids": absent})
        assert code == 200 and r["id"] is None
        assert r["skipped"]
    finally:
        srv.shutdown()


def test_both_new_endpoints_refuse_an_invented_item(tmp_path):
    srv, base = _start(tmp_path)
    try:
        assert call(base, "/api/setup/uninstall", {"ids": ["rm -rf /"], "confirm": True})[0] == 400
        assert call(base, "/api/setup/update", {"ids": ["rm -rf /"]})[0] == 400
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


def test_a_run_folder_gets_the_runs_rules_through_the_api_and_patient_data_never_stages(tmp_path):
    srv, base = _start(tmp_path)
    try:
        repo = tmp_path / "runs" / "run1"
        for rel, text in {"params_used.json": "{}", "results/stage_plan.tsv": "stage", "consensus/S1.fasta": ">S1", "prepare/metadata.clean.tsv": "x",
                          "results/11_summary/sample_table.tsv": "x", "reads/a.fastq.gz": "x"}.items():
            (repo / rel).parent.mkdir(parents=True, exist_ok=True)
            (repo / rel).write_text(text)
        R = str(repo)
        q = "?repo=" + urllib.parse.quote(R)
        st = call(base, "/api/git/status" + q)[1]
        assert st["is_repo"] is False and st["kind"] == "runs"
        code, r = call(base, "/api/git/op", {"op": "init", "repo": R, "branch": "main"})
        assert code == 200 and r["kind"] == "runs"
        call(base, "/api/git/op", {"op": "stage", "repo": R})
        st = call(base, "/api/git/status" + q)[1]
        assert st["kind"] == "runs" and {f["path"] for f in st["files"] if f["staged"]} == {".gitignore", "params_used.json", "results/stage_plan.tsv"}
    finally:
        srv.shutdown()


def test_the_ignore_rules_can_be_read_saved_and_checked_through_the_api(tmp_path):
    srv, base = _start(tmp_path)
    try:
        repo = tmp_path / "runs" / "run2"
        repo.mkdir(parents=True)
        R = str(repo)
        q = "?repo=" + urllib.parse.quote(R)
        assert call(base, "/api/git/op", {"op": "init", "repo": R})[0] == 200
        code, ig = call(base, "/api/git/ignore" + q)
        assert code == 200 and ig["kind"] == "runs" and ig["has_block"] and ig["user"] == "" and "GenoSuv runs block" in ig["managed"]
        code, r = call(base, "/api/git/op", {"op": "ignore_save", "repo": R, "text": "!results/12_surveillance/counts_state.tsv\nscratch/\n"})
        assert code == 200 and r["saved"] and r["warnings"] == []
        assert call(base, "/api/git/ignore" + q)[1]["user"].startswith("!results/12_surveillance/counts_state.tsv")
        code, r = call(base, "/api/git/op", {"op": "ignore_save", "repo": R, "text": "!*.fasta\n"})
        assert code == 200 and r["warnings"] and "still blocked" in r["warnings"][0]["why"]
        assert call(base, "/api/git/op", {"op": "ignore_save", "repo": R, "text": "# >>> your rules\n"})[0] == 400
        assert call(base, "/api/git/op", {"op": "ignore_save", "repo": R, "text": "x" * 70000})[0] == 400
        assert call(base, "/api/git/ignored" + q + "&path=reads/a.fastq.gz")[1]["ignored"] is True
        assert call(base, "/api/git/ignored" + q + "&path=params_used.json")[1]["ignored"] is False
        assert call(base, "/api/git/ignored" + q + "&path=../x")[0] == 400
    finally:
        srv.shutdown()
