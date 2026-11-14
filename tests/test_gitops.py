import subprocess

import pytest

from genosuv import gitops as G

pytestmark = pytest.mark.skipif(not G.find_git(), reason="git not installed")


@pytest.fixture
def repo(tmp_path):
    r = tmp_path / "proj"
    r.mkdir()
    return r


def ident(r):
    G.set_identity(r, "Test User", "test@example.org", "local")


def git(repo, *a):
    subprocess.run(["git", "-C", str(repo), *a], check=True, capture_output=True)


def test_init_status_commit_and_track_changes(repo):
    (repo / "a.py").write_text("print(1)\n")
    assert G.info(repo)["is_repo"] is False
    res = G.init(repo, "main")
    assert res["initialised"] and res["gitignore_updated"] and (repo / ".gitignore").exists()
    with pytest.raises(G.GitError, match="already"):
        G.init(repo)
    ident(repo)
    i = G.info(repo)
    assert i["is_repo"] and i["branch"] == "main" and i.get("no_commits")
    assert {f["path"] for f in i["files"]} == {".gitignore", "a.py"} and all(f["untracked"] for f in i["files"])
    with pytest.raises(G.GitError, match="nothing is staged"):
        G.commit(repo, "x")
    G.stage(repo, ["a.py"])
    assert [f["path"] for f in G.info(repo)["files"] if f["staged"]] == ["a.py"]
    G.unstage(repo, ["a.py"])
    assert not [f for f in G.info(repo)["files"] if f["staged"]]
    G.stage(repo, None)
    r = G.commit(repo, "First")
    assert r["committed"] and G.info(repo)["last"]["subject"] == "First" and G.info(repo)["files"] == []
    # track changes: edit, see the diff, stage, see the staged diff
    (repo / "a.py").write_text("print(2)\n")
    f = [x for x in G.info(repo)["files"] if x["path"] == "a.py"][0]
    assert f["unstaged"] and not f["staged"]
    d = G.diff(repo, "a.py")
    assert "-print(1)" in d and "+print(2)" in d
    G.stage(repo, ["a.py"])
    assert "+print(2)" in G.diff(repo, "a.py", staged=True)
    G.commit(repo, "Change a")
    log = G.log(repo)
    assert [x["subject"] for x in log] == ["Change a", "First"]
    assert "+print(2)" in G.show(repo, log[0]["short"])
    with pytest.raises(ValueError):
        G.show(repo, "HEAD; rm -rf /")
    with pytest.raises(ValueError, match="outside"):
        G.diff(repo, "../../etc/passwd")


def test_commit_guard_blocks_patient_data_and_secrets(repo):
    G.init(repo)
    ident(repo)
    (repo / "x.py").write_text("ok = 1\n")
    (repo / "reads_R1.fastq.gz").write_bytes(b"x")                       # raw sequencing data
    (repo / "Lassa_Seq_metadata.xlsx").write_bytes(b"x")                 # patient metadata
    (repo / "config.txt").write_text("token = 'ghp_" + "a" * 36 + "'\n")  # a secret in content
    (repo / "key.pem").write_text("x")
    G.stage(repo, None)                                                  # the managed .gitignore keeps data out of `add -A`
    staged = {f["path"] for f in G.info(repo)["files"] if f["staged"]}
    assert "reads_R1.fastq.gz" not in staged and "Lassa_Seq_metadata.xlsx" not in staged and "key.pem" not in staged
    with pytest.raises(G.GitError, match="blocked"):
        G.commit(repo, "msg")                                            # config.txt (secret) is staged -> blocked
    G.unstage(repo, ["config.txt"])
    assert G.commit(repo, "ok")["committed"]
    git(repo, "add", "-f", "reads_R1.fastq.gz")                          # forcing data into the index is still caught
    with pytest.raises(G.GitError, match="patient data"):
        G.commit(repo, "sneaky")
    with pytest.raises(G.GitError, match="blocked"):
        G.commit(repo, "sneaky", override="yes")                         # only the exact sentence overrides
    assert G.commit(repo, "deliberate", override=G.OVERRIDE_SENTENCE)["overridden"]


def test_size_limit_cannot_be_overridden_and_synthetic_test_data_allowed(repo, monkeypatch):
    G.init(repo)
    ident(repo)
    monkeypatch.setattr(G, "MAX_FILE", 1000)
    (repo / "big.bin").write_bytes(b"x" * 5000)
    git(repo, "add", "-f", "big.bin")
    with pytest.raises(G.GitError, match="100 MB"):
        G.commit(repo, "big", override=G.OVERRIDE_SENTENCE)
    G.unstage(repo, ["big.bin"])
    (repo / "tests" / "data").mkdir(parents=True)
    (repo / "tests" / "data" / "SampleSheet.csv").write_text("synthetic\n")
    git(repo, "add", "-f", "tests/data/SampleSheet.csv")
    assert G.commit(repo, "synthetic test data is fine")["committed"]


def test_branches_remote_push_pull_clone(repo, tmp_path):
    bare = tmp_path / "remote.git"
    subprocess.run(["git", "init", "--bare", "-b", "main", str(bare)], check=True, capture_output=True)
    (repo / "a.txt").write_text("1\n")
    G.init(repo)
    ident(repo)
    G.stage(repo, None)
    G.commit(repo, "one")
    with pytest.raises(G.GitError, match="no remote"):
        G.argv("push", repo)
    G.set_remote(repo, "origin", str(bare))
    assert G.info(repo)["remotes"] == [{"name": "origin", "url": str(bare)}]
    cmd = G.argv("push", repo)
    assert cmd[-3:] == ["-u", "origin", "main"]                           # first push sets the upstream
    subprocess.run(cmd, check=True, capture_output=True)
    i = G.info(repo)
    assert i["upstream"] == "origin/main" and i["ahead"] == 0 and i["behind"] == 0
    (repo / "a.txt").write_text("2\n")
    G.stage(repo, None)
    G.commit(repo, "two")
    assert G.info(repo)["ahead"] == 1 and G.argv("push", repo)[-1] == "push"
    subprocess.run(G.argv("push", repo), check=True, capture_output=True)
    # clone elsewhere, push a change from there, fetch + pull here (fast-forward only)
    other = tmp_path / "clone"
    subprocess.run(G.argv("clone", None, url=str(bare), dest=str(other)), check=True, capture_output=True)
    ident(other)
    (other / "b.txt").write_text("b\n")
    G.stage(other, None)
    G.commit(other, "from other")
    subprocess.run(G.argv("push", other), check=True, capture_output=True)
    subprocess.run(G.argv("fetch", repo), check=True, capture_output=True)
    assert G.info(repo)["behind"] == 1
    subprocess.run(G.argv("pull", repo), check=True, capture_output=True)
    assert (repo / "b.txt").exists() and G.info(repo)["behind"] == 0
    # branches: switching with uncommitted changes is refused, then works after committing
    G.create_branch(repo, "feature/x")
    assert [b["name"] for b in G.branches(repo) if b["current"]] == ["feature/x"]
    (repo / "c.txt").write_text("c\n")
    G.stage(repo, None)
    with pytest.raises(G.GitError, match="uncommitted"):
        G.checkout(repo, "main")
    G.commit(repo, "on feature")
    G.checkout(repo, "main")
    assert G.info(repo)["branch"] == "main" and not (repo / "c.txt").exists()
    for bad in ("-bad", "a..b", "x.lock"):
        with pytest.raises(ValueError):
            G.create_branch(repo, bad)
    with pytest.raises(ValueError, match="not empty"):
        G.argv("clone", None, url=str(bare), dest=str(other))


def test_remote_url_and_token_safety():
    for ok in ("https://github.com/org/repo.git", "git@github.com:org/repo.git", "ssh://git@host.example:2222/org/repo.git"):
        assert G.valid_remote_url(ok) == ok
    for bad in ("", "  ", "-oProxyCommand=x", "ext::sh -c id", "https://user:ghp_abcdefghijklmnopqrstuvwxyz0123456789@github.com/o/r.git",
                "http://github.com/o/r.git", "file:///etc", "not a url", "https://github.com/o/r .git"):
        with pytest.raises(ValueError):
            G.valid_remote_url(bad)
    tok = "ghp_abcdefghijklmnopqrstuvwxyz0123456789"
    assert tok not in G.redact(f"remote: https://x:{tok}@github.com/o/r failed {tok}")
    if G.find_gh():
        assert G.argv("gh_create", ".", name="my-repo", visibility="private")[3:6] == ["my-repo", "--private", "--source"]
        with pytest.raises(ValueError):
            G.argv("gh_create", ".", name="bad name; rm", visibility="private")


def test_network_operations_carry_the_hostile_config_guards(tmp_path):
    """Was: run() disabled core.fsmonitor / hooks / ext transports, but the fetch, pull, push and
    clone commands built by argv() did not, so a .git/config in the folder was honoured there."""
    from genosuv import gitops
    assert "core.fsmonitor=false" in gitops.SAFE_NET and "protocol.ext.allow=never" in gitops.SAFE_NET
    import inspect
    src = inspect.getsource(gitops.argv)
    for op in ('"push"', '"pull"', '"fetch"', '"clone"'):
        line = next(l for l in src.splitlines() if op in l and "return" in l)
        assert "SAFE_NET" in line, f"{op} command is missing the guards: {line.strip()}"


# ---------------------------------------------------------------- history view, commit tab, file list (adopted from PlasBench's window)
def _two_commits(repo):
    (repo / "a.py").write_text("print(1)\n")
    G.init(repo, "main")
    ident(repo)
    G.stage(repo, ["a.py"])
    G.commit(repo, "first")
    (repo / "a.py").write_text("print(1)\nprint(2)\n")
    (repo / "b.txt").write_text("b\n")
    G.stage(repo, ["a.py", "b.txt"])
    G.commit(repo, "second change")


def test_the_log_marks_the_head_local_commits_and_labels(repo):
    _two_commits(repo)
    rows = G.log(repo, 10)
    assert [r["subject"] for r in rows] == ["second change", "first"]
    assert rows[0]["head"] and not rows[1]["head"] and rows[0]["parents"] == [rows[1]["hash"]] and not rows[0]["merge"]
    assert any("main" in x for x in rows[0]["refs"]) and rows[0]["has_remote"] is False and rows[0]["pushed"] is False
    assert rows[0]["email"] == "test@example.org" and len(rows[0]["short"]) >= 7
    assert len(G.log(repo, 1)) == 1 and len(G.log(repo, 0)) == 1            # at least one, never an error


def test_a_commit_tab_has_message_files_and_a_patch(repo):
    _two_commits(repo)
    rev = G.log(repo, 1)[0]["hash"]
    d = G.commit_detail(repo, rev[:10])
    assert d["subject"] == "second change" and d["hash"] == rev and len(d["parents"]) == 1
    assert {(f["status"], f["path"]) for f in d["files"]} == {("M", "a.py"), ("A", "b.txt")}
    assert "+print(2)" in d["patch"] and "+b" in d["patch"]
    for bad in ("", "xyz", "../../etc", "HEAD; ls", "a" * 41):
        with pytest.raises(ValueError, match="not a commit id"):
            G.commit_detail(repo, bad)
    with pytest.raises(ValueError, match="no such commit"):
        G.commit_detail(repo, "deadbeef")


def test_a_commit_patch_never_shows_a_token(repo):
    (repo / "n.txt").write_text("hello\n")
    G.init(repo, "main")
    ident(repo)
    G.stage(repo, ["n.txt"])
    G.commit(repo, "one")
    (repo / "n.txt").write_text("hello\nurl = https://user:ghp_" + "a" * 36 + "@github.com/x\n")
    G.stage(repo, ["n.txt"])
    git(repo, "-c", "user.name=T", "-c", "user.email=t@e.org", "commit", "-m", "two")      # bypass the scan on purpose
    d = G.commit_detail(repo, G.log(repo, 1)[0]["hash"])
    assert "ghp_" not in d["patch"]


def test_the_file_list_and_file_state(repo):
    _two_commits(repo)
    assert G.files(repo)["files"] == [".gitignore", "a.py", "b.txt"] or set(G.files(repo)["files"]) >= {"a.py", "b.txt"}
    assert G.files(repo, limit=1)["truncated"] is True
    assert G.file_state(repo, "a.py")["changed"] is False
    (repo / "a.py").write_text("changed\n")
    assert G.file_state(repo, "a.py") == {"changed": True, "untracked": False, "staged": False, "unstaged": True}
    (repo / "new.txt").write_text("x\n")
    assert G.file_state(repo, "new.txt")["untracked"] is True
    G.stage(repo, ["a.py"])
    assert G.file_state(repo, "a.py")["staged"] is True
    with pytest.raises(ValueError, match="outside"):
        G.file_state(repo, "../x")
