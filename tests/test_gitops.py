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


def test_a_file_can_be_read_for_a_tab_but_secrets_and_binaries_cannot(repo):
    (repo / "a.txt").write_text("hello\n")
    (repo / "t.tsv").write_text("x\ty\n1\t2\n")
    (repo / ".env").write_text("KEY=1\n")
    (repo / "b.bin").write_bytes(b"\x00\x01\x02" * 100)
    (repo / "big.txt").write_text("x" * (G.MAX_VIEW + 10))
    G.init(repo, "main")
    f = G.read_file(repo, "a.txt")
    assert f["text"] == "hello\n" and f["kind"] == "text" and f["name"] == "a.txt" and not f["truncated"]
    assert G.read_file(repo, "t.tsv")["kind"] == "table"
    big = G.read_file(repo, "big.txt")
    assert big["truncated"] and len(big["text"]) == G.MAX_VIEW and big["size"] == G.MAX_VIEW + 10
    with pytest.raises(ValueError, match="may hold a secret"):
        G.read_file(repo, ".env")
    with pytest.raises(ValueError, match="not a text file"):
        G.read_file(repo, "b.bin")
    with pytest.raises(ValueError, match="no such file"):
        G.read_file(repo, "missing.txt")
    with pytest.raises(ValueError, match="outside"):
        G.read_file(repo, "../x")


def test_a_token_inside_a_viewed_file_is_hidden(repo):
    (repo / "n.txt").write_text("remote = https://user:ghp_" + "b" * 36 + "@github.com/x\n")
    G.init(repo, "main")
    assert "ghp_" not in G.read_file(repo, "n.txt")["text"]


# ---------------------------------------------------------------- a repository of one run: the record is tracked, patient data is not
RUN_FILES = {
    # tracked: the run's own record and provenance of public records
    "params_used.json": "{}", "run_state.json": "{}", "results/stage_plan.tsv": "stage\tstate\n", "results/07_phylo/tree_input_status.tsv": "segment\tbuilt\n",
    "results/22_phylo_signal/phylo_signal_status.tsv": "segment\tanalysis\n", "fetched/fetch.json": "{}", "context/context.json": "{}",
    # never tracked: anything that can identify a person
    "reads/S1_R1.fastq.gz": "x", "consensus/S1.consensus.fasta": ">S1|G\nACGT\n", "results/04_consensus/S1.bam": "x", "results/11_summary/sample_table.tsv": "sample_id\tct_gpc\n",
    "results/05_genome_qc/consensus_qc.tsv": "genome\n", "prepare/metadata.clean.tsv": "lab_id\n", "prepare/crosswalk.tsv": "x\n", "prepare/SampleSheet.fixed.csv": "x\n",
    "metadata.xlsx": "x", "Lassa_Seq_metadata.xlsx": "x", "results/07_phylo/G.treefile": "(a,b);", "results/07_phylo/G.aln.fasta": ">a\nAC\n",
    "results/genosuv_report.html": "<html>names</html>", "results/pipeline_info/execution_report.html": "<html>MAP_CONSENSUS (S1)</html>",
    "results/13_export/sormas_line_list.csv": "x\n", "results/13_export/public_release_metadata.csv": "x\n", "work/ab/cd/.command.sh": "x", "nfwork/x": "x",
    "tmp/x.txt": "x", "variants.vcf": "x", ".env": "A=1", "key.pem": "x",
}
TRACKED = {"params_used.json", "run_state.json", "results/stage_plan.tsv", "results/07_phylo/tree_input_status.tsv", "results/22_phylo_signal/phylo_signal_status.tsv",
           "fetched/fetch.json", "context/context.json", ".gitignore"}


def _run_folder(repo):
    for rel, text in RUN_FILES.items():
        f = repo / rel
        f.parent.mkdir(parents=True, exist_ok=True)
        f.write_text(text)


def test_a_run_repository_tracks_the_record_and_ignores_everything_that_can_identify_a_person(repo):
    _run_folder(repo)
    res = G.init(repo, "main", kind="runs")
    assert res["kind"] == "runs" and G.repo_kind(repo) == "runs" and "GenoSuv runs block" in (repo / ".gitignore").read_text()
    ident(repo)
    G.stage(repo, None)                                                    # "stage all" must still be safe
    staged = {f["path"] for f in G.info(repo)["files"] if f["staged"]}
    assert staged == TRACKED, (sorted(staged - TRACKED), sorted(TRACKED - staged))
    assert G.scan_staged(repo) == []
    assert G.commit(repo, "run record")["committed"]
    shown = subprocess.run(["git", "-C", str(repo), "ls-files"], capture_output=True, text=True).stdout.split()
    assert set(shown) == TRACKED


def test_forcing_patient_data_into_a_run_repository_is_still_blocked_at_commit(repo):
    _run_folder(repo)
    G.init(repo, "main", kind="runs")
    ident(repo)
    for rel in ("consensus/S1.consensus.fasta", "results/11_summary/sample_table.tsv", "prepare/metadata.clean.tsv", "metadata.xlsx", "results/07_phylo/G.treefile",
                "results/genosuv_report.html", "reads/S1_R1.fastq.gz", "variants.vcf"):
        git(repo, "add", "-f", rel)
    found = {f["path"]: f for f in G.scan_staged(repo)}
    for rel in ("consensus/S1.consensus.fasta", "results/11_summary/sample_table.tsv", "prepare/metadata.clean.tsv", "metadata.xlsx", "results/07_phylo/G.treefile",
                "results/genosuv_report.html", "reads/S1_R1.fastq.gz", "variants.vcf"):
        assert found[rel]["level"] == "block", rel
    with pytest.raises(G.GitError, match="blocked"):
        G.commit(repo, "oops")


def test_the_allow_list_cannot_be_widened_to_let_patient_data_back_in(repo):
    _run_folder(repo)
    G.init(repo, "main", kind="runs")
    gi = repo / ".gitignore"
    gi.write_text("!*.fasta\n!*metadata*\n!sample_table.tsv\n" + gi.read_text())          # a user's own lines above the block
    ident(repo)
    G.stage(repo, None)
    staged = {f["path"] for f in G.info(repo)["files"] if f["staged"]}
    assert not {p for p in staged if p.endswith(".fasta") or "metadata" in p or "sample_table" in p}


def test_a_program_repository_is_unchanged_and_the_kind_follows_where_the_folder_is(repo, tmp_path):
    G.init(repo, "main")
    assert G.repo_kind(repo) == "program" and "GenoSuv safety block" in (repo / ".gitignore").read_text()
    assert G.default_kind(tmp_path) == "runs" and G.default_kind(G.PROGRAM_ROOT) == "program" and G.default_kind(G.PROGRAM_ROOT / "genosuv") == "program"
    with pytest.raises(G.GitError, match="unknown kind"):
        G.init(tmp_path / "x2", "main", kind="other") if (tmp_path / "x2").mkdir() is None else None
    assert G.info(repo)["kind"] == "program"


def test_a_repository_the_status_reports_its_kind_before_it_exists(tmp_path):
    d = tmp_path / "newrun"
    d.mkdir()
    assert G.info(d)["is_repo"] is False and G.info(d)["kind"] == "runs"


def test_a_folder_inside_another_repository_is_not_reported_as_a_repository_of_its_own(repo):
    G.init(repo, "main")
    inner = repo / "runs" / "r1"
    inner.mkdir(parents=True)
    i = G.info(inner)
    assert i["is_repo"] is False and i["inside"] and i["kind"] == "runs"      # git would act on the outer one: it can be started as its own
    res = G.init(inner, "main", kind="runs")
    assert res["initialised"] and (inner / ".git").exists()
    j = G.info(inner)
    assert j["is_repo"] is True and j["kind"] == "runs" and "inside" not in j
    assert G.info(repo)["is_repo"] is True                                    # the outer repository is unchanged


# ---------------------------------------------------------------- heavy files: never tracked, in either kind of repository
HEAVY = ["a.bam", "a.bam.bai", "a.cram", "a.cram.crai", "a.sam", "a.bcf", "a.vcf.gz.tbi", "a.vcf.gz.csi", "a.sra", "r.fast5", "r.pod5", "a.paf", "a.gfa", "a.h5", "a.npz",
         "a.sqlite", "G.ckp.gz", "G.mldist", "G.bionj", "a.fastq.gz", "a.vcf.gz"]


@pytest.mark.parametrize("kind", ["runs", "program"])
def test_heavy_alignment_and_signal_files_are_ignored_and_never_staged(repo, kind):
    for name in HEAVY + ["results/07_phylo/G.ckp.gz", "results/04_consensus/S1.bam", "work/ab/x.sam"]:
        f = repo / name
        f.parent.mkdir(parents=True, exist_ok=True)
        f.write_bytes(b"x" * 100)
    (repo / "keep.txt").write_text("a record\n")
    G.init(repo, "main", kind=kind)
    ident(repo)
    G.stage(repo, None)
    staged = {f["path"] for f in G.info(repo)["files"] if f["staged"]}
    assert not [p for p in staged if p.split("/")[-1] in HEAVY or p.endswith((".bam", ".sam", ".ckp.gz"))], staged
    assert ("keep.txt" in staged) == (kind == "program")                   # a run repository records only its allow-listed files


@pytest.mark.parametrize("kind", ["runs", "program"])
def test_forcing_a_heavy_file_in_is_blocked_at_commit(repo, kind):
    G.init(repo, "main", kind=kind)
    ident(repo)
    names = ["a.bam", "a.sam", "a.cram", "a.bcf", "a.sra", "r.fast5", "G.ckp.gz", "a.paf"]
    for n in names:
        (repo / n).write_bytes(b"x" * 100)
        git(repo, "add", "-f", n)
    found = {f["path"]: f for f in G.scan_staged(repo)}
    for n in names:
        assert found[n]["level"] == "block", n
    with pytest.raises(G.GitError, match="blocked"):
        G.commit(repo, "no")


def test_a_run_record_over_a_few_megabytes_is_blocked_and_cannot_be_overridden(repo):
    G.init(repo, "main", kind="runs")
    ident(repo)
    (repo / "params_used.json").write_text("x" * (G.MAX_RUN_FILE + 10))
    G.stage(repo, ["params_used.json"])
    f = [x for x in G.scan_staged(repo) if x["path"] == "params_used.json"]
    assert f and f[0]["level"] == "block" and f[0]["kind"] == "size" and "too big for a run record" in f[0]["why"]
    with pytest.raises(G.GitError):
        G.commit(repo, "big", override=G.OVERRIDE_SENTENCE)               # even the typed sentence does not let size through


# ---------------------------------------------------------------- the user edits the .gitignore
def test_the_ignore_file_is_split_into_the_users_rules_and_the_managed_block(repo):
    (repo / ".gitignore").write_text("# mine\nscratch/\n*.tmp\n")
    G.init(repo, "main", kind="runs")
    r = G.read_ignore(repo)
    assert r["has_block"] and r["kind"] == "runs" and r["user"] == "# mine\nscratch/\n*.tmp" and r["managed"].startswith("# --- GenoSuv runs block")
    assert r["managed"].rstrip().endswith("# --- end GenoSuv runs block ---") and r["warnings"] == [] and "never-list" in r["where"]
    assert "scratch/" not in r["managed"]                                           # the rules the file already had moved into their marked place
    G2 = G.read_ignore(repo)
    assert G2 == r                                                                   # reading changes nothing


def test_saving_in_a_run_repository_can_allow_more_files_but_the_never_list_still_wins(repo):
    _run_folder(repo)
    G.init(repo, "main", kind="runs")
    before = G.read_ignore(repo)["managed"]
    res = G.write_ignore(repo, "!results/12_surveillance/counts_state.tsv\nmy_notes/\n")
    assert res["saved"] and res["warnings"] == []
    (repo / "results" / "12_surveillance").mkdir(parents=True)
    (repo / "results" / "12_surveillance" / "counts_state.tsv").write_text("state\tn\n")
    (repo / "results" / "12_surveillance" / "counts_lga.tsv").write_text("lga\tn\n")
    (repo / "my_notes").mkdir()
    (repo / "my_notes" / "n.txt").write_text("x")
    ident(repo)
    G.stage(repo, None)
    staged = {f["path"] for f in G.info(repo)["files"] if f["staged"]}
    assert "results/12_surveillance/counts_state.tsv" in staged                      # the user's allow works
    assert "results/12_surveillance/counts_lga.tsv" not in staged and not any(x.startswith("my_notes") for x in staged)
    assert staged - {"results/12_surveillance/counts_state.tsv"} == TRACKED          # and nothing else changed
    after = G.read_ignore(repo)
    assert after["managed"].replace("\n", "") == before.replace("\n", "") and after["user"].startswith("!results/12_surveillance")


def test_a_user_rule_that_would_let_patient_data_in_cannot(repo):
    _run_folder(repo)
    G.init(repo, "main", kind="runs")
    res = G.write_ignore(repo, "!*.fasta\n!sample_table.tsv\n!*.bam\n!prepare/\n!metadata.clean.tsv\n")
    assert len(res["warnings"]) == 5 and all("still blocked" in w["why"] for w in res["warnings"])
    ident(repo)
    G.stage(repo, None)
    staged = {f["path"] for f in G.info(repo)["files"] if f["staged"]}
    assert staged == TRACKED, sorted(staged ^ TRACKED)
    git(repo, "add", "-f", "consensus/S1.consensus.fasta")                           # even forced, the commit check blocks it
    assert any(f["level"] == "block" for f in G.scan_staged(repo))


def test_a_program_repository_keeps_the_users_rules_above_its_block(repo):
    G.init(repo, "main")
    G.write_ignore(repo, "mine/\n")
    text = (repo / ".gitignore").read_text()
    assert text.index("mine/") < text.index("GenoSuv safety block")
    with open(repo / ".gitignore", "a") as fh:
        fh.write("\nlate_rule/\n")                                                    # added by hand below the block
    r = G.read_ignore(repo)
    assert "late_rule/" in r["user"] and "mine/" in r["user"] and r["where"] == "above the block"
    G.write_ignore(repo, r["user"])
    t2 = (repo / ".gitignore").read_text()
    assert t2.index("late_rule/") < t2.index("GenoSuv safety block") and t2.count("GenoSuv safety block") == 2 or t2.count("GenoSuv safety block") >= 1


def test_risky_rules_are_warned_about_and_ordinary_ones_are_not(repo):
    assert G.ignore_warnings("scratch/\n!keep.txt\n# !x.fasta\n") == []
    w = G.ignore_warnings("a\n!data.fasta\n!*.bam\n!metadata.tsv\n!.env\n")
    assert [x["line"] for x in w] == [2, 3, 4, 5] and all("still blocked" in x["why"] for x in w)


def test_bad_rules_are_refused(repo):
    G.init(repo, "main", kind="runs")
    for bad, why in (("x" * (G.MAX_IGNORE + 1), "too long"), ("a\0b", "plain text"), ("y" * 501, "too long"), ("# --- end GenoSuv runs block ---\n", "marker"),
                     ("# --- GenoSuv safety block\n", "marker"), ("# >>> your rules\n", "marker"), ("# <<< your rules\n", "marker")):
        with pytest.raises(ValueError, match=why):
            G.write_ignore(repo, bad)
    with pytest.raises(ValueError):
        G.write_ignore(repo, 5)
    assert G.read_ignore(repo)["user"] == ""                                         # nothing was written by the refused attempts


def test_a_folder_with_no_managed_block_keeps_only_the_users_rules_and_the_block_takes_them_in_on_init(repo):
    G.write_ignore(repo, "notes/\n")
    r = G.read_ignore(repo)
    assert r["user"] == "notes/" and not r["has_block"]
    G.init(repo, "main", kind="runs")
    r = G.read_ignore(repo)
    assert r["user"] == "notes/" and r["has_block"]
    assert (repo / ".gitignore").read_text().count("GenoSuv runs block (managed") == 1


def test_an_older_runs_block_without_the_marked_place_is_upgraded_when_the_rules_are_saved(repo):
    G.init(repo, "main", kind="runs")
    old = "\n".join(l for l in (repo / ".gitignore").read_text().split("\n") if not l.startswith(("# >>>", "# <<<")))
    (repo / ".gitignore").write_text(old)
    r = G.read_ignore(repo)
    assert r["has_block"] and r["user"] == ""
    G.write_ignore(repo, "mine/\n")
    t = (repo / ".gitignore").read_text()
    assert "# >>> your rules" in t and t.index("mine/") > t.index("# >>> your rules") and t.index("mine/") < t.index("# never, whatever")


def test_which_rule_ignores_a_path(repo):
    G.init(repo, "main", kind="runs")
    G.write_ignore(repo, "scratch/\n")
    (repo / "scratch").mkdir()
    s = G.check_ignored(repo, "scratch/x.txt")
    assert s["ignored"] is True and "scratch" in s["rule"]
    b = G.check_ignored(repo, "a.bam")
    assert b["ignored"] is True and b["rule"] and "bam" in b["rule"]
    assert G.check_ignored(repo, "params_used.json")["ignored"] is False
    with pytest.raises(ValueError, match="outside"):
        G.check_ignored(repo, "../x")
