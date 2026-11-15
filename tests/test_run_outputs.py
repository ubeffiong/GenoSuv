"""The Run tab's backend: a run's outputs organised by pipeline step, and the outside viewers (install safeguards, what opens what, the API)."""
import hashlib
import io
import json
import threading
import urllib.error
import urllib.request
import zipfile
from http.server import ThreadingHTTPServer
from pathlib import Path

import pytest

from genosuv import runoutputs, viewers, web


def make_run(root: Path) -> Path:
    run = root / "r1"
    files = {
        "prepare/prepare_report.html": "<html>p</html>", "prepare/metadata_qc.tsv": "a\tb\n",
        "results/02_qc/multiqc_report.html": "<html>m</html>", "results/02_qc/fastp.json": "{}",
        "results/05_genome_qc/consensus_qc.tsv": "g\n", "results/05_genome_qc/passed.fasta": ">a\nACGT\n",
        "results/07_phylo/S.aln.fasta": ">a\nACGT\n", "results/07_phylo/S.treefile": "(a:1,b:1);\n", "results/07_phylo/S.iqtree": "x",
        "results/04_consensus/S1.bam": "BAM", "results/dashboard.html": "<html>d</html>", "results/sample_table.tsv": "id\n",
        "results/work/junk.txt": "x", "reads/S1_R1.fastq.gz": "x", "session_report.html": "<html>s</html>",
    }
    for rel, text in files.items():
        f = run / rel
        f.parent.mkdir(parents=True, exist_ok=True)
        f.write_text(text, encoding="utf-8")
    return run


def test_outputs_are_grouped_by_the_step_that_made_them_in_pipeline_order(tmp_path):
    out = runoutputs.outputs(make_run(tmp_path))
    ids = [s["id"] for s in out["steps"]]
    assert ids == ["prepare", "02_qc", "04_consensus", "05_genome_qc", "07_phylo", "_run"]          # heavy and private inputs (reads, work) are not listed
    by = {s["id"]: s for s in out["steps"]}
    assert by["02_qc"]["title"] == "Read quality control" and "fastp" in by["02_qc"]["program"]
    assert by["07_phylo"]["title"] == "Alignment and tree" and "IQ-TREE" in by["07_phylo"]["program"]


def test_each_step_has_a_report_that_opens_as_a_tab(tmp_path):
    by = {s["id"]: s for s in runoutputs.outputs(make_run(tmp_path))["steps"]}
    assert by["02_qc"]["primary"]["name"] == "multiqc_report.html"                  # an HTML page first
    assert by["05_genome_qc"]["primary"]["name"] == "consensus_qc.tsv"              # otherwise a summary or the first table
    assert by["prepare"]["primary"]["name"] == "prepare_report.html"
    assert by["04_consensus"]["primary"] is None                                    # a step with only a BAM has nothing to read in a tab
    assert all(f["tab"] for s in by.values() for f in s["files"] if f["kind"] in ("report", "table", "text"))


def test_files_say_what_opens_them_outside_the_workflow(tmp_path):
    files = {f["name"]: f for s in runoutputs.outputs(make_run(tmp_path))["steps"] for f in s["files"]}
    assert files["S.aln.fasta"]["viewers"] == ["aliview"] and files["S.aln.fasta"]["kind"] == "sequence"
    assert files["S.treefile"]["viewers"] == ["figtree", "treeviewer"] and files["S.treefile"]["kind"] == "tree"
    assert files["S1.bam"]["viewers"] == ["igv"] and not files["S1.bam"]["tab"]
    assert files["multiqc_report.html"]["viewers"] == []
    assert files["S.aln.fasta"]["path"] == "results/07_phylo/S.aln.fasta"             # relative to the run folder, with forward slashes


def test_an_empty_or_new_run_has_no_steps(tmp_path):
    (tmp_path / "r0").mkdir()
    assert runoutputs.outputs(tmp_path / "r0")["steps"] == []


# ---------------------------------------------------------------- viewers
def test_what_a_file_name_means():
    assert viewers.kind_of("x.treefile") == "tree" and viewers.kind_of("A.NWK") == "tree" and viewers.kind_of("a.aln") == "sequence"
    assert viewers.kind_of("a.bam") == "bam" and viewers.kind_of("a.tsv") == "" and viewers.tools_for("a.tsv") == []


def _zip_bytes(entries: dict) -> bytes:
    b = io.BytesIO()
    with zipfile.ZipFile(b, "w") as z:
        for n, t in entries.items():
            z.writestr(n, t)
    return b.getvalue()


class Resp(io.BytesIO):
    def __init__(self, data):
        super().__init__(data)
        self.headers = {"Content-Length": str(len(data))}

    def __enter__(self):
        return self

    def __exit__(self, *a):
        return False


def _patch_tool(monkeypatch, data, sha=None):
    spec = {"type": "zip", "url": "https://example.invalid/t.zip", "version": "1", "sha256": sha or hashlib.sha256(data).hexdigest(), "size": len(data), "exe": "T/t.exe"}
    monkeypatch.setitem(viewers.TOOLS, "figtree", dict(viewers.TOOLS["figtree"], windows=spec, linux=spec, mac=spec))
    monkeypatch.setattr(viewers, "platform_key", lambda: "windows")
    monkeypatch.setattr(viewers, "java_ok", lambda: True)
    return lambda req, timeout=0: Resp(data)


def test_a_verified_package_is_unpacked_into_the_users_own_folder(tmp_path, monkeypatch):
    data = _zip_bytes({"T/t.exe": "MZ", "T/lib/x.jar": "j"})
    r = viewers.install("figtree", log=lambda *_: None, opener=_patch_tool(monkeypatch, data), root=tmp_path)
    assert Path(r["exe"]).is_file() and (tmp_path / "figtree" / "installed.json").is_file()
    assert sorted(p.name for p in tmp_path.iterdir()) == ["figtree"]                      # the .part work folder is gone
    assert json.loads((tmp_path / "figtree" / "installed.json").read_text())["sha256"] == hashlib.sha256(data).hexdigest()
    again = viewers.install("figtree", log=lambda *_: None, opener=lambda *a, **k: (_ for _ in ()).throw(AssertionError("no network")), root=tmp_path)
    assert again["reused"] is True


def test_a_download_that_does_not_match_its_checksum_is_deleted_and_never_run(tmp_path, monkeypatch):
    data = _zip_bytes({"T/t.exe": "MZ"})
    with pytest.raises(viewers.ViewerError, match="does not match the checksum"):
        viewers.install("figtree", log=lambda *_: None, opener=_patch_tool(monkeypatch, data, sha="0" * 64), root=tmp_path)
    assert list(tmp_path.iterdir()) == []


def test_a_package_that_writes_outside_its_folder_is_refused(tmp_path, monkeypatch):
    data = _zip_bytes({"../evil.txt": "x", "T/t.exe": "MZ"})
    with pytest.raises(viewers.ViewerError, match="outside its folder"):
        viewers.install("figtree", log=lambda *_: None, opener=_patch_tool(monkeypatch, data), root=tmp_path)
    assert not (tmp_path.parent / "evil.txt").exists() and list(tmp_path.iterdir()) == []


def test_figtree_without_java_says_so_before_downloading(tmp_path, monkeypatch):
    data = _zip_bytes({"T/t.exe": "MZ"})
    op = _patch_tool(monkeypatch, data)
    monkeypatch.setattr(viewers, "java_ok", lambda: False)
    with pytest.raises(viewers.ViewerError, match="needs Java"):
        viewers.install("figtree", log=lambda *_: None, opener=lambda *a, **k: (_ for _ in ()).throw(AssertionError("must not download")), root=tmp_path)


def test_a_tool_without_a_portable_download_points_to_the_publisher(monkeypatch):
    monkeypatch.setattr(viewers, "platform_key", lambda: "windows")
    with pytest.raises(viewers.ViewerError, match="installer"):
        viewers.install("igv", log=lambda *_: None)
    st = {t["id"]: t for t in viewers.status()}
    assert st["igv"]["can_install"] is False and st["igv"]["manual"] and st["aliview"]["can_install"] is True
    assert viewers.TOOLS["aliview"]["windows"]["sha256"] and viewers.TOOLS["treeviewer"]["windows"]["sha256"] and viewers.TOOLS["figtree"]["windows"]["sha256"]


# ---------------------------------------------------------------- API
@pytest.fixture
def server(tmp_path, monkeypatch):
    monkeypatch.setenv("GENOSUV_HOME", str(tmp_path / "home"))
    wd = tmp_path / "wd"
    run = make_run(wd)
    srv = ThreadingHTTPServer(("127.0.0.1", 0), web.make_handler(tmp_path, workdir=str(wd)))
    srv.no_token = True
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    yield f"http://127.0.0.1:{srv.server_address[1]}", run
    srv.shutdown()


def _get(base, path):
    return json.loads(urllib.request.urlopen(base + path).read())


def _post(base, path, body):
    req = urllib.request.Request(base + path, data=json.dumps(body).encode(), method="POST", headers={"Content-Type": "application/json"})
    try:
        return urllib.request.urlopen(req).status, json.loads(urllib.request.urlopen(req).read()) if False else None
    except urllib.error.HTTPError as e:
        return e.code, json.loads(e.read()).get("error", "")


def test_the_api_lists_outputs_and_tools(server):
    base, run = server
    d = _get(base, "/api/run_outputs?run=r1")
    assert d["run"] == "r1" and [s["id"] for s in d["steps"]][:2] == ["prepare", "02_qc"]
    tools = {t["id"]: t for t in _get(base, "/api/viewers")["tools"]}
    assert set(tools) == {"aliview", "figtree", "treeviewer", "igv"} and tools["igv"]["can_install"] is False
    with pytest.raises(urllib.error.HTTPError) as e:
        urllib.request.urlopen(base + "/api/run_outputs?run=nope")
    assert e.value.code == 404


def test_opening_a_file_is_refused_unless_it_is_a_run_file_of_the_right_kind_and_the_tool_is_installed(server, monkeypatch):
    base, run = server
    monkeypatch.setattr(viewers, "launch", lambda tool, p: (_ for _ in ()).throw(AssertionError("must not launch")))
    assert "known tool" in _post(base, "/api/viewers/open", {"tool": "rm", "run": "r1", "path": "results/07_phylo/S.treefile"})[1]
    assert "known tool" in _post(base, "/api/viewers/open", {"tool": "figtree", "run": "r1", "path": "../../outside.txt"})[1]          # outside the run folder
    assert "does not open this kind" in _post(base, "/api/viewers/open", {"tool": "figtree", "run": "r1", "path": "results/07_phylo/S.aln.fasta"})[1]
    code, msg = _post(base, "/api/viewers/open", {"tool": "igv", "run": "r1", "path": "results/04_consensus/S1.bam"})
    assert code in (400, 500) and msg                                                                                                  # not installed here: refused with a reason, nothing started


def test_the_page_has_the_run_tab_pieces():
    html = (Path(web.__file__).parent / "data" / "wizard.html").read_text(encoding="utf-8")
    for needle in ("function dwRun", "/api/run_outputs", "/api/viewers/open", "/api/viewers/install", "data-outs", "vmOpen", "rnstep"):
        assert needle in html, needle
