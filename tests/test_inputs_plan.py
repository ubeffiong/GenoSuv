import gzip
import json
import random
import threading
import time
import urllib.error
import urllib.parse
import urllib.request
from http.server import ThreadingHTTPServer
from pathlib import Path

import pytest

from genosuv import web, wizard

RND = random.Random(2)


def mk_fastq(d: Path, sid="LF-01", paired=True):
    d.mkdir(parents=True, exist_ok=True)
    for m in ((1, 2) if paired else (1,)):
        (d / f"{sid}_R{m}.fastq.gz").write_bytes(gzip.compress("".join(f"@r{i}\n{''.join(RND.choice('ACGT') for _ in range(40))}\n+\n{'I' * 40}\n" for i in range(8)).encode()))


def mk_fasta(d: Path):
    d.mkdir(parents=True, exist_ok=True)
    (d / "LF-01.fasta").write_text(">LF-01 S\n" + "".join(RND.choice("ACGT") for _ in range(3400)) + "\n>LF-01 L\n" + "".join(RND.choice("ACGT") for _ in range(7300)) + "\n")


def cfg(tmp, itype, **kw):
    return dict({"kind": "all", "mode": "full", "run_name": "r1", "input_type": itype, "input_path": str(tmp / "in"), "refs": str(tmp / "refs.fa")}, **kw)


@pytest.fixture
def stuff(tmp_path):
    (tmp_path / "refs.fa").write_text(">A|G1|S\nACGT\n")
    return tmp_path


def test_plan_for_fastq_has_no_sample_sheet_and_no_demux(stuff):
    mk_fastq(stuff / "in")
    run, st = wizard.build_plan(cfg(stuff, "fastq"), stuff / "runs")
    titles = [s["title"] for s in st]
    assert titles == ["Check and stage your reads", "Run the analysis pipeline (Nextflow)"]
    argv = [str(a) for a in st[0]["argv"]]
    assert argv[argv.index("ingest"):][:1] == ["ingest"] and "--type" in argv and argv[argv.index("--type") + 1] == "fastq" and "--dry-run" not in argv
    sh = (run / "run_pipeline.sh").read_text().replace("\\", "/")
    assert "--fastq_dir" in sh and "/r1/reads" in sh and "--prepared_dir" in sh and "/r1/prepare" in sh
    assert "--samplesheet" not in sh and "--metadata" not in sh and "--fasta_dir" not in sh


def test_plan_for_fasta_and_check_only(stuff):
    mk_fasta(stuff / "in")
    run, st = wizard.build_plan(cfg(stuff, "fasta"), stuff / "runs")
    sh = (run / "run_pipeline.sh").read_text().replace("\\", "/")
    assert "--fasta_dir" in sh and "/r1/consensus" in sh and "--prepared_dir" in sh and "--fastq_dir" not in sh
    run2, st2 = wizard.build_plan(cfg(stuff, "fastq", kind="prepare", run_name="r2"), stuff / "runs")
    assert len(st2) == 1 and "--dry-run" in [str(a) for a in st2[0]["argv"]] and "nothing is copied" in st2[0]["title"]


def test_plan_passes_metadata_and_mapping_and_rejects_bad_input(stuff):
    mk_fastq(stuff / "in")
    (stuff / "m.csv").write_text("Isolate,x\nLF-01,1\n")
    run, st = wizard.build_plan(cfg(stuff, "fastq", metadata=str(stuff / "m.csv"), metadata_map={"Isolate": "lab_id", "x": ""}), stuff / "runs")
    argv = [str(a) for a in st[0]["argv"]]
    assert "--metadata" in argv and argv.count("--map") == 2 and "Isolate=lab_id" in argv and "x=" in argv
    for bad in ({"Isolate": "lab_id; rm -rf /"}, {"a=b": "lab_id"}):
        with pytest.raises(ValueError, match="bad column mapping"):
            wizard.build_plan(cfg(stuff, "fastq", metadata_map=bad, run_name="bad"), stuff / "runs")
    with pytest.raises(ValueError, match="choose your FASTQ"):
        wizard.build_plan(cfg(stuff, "fastq", input_path="", run_name="e"), stuff / "runs")
    with pytest.raises(ValueError, match="reference panel"):
        wizard.build_plan(cfg(stuff, "fastq", refs="", run_name="e2"), stuff / "runs")
    with pytest.raises(ValueError, match="'all' or 'prepare'"):
        wizard.build_plan(cfg(stuff, "fastq", kind="demux", run_name="e3"), stuff / "runs")
    # the BCL path is unchanged
    run, st = wizard.build_plan({"kind": "prepare", "run_name": "b", "samplesheet": str(Path(__file__).parent / "data" / "SampleSheet.csv"),
                                 "metadata": str(Path(__file__).parent / "data" / "metadata.xlsx")}, stuff / "runs")
    assert st[0]["title"] == "Check SampleSheet and metadata"


def test_detect_and_metadata_endpoints_and_a_check_only_job(stuff):
    mk_fastq(stuff / "in", "A")
    mk_fastq(stuff / "in", "B", paired=False)
    (stuff / "m.tsv").write_text("Specimen ID\tPCR result\tState\nA\tpositive\tbauchi\nZ\tnegative\ttaraba\n")
    srv = ThreadingHTTPServer(("127.0.0.1", 0), web.make_handler(stuff))
    srv.no_token = True        # the session token is exercised in test_web.test_session_token
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    base = f"http://127.0.0.1:{srv.server_address[1]}"
    try:
        def call(path, body=None):
            req = urllib.request.Request(base + path, data=None if body is None else json.dumps(body).encode(), method="GET" if body is None else "POST",
                                         headers={"Content-Type": "application/json"})
            try:
                r = urllib.request.urlopen(req)
                return r.status, json.loads(r.read())
            except urllib.error.HTTPError as e:
                return e.code, json.loads(e.read())
        code, d = call("/api/inputs/detect?path=" + urllib.parse.quote(str(stuff / "in")) + "&metadata=" + urllib.parse.quote(str(stuff / "m.tsv")))
        assert code == 200 and d["kind"] == "fastq" and d["layout"] == "mixed" and d["n_samples"] == 2
        assert {r["id"]: r["info"].split(",")[0] for r in d["samples"]} == {"A": "paired", "B": "single-end"}
        assert d["metadata"]["mapping"]["PCR result"] == "result" and d["metadata"]["mapping"]["Specimen ID"] == "lab_id" and d["metadata"]["n_rows"] == 2
        code, m = call("/api/inputs/metadata?path=" + urllib.parse.quote(str(stuff / "m.tsv")))
        assert "lab_id" in m["fields"] and m["unmapped"] == [] and m["missing"] == []
        assert call("/api/inputs/detect?path=" + urllib.parse.quote(str(stuff / "nothing")))[0] == 400
        code, j = call("/api/start", {"kind": "prepare", "run_name": "chk", "input_type": "fastq", "input_path": str(stuff / "in"), "metadata": str(stuff / "m.tsv")})
        assert code == 200
        for _ in range(60):
            if call("/api/job/" + urllib.parse.quote(j["id"]))[1]["state"] != "running":
                break
            time.sleep(0.5)
        # every run session gets its own folder: the API says which one it made
        run = stuff.resolve() / "runs" / j["run"]
        assert j["run"].startswith("chk_") and not j["resumed"]
        job = call("/api/job/" + urllib.parse.quote(j["id"]))[1]
        assert job["state"] == "done", job["log"][-500:]
        assert (run / "prepare" / "crosswalk.tsv").exists() and not (run / "reads").exists()                 # check-only copies nothing
    finally:
        srv.shutdown()
