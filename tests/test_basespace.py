import gzip
import json
import sys
from pathlib import Path

import pytest

from genosuv import basespace as B

FAKE = Path(__file__).parent / "fake_bs.py"


@pytest.fixture
def env(tmp_path, monkeypatch):
    st = tmp_path / "fake_state.json"
    monkeypatch.setenv("FAKE_BS_STATE", str(st))
    monkeypatch.setenv("FAKE_BS_SAMPLES", "S1,S2")
    run = tmp_path / "261031_RUN"
    (run / "Data" / "Intensities").mkdir(parents=True)
    (run / "Images").mkdir()
    for i in range(6):
        (run / "Data" / "Intensities" / f"f{i}.bin").write_bytes(b"x" * 10)
    (run / "Images" / "skipped.tif").write_bytes(b"x")
    (run / "meta.xlsx").write_bytes(b"x")
    (run / "RunInfo.xml").write_text("<RunInfo/>")
    (run / "Lassa_SampleSheet.csv").write_text("x")
    fixed = tmp_path / "SampleSheet.fixed.csv"
    fixed.write_text("[BCLConvert_Data]\nSample_ID,Index,Index2\nS1,AAAAAAAAAA,CCCCCCCCCC\nS2,GGGGGGGGGG,TTTTTTTTTT\nS3,ACACACACAC,GTGTGTGTGT\n")
    cfg = {"run_dir": str(run), "samplesheet_name": "Lassa_SampleSheet.csv", "experiment_name": "EXP1", "outdir": str(tmp_path / "out"),
           "corrected_sheet": str(fixed), "samples": ["S1", "S2", "S3"], "confirm_cloud": True, "poll_seconds": 0, "watch_seconds": 0, "skip_preflight": True}
    return cfg, st


def wf(cfg, **kw):
    bs = B.BS([sys.executable, str(FAKE)], log=lambda *_: None, sleep=lambda s: None)
    return B.Workflow(cfg, bs, log=kw.pop("log", lambda *_: None), sleep=lambda s: None, watchdog=False)


def state(st):
    return json.loads(st.read_text())


def test_full_workflow_and_resume(env):
    cfg, st = env
    w = wf(cfg)
    w.run()
    out = Path(cfg["outdir"])
    s = state(st)
    assert s["uploads"] == 1 and s["launches"] == 1 and s["downloads"] == 1
    # skipped folders/extensions were not counted: 6 bin + RunInfo + SampleSheet = 8 files
    assert s["runs"][0]["files"] == 8
    # lanes concatenated in lane order, mates kept apart, Undetermined left aside, empty gz for the sample without reads
    assert gzip.open(out / "S1_R1.fastq.gz").read().decode().count("@S1.L") == 2
    assert gzip.open(out / "S1_R1.fastq.gz").read().decode().startswith("@S1.L1.R1")
    assert gzip.open(out / "S3_R1.fastq.gz").read() == b"" and gzip.open(out / "S3_R2.fastq.gz").read() == b""
    assert not (out / "Undetermined_R1.fastq.gz").exists() and (out / "Demultiplex_Stats.csv").exists()
    assert w.state["normalised"]["empty_samples"] == 1 and w.state["normalised"]["undetermined_files"] == 1
    # the corrected sheet was uploaded and passed to BCL Convert
    assert state(st)["appsessions"][0]["opts"]["sample_sheet"] == state(st)["datasets"][0]["files"][0]["Id"]
    # second run: every stage skipped, nothing repeated
    wf(cfg).run()
    s2 = state(st)
    assert s2["uploads"] == 1 and s2["launches"] == 1 and s2["downloads"] == 1


def test_cloud_confirmation_and_login_gates(env, monkeypatch):
    cfg, st = env
    with pytest.raises(B.BSError, match="Confirm explicitly"):
        wf(dict(cfg, confirm_cloud=False)).run()
    assert not st.exists() or state(st).get("uploads", 0) == 0            # nothing was sent
    monkeypatch.setenv("FAKE_BS_NOT_LOGGED_IN", "1")
    with pytest.raises(B.BSError, match="not signed in"):
        wf(cfg).run()


def test_existing_run_is_adopted_not_duplicated(env):
    cfg, st = env
    st.write_text(json.dumps({"runs": [{"Id": "55", "Name": "261031_RUN", "ExperimentName": "EXP1", "DateCreated": "2026-11-11T13:00:00Z",
                                        "Status": "Uploading", "DateUploadCompleted": None, "files": 8, "finish_after": 3}],
                              "projects": [], "datasets": [], "appsessions": [], "calls": [], "next": 1000, "polls": {}, "dl_failed": False}))
    logs = []
    wf(cfg, log=logs.append).run()
    s = state(st)
    assert s.get("uploads", 0) == 0                                        # waited for the existing upload instead of starting another
    assert any("adopting existing BaseSpace run 55" in m for m in logs) and any("waiting for the upload" in m for m in logs)
    assert s["appsessions"][0]["opts"]["run_folder"] == "55"


def test_partial_upload_needs_explicit_replace(env, monkeypatch):
    cfg, st = env
    monkeypatch.setenv("FAKE_BS_UPLOAD_FAIL", "1")
    with pytest.raises(B.BSError, match="bs upload failed"):
        wf(cfg).run()
    monkeypatch.delenv("FAKE_BS_UPLOAD_FAIL")
    with pytest.raises(B.BSError, match="cannot resume"):                  # never silently duplicates or deletes
        wf(dict(cfg, assume_upload_running=False)).run()
    assert state(st).get("deleted", 0) == 0
    wf(dict(cfg, assume_upload_running=False, replace_partial=True)).run()  # explicit permission: trash the partial run, upload again
    s = state(st)
    assert s["deleted"] == 1 and s["uploads"] == 2 and len(s["runs"]) == 1 and s["runs"][0]["Status"] == "Complete"


def test_failed_app_session_is_relaunched_on_resume(env, monkeypatch):
    cfg, st = env
    monkeypatch.setenv("FAKE_BS_APP_FAIL", "1")
    with pytest.raises(B.BSError, match="Aborted"):
        wf(cfg).run()
    assert json.loads((Path(cfg["outdir"]) / "basespace_state.json").read_text())["appsession_id"] is None
    monkeypatch.delenv("FAKE_BS_APP_FAIL")
    w = wf(cfg)
    w.run()
    s = state(st)
    assert s["uploads"] == 1 and s["launches"] == 2 and s["downloads"] == 1      # upload kept, only the demux session redone


def test_download_retries_after_network_drop(env, monkeypatch):
    cfg, st = env
    monkeypatch.setenv("FAKE_BS_DL_FAIL_ONCE", "1")
    logs = []
    wf(cfg, log=logs.append).run()
    assert any("download interrupted" in m for m in logs) and state(st)["downloads"] == 1
    assert (Path(cfg["outdir"]) / "S2_R2.fastq.gz").stat().st_size > 20


def test_normalise_names_and_helpers(tmp_path):
    src, dst = tmp_path / "raw", tmp_path / "dst"
    (src / "a").mkdir(parents=True)
    dst.mkdir()
    for name, text in (("ATBU_21_054_S1_L002_R1_001.fastq.gz", "B"), ("ATBU_21_054_S1_L001_R1_001.fastq.gz", "A"),
                       ("X7_S5_R2_001.fastq.gz", "n"), ("Undetermined_S0_L001_R1_001.fastq.gz", "u"), ("notes.fastq.gz", "ignored")):
        (src / "a" / name).write_bytes(gzip.compress(text.encode()))
    info = B.normalise_fastq(src, dst, ["ATBU_21_054", "X7", "NOREADS"])
    assert gzip.open(dst / "ATBU_21_054_R1.fastq.gz").read() == b"AB"          # sample ids may contain underscores; lane order kept
    assert gzip.open(dst / "X7_R2.fastq.gz").read() == b"n"                    # names without a lane field work too
    assert gzip.open(dst / "NOREADS_R1.fastq.gz").read() == b"" and info["undetermined_files"] == 1
    assert B.run_state({"Status": "Uploading", "DateUploadCompleted": None}) == "uploading"
    assert B.run_state({"Status": "Complete"}) == "ready" and B.run_state({"Status": "Failed"}) == "failed"
    assert B.read_progress(tmp_path / "nope") is None
    p = tmp_path / "o.txt"
    p.write_bytes("Uploaded 3 / 9 files (33 %)\nUploaded 4 / 9 files (44 %)\n".encode("utf-16-le"))   # the real log mixes encodings
    assert B.read_progress(p) in (None, (4, 9))
    p.write_bytes(b"Uploaded 3 / 9 files\nUploaded 4 / 9 files\n")
    assert B.read_progress(p) == (4, 9)
    cmd = B.upload_args({"experiment_name": "E", "samplesheet_name": "S.csv", "run_dir": "R"}, Path("log.txt"))
    assert cmd[:6] == ["upload", "run", "-n", "E", "-t", "NextSeq"] and cmd[-1] == "R" and "--skip-dir" in cmd and ".xlsx" in cmd


def test_cli_and_comparison(env):
    from genosuv import demuxcompare
    cfg, st = env
    run = Path(cfg["run_dir"])
    (run / "Lassa_SampleSheet.csv").write_text("[BCLConvert_Data]\nSample_ID,Index,Index2\nS1,AAAAAAAAAA,CCCCCCCCCC\nS2,GGGGGGGGGG,TTTTTTTTTT\nS3,ACACACACAC,GTGTGTGTGT\n")
    # use the Python API (as the CLI would) with the fake, then compare against a "local" demux of the same reads
    w = wf(dict(cfg, samples=["S1", "S2", "S3"]))
    w.run()
    out = Path(cfg["outdir"])
    local = out.parent / "local"
    local.mkdir()
    for s_, n in (("S1", 2), ("S2", 2), ("S3", 0)):
        for m in (1, 2):
            (local / f"{s_}_R{m}.fastq.gz").write_bytes((out / f"{s_}_R{m}.fastq.gz").read_bytes())
    (local / "demux_stats.tsv").write_text("sample\tindex\treads\tpct_of_pf\nS1\ta\t2\t0\nS2\ta\t2\t0\nS3\ta\t0\t0\n")
    res = demuxcompare.run(local, out, out.parent / "cmp", deep=10)
    assert res["n_both"] == 3 and res["n_outliers"] == 0 and res["total_pct_diff"] == 0.0
    assert res["deep"]["identical_pct"] == 100.0
    assert (out.parent / "cmp" / "demux_comparison.md").exists()
    # a discrepancy is detected
    (local / "demux_stats.tsv").write_text("sample\tindex\treads\tpct_of_pf\nS1\ta\t900\t0\nS2\ta\t2\t0\nS3\ta\t0\t0\n")
    (out / "Demultiplex_Stats.csv").write_text("Lane,SampleID,Index,# Reads\n1,S1,A,1000\n1,S2,A,2\n1,Undetermined,,50\n")
    res = demuxcompare.run(local, out, out.parent / "cmp2")
    assert res["outliers"] == ["S1"] and res["only_local"] == [] and res["illumina_undetermined"] == 50   # S3: 0 reads == absent


def test_needs_attention_after_complete_upload_is_not_a_failure(env):
    """Real case: BaseSpace reported 'Needs Attention' for a fully uploaded run (cycle counts unreadable). It must be adopted, never replaced."""
    assert B.run_state({"Status": "Needs Attention", "DateUploadCompleted": "2026-11-12T09:55:20Z"}) == "ready"
    assert B.run_state({"Status": "Needs Attention", "DateUploadCompleted": "0001-01-01T00:00:00Z"}) == "failed"   # no completed upload
    assert B.run_state({"Status": "Needs Attention", "DateUploadCompleted": None}) == "failed"
    assert B.run_state({"Status": "Uploading", "DateUploadCompleted": "0001-01-01T00:00:00Z"}) == "uploading"
    cfg, st = env
    st.write_text(json.dumps({"runs": [{"Id": "77", "Name": "261031_RUN", "ExperimentName": "OTHER_LABEL", "DateCreated": "2026-11-11T13:00:00Z",
                                        "Status": "Needs Attention", "DateUploadCompleted": "2026-11-12T09:55:20Z", "files": 8}],
                              "projects": [], "datasets": [], "appsessions": [], "calls": [], "next": 1000, "polls": {}, "dl_failed": False}))
    logs = []
    w = wf(dict(cfg, run_id="261031_RUN", replace_partial=True), log=logs.append)         # even with replace_partial ticked
    w.run()
    s2 = state(st)
    assert s2.get("deleted", 0) == 0 and s2.get("uploads", 0) == 0                          # the 20-hour upload is kept and reused
    assert any("Needs Attention" in m and "complete" in m for m in logs) and s2["appsessions"][0]["opts"]["run_folder"] == "77"


def test_unsigned_license_is_explained_and_resumable(env, monkeypatch):
    cfg, st = env
    monkeypatch.setenv("FAKE_BS_LICENSE", "1")
    with pytest.raises(B.BSError) as e:
        wf(cfg).run()
    msg = str(e.value)
    assert "license agreement" in msg and "Launch Application" in msg and "Apps tab" in msg and "has to be you" in msg
    saved = json.loads((Path(cfg["outdir"]) / "basespace_state.json").read_text())
    assert saved["done"].get("upload") and saved["done"].get("sheet") and not saved["done"].get("launch") and saved["sheet_file"]
    monkeypatch.delenv("FAKE_BS_LICENSE")                       # the user accepted the license in the browser
    wf(cfg).run()
    s2 = state(st)
    assert s2["uploads"] == 1 and s2["launches"] == 1 and len(s2["datasets"]) == 1             # nothing repeated, sheet not uploaded twice


def test_download_modes_reports_and_subset(env, monkeypatch):
    cfg, st = env
    monkeypatch.setenv("FAKE_BS_SAMPLES", "S1,S2,S3,S4")
    out = Path(cfg["outdir"])
    # reports only: a few kilobytes, no FASTQ at all, and no empty placeholder files
    wf(dict(cfg, download_mode="reports", samples=["S1", "S2", "S3", "S4"])).run()
    assert (out / "Demultiplex_Stats.csv").exists() and not list(out.glob("*.fastq.gz"))
    # subset: reports + only the chosen samples' reads (both mates, both lanes concatenated)
    out2 = Path(cfg["outdir"]).parent / "sub"
    wf(dict(cfg, outdir=str(out2), download_mode="subset", subset_samples=["S2", "S4"], samples=["S1", "S2", "S3", "S4"])).run()
    got = sorted(p.name for p in out2.glob("*.fastq.gz"))
    assert got == ["S2_R1.fastq.gz", "S2_R2.fastq.gz", "S4_R1.fastq.gz", "S4_R2.fastq.gz"]
    assert gzip.open(out2 / "S2_R1.fastq.gz").read().decode().count("@S2.L") == 2
    # subset sample names are validated before they reach a command line
    out3 = Path(cfg["outdir"]).parent / "sub3"
    wf(dict(cfg, outdir=str(out3), download_mode="subset", subset_samples=["S1; rm -rf /"], samples=["S1"])).run()
    assert not list(out3.glob("*.fastq.gz"))
    # the CLI helper picks the busiest samples from our own stats
    stats = Path(cfg["outdir"]).parent / "ours"
    stats.mkdir()
    (stats / "demux_stats.tsv").write_text("sample\tindex\treads\tpct_of_pf\nA\tx\t5\t0\nB\tx\t900\t0\nC\tx\t0\t0\nD\tx\t70\t0\n")
    assert B._pick_subset(stats, 2, ["A", "B", "C", "D"]) == ["B", "D"]


# ---------------------------------------------------------------- i5 orientation check (round 2)
def test_i5_check_that_cannot_run_is_recorded_not_silent(env):
    """Was: a missing run folder / unreadable probe logged 'skipped' and the workflow went on as if
    the orientation were fine, with nothing in the run state for the report to show."""
    cfg, st = env
    w = wf(dict(cfg, run_dir=str(Path(cfg["run_dir"]) / "gone")))
    assert w.check_i5_orientation() is None
    assert w.state["i5_check"]["status"] == "not_verified" and w.state["i5_check"]["reason"]
    with pytest.raises(B.BSError, match="could not be verified"):
        wf(dict(cfg, run_dir=str(Path(cfg["run_dir"]) / "gone"), require_i5_check=True)).check_i5_orientation()


def test_i5_check_stops_when_neither_orientation_matches(env, monkeypatch):
    """Was: detect_i2_flip's 'neither orientation matches' was swallowed by a blanket except, so a
    sheet that does not belong to this run went to BCL Convert."""
    from genosuv import demux
    cfg, st = env
    run = Path(cfg["run_dir"])
    (run / "RunInfo.xml").write_text("<RunInfo/>")
    monkeypatch.setattr(demux, "read_layout", lambda d: {"r1": (1, 20), "i1": (21, 30), "i2": (31, 40), "r2": (41, 60), "_names": {}})
    monkeypatch.setattr(demux, "samples_from_sheet", lambda *a, **k: [{"sample": "S1", "i1": "A" * 10, "i2": "C" * 10, "lane": None}])
    monkeypatch.setattr(demux, "lanes_in_run", lambda d: [1])
    def boom(*a, **k):
        raise ValueError("neither i5 orientation matches the index reads; check the SampleSheet / run")
    monkeypatch.setattr(demux, "detect_i2_flip", boom)
    with pytest.raises(B.BSError, match="Neither orientation"):
        wf(cfg).check_i5_orientation()


def test_i5_check_records_a_verified_result(env, monkeypatch):
    from genosuv import demux
    cfg, st = env
    monkeypatch.setattr(demux, "read_layout", lambda d: {"r1": (1, 20), "i1": (21, 30), "i2": (31, 40), "r2": (41, 60), "_names": {}})
    monkeypatch.setattr(demux, "samples_from_sheet", lambda *a, **k: [{"sample": "S1", "i1": "A" * 10, "i2": "C" * 10, "lane": None}])
    monkeypatch.setattr(demux, "lanes_in_run", lambda d: [1])
    monkeypatch.setattr(demux, "detect_i2_flip", lambda *a, **k: False)
    w = wf(cfg)
    assert w.check_i5_orientation() is False
    assert w.state["i5_check"] == {"status": "verified", "reverse_complement_needed": False}
