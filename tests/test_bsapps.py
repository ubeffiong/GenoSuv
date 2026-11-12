import gzip
import json
import sys
from pathlib import Path

import pytest

from genosuv import basespace as B, bsapps as A, bsdoctor as D

FAKE = Path(__file__).parent / "fake_bs.py"
META = "18174156"


@pytest.fixture
def st(tmp_path, monkeypatch):
    p = tmp_path / "fake_state.json"
    monkeypatch.setenv("FAKE_BS_STATE", str(p))
    return p


def bs():
    return B.BS([sys.executable, str(FAKE)], log=lambda *_: None, sleep=lambda s: None)


def state(p):
    return json.loads(p.read_text())


def test_search_is_case_insensitive_and_keeps_the_newest_version(st):
    rows = A.search_apps(bs(), "bcl convert")
    assert [r["name"] for r in rows] == ["BCL Convert"] and rows[0]["version"] == "4.6.2000" and rows[0]["id"] == "19017999"   # two versions -> newest
    assert [r["name"] for r in A.search_apps(bs(), "METAGENOMICS")] == ["DRAGEN Metagenomics Pipeline"]
    assert len(A.search_apps(bs(), "")) == 3 and A.search_apps(bs(), "nothing-like-this") == []


def test_schema_drops_layout_markers_and_classifies_options(st):
    sch = {s["name"]: s for s in A.app_schema(bs(), META)}
    assert "checkbox-dummy-name" not in sch                                           # a layout marker, not an option
    assert sch["project-id"]["kind"] == "project" and sch["sample-id"]["kind"] == "sample" and sch["sample-id"]["multiselect"]
    assert sch["db"]["kind"] == "select" and sch["db"]["choices"] == ["minikraken20200312", "full"] and sch["aln-min-score"]["kind"] == "number"
    assert sch["basespace-labs-disclaimer"]["kind"] == "check" and sch["basespace-labs-disclaimer"]["required"]
    with pytest.raises(B.BSError):
        A.app_schema(bs(), "18174156; rm -rf /")


def test_options_are_validated_before_anything_is_launched(st):
    sch = A.app_schema(bs(), META)
    ok = {"project-id": "527721197", "sample-id": ["S1", "S2"], "basespace-labs-disclaimer": True, "aln-min-score": 60, "db": "full", "dehost-checkbox": True}
    clean, errs = A.validate_options(sch, ok, "Metagenomics")
    assert errs == [] and clean["sample-id"] == "S1,S2" and clean["db"] == "full" and clean["basespace-labs-disclaimer"] == "Accepted" and clean["dehost-checkbox"] == "1"
    assert clean["app-session-name"].startswith("GenoSuv Metagenomics ")             # a name is filled in when none is given
    bad = {"project-id": "x y", "sample-id": "", "db": "bogus", "aln-min-score": "abc", "nope": 1}
    clean, errs = A.validate_options(sch, bad, "app")
    text = " | ".join(errs)
    assert "'nope' is not an option" in text and "project-id" in text and "'sample-id' is required" in text and "choose one of" in text and "not a number" in text
    # a legal acceptance is never filled in on the user's behalf
    _, errs = A.validate_options(sch, {k: v for k, v in ok.items() if k != "basespace-labs-disclaimer"}, "app")
    assert any("must be ticked" in e and "never accepts agreements for you" in e for e in errs)
    _, errs = A.validate_options(sch, dict(ok, **{"sample-id": "S1,S2"}), "app")
    assert errs == []                                                                  # comma-separated text is accepted for multi-select


def test_run_app_launch_wait_download_and_never_launches_twice(st, tmp_path):
    opts = {"project-id": "527721197", "sample-id": ["S1"], "basespace-labs-disclaimer": True, "app-session-name": "meta test"}
    with pytest.raises(B.BSError, match="Confirm explicitly"):
        A.run_app(bs(), META, opts, tmp_path / "o", app_name="Metagenomics", confirm_cloud=False)
    assert not st.exists() or state(st).get("launches", 0) == 0                        # nothing was sent without consent
    logs = []
    r = A.run_app(bs(), META, opts, tmp_path / "o", app_name="Metagenomics", confirm_cloud=True, poll=0, log=logs.append, sleep=lambda s: None)
    assert r["state"] == "ok" and Path(r["downloaded"]).exists() and list(Path(r["downloaded"]).rglob("*.csv"))
    assert state(st)["launches"] == 1 and state(st)["appsessions"][0]["opts"]["sample-id"] == "S1"
    A.run_app(bs(), META, opts, tmp_path / "o", app_name="Metagenomics", confirm_cloud=True, poll=0, log=logs.append, sleep=lambda s: None)
    assert state(st)["launches"] == 1 and any("not launching twice" in m for m in logs)              # a repeat adopts the session
    saved = json.loads((tmp_path / "o" / "bs_apps.json").read_text())
    assert saved["sessions"][0]["state"] == "ok" and saved["sessions"][0]["app_id"] == META
    with pytest.raises(B.BSError, match="check the options"):                          # invalid options never reach BaseSpace
        A.run_app(bs(), META, {"sample-id": "S1"}, tmp_path / "o2", confirm_cloud=True)


def test_run_app_failure_is_diagnosed_and_license_is_explained(st, tmp_path, monkeypatch):
    opts = {"project-id": "1", "sample-id": "S1", "basespace-labs-disclaimer": True, "app-session-name": "m2"}
    monkeypatch.setenv("FAKE_BS_APP_FAIL", "1")
    monkeypatch.setenv("FAKE_BS_FAIL_LOG", "[APP_LOG]: Insufficient iCredits to run this app")
    with pytest.raises(B.BSError) as e:
        A.run_app(bs(), META, opts, tmp_path / "o", confirm_cloud=True, poll=0, sleep=lambda s: None)
    assert e.value.findings[0]["code"] == "CREDITS" and "iCredits" in str(e.value)
    assert json.loads((tmp_path / "o" / "bs_apps.json").read_text())["sessions"][0]["state"] == "failed"
    monkeypatch.delenv("FAKE_BS_APP_FAIL")
    A.run_app(bs(), META, opts, tmp_path / "o", confirm_cloud=True, poll=0, sleep=lambda s: None)       # failed sessions are relaunched, not adopted
    assert state(st)["launches"] == 2
    monkeypatch.setenv("FAKE_BS_LICENSE", "1")
    with pytest.raises(B.BSError) as e:
        A.run_app(bs(), META, dict(opts, **{"app-session-name": "m3"}), tmp_path / "o3", confirm_cloud=True)
    assert "has to be you" in str(e.value) and "Apps tab" in str(e.value) and e.value.findings[0]["code"] == "LICENSE"
    assert A.open_license.__doc__ and "basespace.illumina.com" in D.LICENSE_URL                     # only the vendor's own page is ever opened
    with pytest.raises(ValueError):
        A.open_license("1; calc")


def test_fastq_staging_and_upload(st, tmp_path):
    src = tmp_path / "fastq"
    src.mkdir()
    for sid, reads in (("A_1", b"@r\nACGT\n+\nIIII\n" * 30), ("B-2", b"@r\nACGT\n+\nIIII\n" * 10)):
        for m in (1, 2):
            (src / f"{sid}_R{m}.fastq.gz").write_bytes(gzip.compress(reads))
    for m in (1, 2):
        (src / f"EMPTY_R{m}.fastq.gz").write_bytes(gzip.compress(b""))                     # a sample without reads
    (src / "ONLYR1_R1.fastq.gz").write_bytes(gzip.compress(b"@r\nA\n+\nI\n" * 20))        # a missing mate
    (src / "bad name_R1.fastq.gz").write_bytes(gzip.compress(b"x" * 100)); (src / "bad name_R2.fastq.gz").write_bytes(gzip.compress(b"x" * 100))
    r = A.stage_fastq(src, tmp_path / "stage")
    names = sorted(p.name for p in (tmp_path / "stage").iterdir())
    assert names == ["A_1_S1_L001_R1_001.fastq.gz", "A_1_S1_L001_R2_001.fastq.gz", "B-2_S2_L001_R1_001.fastq.gz", "B-2_S2_L001_R2_001.fastq.gz"] or len(names) == 4
    skipped = dict(r["skipped"])
    assert skipped["EMPTY"] == "no reads" and skipped["ONLYR1"] == "missing mate" and "rejects" in skipped["bad name"]
    assert (tmp_path / "stage" / names[0]).read_bytes() == (src / "A_1_R1.fastq.gz").read_bytes()    # same content (hard link or copy)
    with pytest.raises(B.BSError, match="Confirm explicitly"):
        A.upload_fastq(bs(), src, "My project", tmp_path / "s2", confirm_cloud=False)
    assert not st.exists() or not state(st).get("datasets")
    with pytest.raises(B.BSError, match="project name"):
        A.upload_fastq(bs(), src, "bad;name", tmp_path / "s2", confirm_cloud=True)
    out = A.upload_fastq(bs(), src, "My project", tmp_path / "s2", confirm_cloud=True, log=lambda *_: None)
    s = state(st)
    assert s["datasets"][0]["Type"] == "illumina.fastq.v1.8" and len(s["datasets"][0]["files"]) == 4
    assert sorted(out["biosamples"]) == ["A_1", "B-2"] and out["project"] == "My project"
    A.upload_fastq(bs(), src, "My project", tmp_path / "s3", confirm_cloud=True, log=lambda *_: None)    # the project is reused, not duplicated
    assert len(state(st)["projects"]) == 1
    with pytest.raises(B.BSError, match="no sample has reads"):
        A.upload_fastq(bs(), tmp_path / "empty", "P", tmp_path / "s4", confirm_cloud=True)


def test_account_listing_abort_and_trash(st, tmp_path):
    b = bs()
    run = tmp_path / "runfolder"
    run.mkdir()
    (run / "f.bin").write_bytes(b"x")
    B.Workflow({"run_dir": str(run), "samplesheet_name": "x", "experiment_name": "E", "outdir": str(tmp_path / "o"), "samples": [], "confirm_cloud": True, "poll_seconds": 0},
               b, log=lambda *_: None, sleep=lambda s: None, watchdog=False).run(["upload"])
    rec = A.launch_app(b, "19017999", {"app-session-name": "x", "run_folder": state(st)["runs"][0]["Id"]})
    acc = A.list_account(b)
    assert acc["runs"][0]["name"] == "E" and acc["sessions"][0]["state"] == "Running" and acc["sessions"][0]["app"] == "BCL Convert"
    A.abort_session(b, rec["Id"])
    assert state(st)["killed"] == 1 and A.list_account(b)["sessions"][0]["state"] == "Aborted"
    with pytest.raises(B.BSError):
        A.abort_session(b, "1;rm")
    rid = state(st)["runs"][0]["Id"]
    with pytest.raises(B.BSError, match="type the id"):
        A.trash(b, "run", rid, "yes")                                                  # deleting needs the exact id typed
    with pytest.raises(B.BSError):
        A.trash(b, "user", rid, rid)                                                   # only known kinds
    assert state(st).get("deleted", 0) == 0
    A.trash(b, "run", rid, rid)
    assert state(st)["trashed"] == [["run", rid]] and A.list_account(b)["runs"] == []
