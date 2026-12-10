"""Container images pinned by content: written from a build, checked later, and never reported ok when the evidence is missing."""
import json
import subprocess
import sys
from pathlib import Path

from genosuv import images, repro, verify

ROOT = Path(__file__).resolve().parent.parent
FAKE = {"genosuv:0.1.0": {"id": "sha256:aaa", "repo_digest": ""}, "genosuv-phylodyn:0.1.0": {"id": "sha256:bbb", "repo_digest": "x@sha256:ccc"}}


def fake_inspect(table):
    return lambda name: table.get(name)


def test_the_images_the_workflow_names_are_read_from_its_config_and_the_vendor_one_is_left_out():
    w = images.wanted()
    assert "genosuv:0.1.0" in w and "genosuv-phylodyn:0.1.0" in w
    assert not any(n.startswith("bclconvert") for n in w)
    assert len(w) == len(set(w))


def test_pin_writes_only_images_docker_has_and_names_the_rest(tmp_path):
    out = tmp_path / "d.json"
    res = images.pin(["genosuv:0.1.0", "genosuv-denovo:0.1.0"], out, inspect=fake_inspect(FAKE))
    assert res == {"written": ["genosuv:0.1.0"], "missing": ["genosuv-denovo:0.1.0"]}
    assert json.loads(out.read_text()) == {"genosuv:0.1.0": FAKE["genosuv:0.1.0"]}


def test_pin_writes_no_file_when_no_image_is_found(tmp_path):
    out = tmp_path / "d.json"
    assert images.pin(["genosuv:0.1.0"], out, inspect=fake_inspect({})) == {"written": [], "missing": ["genosuv:0.1.0"]}
    assert not out.exists()


def test_check_says_ok_different_or_not_built_and_nothing_when_unpinned(tmp_path):
    out = tmp_path / "d.json"
    assert images.check(out, inspect=fake_inspect(FAKE)) == []          # no file: not pinned, not an error, Docker not needed
    out.write_text(json.dumps(FAKE))
    now = {"genosuv:0.1.0": {"id": "sha256:aaa"}, "genosuv-phylodyn:0.1.0": {"id": "sha256:CHANGED"}}
    got = {r["image"]: r["status"] for r in images.check(out, inspect=fake_inspect(now))}
    assert got == {"genosuv:0.1.0": "ok", "genosuv-phylodyn:0.1.0": "different"}
    assert {r["status"] for r in images.check(out, inspect=fake_inspect({}))} == {"not_built"}


def test_a_damaged_or_foreign_pin_file_counts_as_not_pinned(tmp_path):
    for body in ("{not json", "[1, 2]", json.dumps({"a": "string", "b": {"no_id": 1}})):
        p = tmp_path / "d.json"
        p.write_text(body)
        assert images.read(p) == {} and images.check(p, inspect=fake_inspect(FAKE)) == []


def test_verify_reports_an_image_that_is_not_the_pinned_one_as_a_warning_not_a_failure():
    rows = [{"image": "genosuv:0.1.0", "status": "different", "pinned": "sha256:a", "found": "sha256:b"}]
    v = verify.run(finder=lambda env: {}, image_checker=lambda: rows)
    assert v["images_different"] == ["genosuv:0.1.0"]
    assert "is NOT the image that was pinned" in verify.render(v)
    assert v["ok"] == verify.run(finder=lambda env: {}, image_checker=lambda: [])["ok"]   # a mismatch warns; it does not change `ok`


def test_the_reproducibility_bundle_carries_the_pins_it_is_given(tmp_path):
    run = tmp_path / "run"
    res = run / "results"
    (res / "pipeline_info").mkdir(parents=True)
    d = tmp_path / "d.json"
    d.write_text(json.dumps(FAKE))
    b = repro.collect(res, run, lock=tmp_path / "none.lock", digests=d)
    assert b["images_pinned"] is True and set(b["images"]) == set(FAKE)


def test_the_pin_tool_runs_and_refuses_to_write_when_docker_has_nothing(tmp_path):
    out = tmp_path / "d.json"
    p = subprocess.run([sys.executable, "-I", str(ROOT / "tools" / "pin_images.py"), "--out", str(out), "--check"], capture_output=True, text=True)
    assert p.returncode == 0 and "nothing is pinned" in p.stdout
