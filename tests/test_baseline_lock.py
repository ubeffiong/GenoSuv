"""The frozen baseline: locked once, never moved by later samples, never silently replaced, and honest when the data drift."""
import json
from argparse import Namespace
from pathlib import Path

import pytest

import dashrun
from genosuv import baselinelock as BL, cli_baseline, metadata
from genosuv.dashboard import common as C
from genosuv.dashboard import lineage as LIN


def _fixture(tmp_path, window="2023-01:2023-06", late=0, late_date="2024-11-15", late_alt="K"):
    fx = dashrun.make_results(tmp_path)
    params = json.loads((fx["run"] / "params_used.json").read_text())
    params["baseline_window"] = window
    (fx["run"] / "params_used.json").write_text(json.dumps(params))
    add_late(fx, late, late_date, late_alt)
    return fx


def add_late(fx, n, date, alt="K", start=0):
    if not n:
        return
    muts = fx["results"] / "10_gpc" / "gpc_mutations.tsv"
    table = fx["results"] / "11_summary" / "sample_table.tsv"
    rows, samples = metadata.read_tsv(muts), metadata.read_tsv(table)
    new = [dict(r) for r in samples[:n]]
    for i, r in enumerate(new):
        r["sample_id"] = f"LATE{start + i}"
        r["collection_date"] = date
        rows.append({"sample": r["sample_id"], "type": "sub", "ref": "Q", "pos": "999", "alt": alt})
    metadata.write_tsv(samples + new, table)
    metadata.write_tsv(rows, muts)


def panel(fx):
    return LIN.build(C.Results(fx["results"], fx["run"]))["panels"]["gpc_baseline"]


def lock(fx, **kw):
    return cli_baseline.cmd_baseline(Namespace(run=str(fx["run"]), window=kw.get("window"), force=kw.get("force", False), check=kw.get("check", False)))


def test_the_lock_record_is_hash_only_and_detects_an_edit(tmp_path):
    rec = BL.make("2021-01", "2022-12", {"Q1K", "A2B"}, 12, ["s1", "s2"])
    assert BL.check(rec) and rec["known"] == ["A2B", "Q1K"] and "s1" not in json.dumps(rec)
    assert not BL.check({**rec, "n_baseline": 99}) and not BL.check({**rec, "known": []})
    assert rec["baseline_ids_sha256"] == BL.ids_hash(["s2", "s1"])             # order does not matter


def test_an_existing_lock_is_not_replaced_without_force_and_the_new_one_keeps_the_old_hash(tmp_path):
    a = BL.make("2021-01", "2022-12", {"X"}, 5, ["a"])
    BL.write(tmp_path, a)
    with pytest.raises(FileExistsError):
        BL.write(tmp_path, BL.make("2021-01", "2022-12", {"Y"}, 5, ["a"]))
    b = BL.make("2021-01", "2022-12", {"Y"}, 5, ["a"], replaces=a["sha256"])
    BL.write(tmp_path, b, force=True)
    assert BL.read(tmp_path)["replaces_sha256"] == a["sha256"]


def test_an_unreadable_lock_is_ignored_by_read_and_refused_by_the_panel(tmp_path):
    fx = _fixture(tmp_path, late=8)
    p = BL.path_for(fx["results"])
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text("{not json")
    assert BL.read(fx["results"]) is None
    p.write_text(json.dumps({**BL.make("2021-01", "2022-12", {"X"}, 9, ["a"]), "n_baseline": 1}))    # edited after hashing
    pan = panel(fx)
    assert pan["status"] == "not_assessed" and "altered" in pan["need"]


def test_unlocked_the_panel_says_so_and_locking_writes_a_record(tmp_path, capsys):
    fx = _fixture(tmp_path, late=8)
    assert "NOT locked" in panel(fx)["note"]
    assert lock(fx) == 0
    rec = BL.read(fx["results"])
    assert rec and BL.check(rec) and rec["window"] == {"start": "2023-01", "end": "2023-06"} and rec["n_baseline"] >= 3
    assert "LOCKED" in panel(fx)["note"] and panel(fx)["lock"]["locked"] is True
    assert lock(fx) == 2 and "not replaced" in capsys.readouterr().err               # no silent re-lock


def test_pre_lock_substitutions_are_never_new_and_later_samples_cannot_move_the_baseline(tmp_path):
    fx = _fixture(tmp_path, late=8)                                                   # eight late genomes carrying Q999K
    before = panel(fx)
    assert lock(fx) == 0
    keys = {r[0] for r in panel(fx)["table"]["rows"]}
    assert "Q999K" in keys                                                            # new after the baseline, seen in 8 genomes >= k
    known = set(BL.read(fx["results"])["known"])
    assert "Q999K" not in known and not (keys & known)                                # nothing already known is listed as new
    add_late(fx, 4, "2023-03-10", alt="K", start=50)                                  # backfill: four genomes dated INSIDE the window, carrying Q999K
    pan = panel(fx)
    assert "Q999K" in {r[0] for r in pan["table"]["rows"]}                           # the locked baseline did not absorb it
    assert pan["lock"]["drift"] is True and "no longer the ones that were locked" in pan["note"]
    assert before["status"] == "ok" and pan["status"] == "ok"


def test_without_the_lock_the_same_backfill_silently_moves_the_baseline(tmp_path):
    fx = _fixture(tmp_path, late=8)
    assert "Q999K" in {r[0] for r in panel(fx)["table"]["rows"]}
    add_late(fx, 4, "2023-03-10", alt="K", start=50)
    rows = panel(fx)["table"]["rows"]
    assert "Q999K" not in {r[0] for r in rows}                                        # this is the weakness the lock removes


def test_check_reports_intact_changed_and_missing(tmp_path, capsys):
    fx = _fixture(tmp_path, late=8)
    assert lock(fx, check=True) == 2 and "no baseline lock" in capsys.readouterr().err
    assert lock(fx) == 0
    capsys.readouterr()
    assert lock(fx, check=True) == 0 and "lock intact" in capsys.readouterr().out
    add_late(fx, 4, "2023-03-10", start=50)
    assert lock(fx, check=True) == 3 and "have changed since the lock" in capsys.readouterr().out
    p = BL.path_for(fx["results"])
    rec = json.loads(p.read_text())
    rec["n_baseline"] = 999
    p.write_text(json.dumps(rec))
    assert lock(fx, check=True) == 3 and "altered" in capsys.readouterr().out


def test_a_bad_window_or_a_too_small_window_is_refused(tmp_path, capsys):
    fx = _fixture(tmp_path, window="", late=8)
    assert lock(fx) == 2 and "two months" in capsys.readouterr().err
    assert lock(fx, window="2030-01:2030-12") == 2 and "fewer than k" in capsys.readouterr().err
    assert not BL.path_for(fx["results"]).exists()
