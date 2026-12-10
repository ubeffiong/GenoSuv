"""End to end for schema 1.5.0 and 1.6.0: a run with every new input, exported in both tiers, pushed to the reference receiver, replayed."""
import gzip
import json
import random
import sys
import threading
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).parent))
from genosuv.davt import contract as C, export, mock, push  # noqa: E402
from test_davt_tables import _rows, _write  # noqa: E402
from test_schema_1_5 import _tree  # noqa: E402

TAB, NL = chr(9), chr(10)
NEW_PUBLIC = ("GenomicLabPerformance", "GenomicTreeNodes", "GenomicTreeInfo", "GenomicCoverageTrack")


def _run(tmp):
    rows = _rows(n=120)
    for i, r in enumerate(rows):
        r["sequencing_lab"] = ["Irrua", "Abuja"][i % 2]
        r["epid_number"] = f"NIG-BAU-BAU-23-{i:03d}"
        r["lab_number"] = f"LAB{i}"
        r["batch"], r["sequencing_run"] = f"EXB-{i % 5}", f"RUN-{i % 3}"
    res = _write(tmp, rows, {"k_anonymity": 5})
    by = {}
    for r in rows:
        by.setdefault(r["state"], []).append(r["sample_id"] + "|S")
    (res / "07_phylo").mkdir(exist_ok=True)
    (res / "07_phylo" / "S.treefile").write_text(_tree(list(by.values()), random.Random(1)), encoding="utf-8")
    d = res / "04_consensus"
    d.mkdir(exist_ok=True)
    for r in rows:
        body = NL.join(TAB.join(["NC_X|Lassa|S", str(b * 100), str(b * 100 + 100), "80.0"]) for b in range(4)) + NL
        with gzip.open(d / f"{r['sample_id']}.coverage_windows.bed.gz", "wt", encoding="utf-8") as fh:
            fh.write(body)
    return res


@pytest.fixture
def srv(tmp_path):
    s = mock.make_server(tmp_path / "store")
    threading.Thread(target=s.serve_forever, daemon=True).start()
    yield s
    s.shutdown()
    s.server_close()


def test_both_tiers_export_validate_push_and_replay(tmp_path, srv):
    res = _run(tmp_path)
    pub = export.export(res, tmp_path / "o")
    for t in NEW_PUBLIC:
        assert t in pub["tables"], (t, pub["skipped"])
    env = json.loads((Path(pub["folder"]) / "envelope.json").read_text(encoding="utf-8"))
    assert env["SchemaVersion"] == "1.6.0"
    assert all(len(env["Tables"][t]["Rows"]) for t in NEW_PUBLIC)
    blob = json.dumps(env)
    assert "NIG-BAU" not in blob and "LAB1" not in blob and "EXB-" not in blob and "RUN-" not in blob      # nothing identifying in the public tier
    url = f"http://127.0.0.1:{srv.server_address[1]}"
    e = {"GENOSUV_DAVT_URL": url}
    assert push.push(pub["folder"], log_dir=tmp_path, environ=e, send=True)["outcome"] == "sent"
    assert push.push(pub["folder"], log_dir=tmp_path, environ=e, send=True)["outcome"] == "duplicate"
    rst = export.export(res, tmp_path / "r", tier=C.RESTRICTED, confirm_restricted=True)
    renv = json.loads((Path(rst["folder"]) / "envelope.json").read_text(encoding="utf-8"))
    assert set(renv["Tables"]) <= {"GenomicCaseResults", "GenomicContactLinkConcordance"}
    cr = renv["Tables"]["GenomicCaseResults"]["Rows"]
    assert any(x["SequencingLab"] for x in cr) and any(x["TreeTipId"] for x in cr)
    tips = {n["NodeId"] for n in env["Tables"]["GenomicTreeNodes"]["Rows"] if n["IsTip"]}
    assert {x["TreeTipId"] for x in cr if x["TreeTipId"]} == tips                   # restricted mapping lines up with the public tree
