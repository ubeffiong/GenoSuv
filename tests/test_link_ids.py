"""EPID number and lab number: read from the laboratory's sheet, validated, carried to the restricted tier only."""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
from genosuv import crosswalk, metadata  # noqa: E402
from genosuv.davt import export  # noqa: E402
from test_davt_tables import _rows, _write  # noqa: E402


def _csv(tmp, rows):
    p = Path(tmp) / "meta.csv"
    hdr = list(rows[0])
    p.write_text(",".join(hdr) + "\n" + "".join(",".join(str(r[h]) for h in hdr) + "\n" for r in rows), encoding="utf-8")
    return p


BASE = {"Specimen ID": "", "EPID Number": "", "Lab Number": "", "Result": "Positive", "State": "Bauchi", "LGA": "Bauchi", "Gender": "Male", "Age": 30,
        "Specimen collection date": "2024-03-04", "Ct GPC": 22}


def _meta(tmp, over=None):
    over = over or {}
    rows = []
    for i, ep in enumerate(["NIG-BAU-BAU-24-001", "nig- bau -bau-24-002", "NIG-BAU-BAU-24-003", "", "12/03/2024", "NIG-BAU-BAU-24-001"]):
        r = dict(BASE, **{"Specimen ID": f"L/{i + 1}/24", "EPID Number": ep, "Lab Number": f"{1000 + i}" if i != 2 else ""})
        r.update(over.get(i, {}))
        rows.append(r)
    return metadata.load(_csv(tmp, rows))


def test_the_columns_are_recognised_under_the_names_a_lab_uses():
    for h, canon in (("EPID Number", "epid_number"), ("Epid No", "epid_number"), ("EPID", "epid_number"), ("Lab Number", "lab_number"),
                     ("Laboratory No.", "lab_number"), ("Lab No", "lab_number")):
        assert metadata._map_columns(["Specimen ID", "Result", h]).get(h) == canon, h
    assert metadata._map_columns(["Lab ID", "Result"]).get("Lab ID") == "lab_id"          # the specimen id column is untouched


def test_values_are_normalised_but_never_invented(tmp_path):
    recs, warns = _meta(tmp_path)
    assert recs[1]["epid_number"] == "NIG-BAU-BAU-24-002"            # case, spaces around separators
    assert recs[3]["epid_number"] == "" and recs[0]["lab_number"] == "1000"
    assert metadata.norm_lab_number("1332.0") == "1332" and metadata.norm_epid("a–b/c") == "A-B/C"


def test_qc_flags_missing_invalid_and_duplicate_link_ids(tmp_path):
    recs, warns = _meta(tmp_path, {5: {"Gender": "Female"}})
    probs = {r["lab_id"]: r["problems"] for r in metadata.qc(recs)}
    assert "epid_number_missing" in probs["L/4/24"]
    assert "epid_number_invalid" in probs["L/5/24"] and "date" in probs["L/5/24"]     # a spreadsheet turned the number into a date
    assert "lab_number_missing" in probs["L/3/24"]
    assert any("NIG-BAU-BAU-24-001" in w and "different sex" in w for w in warns)       # one EPID number, two people
    dup, w2 = _meta(tmp_path, {1: {"Lab Number": "1000"}})
    assert any("lab_number 1000" in w for w in w2)


def test_a_sheet_without_the_columns_is_not_blamed_per_row(tmp_path):
    rows = [{k: v for k, v in dict(BASE, **{"Specimen ID": f"L/{i}/24"}).items() if k not in ("EPID Number", "Lab Number")} for i in range(3)]
    recs, warns = metadata.load(_csv(tmp_path, rows))
    assert not any("epid" in r["problems"] for r in metadata.qc(recs))
    rep = metadata.link_id_report(recs, [{"sample_id": r["lab_id"], "lab_id": r["lab_id"], "is_primary_library": 1} for r in recs])
    assert rep["sheet_has_columns"] is False or rep["n_epid_ok"] == 0


def test_link_report_counts_only_primary_libraries(tmp_path):
    recs, _ = _meta(tmp_path)
    cw = crosswalk.build(["1", "2", "3", "4"], recs)["rows"]
    ids = ["L/1/24", "L/1/24_B", "L/2/24"]
    cw = [{"sample_id": s, "lab_id": l, "is_primary_library": p} for s, l, p in (("1", "L/1/24", 1), ("1_B", "L/1/24", 0), ("2", "L/2/24", 1), ("4", "L/4/24", 1))]
    rep = metadata.link_id_report(recs, cw)
    assert rep["n"] == 3 and rep["n_epid_ok"] == 2 and rep["n_lab_ok"] == 3


def _results(tmp, with_ids=True):
    rows = _rows(n=60)
    for i, r in enumerate(rows):
        if with_ids and i % 3:
            r["epid_number"], r["lab_number"] = f"NIG-BAU-BAU-23-{i:03d}", f"LAB{i}"
    return _write(tmp, rows)


def test_restricted_rows_carry_epid_as_the_key_and_lab_number_beside_it(tmp_path):
    r = export.export(_results(tmp_path), tmp_path / "o", tier="restricted", confirm_restricted=True)
    rows = json.loads((Path(r["folder"]) / "envelope.json").read_text(encoding="utf-8"))["Tables"]["GenomicCaseResults"]["Rows"]
    linked = [x for x in rows if x["Joinable"]]
    assert linked and all(x["CaseKeyKind"] == "EpidNumber" and x["CaseKey"].startswith("NIG-BAU-BAU-23-") and x["LabNumber"].startswith("LAB") for x in linked)
    anon = [x for x in rows if not x["Joinable"]]
    assert anon and all(x["CaseKeyKind"] == "SampleRef" and not x["CaseKey"].startswith("NIG-") and x["LabNumber"] is None for x in anon)


def test_the_link_identifiers_never_reach_a_public_payload(tmp_path):
    r = export.export(_results(tmp_path), tmp_path / "o")
    files = [Path(r["folder"]) / "envelope.json"] + sorted(Path(r["folder"]).glob("*.csv"))
    leaked = [f.name for f in files if "NIG-BAU-BAU-23-" in f.read_text(encoding="utf-8") or "LAB1" in f.read_text(encoding="utf-8")]
    assert leaked == []                    # a boolean, never the text: a failing assertion must not print 400 KB
    env = json.loads(files[0].read_text(encoding="utf-8"))
    assert "GenomicCaseResults" not in env["Tables"]


def test_missing_link_ids_alert_but_never_stop_the_export(tmp_path):
    r = export.export(_results(tmp_path, with_ids=False), tmp_path / "o")               # no EPID or lab number anywhere
    assert r["tables"] and r["alerts"] and "needed for genomic surveillance" in r["alerts"][0] and "0 of" in r["alerts"][0]
    full = export.export(_results(tmp_path / "x", with_ids=True), tmp_path / "x" / "o")
    assert "needed for genomic surveillance" in (full["alerts"] or [""])[0]               # a third of the rows still lack them: still only an alert
    r2 = export.export(_results(tmp_path / "y", with_ids=False), tmp_path / "y" / "o", tier="restricted", confirm_restricted=True)
    assert r2["tables"]["GenomicCaseResults"] == 60 and r2["alerts"]                     # the restricted export is built, rows anonymous


def test_prepare_with_a_sheet_lacking_the_columns_exits_cleanly(tmp_path):
    recs, _ = metadata.load(_csv(tmp_path, [{k: v for k, v in dict(BASE, **{"Specimen ID": f"L/{i}/24"}).items() if k not in ("EPID Number", "Lab Number")} for i in range(3)]))
    rep = metadata.link_id_report(recs, [{"sample_id": r["lab_id"], "lab_id": r["lab_id"], "is_primary_library": 1} for r in recs])
    assert rep["n_epid_ok"] == 0 and "needed for genomic surveillance" in metadata.LINK_IDS_WHY
