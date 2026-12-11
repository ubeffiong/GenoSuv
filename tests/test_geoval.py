"""Place-name checks against the SORMAS lists (Nigerian rows only), the DAVT disease map and the schema 1.8.0 tables."""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
from genosuv import geoval as G, metadata  # noqa: E402
from genosuv.davt import contract as C, diseases, export  # noqa: E402
from test_davt_tables import _rows, _write  # noqa: E402


def _apply(rows):
    recs, findings, notes = G.apply([dict(r) for r in rows])
    return recs, {(f["field"], f["given"], f["status"]): f for f in findings}, notes


def test_the_reference_is_the_sormas_hierarchy():
    ref = G.reference()
    assert len(ref) == 37 and sum(len(v) for v in ref.values()) >= 790 and "Bauchi" in ref and "Fct" in ref
    assert any(len(ws) for ls in ref.values() for ws in ls.values())


def test_exact_fuzzy_unknown_blank_and_mismatch():
    recs, f, notes = _apply([
        {"lab_id": "A", "state": "Bauchi", "lga": "Bauchi", "ward": ""},
        {"lab_id": "B", "state": "Bauchii", "lga": "Dass", "ward": ""},                    # a typo, 92 percent
        {"lab_id": "C", "state": "Abuja", "lga": "Abuja Municipal", "ward": ""},            # an alias of the FCT
        {"lab_id": "D", "state": "Lagos", "lga": "Dutse", "ward": ""},                      # Dutse is in Jigawa
        {"lab_id": "E", "state": "Gombe", "lga": "Zzzzzzz", "ward": ""},                    # nothing like it
        {"lab_id": "F", "state": "", "lga": "", "ward": ""},                                # blank is allowed
    ])
    assert recs[1]["state"] == "Bauchi" and recs[1]["state_given"] == "Bauchii" and f[("state", "Bauchii", "fuzzy")]["score"] >= 80
    assert recs[2]["state"] == "Fct" and recs[2]["lga"].startswith("Abuja")
    assert ("lga", "Dutse", "mismatch") in f and "Jigawa" in f[("lga", "Dutse", "mismatch")]["extra"]
    assert ("lga", "Zzzzzzz", "unknown") in f and recs[4]["lga"] == "Zzzzzzz"             # an unknown value is kept as written, never invented
    assert recs[5]["state"] == "" and any("state is blank in 1" in n for n in notes)
    assert not any("'Bauchi'" in n and "not a SORMAS" in n for n in notes)


def test_threshold_is_eighty_percent():
    assert G.match_name("Bauchii", list(G.reference()))["status"] == "fuzzy"
    assert G.match_name("Bau", list(G.reference()))["status"] == "unknown"
    assert G.match_name("", list(G.reference()))["status"] == "missing"
    assert G.match_name("Akwa Ibom State", list(G.reference()))["canonical"] == "Akwa-Ibom"


def test_other_countries_are_ignored_and_a_sheet_without_country_is_all_nigerian():
    recs, f, notes = _apply([{"lab_id": "A", "country": "Ghana", "state": "Greater Accra", "lga": "Accra"}, {"lab_id": "B", "country": "Nigeria", "state": "Kano", "lga": ""}])
    assert recs[0].get("geo_checked") is None and recs[0]["state"] == "Greater Accra" and recs[1]["geo_checked"] == "yes" and not any("Accra" in n for n in notes)
    recs, f, notes = _apply([{"lab_id": "A", "state": "Kanoo"}])
    assert recs[0]["state"] == "Kano" and any("no country column" in n for n in notes)
    recs, f, notes = _apply([{"lab_id": "A", "country": "Nigeria", "state": "Kano"}, {"lab_id": "B", "country": "", "state": "Nowhereland"}, {"lab_id": "C", "country": "", "state": "Kaduna"}])
    assert recs[1].get("geo_checked") is None and recs[2]["geo_checked"] == "yes"          # blank country: checked only when the state is a Nigerian one


def test_the_sheet_reader_reports_place_names_and_never_stops(tmp_path):
    import csv
    p = tmp_path / "meta.csv"
    with open(p, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["Sample ID", "State", "LGA", "Result"])
        w.writerows([["S1", "Bauchii", "Bauchi", "Positive"], ["S2", "Kano", "Nowhere", "Positive"]])
    recs, warns, _ = metadata.load_flexible(p, None)
    assert len(recs) == 2 and any(w.startswith("place names: state 'Bauchii'") for w in warns) and any("'Nowhere'" in w for w in warns)


def test_disease_map_matches_profiles_to_davt_names():
    rows = diseases.rows("mpox")
    by = {}
    for r in rows:
        by.setdefault(r["PathogenProfile"], []).append(r)
    assert {r["SormasDisease"] for r in by["mpox"]} == {"MONKEYPOX", "MPOX"} and all(r["IsRunProfile"] for r in by["mpox"]) and not by["lassa"][0]["IsRunProfile"]
    assert {r["SormasDisease"] for r in by["sars-cov-2"]} >= {"COVID19", "CORONAVIRUS"}
    assert by["poliovirus"][0]["MatchStatus"] == "alias" and by["poliovirus"][0]["SormasDisease"] == "AFP"
    for p in ("mers-cov", "norovirus", "zika"):
        assert by[p][0]["SormasDisease"] == diseases.NOT_LISTED and by[p][0]["MatchStatus"] == "none"           # no spurious fuzzy match ('mers cov' is not 'coronavirus')


def test_the_tables_are_marked_1_8_and_built(tmp_path):
    assert C.SCHEMA_VERSION == "1.8.0" and C.TABLES["GenomicDiseaseMap"].version == "1.8.0" and C.TABLES["GenomicGeoValidation"].version == "1.8.0"
    rows = _rows(n=120, states=("Bauchi", "Gombe", "Abuja", "Gombee"))
    for i, r in enumerate(rows):
        r["lga"] = ["Bauchi", "Dass", "Gombe", "Nowhere"][i % 4]
        r["country"] = "Nigeria"
    res = _write(tmp_path, rows, {"k_anonymity": 5, "pathogen": "lassa"})
    r = export.export(res, tmp_path / "o")
    env = json.loads((Path(r["folder"]) / "envelope.json").read_text(encoding="utf-8"))
    dm = env["Tables"]["GenomicDiseaseMap"]["Rows"]
    assert any(x["PathogenProfile"] == "lassa" and x["IsRunProfile"] and x["SormasDisease"] == "LASSA" for x in dm)
    gv = {x["Field"]: x for x in env["Tables"]["GenomicGeoValidation"]["Rows"]}
    assert gv["state"]["NChecked"] == 120 and gv["lga"]["NChecked"] == 120
    assert gv["state"]["NUnknown"] is None or gv["state"]["NUnknown"] >= 30                 # 'Abuja' and 'Gombee' reach the table unnormalised here (the sheet reader would have fixed them)
    assert gv["lga"]["NUnknown"] == 30 and gv["lga"]["NExact"] == 90 and gv["ward"]["NMissing"] == 120
    for x in gv.values():
        for k in ("NExact", "NFuzzy", "NUnknown", "NMissing"):
            assert x[k] is None or x[k] == 0 or x[k] >= 5, (x["Field"], k, x[k])
