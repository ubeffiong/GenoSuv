"""The 'negatives' dashboard pack: recovery of planted truth, honest degradation, and privacy."""
import json
import re

import pytest

from genosuv.dashboard import common as C
from genosuv.dashboard import negatives as N
import negrun as F


def build(tmp_path, **kw):
    fx = F.make_negatives_run(tmp_path, **kw)
    R = C.Results(fx["results"], fx["run"])
    return N.build(R), fx


def rowsum(panel):
    return {r["label"]: r["n"] for r in panel["rows"]}


def test_pack_has_every_panel_and_is_json(tmp_path):
    pack, _ = build(tmp_path)
    ids = [p for t in pack["tabs"] for p in t["panels"]]
    assert len(ids) == len(set(ids)) == 34 and set(ids) == set(pack["panels"])
    assert [t["id"] for t in pack["tabs"]] == ["cohort", "recovery", "drift", "aetiology", "codetection", "unresolved", "outcome", "reprep"]
    json.dumps(pack)                                                       # serialisable
    assert all(p["status"] in ("ok", "not_assessed", "insufficient") for p in pack["panels"].values())


def test_cohort_is_defined_from_the_data(tmp_path):
    pack, fx = build(tmp_path)
    items = dict(pack["panels"]["cohort_definition"]["items"])
    assert items["In this analysis (result NEGATIVE)"] == 40 and items["Left out: PCR-positive"] == 8
    assert items["Sequenced samples in the table"] == 48


def test_lasv_recovery_recovers_the_planted_verdicts(tmp_path):
    pack, fx = build(tmp_path)
    t = fx["truth"]
    assert sorted(s for s, c in t["audit_calls"].items() if c in N.CALLS_LASV) == t["lasv_candidates"]       # the fixture itself plants what it says
    assert t["audit_calls"][t["floor"]] == "SIGNAL_AT_CONTAMINATION_FLOOR"                                    # a floor only because the control exists
    cat = rowsum(pack["panels"]["rec_categories"])
    # one sample at the floor is below k and is pooled with the smallest visible category, so it can never be read off by subtraction
    assert cat["Recovered: strong read evidence"] == 3 and sum(cat.values()) == 40
    assert cat["Below k (pooled)"] == 4 and "Signal at the contamination floor (not called)" not in cat
    det = pack["panels"]["rec_detail"]
    assert len(det["table"]["rows"]) == 6
    labels = {r[0] for r in det["table"]["rows"]}
    assert labels == {f"S{i:03d}" for i in range(1, 41)} & labels and len(labels) == 6


def test_divergent_versus_clean_split_and_3prime_positions(tmp_path):
    pack, fx = build(tmp_path)
    b = rowsum(pack["panels"]["drift_breakdown"])
    assert b["Divergent (oligo mismatch)"] == 3 and b["Low titre (oligo sites clean)"] == 3
    calls = pack["panels"]["drift_calls"]["table"]["rows"]
    assert len(calls) == 3
    mm = {r[0]: r for r in pack["panels"]["drift_detail"]["table"]["rows"]}
    lab = {sid: f"S{n:03d}" for n, sid in enumerate(sorted(F.IDS, key=lambda s: int(s[2:])), 1)}
    # ZQ103: one mismatch at the 3'-terminal base of the first S primer -> position 1 from the 3' end, flagged terminal
    r103 = [r for r in pack["panels"]["drift_detail"]["table"]["rows"] if r[0] == lab["ZQ103"]]
    assert r103 and r103[0][2] == "S_F" and r103[0][6] == "1*"
    # ZQ104: internal mismatch only (index 4 from the 5' end of a 22-mer = 18 from the 3' end), not terminal
    r104 = [r for r in pack["panels"]["drift_detail"]["table"]["rows"] if r[0] == lab["ZQ104"]]
    assert r104 and r104[0][6] == "18"
    # ZQ105 carries both
    r105 = [r for r in pack["panels"]["drift_detail"]["table"]["rows"] if r[0] == lab["ZQ105"]][0]
    assert "1*" in r105[6] and r105[5] == 2
    om = pack["panels"]["drift_map"]
    assert om["type"] == "oligomap" and len(om["rows"]) == 3 and om["oligos"][0]["oligo"] == "S_F"


def test_other_organisms_and_control_adjustment(tmp_path):
    pack, fx = build(tmp_path)
    f = rowsum(pack["panels"]["aet_freq"])
    # the fixture asks for k=2, but the one disclosure floor (genosuv/disclosure.py) is 3: Salmonella (2) is below it, so it is pooled with the
    # next-smallest category (Rickettsia, 3) and neither is shown on its own
    assert f == {"Plasmodium falciparum": 6, "LASV (read recovery)": 6, "Below k (pooled)": 5} and "Dengue virus" not in f
    det = {(r[1]): r for r in pack["panels"]["aet_detail"]["table"]["rows"]}
    rows = pack["panels"]["aet_detail"]["table"]["rows"]
    st = {(r[0], r[1]): r[6] for r in rows}
    lab = {sid: f"S{n:03d}" for n, sid in enumerate(sorted(F.IDS, key=lambda s: int(s[2:])), 1)}
    assert st[(lab["ZQ113"], "Plasmodium falciparum")] == "at the contamination floor"       # 30 RPM is under 10x the control's 5 RPM
    assert st[(lab["ZQ117"], "Dengue virus")] == "below the read minimum"
    assert st[(lab["ZQ108"], "Plasmodium falciparum")] == "candidate (control-adjusted)"
    assert pack["panels"]["aet_freq"]["uncontrolled"] is False


def test_without_a_control_nothing_can_be_called(tmp_path):
    pack, fx = build(tmp_path, control=False)
    assert pack["control"] is False
    assert pack["panels"]["aet_freq"]["uncontrolled"] is True
    assert all("UNCONTROLLED" in r[6] for r in pack["panels"]["aet_detail"]["table"]["rows"] if r[6].startswith("candidate"))
    b = pack["panels"]["cod_batch"]
    assert b["status"] == "not_assessed" and "negative-template" in b["need"]
    assert any(k["flag"] == "uncontrolled" for k in pack["kpis"]["all"] if k["l"] == "LASV read evidence")
    # the uncontrolled run has no floor: the 'floor' sample reads as a low-level candidate
    cat = rowsum(pack["panels"]["rec_categories"])
    assert cat["Recovered: low-level read evidence"] == 4


def test_codetections_and_contamination_table(tmp_path):
    pack, fx = build(tmp_path)
    pairs = pack["panels"]["cod_matrix"]
    assert pairs["status"] == "ok"
    s = pack["panels"]["cod_samples"]["table"]["rows"]
    assert len(s) == 3
    assert {r[2] for r in s} <= {"A", "B"}
    b = {r[0]: r for r in pack["panels"]["cod_batch"]["table"]["rows"]}
    assert b["Plasmodium falciparum"][4] == "ok"                      # control 5 RPM against a 600 RPM sample: far under 1/10
    assert b["Dengue virus"][4] == "contamination-suspect"            # control 1 RPM against a 5 RPM sample: above 1/10
    assert "batch" in pack["panels"]["cod_batch"]["note"].lower()


def test_unresolved_fraction_and_wilson_intervals(tmp_path):
    pack, fx = build(tmp_path)
    assert len(fx["truth"]["unresolved"]) == 26
    for pid in ("unr_type", "unr_rin", "unr_time", "unr_lib"):
        p = pack["panels"][pid]
        assert p["status"] == "ok", pid
        for r in p["rows"]:
            assert 0 <= r["ci"][0] <= r["frac"] <= r["ci"][1] <= 1
    ty = {r["label"]: r for r in pack["panels"]["unr_type"]["rows"]}
    assert ty["dbs"]["n"] == 6 and ty["dbs"]["u"] == 6                               # all six dried blood spots are unresolved
    assert sum(r["n"] for r in ty.values()) == 40 and sum(r["u"] for r in ty.values()) == 26


def test_outcomes_are_descriptive_and_the_referral_pattern_is_recovered(tmp_path):
    pack, fx = build(tmp_path)
    t = pack["panels"]["out_table"]
    assert t["status"] == "ok"
    tot = {r["group"]: r["total"] for r in t["rows"]}
    assert tot["Died"] == fx["truth"]["died"] == 14 and tot["Survived"] == fx["truth"]["survived"] and tot["Unknown"] == fx["truth"]["unknown"]
    assert pack["panels"]["out_schematic"]["schematic"] is True
    # descriptive only: no test statistic or odds ratio anywhere in the pack
    blob = json.dumps(pack).lower()
    assert "odds ratio" not in blob and "p-value" not in blob and "fisher" not in blob


def test_reprep_tiers_follow_the_visible_rule(tmp_path):
    pack, fx = build(tmp_path)
    rows = pack["panels"]["rp_candidates"]["table"]["rows"]
    assert len(rows) == 26
    by_tier = {}
    for r in rows:
        by_tier.setdefault(r[1], []).append(r)
    assert set(by_tier) <= {"Priority", "Possible", "Not suitable"}
    for r in rows:
        crit = dict(zip(["Sample type", "RIN", "Time to processing", "Residual volume", "Library complexity"], r[2:]))
        missed = [k for k, v in crit.items() if v == "missed"]
        met = sum(v == "met" for v in crit.values())
        want = "Not suitable" if ("Sample type" in missed or "Residual volume" in missed or len(missed) >= 2) else ("Priority" if not missed and met >= 3 else "Possible")
        assert r[1] == want
    assert all(r[1] == "Not suitable" for r in rows if r[2] == "missed")             # the six dried blood spots
    alt = pack["panels"]["rp_alternatives"]["table"]["rows"]
    assert len(alt) == len(by_tier["Not suitable"]) and all(a[2] for a in alt)


def test_missing_fields_are_undeterminable_never_met(tmp_path):
    pack, fx = build(tmp_path, with_qc=False)
    rows = pack["panels"]["rp_candidates"]["table"]["rows"]
    assert rows and all(r[3] == "undeterminable" and r[5] == "undeterminable" and r[6] == "undeterminable" for r in rows)   # RIN, volume, complexity
    for pid in ("unr_rin", "unr_lib"):
        assert pack["panels"][pid]["status"] == "not_assessed" and "column" in pack["panels"][pid]["need"]
    q = pack["panels"]["coh_quality"]
    assert q["status"] == "ok" and any("RIN" in m for m in q["missing"])


def test_without_assay_table_recovered_samples_are_not_split(tmp_path):
    pack, fx = build(tmp_path, with_assays=False)
    for pid in ("drift_breakdown", "drift_map", "drift_calls", "drift_detail"):
        p = pack["panels"][pid]
        assert p["status"] == "not_assessed" and "assay table" in p["need"] and "bundles no oligo" in p["need"]


def test_without_taxonomy_the_organism_tabs_say_what_they_need(tmp_path):
    pack, fx = build(tmp_path, with_taxonomy=False)
    for pid in ("aet_scatter", "aet_matrix", "aet_detail"):
        assert pack["panels"][pid]["status"] == "not_assessed" and "Kraken2" in pack["panels"][pid]["need"]


def test_no_negatives_degrades_without_errors(tmp_path):
    fx = F.make_negatives_run(tmp_path)
    t = fx["results"] / "11_summary" / "sample_table.tsv"
    t.write_text("\n".join(l for i, l in enumerate(t.read_text().splitlines()) if i == 0 or "\tPOSITIVE\t" in l) + "\n")
    pack = N.build(C.Results(fx["results"], fx["run"]))
    assert all(p["status"] != "ok" or p["id"] in ("rec_thresholds", "cohort_definition", "out_schematic") for p in pack["panels"].values()), \
        [p["id"] for p in pack["panels"].values() if p["status"] == "ok"]
    empty = tmp_path / "empty"
    (empty / "results").mkdir(parents=True)
    pack = N.build(C.Results(empty / "results", empty))
    assert all(p["status"] == "not_assessed" or p["status"] == "ok" for p in pack["panels"].values())
    json.dumps(pack)


def test_thresholds_come_from_the_run_and_the_hash_changes_with_them(tmp_path):
    pack, fx = build(tmp_path)
    th = pack["panels"]["rec_thresholds"]
    items = dict(th["items"])
    assert items["Other organisms: reads at least"] == 10 and items["Same as the shipped defaults"] == "yes"
    assert re.fullmatch(r"[0-9a-f]{64}", th["hash"]) and th["run_time"]
    p = json.loads((fx["run"] / "params_used.json").read_text())
    p["min_reads"] = 25
    (fx["run"] / "params_used.json").write_text(json.dumps(p))
    th2 = N.build(C.Results(fx["results"], fx["run"]))["panels"]["rec_thresholds"]
    assert dict(th2["items"])["Same as the shipped defaults"].startswith("NO") and th2["hash"] != th["hash"]


def test_privacy_small_cells_ids_and_secrets(tmp_path):
    pack, fx = build(tmp_path, k=5)
    k = 5
    # aggregated panels never show a count between 1 and k-1 (pooled instead)
    for pid in ("rec_categories", "drift_breakdown", "aet_freq", "coh_type", "coh_time", "rp_tiers"):
        p = pack["panels"][pid]
        if p["status"] == "ok":
            assert all(not (0 < r["n"] < k) for r in p["rows"]), (pid, p["rows"])
    for pid in ("coh_age", "coh_sex", "out_organisms", "out_table"):
        p = pack["panels"][pid]
        if p["status"] == "ok":
            for r in p["rows"]:
                assert all(not (0 < n < k) for n in r["parts"].values()), (pid, r)
    for r in pack["panels"]["cod_matrix"].get("grid", []):
        pass
    cm = pack["panels"]["cod_matrix"]
    if cm["status"] == "ok":
        assert all(v is None or v == 0 or isinstance(v, str) or v >= k for row in cm["grid"] for v in row)          # '<5' strings or >= k
    # KPIs: counts between 1 and k-1 are masked
    for kp in pack["kpis"]["all"]:
        if isinstance(kp["v"], int) and kp["l"] != "PCR-negative samples":
            assert not (0 < kp["v"] < k)
    blob = json.dumps(pack)
    assert F.SECRET_LAB not in blob and "must-never-appear" not in blob                     # lab ids and the salt never appear
    assert not re.search(r"ZQ\d{3}", blob)                                                  # sample ids never appear (anonymous labels only)
    assert not re.search(r"https?://", blob)
    # sample-level tables carry no demographic or outcome column
    for pid in ("rec_detail", "drift_calls", "aet_detail", "rp_candidates", "cod_samples"):
        cols = " ".join(pack["panels"][pid].get("table", {}).get("columns", [])).lower()
        assert not re.search(r"\b(age|sex|outcome|state|date|dates)\b", cols), (pid, cols)


def test_show_ids_is_an_explicit_opt_in(tmp_path):
    fx = F.make_negatives_run(tmp_path)
    pack = N.build(C.Results(fx["results"], fx["run"], show_ids=True))
    assert re.search(r"ZQ\d{3}", json.dumps(pack["panels"]["rec_detail"]))
    assert F.SECRET_LAB not in json.dumps(pack)


def test_build_is_deterministic(tmp_path):
    a, _ = build(tmp_path / "a")
    b, _ = build(tmp_path / "b")
    for pack in (a, b):
        for p in pack["panels"].values():
            p.pop("run_time", None)
    for pack in (a, b):
        pack["panels"]["rec_thresholds"].pop("settings_hash", None)          # covers the temp path of the assay table, which differs by design
    assert json.dumps(a["panels"], sort_keys=True) == json.dumps(b["panels"], sort_keys=True)
