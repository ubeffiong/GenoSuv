"""DAVT dimensions, further fact tables, reconciliation checks, data dictionary and catalog depth."""
import datetime as dt
import json
import random
import re
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).parent))
from genosuv import metadata  # noqa: E402
from genosuv.davt import builders_ext as X, catalog, contract as C, dictionary, envelope, export  # noqa: E402

DOCS = Path(__file__).parent.parent / "docs"


def _write(tmp, rows, params=None, name="r"):
    res = Path(tmp) / name / "results"
    (res / "11_summary").mkdir(parents=True)
    metadata.write_tsv(rows, res / "11_summary" / "sample_table.tsv")
    (res.parent / "params_used.json").write_text(json.dumps({"k_anonymity": 5, "geo_level": "state", **(params or {})}), encoding="utf-8")
    return res


def _env(r):
    return json.loads((Path(r["folder"]) / "envelope.json").read_text(encoding="utf-8"))


def _rows(n=120, seed=1, months=12, states=("Bauchi", "Gombe", "Abuja", "Gombee"), start=2023):
    rnd = random.Random(seed)
    out = []
    for i in range(n):
        m = i % months
        d = dt.date(start + m // 12, m % 12 + 1, rnd.randint(1, 27))
        onset = d - dt.timedelta(days=rnd.randint(1, 6))
        out.append({"sample_id": f"S{i:04d}", "lab_id": f"L{i:05d}", "state": states[i % len(states)], "collection_date": d.isoformat(), "onset_date": onset.isoformat(),
                    "sequencing_date": (d + dt.timedelta(days=7)).isoformat(), "lineage": ["II", "III"][i % 2], "ref_group": "G1", "genome_status": "PASS" if i % 5 else "PARTIAL",
                    "sex": ["Male", "Female"][i % 2], "age": str(10 + i % 60), "ct_gpc": str(18 + i % 14), "ct_l": str(20 + i % 12), "outcome": ["Alive", "Dead", "", "Alive"][i % 4]})
    return out


# ---------------------------------------------------------------- calendar
def test_week_definitions_are_correct_on_known_dates():
    assert X.iso_week(dt.date(2021, 1, 3)) == ("2020-W53", dt.date(2020, 12, 28))
    assert X.iso_week(dt.date(2024, 12, 30)) == ("2025-W01", dt.date(2024, 12, 30))
    assert X.sunday_week(dt.date(2024, 12, 31)) == ("2025-SW01", dt.date(2024, 12, 29))
    assert X.sunday_week(dt.date(2021, 1, 1)) == ("2020-SW53", dt.date(2020, 12, 27))
    assert X.sunday_week(dt.date(2021, 1, 3)) == ("2021-SW01", dt.date(2021, 1, 3))
    for d in (dt.date(2022, 6, 15), dt.date(2023, 12, 31), dt.date(2024, 2, 29)):          # a Sunday-start week always starts on a Sunday, an ISO week on a Monday
        assert X.sunday_week(d)[1].isoweekday() == 7 and X.iso_week(d)[1].isoweekday() == 1


def test_dim_date_covers_the_data_and_flags_the_season(tmp_path):
    r = export.export(_write(tmp_path, _rows()), tmp_path / "o")
    days = _env(r)["Tables"]["GenomicDimDate"]["Rows"]
    keys = [x["DateKey"] for x in days]
    assert keys == sorted(set(keys)) and keys[0] <= "2022-12-25" and keys[-1] >= "2024-01-01"
    by = {x["DateKey"]: x for x in days}
    assert by["2023-12-15"]["SeasonFlag"] is True and by["2023-02-10"]["SeasonFlag"] is True and by["2023-07-10"]["SeasonFlag"] is False
    assert by["2023-03-01"]["IsoWeek"] == "2023-W09" and by["2023-03-01"]["Month"] == "2023-03" and by["2023-03-01"]["Quarter"] == "2023-Q1"
    assert by["2023-06-15"]["InDataRange"] is True and by["2022-12-26"]["InDataRange"] is False
    r2 = export.export(_write(tmp_path, _rows(), {"dashboard_season_months": "6,7"}, "r2"), tmp_path / "o2")
    by2 = {x["DateKey"]: x for x in _env(r2)["Tables"]["GenomicDimDate"]["Rows"]}
    assert by2["2023-07-10"]["SeasonFlag"] is True and by2["2023-12-15"]["SeasonFlag"] is False


# ---------------------------------------------------------------- dimensions
def test_place_dimension_matches_states_and_reports_what_does_not(tmp_path):
    r = export.export(_write(tmp_path, _rows()), tmp_path / "o")
    dim = {x["PlaceKey"]: x for x in _env(r)["Tables"]["GenomicDimPlace"]["Rows"]}
    assert dim["Bauchi"]["MatchStatus"] == "matched" and dim["Bauchi"]["SormasName"] == "Bauchi" and dim["Bauchi"]["GeopoliticalZone"] == "North-East"
    assert dim["Abuja"]["SormasName"] == "FCT" and dim["Abuja"]["MatchStatus"] == "matched" and dim["Abuja"]["GeopoliticalZone"] == "North-Central"
    assert dim["Gombee"]["MatchStatus"] == "unmatched" and dim["Gombee"]["SormasName"] is None
    assert "coordinates" not in json.dumps(dim).lower().replace("no coordinates", "")


def test_place_dimension_hides_places_below_k(tmp_path):
    rows = _rows(100, states=("Bauchi", "Gombe"))
    for i in range(3):
        rows[i]["state"] = "Taraba"
    r = export.export(_write(tmp_path, rows), tmp_path / "o")
    keys = {x["PlaceKey"] for x in _env(r)["Tables"]["GenomicDimPlace"]["Rows"]}
    assert "Taraba" not in keys and "Other places" in keys


def test_lineage_dimension_is_honest_about_labels(tmp_path):
    rows = _rows(100)
    r = export.export(_write(tmp_path, rows), tmp_path / "o")
    dim = {x["Label"]: x for x in _env(r)["Tables"]["GenomicDimLineage"]["Rows"]}
    assert dim["II"]["IsCuratedLineage"] is True and dim["II"]["LabelKind"] == "lineage" and dim["Other"]["LabelKind"] == "pooled"
    for x in rows:
        x["lineage"] = ""
    r2 = export.export(_write(tmp_path, rows, name="r2"), tmp_path / "o2")
    d2 = {x["Label"]: x for x in _env(r2)["Tables"]["GenomicDimLineage"]["Rows"]}
    assert d2["G1"]["IsCuratedLineage"] is False and d2["G1"]["LabelKind"] == "reference_group" and "NOT a lineage" in d2["G1"]["Definition"]


def test_segment_lab_and_assay_dimensions(tmp_path):
    res = _write(tmp_path, _rows(60), {"lab_name": "Example Genomics Laboratory"})
    r = export.export(res, tmp_path / "o")
    t = _env(r)["Tables"]
    assert {x["Segment"] for x in t["GenomicDimSegment"]["Rows"]} == {"S", "L"} and all(x["ExpectedLength"] > 0 for x in t["GenomicDimSegment"]["Rows"])
    assert t["GenomicDimLab"]["Rows"][0]["LabName"] == "Example Genomics Laboratory" and t["GenomicDimLab"]["Rows"][0]["Anonymised"] is False
    assert "GenomicDimAssay" not in t                                                              # no assay results: nothing is invented
    a = res / "09_assays"
    a.mkdir()
    (a / "assay_oligo_mismatches.tsv").write_text("genome\tsegment\tassay\toligo\trole\tmismatches\tweighted\tpositions\tstart\tn_unknown\tn_unknown_3prime\tstrand\tstatus\n"
                                                  + "".join(f"S{i:04d}|S\tS\tASSAY_A\tF1\tF\t{1 if i % 3 == 0 else 0}\t0\t{'1*' if i % 6 == 0 else ''}\t10\t0\t0\t+\tok\n" for i in range(60)))
    r2 = export.export(res, tmp_path / "o2")
    t2 = _env(r2)["Tables"]
    assert t2["GenomicDimAssay"]["Rows"][0]["OligoId"] == "F1" and "Sequence" not in json.dumps(t2["GenomicDimAssay"])
    row = t2["GenomicAssayMismatchSummary"]["Rows"][0]
    assert row["NGenomes"] == 60 and row["NWithMismatch"] == 20 and row["NWith3PrimeMismatch"] == 10


# ---------------------------------------------------------------- planted truth
def test_turnaround_recovers_planted_delays(tmp_path):
    rows = _rows(120)
    r = export.export(_write(tmp_path, rows), tmp_path / "o")
    got = {(x["Period"], x["Stage"]): x for x in _env(r)["Tables"]["GenomicTurnaroundStages"]["Rows"] if not x["Suppressed"]}
    cs = [x for (p, st), x in got.items() if st == "collection_to_sequencing"]
    assert cs and all(x["MedianDays"] == 7.0 and x["P90Days"] == 7.0 for x in cs)
    oc = [x for (p, st), x in got.items() if st == "onset_to_collection"]
    assert oc and all(1.0 <= x["MedianDays"] <= 6.0 for x in oc)


def test_growth_rate_recovers_a_planted_trend(tmp_path):
    rnd = random.Random(5)
    rows = []
    b = 1.5                                                    # log-odds per year, planted
    for m in range(24):
        t = (m + 0.5) / 12
        p = 1 / (1 + pow(2.718281828, -(-1.0 + b * (t - 1))))
        for j in range(40):
            d = dt.date(2023 + m // 12, m % 12 + 1, 1 + j % 27)
            rows.append({"sample_id": f"G{m:02d}{j:02d}", "state": "Bauchi", "collection_date": d.isoformat(), "lineage": "III" if rnd.random() < p else "II", "genome_status": "PASS"})
    r = export.export(_write(tmp_path, rows), tmp_path / "o")
    g = {x["Label"]: x for x in _env(r)["Tables"]["GenomicGrowthRates"]["Rows"]}
    assert g["III"]["Lo95"] < b < g["III"]["Hi95"] and g["III"]["GrowthRatePerYear"] > 0 > g["II"]["GrowthRatePerYear"]
    assert g["III"]["MinN"] == 30 and g["III"]["NPeriods"] == 24


def test_growth_rates_are_refused_with_too_little_data(tmp_path):
    r = export.export(_write(tmp_path, _rows(60, months=3)), tmp_path / "o")
    assert "GenomicGrowthRates" not in _env(r)["Tables"] and any(s["table"] == "GenomicGrowthRates" for s in r["skipped"])


def test_outcome_table_is_descriptive_and_hides_the_unknown_share_when_unsafe(tmp_path):
    r = export.export(_write(tmp_path, _rows(200)), tmp_path / "o")
    rows = _env(r)["Tables"]["GenomicOutcomeByLineage"]["Rows"]
    assert {x["Outcome"] for x in rows} <= {"Died", "Survived", "Unknown", "Other"} and all("fatality" in (x["Caveat"] or "") for x in rows if x["Caveat"])
    ok = [x for x in rows if x["OutcomeUnknownShare"] is not None]
    assert ok and all(0 <= x["OutcomeUnknownShare"] <= 1 for x in ok)


def test_funnel_withholds_a_stage_that_would_expose_a_small_drop(tmp_path):
    rows = _rows(120)
    for x in rows[:2]:                                         # two samples were not sequenced in some months: a drop of 2 (< k) must not show
        x["genome_status"] = "NOT_SEQUENCED"
        x["sample_id"] = ""
    r = export.export(_write(tmp_path, rows), tmp_path / "o")
    by: dict = {}
    for x in _env(r)["Tables"]["GenomicSampleFunnel"]["Rows"]:
        by.setdefault(x["Period"], {})[x["Stage"]] = x
    for per, d in by.items():
        shown = [(s, d[s]["NSamples"]) for s in ("received", "sequenced", "genome_pass", "lineage_assigned") if s in d and d[s]["NSamples"] is not None]
        for (a, na), (b, nb) in zip(shown, shown[1:]):
            assert na - nb == 0 or na - nb >= 5, (per, a, b, na, nb)


def test_distances_are_binned_and_small_bins_withheld(fx_results, tmp_path):
    r = export.export(fx_results, tmp_path / "o")
    rows = _env(r)["Tables"]["GenomicSnpDistanceDistribution"]["Rows"]
    assert rows and {x["Scope"] for x in rows} <= {"within_place", "between_place", "all"}
    assert all(x["NPairs"] is None or x["NPairs"] == 0 or x["NPairs"] >= 5 for x in rows)


@pytest.fixture(scope="module")
def fx_results(tmp_path_factory):
    import dashrun
    return dashrun.make_results(tmp_path_factory.mktemp("davtfx2"))["results"]


# ---------------------------------------------------------------- reconciliation checks
def test_every_reconciliation_check_passes_on_a_real_style_run_and_one_can_fail(fx_results, tmp_path):
    r = export.export(fx_results, tmp_path / "o")
    chk = _env(r)["Tables"]["GenomicDataQualityChecks"]["Rows"]
    assert chk and all(x["Result"] in ("pass", "skipped") for x in chk), [x for x in chk if x["Result"] == "fail"]
    assert {"no-negative-counts", "no-small-cells", "dates-plausible", "places-in-dimension", "labels-in-dimension", "restricted-absent"} <= {x["CheckId"] for x in chk}
    from genosuv.dashboard import common as D
    from genosuv.davt import builders as B
    c = B.Ctx(D.Results(fx_results, k=5), 5)
    tables = B.build_public(c)
    tables["GenomicLineageByPeriod"][0]["NGenomes"] = -3                                          # a broken table is reported, not hidden
    bad = {x["CheckId"]: x["Result"] for x in X.quality_checks(c, tables)}
    assert bad["no-negative-counts"] == "fail"


# ---------------------------------------------------------------- data dictionary
def test_the_dictionary_files_are_generated_from_the_specs():
    d = dictionary.dictionary()
    assert json.loads((Path(C.SCHEMA_DIR).parent.parent / "data_dictionary.json").read_text(encoding="utf-8")) == d, "run: genosuv davt-dictionary --json genosuv/data/davt/data_dictionary.json"
    assert (DOCS / "davt_data_dictionary.md").read_text(encoding="utf-8") == dictionary.to_markdown(d), "run: genosuv davt-dictionary --markdown docs/davt_data_dictionary.md"
    assert {t["name"] for t in d["tables"]} == set(C.TABLES)
    for t in d["tables"]:
        assert t["grain"] and t["minimum_n_rule"] and t["key"] and all(c["description"] and c["null_semantics"] for c in t["columns"]), t["name"]
        for c in t["columns"]:
            if c["name"].startswith("N") and c["type"] == "integer":
                assert c["unit"], (t["name"], c["name"])


def test_dimensions_and_relationships_are_consistent():
    d = dictionary.dictionary()
    names = {t["name"] for t in d["tables"]}
    for r in d["relationships"]:
        assert r["to_table"] in names
        if not r["from_table"].startswith("("):
            assert r["from_column"] in C.TABLES[r["from_table"]].colnames and r["to_column"] in C.TABLES[r["to_table"]].colnames, r
    assert {t["name"] for t in d["tables"] if t["kind"] == "dimension"} == {"GenomicDimPlace", "GenomicDimDate", "GenomicDimLineage", "GenomicDimSegment", "GenomicDimLab", "GenomicDimAssay"}
    md = dictionary.to_markdown(d)
    assert "erDiagram" in md and "NULL = not applicable" in md and "Suppressed" in md and "Sunday-start" in md
    joins = " ".join(" ".join(v) for t in d["tables"] for v in t["sormas_join"].values())
    for f in ("EpidNumber", "CaseId", "FieldSampleNumber", "ResponsibleRegion", "ResponsibleDistrict", "DateOfOnset", "DateOfReport", "DateSampleCollected", "DateReceivedInTheLaboratory",
              "CaseOutcome", "CaseClassification", "Sex", "AgeGroup"):
        assert f in joins, f


def test_every_payload_carries_the_dictionary(fx_results, tmp_path):
    r = export.export(fx_results, tmp_path / "o")
    assert json.loads((Path(r["folder"]) / "DATA_DICTIONARY.json").read_text(encoding="utf-8")) == dictionary.dictionary()
    assert envelope.verify_archive(r["folder"]) == []


# ---------------------------------------------------------------- catalog depth
def test_the_catalog_is_deep_and_complete():
    cat = catalog.load()
    assert 100 <= len(cat["analytics"]) <= 140 and catalog.validate(cat) == []
    cols = {t: set(C.TABLES[t].colnames) for t in C.TABLES}
    for r in cat["analytics"]:
        for need in catalog.DEPTH_TEXT:
            assert r[need].strip(), (r["id"], need)
        for rc in r["required_columns"]:
            t, _, c = rc.partition(".")
            assert c in cols[t], rc
        assert set(r["required_tables"]) == set(r["davt_tables"])
        if r["status"] == "future_support":
            assert "PLACEHOLDERS" in r["future_support_needs"] and r["tier"] != "internal" or r["status"] == "future_support"
    dom = {r["domain"] for r in cat["analytics"]}
    assert {"Timeliness", "Seasonality", "Transmission", "Laboratory network", "Sequencing quality", "Lineage and diversity", "Equity", "Epidemic dynamics"} <= dom
    ids = {r["id"] for r in cat["analytics"]}
    for must in ("cov-representativeness", "time-onset-to-sample", "time-sample-to-result", "time-notification-delay", "season-incidence-overlay", "desc-sequenced-vs-unsequenced",
                 "rt-nowcast-incidence", "ews-weekly-rules", "assay-gpc-l-discordance", "lab-concordance-pcr-seq", "equity-vaccination", "tx-network", "contact-linked-share", "dq-reconciliation"):
        assert must in ids, must


def test_the_catalog_table_carries_the_depth(fx_results, tmp_path):
    r = export.export(fx_results, tmp_path / "o")
    rows = _env(r)["Tables"]["GenomicCatalog"]["Rows"]
    one = next(x for x in rows if x["AnalyticId"] == "tx-concordance")
    assert one["Status"] == "future_support" and "ContactClassification" in one["FutureSupportNeeds"] and one["Question"] and one["MinimumN"] and one["OwnerRole"]
    assert envelope.validate_envelope(_env(r)) == []


def test_sormas_dependent_analytics_name_their_fields_and_none_is_marked_available_by_mistake():
    cat = catalog.load()
    for r in cat["analytics"]:
        if r["status"] == "needs_sormas":
            assert r["sormas_fields"] or r["needs"], r["id"]
        if r["status"] == "available":
            assert r["required_tables"] or r["genosuv_sources"], r["id"]
            assert not r["sormas_fields"] or r["id"] in ("own-lineage-place", "spread-cases-lineage"), (r["id"], r["sormas_fields"])
    assert not [r["id"] for r in cat["analytics"] if r["status"] == "available" and "CaseId" in (r.get("sormas_fields") or [])]
