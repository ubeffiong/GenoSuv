"""Reported cases as a denominator: the one number sequencing cannot supply about itself.

The sample table counts genomes. It never counts cases, so "how much of this outbreak did we look at?" can
only be answered against a count that came from somewhere else — the `case_counts` file. This file checks the
reader that loads it and the two panels that divide by it:

* the reader says what it found and what it could not use, rather than silently dropping rows;
* a share is only shown where the genome count is shown, because a share beside a visible case count hands
  back a withheld genome count exactly;
* a place with no matching case row is named, not counted as zero — a missing denominator is not a zero one.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).parent))

import dashrun                                                          # noqa: E402
from genosuv import dashboard                                           # noqa: E402
from genosuv.dashboard import common as C                               # noqa: E402

TAB, NL = chr(9), chr(10)


class FakeResults:
    """Just enough of Results for the reader: the setting, and the two folders it resolves a relative path in."""

    def __init__(self, params, run=None, res=None):
        self.params, self.run, self.res = params, run, res


def write(path: Path, text: str) -> Path:
    path.write_text(text, encoding="utf-8")
    return path


# ---------------------------------------------------------------- the reader
def test_the_reader_says_why_it_has_nothing_rather_than_returning_an_empty_count(tmp_path):
    none = C.case_counts(FakeResults({}))
    assert none["found"] is False and "case_counts" in none["problem"]
    missing = C.case_counts(FakeResults({"case_counts": str(tmp_path / "nope.csv")}))
    assert missing["found"] is False and "not found" in missing["problem"]
    wrong = write(tmp_path / "wrong.csv", "district,total" + NL + "Bauchi,5" + NL)
    bad = C.case_counts(FakeResults({"case_counts": str(wrong)}))
    assert bad["found"] is True and bad["by_period"] == {} and "needs a date column" in bad["problem"]


def test_the_reader_takes_either_delimiter_and_the_usual_column_names(tmp_path):
    tsv = write(tmp_path / "c.tsv", TAB.join(["week", "confirmed", "region"]) + NL
                + TAB.join(["2024-01-10", "12", "Bauchi"]) + NL
                + TAB.join(["2024-01-24", "8", "Bauchi"]) + NL
                + TAB.join(["2024-02-02", "5", "Gombe"]) + NL)
    got = C.case_counts(FakeResults({"case_counts": str(tsv)}))
    assert got["by_period"] == {"2024-01": 20, "2024-02": 5}            # the two January weeks add up
    assert got["has_place"] and got["by_place"]["Bauchi"] == {"2024-01": 20}
    assert got["total"] == 25 and got["unusable"] == 0


def test_a_row_the_reader_cannot_use_is_counted_and_reported_not_dropped_silently(tmp_path):
    f = write(tmp_path / "c.csv", "date,cases" + NL + "2024-01-10,12" + NL + "not a date,4" + NL
              + "2024-02-01,,"[:-1] + NL + "2024-03-01,-3" + NL + '2024-04-01,"1,200"' + NL)
    got = C.case_counts(FakeResults({"case_counts": str(f)}))
    assert got["by_period"] == {"2024-01": 12, "2024-04": 1200}         # a thousands separator is still a number
    assert got["unusable"] == 3 and "3 row(s)" in got["problem"]
    assert got["total"] == 1212


def test_a_relative_path_is_looked_for_beside_the_run_and_the_results(tmp_path):
    run, res = tmp_path / "run", tmp_path / "run" / "results"
    res.mkdir(parents=True)
    write(res / "cases.csv", "date,cases" + NL + "2024-01-01,7" + NL)
    got = C.case_counts(FakeResults({"case_counts": "cases.csv"}, run=run, res=res))
    assert got["found"] and got["by_period"] == {"2024-01": 7}


# ---------------------------------------------------------------- the panels that divide by it
@pytest.fixture(scope="module")
def built(tmp_path_factory):
    """The lineage pack built against a case file that names places, so both denominators are exercised."""
    tmp = tmp_path_factory.mktemp("cases")
    fx = dashrun.make_results(tmp)
    run = fx["run"]
    # Bauchi, Plateau and Gombe carry genomes in the fixture (49, 22, 13); Taraba has 12. "Yobe" is in the
    # case file and in no genome, and the genomes' Taraba is spelled differently here on purpose.
    lines = ["date,cases,state"]
    for m in range(12):
        month = f"2023-{m + 1:02d}-15"
        for place, n in (("Bauchi", 60), ("Plateau", 90), ("Gombe", 25), ("  taraba ", 10), ("Yobe", 40)):
            lines.append(f"{month},{n},{place}")
    (run / "cases.csv").write_text(NL.join(lines) + NL, encoding="utf-8")
    params = json.loads((run / "params_used.json").read_text())
    params["case_counts"] = str(run / "cases.csv")
    (run / "params_used.json").write_text(json.dumps(params))
    page = dashboard.build(fx["results"], kind="lineage", generated="2026-01-01 00:00")
    panels = {pid: p for pk in page["packs"] for pid, p in pk["panels"].items()}
    return panels, C.Results(fx["results"])


def test_the_period_panel_withholds_the_share_wherever_it_withholds_the_count(built):
    panels, R = built
    p = panels["cases_vs_seq"]
    assert p["status"] == "ok"
    for row in p["rows"]:
        if row["seq"] is None:
            assert row["frac"] is None and row["lo"] is None, "a withheld count must not come back as a share"
        else:
            assert row["seq"] >= R.k
            if row["cases"]:
                assert row["lo"] <= row["frac"] <= row["hi"]
    assert p["coverage"]["genomes"] and p["coverage"]["cases"]
    assert 0 < p["coverage"]["share"] <= 1


def test_the_place_panel_matches_names_loosely_and_names_what_it_could_not_match(built):
    panels, R = built
    p = panels["cases_by_place"]
    assert p["status"] == "ok", p.get("need")
    cols = {c: i for i, c in enumerate(p["table"]["columns"])}
    shown = {row[cols["Place"]]: row for row in p["table"]["rows"]}
    assert "Bauchi" in shown and "Plateau" in shown
    assert "Yobe" not in shown                                          # cases there, no genomes: not a row
    assert "Unknown" not in shown                                       # a sample with no place has no denominator
    # The genomes' "Taraba" and the file's "  taraba " are the same place.
    assert shown["Taraba"][cols["Reported cases"]] == 120
    frac = lambda place: shown[place][cols["Share sequenced"]]
    for row in p["table"]["rows"]:
        assert row[cols["Genomes"]] >= R.k and row[cols["Reported cases"]] > 0
        assert row[cols["Low"]] <= row[cols["Share sequenced"]] <= row[cols["High"]]
    assert {r["label"] for r in p["rows"]} == set(shown)                # the chart draws exactly these places
    # Plateau has fewer genomes than Bauchi over a larger case count, so it must rank lower.
    assert frac("Plateau") < frac("Bauchi")
    assert "coverage" in p["note"] or "denominator" in p["note"]


def test_the_place_panel_says_what_it_needs_when_the_file_has_no_place_column(tmp_path):
    fx = dashrun.make_results(tmp_path)                                 # the stock fixture's file is date,cases
    page = dashboard.build(fx["results"], kind="lineage", generated="2026-01-01 00:00")
    panels = {pid: p for pk in page["packs"] for pid, p in pk["panels"].items()}
    p = panels["cases_by_place"]
    assert p["status"] == "not_assessed"
    assert "place column" in p["need"]
    assert panels["cases_vs_seq"]["status"] == "ok"                     # the period denominator still works


def test_one_wilson_interval_for_the_whole_dashboard():
    """Four packs kept their own copy. They now call one function, and it behaves at both ends."""
    from genosuv.dashboard import alignment, amr, cohort, operations
    for mod in (alignment, amr, cohort, operations):
        assert mod._wilson(3, 10) == C.wilson(3, 10)
    assert C.wilson(0, 0) == (None, None)
    lo, hi = C.wilson(0, 20)
    assert lo == 0.0 and 0 < hi < 1                                     # zero of twenty is not "zero, certainly"
    lo, hi = C.wilson(20, 20)
    assert hi == 1.0 and 0 < lo < 1
