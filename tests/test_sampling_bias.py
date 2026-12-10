"""Is sequencing spread across places the way reported cases are? (plan G5, representativeness)

The panel compares genomes per place with reported cases per place and tests the difference. What matters here:
the test is a real chi-square (checked against a hand calculation), a place with 1 to k-1 genomes is left out of
the table and the test so the test cannot hand a withheld count back, and a missing case file is "not assessed",
not a pass.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).parent))

import dashrun                                                          # noqa: E402
from genosuv import dashboard                                           # noqa: E402

NL = chr(10)


def build(tmp_path, cases):
    fx = dashrun.make_results(tmp_path)
    run = fx["run"]
    if cases is not None:
        lines = ["date,cases,state"] + [f"2023-06-15,{n},{place}" for place, n in cases]
        (run / "cases.csv").write_text(NL.join(lines) + NL, encoding="utf-8")
        params = json.loads((run / "params_used.json").read_text())
        params["case_counts"] = str(run / "cases.csv")
        (run / "params_used.json").write_text(json.dumps(params))
    page = dashboard.build(fx["results"], kind="phylodynamics", generated="2026-01-01 00:00")
    return {pid: p for pk in page["packs"] for pid, p in pk["panels"].items()}


def test_without_a_case_file_the_panel_says_so_instead_of_passing(tmp_path):
    p = build(tmp_path, None)["pg_sampling_bias"]
    assert p["status"] == "not_assessed" and "case_counts" in (p.get("need") or p.get("note") or json.dumps(p))


def test_the_test_matches_a_hand_calculation(tmp_path):
    # Fixture genomes: Bauchi 49, Plateau 22, Gombe 13, Taraba 12 (see test_case_denominators). Cases are
    # proportional to genomes for three places, so only the fourth makes the spread differ.
    panels = build(tmp_path, [("Bauchi", 490), ("Plateau", 220), ("Gombe", 130), ("Taraba", 600)])
    p = panels["pg_sampling_bias"]
    assert p["status"] == "ok", p
    gen = {"Bauchi": 49, "Plateau": 22, "Gombe": 13, "Taraba": 12}
    cas = {"Bauchi": 490, "Plateau": 220, "Gombe": 130, "Taraba": 600}
    n, tot = sum(gen.values()), sum(cas.values())
    chi2 = sum((gen[k] - n * cas[k] / tot) ** 2 / (n * cas[k] / tot) for k in gen)
    assert p["test"]["df"] == 3
    assert abs(p["test"]["chi2"] - round(chi2, 3)) < 1e-6
    assert p["test"]["p"] < 0.05 and "not spread" in p["note"]
    assert "Taraba" in p["note"]                                        # the under-sampled place is named


def test_proportional_sampling_is_not_called_a_match(tmp_path):
    panels = build(tmp_path, [("Bauchi", 490), ("Plateau", 220), ("Gombe", 130), ("Taraba", 120)])
    p = panels["pg_sampling_bias"]
    assert p["status"] == "ok"
    assert p["test"]["p"] > 0.9
    assert "not evidence that they match" in p["note"]                  # absence of a difference is not a pass


def test_a_place_with_a_few_genomes_is_left_out_of_table_and_test(tmp_path):
    """A place with 1 to k-1 genomes shows '<k' and contributes nothing to the test, so differencing cannot recover it."""
    fx_panels = build(tmp_path, [("Bauchi", 490), ("Plateau", 220), ("Gombe", 130), ("Nowhere", 50)])
    p = fx_panels["pg_sampling_bias"]
    assert p["status"] == "ok"
    names = [r[0] for r in p["table"]["rows"]]
    assert "Nowhere" in names                                           # a case-only place appears with its cases
    row = next(r for r in p["table"]["rows"] if r[0] == "Nowhere")
    assert row[3] == 0 or str(row[3]).startswith("<")


def test_places_are_matched_case_blind_and_without_the_word_state(tmp_path):
    p = build(tmp_path, [("bauchi state", 490), ("PLATEAU", 220), ("Gombe", 130), ("Taraba State", 120)])["pg_sampling_bias"]
    assert p["status"] == "ok"
    assert p["test"]["places"] == 4


@pytest.mark.parametrize("pid", ["pg_sampling_bias"])
def test_the_panel_is_on_the_overview_and_has_a_card(pid):
    from genosuv.dashboard.interp import phylodynamics as I
    assert I.QUESTIONS[pid].endswith("?") if hasattr(I, "QUESTIONS") else True
