"""Does the language-model ranking know anything about this protein, and does it stay in its place?

A protein language model will produce a number for every substitution in any protein you give it, whether
or not it understands that protein. So the test that matters is not "are the numbers there" but "do the
positions the catalogue already calls drug-associated score above the rest" - and the model is asked to
fail that test as well as pass it. A ranking nobody has shown to be informative is withheld, because a list
of numbers on a page gets acted on.

The rest of the suite holds the boundaries that make a score safe to ship:

* a table without provenance is unusable whatever its numbers say, because an unreproducible number has no
  place in a catalogue;
* a score is never promoted into a marker, and the module has no path that writes one;
* a variant with no score is kept and marked, not dropped, because a gap in the table is not evidence that
  a variant is unremarkable.
"""
from __future__ import annotations

import random

import pytest

from genosuv import variantscore as VS

PROVENANCE = {"model": "esm2_t33_650M_UR50D", "model_version": "esm2_t33_650M_UR50D",
              "computed": "2026-11-19", "licence": "MIT (Meta AI)"}
MARKER_POSITIONS = [10, 20, 30, 40, 50, 60]


def table(informative=True, seed=1, length=60, target="GPC"):
    """Scores for every substitution in a short protein, with the marker positions planted high or not."""
    rng = random.Random(seed)
    rows = []
    for pos in range(1, length + 1):
        high = informative and pos in MARKER_POSITIONS
        for alt in "ACDEFG":
            rows.append({"target_id": target, "position": pos, "wildtype": "M", "alt": alt,
                         "score": rng.gauss(4.0 if high else 0.0, 1.0)})
    return rows


def markers(target="GPC"):
    return [{"target_id": target, "position": p, "evidence": "clinical"} for p in MARKER_POSITIONS]


def as_text_rows(rows, provenance=PROVENANCE):
    return [dict({k: str(v) for k, v in r.items()}, **provenance) for r in rows]


# ---------------------------------------------------------------- does it know anything
def test_a_ranking_that_finds_the_known_positions_is_reported():
    got = VS.separation(table(informative=True), markers(), replicates=199)
    assert got["status"] == "ok"
    assert got["auc"] > 0.9, got
    assert got["p"] <= 0.05
    assert got["informative"] is True
    assert "carries information on this protein" in got["reading"]


def test_a_ranking_that_does_not_find_them_is_said_to_know_nothing():
    """The result this exists to produce honestly."""
    got = VS.separation(table(informative=False, seed=5), markers(), replicates=199)
    assert got["status"] == "ok"
    assert got["informative"] is False, got
    assert "has not been shown to know anything here" in got["reading"]


def test_an_uninformative_ranking_is_withheld_rather_than_shown_with_a_caveat():
    got = VS.run({"scores": table(informative=False, seed=5), "markers": markers(),
                  "provenance": PROVENANCE,
                  "observed": [{"target_id": "GPC", "position": 12, "alt": "A"}]},
                 {"replicates": 199})
    assert got["status"] == "insufficient"
    assert "ranked" not in got
    assert "not been shown to know anything" in got["need"]


def test_the_area_under_the_curve_is_the_probability_a_known_position_outscores_another():
    assert VS._auc([2.0, 3.0], [0.0, 1.0]) == pytest.approx(1.0)
    assert VS._auc([0.0, 1.0], [2.0, 3.0]) == pytest.approx(0.0)
    assert VS._auc([1.0, 1.0], [1.0, 1.0]) == pytest.approx(0.5)   # ties count as half
    assert VS._auc([], [1.0]) is None


# ---------------------------------------------------------------- provenance
def test_a_table_without_provenance_is_unusable_whatever_its_numbers_say():
    rows, problems = VS.validate(as_text_rows(table(), provenance={"model": "esm2"}))
    assert rows == []
    assert problems[0]["code"] == "provenance_missing"
    assert "model_version" in problems[0]["message"] and "cannot be reproduced" in problems[0]["message"]


def test_a_table_with_provenance_passes_and_keeps_its_numbers():
    rows, problems = VS.validate(as_text_rows(table()))
    assert not problems
    assert len(rows) == 60 * 6
    assert isinstance(rows[0]["score"], float)


def test_a_bad_row_is_named_by_line_rather_than_dropped_silently():
    raw = as_text_rows(table(length=3))
    raw[0]["position"] = "x"
    raw[1]["alt"] = "Z"
    raw[2]["score"] = "not a number"
    rows, problems = VS.validate(raw)
    codes = {p["code"] for p in problems}
    assert codes == {"position_invalid", "residue_invalid", "score_invalid"}
    assert all(p["line"] >= 2 for p in problems)
    assert len(rows) == 3 * 6 - 3


def test_the_same_substitution_twice_is_a_problem_not_two_rows():
    raw = as_text_rows(table(length=2))
    raw.append(dict(raw[0]))
    rows, problems = VS.validate(raw)
    assert any(p["code"] == "duplicate" for p in problems)
    assert len(rows) == 2 * 6


def test_an_infinite_score_is_rejected():
    raw = as_text_rows(table(length=2))
    raw[0]["score"] = "inf"
    rows, problems = VS.validate(raw)
    assert any(p["code"] == "score_invalid" for p in problems)


# ---------------------------------------------------------------- the ranking
def test_a_variant_with_no_score_is_kept_and_marked_rather_than_dropped():
    scored = VS.attach(table(), [{"target_id": "GPC", "position": 10, "alt": "A"},
                                 {"target_id": "GPC", "position": 999, "alt": "A"}])
    assert len(scored) == 2
    assert scored[0]["scored"] is True
    assert scored[1]["scored"] is False and scored[1]["score"] is None


def test_the_ranking_is_worst_first_and_says_which_the_catalogue_already_names():
    rows = table(informative=True)
    observed = [{"target_id": "GPC", "position": p, "alt": "A"} for p in (10, 11, 20, 21)]
    ranked = VS.rank(VS.attach(rows, observed), markers(), limit=10)
    assert [r["score"] for r in ranked] == sorted((r["score"] for r in ranked), reverse=True)
    known = {r["position"] for r in ranked if r["already_known"]}
    assert known == {10, 20}                                       # named, not filtered out


def test_a_run_that_passes_the_check_ranks_what_was_observed():
    observed = [{"target_id": "GPC", "position": p, "alt": "A"} for p in (10, 15, 20, 25, 999)]
    got = VS.run({"scores": table(informative=True), "markers": markers(), "provenance": PROVENANCE,
                  "observed": observed}, {"replicates": 199, "limit": 3})
    assert got["status"] == "ok"
    assert len(got["ranked"]) == 3
    assert got["observed"] == 5 and got["unscored"] == 1
    assert got["exploratory"] is True
    assert got["provenance"]["model"] == "esm2_t33_650M_UR50D"


# ---------------------------------------------------------------- gates
def test_too_few_scored_substitutions_is_refused():
    got = VS.separation(table(length=5), markers(), replicates=19)
    assert got["status"] == "insufficient"
    assert "too few to measure" in got["need"]


def test_too_few_known_positions_to_check_against_is_refused():
    got = VS.separation(table(), markers()[:2], replicates=19)
    assert got["status"] == "insufficient"
    assert "at least 5 are needed" in got["need"] or "needed" in got["need"]


def test_a_run_with_no_table_says_what_it_needed():
    got = VS.run({"markers": markers()}, {})
    assert got["status"] == "insufficient"
    assert "table of scored substitutions" in got["need"]


# ---------------------------------------------------------------- what ships
def test_a_ranked_row_carries_no_field_that_would_read_as_evidence():
    """A score is never promoted into a catalogue row: the ranking has a number and a flag, nothing more."""
    observed = [{"target_id": "GPC", "position": p, "alt": "A"} for p in (10, 15, 20)]
    got = VS.run({"scores": table(informative=True), "markers": markers(), "provenance": PROVENANCE,
                  "observed": observed}, {"replicates": 99})
    for row in got["ranked"]:
        assert set(row) <= {"target_id", "position", "alt", "score", "scored", "already_known"}
        for forbidden in ("evidence", "effect", "drug", "resistance", "phenotype", "status"):
            assert forbidden not in row


def test_the_known_marker_rows_are_never_altered_by_scoring_them():
    given = markers()
    before = [dict(m) for m in given]
    VS.run({"scores": table(informative=True), "markers": given, "provenance": PROVENANCE,
            "observed": [{"target_id": "GPC", "position": 10, "alt": "A"}]}, {"replicates": 99})
    assert given == before


def test_a_pathogen_with_no_table_says_so_without_implying_anything(tmp_path):
    got = VS.load("lassa", base=tmp_path)
    assert got["rows"] == []
    assert "is not a statement that its variants are unremarkable" in got["empty_reason"]
    assert "tools/esm_precompute.py" in got["empty_reason"]


def test_a_shipped_table_is_read_with_its_provenance_and_note(tmp_path):
    d = tmp_path / "lassa"
    d.mkdir()
    rows = as_text_rows(table(length=3))
    header = "\t".join(list(VS.COLUMNS) + list(VS.PROVENANCE))
    lines = [header] + ["\t".join(str(r[c]) for c in list(VS.COLUMNS) + list(VS.PROVENANCE)) for r in rows]
    (d / "variant_scores.tsv").write_text("\n".join(lines) + "\n", encoding="utf-8")
    (d / "SCORES.md").write_text("# Variant scores for lassa\n", encoding="utf-8")
    got = VS.load("lassa", base=tmp_path)
    assert len(got["rows"]) == 3 * 6
    assert got["provenance"]["model"] == "esm2_t33_650M_UR50D"
    assert "Variant scores" in got["note"]
    assert got["empty_reason"] == ""


def test_a_shipped_table_without_provenance_is_reported_as_unusable(tmp_path):
    d = tmp_path / "lassa"
    d.mkdir()
    (d / "variant_scores.tsv").write_text("target_id\tposition\twildtype\talt\tscore\nGPC\t1\tM\tA\t1.0\n",
                                          encoding="utf-8")
    got = VS.load("lassa", base=tmp_path)
    assert got["rows"] == []
    assert "no row in it passed validation" in got["empty_reason"]
    assert got["problems"][0]["code"] == "provenance_missing"


# ---------------------------------------------------------------- through the dashboard
def _plant_table(base, pathogen, target, positions, length=140):
    d = base / pathogen
    d.mkdir(parents=True, exist_ok=True)
    rng = random.Random(2)
    header = list(VS.COLUMNS) + list(VS.PROVENANCE)
    lines = ["\t".join(header)]
    for pos in range(1, length + 1):
        for alt in "ACDEFG":
            score = rng.gauss(4.0 if pos in positions else 0.0, 1.0)
            lines.append("\t".join([target, str(pos), "M", alt, f"{score:.4f}"]
                                   + [PROVENANCE[k] for k in VS.PROVENANCE]))
    (d / "variant_scores.tsv").write_text("\n".join(lines) + "\n", encoding="utf-8")
    (d / "SCORES.md").write_text("# planted\n", encoding="utf-8")
    return d


def test_a_catalogue_too_small_to_check_the_ranking_against_withholds_it(tmp_path, monkeypatch):
    """End to end: the model reaches the panel, and the panel still refuses to print an unchecked order.

    The fixture's catalogue names two positions. Two is not enough to tell whether the ranking knows
    anything, so the whole stack has to withhold rather than show twenty-five numbers under a caveat.
    """
    import sys
    sys.path.insert(0, "tests")
    import amrrun                                                   # noqa: E402

    from genosuv import dashboard                                   # noqa: E402

    _plant_table(tmp_path, "lassa", "SYNPOL", {40, 80})
    monkeypatch.setattr(VS, "DATA", tmp_path)
    fx = amrrun.make_amr_run(tmp_path / "run")
    page = dashboard.build(fx["results"], kind="amr", generated="2026-01-01 00:00")
    panels = {pid: p for pk in page["packs"] for pid, p in pk["panels"].items()}
    panel = panels["amr_variant_rank"]
    assert panel["status"] == "insufficient", panel
    assert "ranked" not in panel
    assert "at least 5 are needed" in (panel.get("need") or "") or "needed" in (panel.get("need") or "")
