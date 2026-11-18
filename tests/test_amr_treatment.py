"""Before and after treatment: the one comparison this page may make, and only when the data support it.

The treatment question is the one most likely to be answered by wishful thinking. A sequence cannot say that a
drug selected anything; the most it can support is that, among patients sampled on both sides of the start of
treatment, the residue changed more often one way than the other. That needs three things the sample table
usually lacks: a patient identifier, a timing field, and enough patients with both samples.

So the panel has two honest states and one real one, and this file holds it to all three:

* **blocked** when the fields are missing, naming them;
* **insufficient** when the fields exist but the pairs do not, saying how many were found;
* **ok** with an exact McNemar on the discordant pairs, Holm-adjusted across markers, and wording that says a
  change after treatment began is a change in time.
"""
from __future__ import annotations

import shutil
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).parent))

import amrrun as F                                                      # noqa: E402
from genosuv import dashboard, metadata                                 # noqa: E402
from genosuv.stats import mcnemar_exact                                 # noqa: E402

TAB, NL = chr(9), chr(10)


def build(res: Path):
    page = dashboard.build(res, kind="amr", generated="2026-01-01 00:00")
    return {pid: p for pk in page["packs"] for pid, p in pk["panels"].items()}


@pytest.fixture(scope="module")
def run(tmp_path_factory):
    return F.make_amr_run(tmp_path_factory.mktemp("amrtx"))


def rewrite_table(res: Path, rows: list, extra_cols: list) -> None:
    path = Path(res) / "11_summary" / "sample_table.tsv"
    cols = [c for c in rows[0] if c not in extra_cols] + extra_cols
    lines = [TAB.join(cols)]
    for r in rows:
        lines.append(TAB.join(str(r.get(c, "") or "") for c in cols))
    path.write_text(NL.join(lines) + NL, encoding="utf-8")


def plant_pairs(run, tmp_path, name, n_pairs=12, gained=7, lost=1):
    """Give `n_pairs` patients a before and an after sample, planting a known direction of change.

    The planted truth is in the screen's own site table: the 'after' sample of a gaining patient is given the
    marker-carrying state, and its 'before' sample the reference state.
    """
    res = tmp_path / name
    shutil.copytree(run["results"], res)
    rows = metadata.read_tsv(res / "11_summary" / "sample_table.tsv")
    sites = metadata.read_tsv(res / "30_amr" / "amr_sites.tsv")
    by_sample = {}
    for r in sites:
        by_sample.setdefault(r["sample"], []).append(r)
    usable = [r for r in rows if r["sample_id"] in by_sample]
    assert len(usable) >= 2 * n_pairs, "the fixture should hold enough screened samples to pair"

    for i in range(n_pairs):
        before, after = usable[2 * i], usable[2 * i + 1]
        for r, when in ((before, "pre"), (after, "post")):
            r["patient_id"] = f"P{i:03d}"
            r["timepoint"] = when
            r["ribavirin"] = "yes"          # exposure recorded: the panel needs two of its three field groups
        want_before, want_after = "reference", "reference"
        if i < gained:
            want_after = "marker_alt"
        elif i < gained + lost:
            want_before = "marker_alt"
        for r, want in ((before, want_before), (after, want_after)):
            for site in by_sample[r["sample_id"]]:
                if site["marker_id"] == F.MARKER_ID:
                    site["state"] = want
                    site["reason"] = ""
    rewrite_table(res, rows, ["patient_id", "timepoint", "ribavirin"])
    cols = list(sites[0].keys())
    (res / "30_amr" / "amr_sites.tsv").write_text(
        TAB.join(cols) + NL + NL.join(TAB.join(str(r.get(c, "") or "") for c in cols) for r in sites) + NL,
        encoding="utf-8")
    return res


# ---------------------------------------------------------------- the test itself
def test_the_exact_test_matches_the_textbook():
    assert mcnemar_exact(0, 0)["p"] == 1.0
    assert mcnemar_exact(5, 5)["p"] == 1.0                              # symmetric change is no evidence
    got = mcnemar_exact(1, 9)
    assert got["p"] == pytest.approx(22 / 1024, abs=1e-9)               # 2 * P(X <= 1), n = 10, p = 0.5
    assert got["discordant"] == 10
    # Concordant pairs carry no information, so adding them cannot change the p-value.
    assert mcnemar_exact(1, 9)["p"] == got["p"]
    assert mcnemar_exact(0, 6)["p"] == pytest.approx(2 / 64, abs=1e-9)
    assert mcnemar_exact(0, 0)["odds_ratio"] is None


def test_without_the_fields_the_panel_names_them(run):
    panel = build(run["results"])["amr_treatment"]
    assert panel["status"] == "not_assessed"
    assert "treatment" in panel["need"] and "timepoint" in panel["need"]


def test_with_timing_but_no_patient_identifier_nothing_is_paired(run, tmp_path):
    res = tmp_path / "nokey"
    shutil.copytree(run["results"], res)
    rows = metadata.read_tsv(res / "11_summary" / "sample_table.tsv")
    for i, r in enumerate(rows):
        r["timepoint"] = "pre" if i % 2 else "post"
        r["ribavirin"] = "yes"
    rewrite_table(res, rows, ["timepoint", "ribavirin"])
    panel = build(res)["amr_treatment"]
    assert panel["status"] == "insufficient"
    assert "no patient identifier" in panel["need"]                     # never guessed from the sample id


def test_paired_patients_give_an_exact_test_in_the_planted_direction(run, tmp_path):
    res = plant_pairs(run, tmp_path, "paired", n_pairs=12, gained=7, lost=0)
    panel = build(res)["amr_treatment"]
    assert panel["status"] == "ok", panel.get("need")
    assert panel["pairs"] == 12
    cols = {c: i for i, c in enumerate(panel["table"]["columns"])}
    row = next(r for r in panel["table"]["rows"] if r[cols["Marker"]] == F.MARKER_ID)
    assert row[cols["Gained after"]] == 7 and row[cols["Lost after"]] == 0
    assert row[cols["Pairs that changed"]] == 7
    assert row[cols["p (exact McNemar)"]] == pytest.approx(mcnemar_exact(0, 7)["p"], abs=1e-4)  # the table rounds to 4 places
    assert row[cols["Holm-adjusted p"]] >= row[cols["p (exact McNemar)"]]
    assert "change in time, not a change caused by the drug" in panel["note"]
    assert "randomised" in panel["note"]


def test_a_change_counted_only_where_the_residue_was_read_on_both_sides(run, tmp_path):
    """An unreadable residue is not 'unchanged': the pair is dropped from that marker, not counted as stable."""
    res = plant_pairs(run, tmp_path, "unread", n_pairs=12, gained=7, lost=0)
    sites = metadata.read_tsv(res / "30_amr" / "amr_sites.tsv")
    rows = metadata.read_tsv(res / "11_summary" / "sample_table.tsv")
    first = sorted({r["patient_id"] for r in rows if r.get("patient_id")})[0]
    blinded = {r["sample_id"] for r in rows if r.get("patient_id") == first}
    for r in sites:
        if r["sample"] in blinded and r["marker_id"] == F.MARKER_ID:
            r["state"], r["reason"] = "uncallable", "not_covered"
    cols = list(sites[0].keys())
    (res / "30_amr" / "amr_sites.tsv").write_text(
        TAB.join(cols) + NL + NL.join(TAB.join(str(r.get(c, "") or "") for c in cols) for r in sites) + NL, encoding="utf-8")
    panel = build(res)["amr_treatment"]
    assert panel["status"] == "ok", panel.get("need")
    tcols = {c: i for i, c in enumerate(panel["table"]["columns"])}
    row = next(r for r in panel["table"]["rows"] if r[tcols["Marker"]] == F.MARKER_ID)
    assert row[tcols["Paired patients"]] == 11                          # the blinded pair is dropped, not counted
    assert row[tcols["Gained after"]] == 6


def test_too_few_pairs_says_how_many_it_found(run, tmp_path):
    res = plant_pairs(run, tmp_path, "few", n_pairs=3, gained=2, lost=0)
    panel = build(res)["amr_treatment"]
    assert panel["status"] == "insufficient"
    assert "has 3" in panel["need"]
    assert "paired samples from the same patient" in panel["need"]

def test_a_direction_below_k_withholds_the_whole_row(run, tmp_path):
    """The total minus one direction gives the other, and the exact p inverts to both: all or nothing."""
    res = plant_pairs(run, tmp_path, "leak", n_pairs=12, gained=7, lost=1)
    panel = build(res)["amr_treatment"]
    assert panel["status"] == "ok", panel.get("need")
    cols = {c: i for i, c in enumerate(panel["table"]["columns"])}
    row = next(r for r in panel["table"]["rows"] if r[cols["Marker"]] == F.MARKER_ID)
    for col in ("Gained after", "Lost after", "Pairs that changed"):
        assert str(row[cols[col]]).startswith("<"), (col, row[cols[col]])
    assert row[cols["p (exact McNemar)"]] == ""                         # the p-value would give the counts back
    assert row[cols["Holm-adjusted p"]] == ""
    assert "withheld whole" in panel["note"]
