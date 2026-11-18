"""Crossing the screen's own readings with the independent evidence map.

The AMR screen decides whether a residue could be read from the codon it finds in the target gene. The
per-position evidence map decides, per nucleotide and against the whole-genome reference, how much of the
genome could be read at all. They are computed from different things, which is what makes crossing them worth
doing: a genome the map says is mostly unread, yet which the screen reports readable at every marker, is a
sign that the target alignment found a gene where there was not much sequence to find one in.

What is checked here: the panel asks for the map rather than inventing a denominator, the weighting is by
sequence length rather than an average of segment shares, the suspicious cell is named in words, and every
count obeys the small-cell rule including the row totals.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).parent))

import amrrun as F                                                      # noqa: E402
from genosuv import dashboard, metadata                                 # noqa: E402

TAB, NL = chr(9), chr(10)
COLS = ["sample", "segment", "length", "called", "called_share"]


def plant_posmap(res: Path, shares: dict, length: int = 1000, segments=("S",)) -> None:
    """Write a posmap summary giving each named sample that share of the reference as read."""
    d = Path(res) / "31_posmap"
    d.mkdir(parents=True, exist_ok=True)
    rows = []
    for sample, share in shares.items():
        for seg in segments:
            called = int(round(share * length))
            rows.append(TAB.join([sample, seg, str(length), str(called), f"{share:.4f}"]))
    (d / "posmap_summary.tsv").write_text(TAB.join(COLS) + NL + NL.join(rows) + NL, encoding="utf-8")


def build(res: Path):
    page = dashboard.build(res, kind="amr", generated="2026-01-01 00:00")
    return {pid: p for pk in page["packs"] for pid, p in pk["panels"].items()}


@pytest.fixture(scope="module")
def run(tmp_path_factory):
    return F.make_amr_run(tmp_path_factory.mktemp("amrev"))


@pytest.fixture(scope="module")
def samples(run):
    rows = metadata.read_tsv(Path(run["results"]) / "30_amr" / "amr_sites.tsv")
    readable = {}
    for r in rows:
        s = r["sample"]
        readable.setdefault(s, [0, 0])
        readable[s][1] += 1
        if r["state"] in ("reference", "variant", "marker_alt", "other_variant", "deletion"):
            readable[s][0] += 1
    return readable


def copy(run, tmp_path, name):
    import shutil
    res = tmp_path / name
    shutil.copytree(run["results"], res)
    return res


def test_without_the_evidence_map_the_panel_asks_for_it_rather_than_using_its_own_numbers(run):
    panel = build(run["results"])["amr_evidence"]
    assert panel["status"] == "not_assessed"
    assert "posmap" in panel["need"] and "denominator" in panel["need"]


def test_genomes_are_banded_by_how_much_of_the_reference_was_read(run, samples, tmp_path):
    res = copy(run, tmp_path, "banded")
    # Every genome the screen saw, read almost completely: they must all land in the top band.
    plant_posmap(res, {s: 0.99 for s in samples})
    panel = build(res)["amr_evidence"]
    assert panel["status"] == "ok", panel.get("need")
    cols = {c: i for i, c in enumerate(panel["table"]["columns"])}
    rows = {r[0]: r for r in panel["table"]["rows"]}
    assert list(rows) == ["95% or more read"]
    assert rows["95% or more read"][cols["Genomes"]] == len(samples)
    assert panel["genomes"] == len(samples) and panel["markers"] == 2


def test_the_share_is_weighted_by_sequence_length_not_averaged_over_segments(run, samples, tmp_path):
    """A genome with a long unread segment and a short complete one is mostly unread, not half read."""
    res = copy(run, tmp_path, "weighted")
    d = Path(res) / "31_posmap"
    d.mkdir(parents=True, exist_ok=True)
    rows = []
    for s in samples:
        rows.append(TAB.join([s, "L", "9000", "900", "0.1000"]))        # 900 of 9000
        rows.append(TAB.join([s, "S", "1000", "1000", "1.0000"]))       # 1000 of 1000
    (d / "posmap_summary.tsv").write_text(TAB.join(COLS) + NL + NL.join(rows) + NL, encoding="utf-8")
    panel = build(res)["amr_evidence"]
    assert panel["status"] == "ok", panel.get("need")
    # 1900 of 10000 is 19%: under half. An average of the two shares would have been 55%.
    assert [r[0] for r in panel["table"]["rows"]] == ["Under 50% read"]


def test_a_barely_read_genome_readable_at_every_marker_is_named_in_the_note(run, samples, tmp_path):
    res = copy(run, tmp_path, "suspect")
    full = [s for s, (n, total) in samples.items() if n == total]
    assert len(full) >= 5, "the fixture should hold genomes readable at every marker"
    shares = {s: (0.2 if s in full else 0.99) for s in samples}
    plant_posmap(res, shares)
    panel = build(res)["amr_evidence"]
    assert panel["status"] == "ok", panel.get("need")
    rows = {r[0]: r for r in panel["table"]["rows"]}
    cols = {c: i for i, c in enumerate(panel["table"]["columns"])}
    assert rows["Under 50% read"][cols["All readable"]] == len(full)
    assert "worth a look at the target's alignment" in panel["note"]
    assert str(len(full)) in panel["note"]


def test_when_nothing_is_suspicious_the_note_says_so_plainly(run, samples, tmp_path):
    res = copy(run, tmp_path, "clean")
    plant_posmap(res, {s: 0.99 for s in samples})
    panel = build(res)["amr_evidence"]
    assert "are none." in panel["note"]
    assert "worth a look" not in panel["note"]


def test_a_cell_below_k_is_withheld_and_the_row_total_with_it(run, samples, tmp_path):
    """A masked cell beside a shown total is no mask at all, so the total is pooled on the same rule."""
    res = copy(run, tmp_path, "small")
    names = sorted(samples)
    shares = {s: (0.3 if i < 2 else 0.99) for i, s in enumerate(names)}  # only two genomes in the low band
    plant_posmap(res, shares)
    panel = build(res)["amr_evidence"]
    assert panel["status"] == "ok", panel.get("need")
    rows = {r[0]: r for r in panel["table"]["rows"]}
    cols = {c: i for i, c in enumerate(panel["table"]["columns"])}
    low = rows["Under 50% read"]
    assert str(low[cols["Genomes"]]).startswith("<")                    # two genomes is a small cell
    shown = [low[cols[lab]] for lab in ("None readable", "Some readable", "All readable")]
    assert all(v == 0 or str(v).startswith("<") for v in shown), shown  # nothing between 1 and k-1 is printed


def test_a_run_whose_genomes_do_not_appear_in_the_map_says_so_rather_than_dividing_by_nothing(run, tmp_path):
    res = copy(run, tmp_path, "mismatch")
    plant_posmap(res, {"SOMEONE-ELSE-1": 0.9, "SOMEONE-ELSE-2": 0.9})
    panel = build(res)["amr_evidence"]
    assert panel["status"] == "insufficient"
    assert "both the evidence map and the screen" in panel["need"]
