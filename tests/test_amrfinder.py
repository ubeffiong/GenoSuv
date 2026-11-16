"""Bacterial resistance elements from incidental sequence: read honestly, pooled, and never promoted.

AMRFinderPlus is a good tool pointed at the wrong thing here: these libraries are probe-captured for a virus,
so whatever bacterium it finds arrived by accident. What this module has to get right is therefore not the
calling - the tool does that - but the arithmetic and the wording around it:

* the denominator is the samples that were **searched**, so a sample with no assembly is absent, not negative;
* a count of samples below k is withheld, including the count of samples with any element at all;
* a partial hit is a fragment of an element, not another element;
* the column names have changed between AMRFinderPlus versions, and a file in neither spelling is an error
  rather than an empty result that reads as "nothing found".
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).parent))

from genosuv import amrfinder                                           # noqa: E402
from genosuv.cli import main                                            # noqa: E402

TAB, NL = chr(9), chr(10)
NEW = ["Protein id", "Contig id", "Start", "Stop", "Strand", "Element symbol", "Element name", "Scope", "Type",
       "Subtype", "Class", "Subclass", "Method", "% Coverage of reference", "% Identity to reference"]
OLD = ["Protein identifier", "Contig id", "Start", "Stop", "Strand", "Gene symbol", "Sequence name", "Scope",
       "Element type", "Element subtype", "Class", "Subclass", "Method",
       "% Coverage of reference sequence", "% Identity to reference sequence"]


def hit(symbol="blaTEM-156", klass="BETA-LACTAM", etype="AMR", method="ALLELEP", identity="100.00", name="class A beta-lactamase"):
    return ["NA", "contig01", "101", "961", "+", symbol, name, "core", etype, etype, klass, klass, method, "100.00", identity]


def report(path: Path, hits, header=None) -> Path:
    cols = header or NEW
    path.write_text(TAB.join(cols) + NL + "".join(TAB.join(h) + NL for h in hits), encoding="utf-8")
    return path


def rows_from(hits, sample="S1", header=None):
    import io
    import csv
    cols = header or NEW
    text = TAB.join(cols) + NL + "".join(TAB.join(h) + NL for h in hits)
    out = []
    for r in csv.DictReader(io.StringIO(text), delimiter=TAB):
        r["sample"] = sample
        out.append(r)
    return amrfinder.read(out)


# ---------------------------------------------------------------- reading
def test_both_column_spellings_are_read_the_same_way():
    new = rows_from([hit()], header=NEW)[0]
    old = rows_from([hit()], header=OLD)[0]
    for field in ("symbol", "type", "class", "method", "identity", "name"):
        assert new[field] == old[field], field
    assert new["symbol"] == "blaTEM-156" and new["type"] == "AMR" and new["identity"] == 100.0


def test_a_file_in_neither_spelling_is_an_error_not_an_empty_result():
    with pytest.raises(ValueError) as e:
        amrfinder.read([{"gene": "blaTEM", "sample": "S1"}])
    assert "does not look like AMRFinderPlus output" in str(e.value)


def test_a_partial_hit_is_marked_as_a_fragment():
    full = rows_from([hit(method="ALLELEP")])[0]
    part = rows_from([hit(method="PARTIALX")])[0]
    assert full["complete"] is True and part["complete"] is False
    assert full["symbol"] == part["symbol"]                              # same element, not a different one


# ---------------------------------------------------------------- pooling
def test_the_denominator_is_what_was_searched_not_the_whole_run():
    rows = []
    for s in ("S1", "S2", "S3", "S4", "S5"):
        rows += rows_from([hit()], sample=s)
    got = amrfinder.summarise(rows, searched=["S1", "S2", "S3", "S4", "S5", "S6", "S7"], k=5)
    el = got["elements"][0]
    assert el["samples"] == 5 and el["searched"] == 7
    assert el["share"] == pytest.approx(5 / 7, abs=1e-4)
    # S8 never had an assembly, so it is not in `searched` and does not change anything.
    same = amrfinder.summarise(rows, searched=["S1", "S2", "S3", "S4", "S5", "S6", "S7"], k=5)
    assert same["elements"][0]["share"] == el["share"]


def test_an_element_in_fewer_than_k_samples_is_withheld_and_counted():
    rows = rows_from([hit()], sample="S1") + rows_from([hit()], sample="S2")
    got = amrfinder.summarise(rows, searched=[f"S{i}" for i in range(1, 9)], k=5)
    assert got["elements"] == []
    assert got["search"]["elements_seen"] == 1 and got["search"]["elements_withheld"] == 1
    assert got["search"]["with_a_hit"] is None                           # 2 of 8 is itself a small cell


def test_the_count_of_samples_with_any_element_is_shown_only_at_k():
    rows = []
    for s in [f"S{i}" for i in range(1, 7)]:
        rows += rows_from([hit()], sample=s)
    got = amrfinder.summarise(rows, searched=[f"S{i}" for i in range(1, 11)], k=5)
    assert got["search"]["with_a_hit"] == 6
    none = amrfinder.summarise([], searched=[f"S{i}" for i in range(1, 11)], k=5)
    assert none["search"]["with_a_hit"] == 0                             # nobody is not a small cell


def test_stress_and_virulence_elements_are_left_out_unless_asked_for():
    rows = []
    for s in [f"S{i}" for i in range(1, 7)]:
        rows += rows_from([hit(symbol="qacE", klass="QUATERNARY AMMONIUM", etype="STRESS")], sample=s)
    amr_only = amrfinder.summarise(rows, searched=[f"S{i}" for i in range(1, 7)], k=5)
    assert amr_only["elements"] == []
    everything = amrfinder.summarise(rows, searched=[f"S{i}" for i in range(1, 7)], k=5, only_amr=False)
    assert [e["symbol"] for e in everything["elements"]] == ["qacE"]


def test_the_same_element_in_one_sample_twice_is_one_sample():
    rows = rows_from([hit(), hit(method="PARTIALX")], sample="S1")
    for s in ("S2", "S3", "S4", "S5"):
        rows += rows_from([hit()], sample=s)
    got = amrfinder.summarise(rows, searched=[f"S{i}" for i in range(1, 6)], k=5)
    el = got["elements"][0]
    assert el["samples"] == 5 and el["complete"] == 5 and el["partial"] == 1


# ---------------------------------------------------------------- the command
def test_the_command_pools_reports_and_states_the_denominator(tmp_path, capsys):
    reports = tmp_path / "samples"
    reports.mkdir()
    searched = [f"S{i}" for i in range(1, 9)]
    for s in searched:
        report(reports / f"{s}.amrfinder.tsv", [hit()] if s in searched[:6] else [])
    listing = tmp_path / "searched.txt"
    listing.write_text(NL.join(searched) + NL, encoding="utf-8")
    out = tmp_path / "32_amrfinder"
    code = main(["amrfinder-summary", *[str(reports / f"{s}.amrfinder.tsv") for s in searched],
                 "--searched-file", str(listing), "--k", "5", "--outdir", str(out)])
    assert code == 0
    from genosuv import metadata
    elements = metadata.read_tsv(out / "amrfinder_elements.tsv")
    assert len(elements) == 1 and elements[0]["symbol"] == "blaTEM-156"
    assert elements[0]["samples"] == "6" and elements[0]["searched"] == "8"
    status = json.loads((out / "amrfinder_status.json").read_text(encoding="utf-8"))
    assert status["searched"] == 8 and status["k"] == 5
    blob = (out / "amrfinder_elements.tsv").read_text(encoding="utf-8")
    for s in searched:
        assert s not in blob                                             # the pooled table carries no sample id
    printed = capsys.readouterr().out
    assert "not a statement about any organism" in printed


def test_the_command_refuses_a_file_that_is_not_amrfinder_output(tmp_path, capsys):
    bad = tmp_path / "S1.amrfinder.tsv"
    bad.write_text("gene" + TAB + "n" + NL + "blaTEM" + TAB + "3" + NL, encoding="utf-8")
    assert main(["amrfinder-summary", str(bad), "--outdir", str(tmp_path / "out")]) == 1
    assert "does not look like AMRFinderPlus output" in capsys.readouterr().out


def test_a_sample_with_an_empty_report_was_still_searched(tmp_path):
    for s in ("S1", "S2"):
        report(tmp_path / f"{s}.amrfinder.tsv", [])
    out = tmp_path / "out"
    assert main(["amrfinder-summary", str(tmp_path / "S1.amrfinder.tsv"), str(tmp_path / "S2.amrfinder.tsv"),
                 "--outdir", str(out)]) == 0
    status = json.loads((out / "amrfinder_status.json").read_text(encoding="utf-8"))
    assert status["searched"] == 2 and status["elements_seen"] == 0


# ---------------------------------------------------------------- the panel
def _build(res):
    from genosuv import dashboard
    page = dashboard.build(res, kind="amr", generated="2026-01-01 00:00")
    return {pid: p for pk in page["packs"] for pid, p in pk["panels"].items()}


@pytest.fixture(scope="module")
def run(tmp_path_factory):
    import amrrun
    return amrrun.make_amr_run(tmp_path_factory.mktemp("amrfinder"))


def test_without_the_step_the_panel_names_the_setting(run):
    panel = _build(run["results"])["amr_bacterial_genes"]
    assert panel["status"] == "not_assessed" and "run_amrfinder" in panel["need"]


def test_the_panel_divides_by_the_searched_samples_and_says_so(run, tmp_path):
    import shutil
    res = tmp_path / "res"
    shutil.copytree(run["results"], res)
    d = res / "32_amrfinder"
    d.mkdir()
    (d / "amrfinder_elements.tsv").write_text(
        TAB.join(["symbol", "class", "subtype", "name", "samples", "searched", "share", "complete", "partial",
                  "median_identity", "methods"]) + NL
        + TAB.join(["blaTEM-156", "BETA-LACTAM", "AMR", "class A beta-lactamase", "6", "8", "0.75", "6", "1",
                    "99.8", "ALLELEP (6)"]) + NL, encoding="utf-8")
    (d / "amrfinder_status.json").write_text(json.dumps(
        {"searched": 8, "k": 5, "with_a_hit": 6, "elements_seen": 3, "elements_shown": 1, "elements_withheld": 2}), encoding="utf-8")
    panel = _build(res)["amr_bacterial_genes"]
    assert panel["status"] == "ok", panel.get("need")
    assert panel["searched"] == 8
    assert panel["rows"][0]["mean"] == 75.0 and panel["rows"][0]["n"] == 6
    assert "6 of 8" in panel["note"] and "2 withheld" in panel["note"]
    assert "not searched" in panel["note"] and "incidental" in panel["note"]
    assert "susceptibility" in panel["note"]


def test_a_step_that_found_everything_below_k_says_so_rather_than_showing_nothing(run, tmp_path):
    import shutil
    res = tmp_path / "small"
    shutil.copytree(run["results"], res)
    d = res / "32_amrfinder"
    d.mkdir()
    (d / "amrfinder_elements.tsv").write_text(TAB.join(["symbol", "class", "samples"]) + NL, encoding="utf-8")
    (d / "amrfinder_status.json").write_text(json.dumps(
        {"searched": 7, "k": 5, "with_a_hit": None, "elements_seen": 2, "elements_shown": 0, "elements_withheld": 2}), encoding="utf-8")
    panel = _build(res)["amr_bacterial_genes"]
    assert panel["status"] == "insufficient"
    assert "none reached" in panel["need"] and "7 searched" in panel["need"]
