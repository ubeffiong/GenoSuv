"""Nextclade's per-rule QC results are carried from its output to the sample table and shown, rule by rule, with small cells masked (G12)."""
from argparse import Namespace
from types import SimpleNamespace
import csv

from genosuv import cli_extra, metadata
from genosuv.dashboard import lineage as L

HEAD = ["seqName", "clade", "qc.overallScore", "qc.overallStatus", "qc.missingData.status", "qc.mixedSites.status", "qc.privateMutations.status", "alignmentScore"]


def _nc(path, rows):
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(HEAD)
        w.writerows(rows)


def test_merge_keeps_only_the_qc_rule_columns_that_exist(tmp_path):
    _nc(tmp_path / "nextclade_s.tsv", [["A|S", "I", "3.2", "good", "good", "good", "mediocre", "99"], ["B|S", "II", "80", "bad", "bad", "good", "good", "1"]])
    out = tmp_path / "calls.tsv"
    cli_extra.cmd_nextclade_merge(Namespace(inputs=[str(tmp_path / "nextclade_s.tsv")], out=str(out), region_fasta=None))
    rows = list(csv.DictReader(open(out, encoding="utf-8"), delimiter="\t"))
    assert rows[0]["qc.missingData.status"] == "good" and rows[1]["qc.mixedSites.status"] == "good" and rows[0]["qc.overallScore"] == "3.2"
    assert "alignmentScore" not in rows[0]


def test_old_calls_without_rule_columns_still_merge(tmp_path):
    p = tmp_path / "nextclade_s.tsv"
    p.write_text("seqName\tclade\tqc.overallStatus\nA|S\tI\tgood\n", encoding="utf-8")
    out = tmp_path / "calls.tsv"
    cli_extra.cmd_nextclade_merge(Namespace(inputs=[str(p)], out=str(out), region_fasta=None))
    assert list(csv.DictReader(open(out, encoding="utf-8"), delimiter="\t"))[0]["clade"] == "I"


def _S(grades, k=3):
    by = {f"S{i}": {"nextclade_qc_missingdata": g[0], "nextclade_qc_mixedsites": g[1]} for i, g in enumerate(grades)}
    return SimpleNamespace(by_sample=by, k=k)


def test_panel_counts_each_rule_and_hides_small_cells_with_a_partner():
    grades = [("good", "good")] * 10 + [("bad", "good")] * 1 + [("mediocre", "good")] * 6
    p = L.p_nextclade_rules(_S(grades))
    assert p["status"] == "ok"
    t = {r[0]: r[1:] for r in p["table"]["rows"]}
    assert t["Mixed sites"] == [17, 0, 0]                                   # one rule, all good: exact
    assert t["Missing data"] == [10, "<3", "<3"]      # the 1 is below k=3; the smallest visible cell (6) is hidden with it, so 17 - 10 cannot give the 1 back


def test_panel_is_not_assessed_without_the_columns():
    p = L.p_nextclade_rules(SimpleNamespace(by_sample={"S1": {"nextclade_qc": "good"}}, k=3))
    assert p["status"] == "not_assessed"


def test_the_panel_is_registered_with_a_question_and_a_card():
    from pathlib import Path
    from genosuv.dashboard.interp import lineage as I
    js = Path(L.__file__).resolve().parent.parent / "data" / "dashboard" / "pack_lineage.js"
    assert "id:'nextclade_rules'" in js.read_text(encoding="utf-8")
    src = Path(I.__file__).read_text(encoding="utf-8")
    assert src.count('"nextclade_rules"') == 2          # one question, one card
