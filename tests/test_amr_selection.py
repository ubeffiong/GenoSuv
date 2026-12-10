"""Reading the selection fit at the drug-target residues, without renumbering anything by accident.

The selection step fits one gene and numbers its sites by that gene's codons. A marker position belongs to a
target table with its own numbering. Laying one over the other is only meaningful when they are the same gene,
and even then only after the target's stated offset is applied. The failure this file guards against is the
quiet one: a panel that joins codon 120 of the wrong gene and prints a verdict about it.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).parent))

import amrrun as F                                                      # noqa: E402
from genosuv import dashboard                                           # noqa: E402

TAB, NL = chr(9), chr(10)
FITTED = {F.MARKER_POS: ("0.21", "4.80", "0.004", "positive"),           # the marker site, flagged
          F.MARKER_POS + 1: ("1.10", "0.90", "0.700", "not_significant")}


def plant_selection(res: Path, gene: str, sites=FITTED, methods=("FEL",)) -> None:
    """Write what the selection step leaves behind: per-site rows, and the dnds row that names the gene."""
    d = Path(res) / "21_gpc_selection"
    d.mkdir(parents=True, exist_ok=True)
    head = TAB.join(["method", "site", "alpha_dS", "beta_dN", "dn_ds", "p", "q", "verdict"])
    rows = []
    for method in methods:
        for site, (alpha, beta, q, verdict) in sorted(sites.items()):
            dn_ds = str(round(float(beta) / float(alpha), 3)) if float(alpha) else ""
            rows.append(TAB.join([method, str(site), alpha, beta, dn_ds, q, q, verdict]))
    (d / "selection_sites.tsv").write_text(head + NL + NL.join(rows) + NL, encoding="utf-8")
    (d / "dnds.tsv").write_text(TAB.join(["region", "start", "end", "dn_ds", "pairs_used"]) + NL
                                + TAB.join([gene, "1", "400", "0.42", "100"]) + NL, encoding="utf-8")


def build(res: Path):
    page = dashboard.build(res, kind="amr", generated="2026-01-01 00:00")
    return {pid: p for pk in page["packs"] for pid, p in pk["panels"].items()}


@pytest.fixture(scope="module")
def run(tmp_path_factory):
    return F.make_amr_run(tmp_path_factory.mktemp("amrsel"))


def test_without_the_selection_step_the_panel_names_the_setting_it_needs(run):
    panel = build(run["results"])["amr_selection"]
    assert panel["status"] == "not_assessed"
    assert "ref_protein" in panel["need"]


def test_a_fit_of_a_different_gene_is_refused_and_both_genes_are_named(run, tmp_path):
    import shutil
    res = tmp_path / "other"
    shutil.copytree(run["results"], res)
    plant_selection(res, "nucleoprotein")                               # the targets are on 'synthetic polymerase'
    panel = build(res)["amr_selection"]
    assert panel["status"] == "not_assessed"
    assert "nucleoprotein" in panel["need"] and "synthetic polymerase" in panel["need"]


def test_the_fitted_gene_is_read_at_each_marker_and_an_unfitted_codon_says_so(run, tmp_path):
    import shutil
    res = tmp_path / "same"
    shutil.copytree(run["results"], res)
    plant_selection(res, "synthetic polymerase")
    panel = build(res)["amr_selection"]
    assert panel["status"] == "ok", panel.get("need")
    cols = {c: i for i, c in enumerate(panel["table"]["columns"])}
    rows = panel["table"]["rows"]
    at_marker = [r for r in rows if r[cols["Marker"]] == F.MARKER_ID]
    assert at_marker and at_marker[0][cols["Codon (fitted gene)"]] == F.MARKER_POS
    assert at_marker[0][cols["Verdict"]] == "positive"
    # SYN-2 sits 40 residues further on, where the fit has no row: that is "not covered", not "not selected".
    other = [r for r in rows if r[cols["Marker"]] == "SYN-2"]
    assert other and other[0][cols["Verdict"]] == ""
    assert other[0][cols["Method"]] == "not covered by the fit"
    assert panel["summary"] == {"gene": "synthetic polymerase", "markers_fitted": 1, "calls_flagged": 1}
    assert "not under selection" in panel["note"]                       # the panel says what it will not claim
    assert "resistance" not in panel["note"].lower() or "not" in panel["note"].lower()


def test_a_mature_numbering_offset_is_applied_rather_than_ignored(run, tmp_path):
    """A target numbered from a mature protein has its positions shifted before the fit is read."""
    import shutil
    res = tmp_path / "mature"
    shutil.copytree(run["results"], res)
    status = json.loads((res / "30_amr" / "amr_status.json").read_text(encoding="utf-8"))
    for t in status["targets"]:
        t["numbering"] = "mature:7"
    (res / "30_amr" / "amr_status.json").write_text(json.dumps(status), encoding="utf-8")
    plant_selection(res, "synthetic polymerase", sites={F.MARKER_POS + 7: ("0.3", "2.0", "0.01", "positive")})
    panel = build(res)["amr_selection"]
    assert panel["status"] == "ok", panel.get("need")
    cols = {c: i for i, c in enumerate(panel["table"]["columns"])}
    hit = [r for r in panel["table"]["rows"] if r[cols["Marker"]] == F.MARKER_ID][0]
    assert hit[cols["Position (marker numbering)"]] == F.MARKER_POS
    assert hit[cols["Codon (fitted gene)"]] == F.MARKER_POS + 7
    assert hit[cols["Verdict"]] == "positive"
    assert "+7" in panel["note"]


def test_every_method_that_covered_a_codon_is_reported_separately(run, tmp_path):
    import shutil
    res = tmp_path / "two"
    shutil.copytree(run["results"], res)
    plant_selection(res, "synthetic polymerase", methods=("FEL", "MEME"))
    panel = build(res)["amr_selection"]
    cols = {c: i for i, c in enumerate(panel["table"]["columns"])}
    methods = {r[cols["Method"]] for r in panel["table"]["rows"] if r[cols["Marker"]] == F.MARKER_ID}
    assert methods == {"FEL", "MEME"}
    assert panel["summary"]["calls_flagged"] == 2                       # one site, two methods, two calls
