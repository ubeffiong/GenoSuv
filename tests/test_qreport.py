"""Quarto report: pure-markdown .qmd from a results folder, privacy defaults, discovery by folder, never failing a run."""
import os
import stat

import pytest

from genosuv import qreport
from pubrun import make_run


@pytest.fixture(scope="module")
def run(tmp_path_factory):
    return make_run(tmp_path_factory.mktemp("pub"))


def _qmd(p):
    return (p / "report.qmd").read_text(encoding="utf-8")


def test_qmd_has_the_honesty_provenance_and_discovered_sections(run, tmp_path):
    info = qreport.build_qmd(run["results"], tmp_path / "q")
    t = _qmd(tmp_path / "q")
    assert t.startswith("---\ntitle:") and "embed-resources: true" in t and "docx:" in t
    assert "exploratory, not validated" in t and "Provenance" in t
    assert "minimap2" in t and "genosuv build" in t and "abc1234" in t           # versions read from VERSIONS.txt
    assert "run_treetime" in t and "max_cpus" in t                                # settings from params_used.json
    assert "Time-scaled tree (TreeTime)" in t and "treetime_summary.tsv" in t     # module found by its folder
    assert "De novo assembly" not in t and "Epitope prediction" in t              # absent folders are skipped, present ones shown
    assert {"caveats", "provenance", "samples", "20_treetime", "26_epitopes"} <= set(info["sections"])


def test_no_secret_and_no_patient_level_rows(run, tmp_path):
    qreport.build_qmd(run["results"], tmp_path / "q")
    t = _qmd(tmp_path / "q")
    assert "must-never-appear" not in t                                           # a salt in the settings is never printed
    assert "SYN/DEMO" not in t
    assert "12 rows (one per sample; rows are not printed" in t                   # per-sample table is summarised
    assert "AAAAAAAAA" not in t                                                   # its rows are not printed
    qreport.build_qmd(run["results"], tmp_path / "q2", per_sample=True)
    t2 = _qmd(tmp_path / "q2")
    assert "SYN/DEMO" not in t2 and "AAAAAAAAA" in t2                             # per-sample rows come back, but a lab id never does


def test_small_counts_are_masked_and_k_has_a_floor(run, tmp_path):
    qreport.build_qmd(run["results"], tmp_path / "q", k=5)
    t = _qmd(tmp_path / "q")
    assert "<5" in t and "suppressed" in t
    qreport.build_qmd(run["results"], tmp_path / "q1", k=1)                       # k cannot be lowered below export.MIN_K (3)
    t1 = _qmd(tmp_path / "q1")
    assert "<1" not in t1 and "<2" not in t1


def test_figures_are_copied_and_svg_is_html_only(run, tmp_path):
    qreport.build_qmd(run["results"], tmp_path / "q")
    t = _qmd(tmp_path / "q")
    assert (tmp_path / "q" / "figures" / "20_treetime_clock.png").is_file() and "figures/20_treetime_clock.png" in t
    assert 'content-visible when-format="html"' in t and "20_treetime_tree.svg" in t


def test_empty_or_missing_results_still_give_a_report(tmp_path):
    (tmp_path / "res").mkdir()
    info = qreport.build_qmd(tmp_path / "res", tmp_path / "q")
    assert (tmp_path / "q" / "report.qmd").is_file() and info["warnings"] and "caveats" in info["sections"]


def test_render_without_quarto_never_raises(run, tmp_path, monkeypatch):
    monkeypatch.setattr(qreport, "find_quarto", lambda: None)
    info = qreport.build_qmd(run["results"], tmp_path / "q")
    res = qreport.render(info["qmd"])
    assert res["rendered"] == [] and "quarto was not found" in res["status"]
    assert "quarto render report.qmd" in (tmp_path / "q" / "report_status.txt").read_text()


@pytest.mark.skipif(os.name == "nt", reason="uses a shell script as a stand-in for the quarto binary")
def test_render_runs_the_binary_per_format_and_reports_failure(run, tmp_path):
    info = qreport.build_qmd(run["results"], tmp_path / "q")
    fake = tmp_path / "quarto"
    fake.write_text('#!/bin/sh\nif [ "$4" = "docx" ]; then echo broken >&2; exit 3; fi\necho "<html>ok</html>" > report.html\n')
    fake.chmod(fake.stat().st_mode | stat.S_IEXEC)
    res = qreport.render(info["qmd"], formats=("html", "docx"), quarto=str(fake))
    assert any(p.endswith("report.html") for p in res["rendered"])
    assert "docx: quarto failed (exit 3)" in res["status"]


def test_cli_never_fails_without_quarto(run, tmp_path, monkeypatch, capsys):
    from genosuv import cli
    monkeypatch.setattr(qreport, "find_quarto", lambda: None)
    assert cli.main(["qreport", str(run["results"]), "--outdir", str(tmp_path / "q")]) == 0
    assert "report.qmd written" in capsys.readouterr().out


@pytest.mark.skipif(not qreport.find_quarto(), reason="quarto is not installed here")
def test_real_quarto_renders_html_and_docx(run, tmp_path):
    info = qreport.build_qmd(run["results"], tmp_path / "q")
    res = qreport.render(info["qmd"], formats=("html", "docx"))
    assert len(res["rendered"]) == 2, res["status"]
    assert (tmp_path / "q" / "report.html").stat().st_size > 20_000 and (tmp_path / "q" / "report.docx").stat().st_size > 5_000
