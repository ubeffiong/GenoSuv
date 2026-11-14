"""Static contract of the single-page UI and the report catalogue behind its Reports panel.

The page is one HTML file with inline JS, so these checks stop the common regressions: a script that
no longer parses, an id the code needs but the markup lost, a step the page cannot show."""
import re
import shutil
import subprocess
from pathlib import Path

import pytest

from genosuv import pipeline_steps, web

PAGE = Path(web.__file__).parent / "data" / "wizard.html"


@pytest.fixture(scope="module")
def html():
    return PAGE.read_text(encoding="utf-8")


def _script(html):
    return re.search(r"<script>([\s\S]*)</script>\s*</body>", html).group(1)


def test_every_id_the_script_selects_exists_in_the_page(html):
    ids = set(re.findall(r'\bid=\\?["\']([A-Za-z0-9_]+)', html))
    used = set(re.findall(r"\$\('#([A-Za-z0-9_]+)'\)", _script(html)))
    assert not sorted(used - ids)


@pytest.mark.skipif(not shutil.which("node"), reason="node is not installed")
def test_the_script_parses(html, tmp_path):
    f = tmp_path / "page.js"
    f.write_text(_script(html), encoding="utf-8")
    r = subprocess.run(["node", "--check", str(f)], capture_output=True, text=True)
    assert r.returncode == 0, r.stderr


def test_the_page_has_the_landmarks_and_panels(html):
    for needle in ('aria-label="Workflow"', 'aria-label="Pipeline steps"', 'id="main"', 'id="rp"', 'id="rp_open"',
                   'aria-labelledby="rp_t"', "prefers-reduced-motion"):
        assert needle in html, needle


def test_the_page_reads_its_steps_from_the_server_not_a_copy(html):
    assert "/api/params" in html and "/api/validate" in html
    assert len(pipeline_steps.STEPS) >= 15


def test_the_reports_panel_offers_every_cataloged_report():
    names = {Path(rel).name for rel, *_ in web.REPORT_CATALOGUE}
    assert {"genosuv_report.html", "prepare_report.html", "consensus_qc.tsv", "session_report.html"} <= names
    assert all(kind in ("html", "text") for *_, kind in web.REPORT_CATALOGUE)
    assert all(not rel.startswith(("/", "..")) for rel, *_ in web.REPORT_CATALOGUE)


def test_run_reports_lists_only_what_exists_in_workflow_order(tmp_path):
    assert web.run_reports(tmp_path) == []
    (tmp_path / "results").mkdir()
    (tmp_path / "prepare").mkdir()
    (tmp_path / "results" / "genosuv_report.html").write_text("<p>r</p>")
    (tmp_path / "prepare" / "prepare_report.html").write_text("<p>p</p>")
    (tmp_path / "results" / "consensus_qc.tsv").write_bytes(b"a\tb\n1\t2\n")
    got = web.run_reports(tmp_path)
    assert [r["title"] for r in got] == ["Prepare report", "Consensus genome QC", "Pipeline report"]
    assert got[0]["kind"] == "html" and got[1]["kind"] == "text" and got[1]["bytes"] == 8


def test_reports_can_be_framed_by_the_page_but_by_nothing_else():
    assert "frame-ancestors 'self'" in web.FILE_CSP
    assert "sandbox" in web.FILE_CSP and "allow-scripts" not in web.FILE_CSP


def test_the_page_has_document_tabs_and_a_richer_git_panel():
    """Adopted from PlasBench's window: commits, changed files, tracked files and reports open as tabs; history shows where you are."""
    page = (web.Path(web.__file__).parent / "data" / "wizard.html").read_text(encoding="utf-8")
    for needle in ('id="mtabs"', 'id="v_doc"', "function openDoc(", "function mtActivate(", "function mtClose(", "function diffTable(", "function renderDoc(",
                   "'git/commit'" if False else "/api/git/commit?", "/api/git/file?", "/api/git/filestate?", "data-ct=", "data-dt=", "data-ft=", "HLEG", "commitKind"):
        assert needle in page, needle
    assert "'doc']" in page and "files:'Files'" in page
    # the pages that worked before are still there
    for needle in ('id="v_pipeline"', 'id="v_runs"', 'id="v_setup"', 'id="v_bs"', 'id="v_git"', 'id="v_rep"', 'id="ncbicard"', 'id="facc"'):
        assert needle in page, needle


def test_the_git_panel_lets_the_user_edit_the_ignore_rules():
    page = (web.Path(web.__file__).parent / "data" / "wizard.html").read_text(encoding="utf-8")
    for needle in ("ignore:'Ignore rules'", "id=\"g_ign_t\"", "op:'ignore_save'", "gget('ignore')", "gget('ignored'", "protective block", "data-vc="):
        assert needle in page, needle
