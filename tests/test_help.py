"""Help for every page: the registry, the page that inlines it, and the per-tab help of the dashboards."""
import json
import re
import sys
from pathlib import Path

import pytest

from genosuv import helpdata, pipeline_steps, web

REPO = Path(__file__).resolve().parent.parent
DATA = REPO / "genosuv" / "data"
HELP_JS = (DATA / "help.js").read_text(encoding="utf-8")
CORE_JS = (DATA / "dashboard" / "core.js").read_text(encoding="utf-8")


@pytest.fixture(scope="module")
def reg():
    return json.loads((DATA / "help.json").read_text(encoding="utf-8"))


# ------------------------------------------------------------------ the registry
def test_every_pipeline_step_has_help(reg):
    ids = {t["id"] for t in reg["topics"]}
    assert {"step." + s["id"] for s in pipeline_steps.STEPS} <= ids


def test_the_committed_help_json_is_current():
    """help.json is generated from help_src.json and pipeline_steps.py: run `python tools/gen_help.py` after editing either."""
    built = helpdata.build()
    assert helpdata.validate(built) == []
    assert (DATA / "help.json").read_text(encoding="utf-8") == helpdata.dumps(built)


def test_registry_shape_and_plain_text(reg):
    assert helpdata.validate(reg) == []
    for t in reg["topics"]:
        for k in helpdata.KEYS:
            assert k in t
        assert t["summary"].strip() and t["title"].strip()
        assert 1 <= len(re.split(r"(?<=[.!?])\s+", t["summary"].strip())) <= 3, t["id"]       # one to two sentences (three with an abbreviation)
        assert not re.search(r"<[A-Za-z/!][^>]*>", json.dumps(t)), t["id"]
        assert "http://" not in json.dumps(t) and "https://" not in json.dumps(t), t["id"]
    assert len({t["id"] for t in reg["topics"]}) == len(reg["topics"])


def test_honest_cautions_are_present_where_they_matter(reg):
    by = {t["id"]: t for t in reg["topics"]}
    assert any("first 2 tiles" in w or "first tiles" in w for w in by["app.modes"]["watchOutFor"] + by["app.modes"]["whatYouDo"])
    assert any("restricted" in w.lower() and "off by default" in w.lower() for w in by["step.davt"]["watchOutFor"])
    assert any("never sends" in x.lower() for x in by["step.davt"]["whatYouDo"])
    assert any("not immunogenicity" in w for w in by["step.epitope"]["watchOutFor"])
    assert any("hypothes" in w for w in by["step.transmission"]["watchOutFor"])


# ------------------------------------------------------------------ the icon registry in the page code
def test_every_topic_the_page_code_refers_to_exists(reg):
    ids = {t["id"] for t in reg["topics"]}
    named = set(re.findall(r"'((?:app|page|dlg|step|report)\.[A-Za-z0-9_.]+|console)'", HELP_JS))
    assert named, "no topic ids found in help.js"
    missing = {n for n in named if n not in ids and not n.endswith(".")}
    assert not missing, missing
    # tab sets build ids from a prefix + key: every combination must exist
    for prefix, keys in (("page.bs.", ["check", "run", "apps", "acct"]), ("page.git.", ["changes", "history", "files", "branches", "remote"])):
        for k in keys:
            assert prefix + k in ids


def test_every_selector_target_exists_in_the_page():
    """The ATTACH table points at real elements: a renamed id would silently lose its icon."""
    page = (DATA / "wizard.html").read_text(encoding="utf-8")
    for sel in re.findall(r"\['(#[A-Za-z_][\w-]*)[^']*',\s*'(?:app|page|dlg)\.", HELP_JS):
        assert f'id="{sel[1:]}"' in page or f"id='{sel[1:]}'" in page, sel
    for cls in ("brand", "viewhd", "rgrp", "ph", "dh", "footnote", "gh2", "navhd"):
        assert cls in page, cls


# ------------------------------------------------------------------ the page that is served
def test_the_page_inlines_the_help_and_stays_offline():
    web._build_page()
    page = web.PAGE.decode("utf-8")
    assert 'id="gs-help-data"' in page and 'id="gs-help-js"' in page and 'id="gs-help-css"' in page
    assert "<!--GENOSUV_HELP-->" not in page
    data = re.search(r'<script type="application/json" id="gs-help-data">(.*?)</script>', page, re.S).group(1)
    assert json.loads(data)["topics"]
    block = page[page.index('id="gs-help-css"'):]
    assert not re.search(r"""(src|href)\s*=\s*["']https?://""", block)
    assert "fetch(" not in HELP_JS and "XMLHttpRequest" not in HELP_JS


def test_the_build_id_changes_when_the_help_changes(monkeypatch):
    web._build_page()
    first = web.BUILD
    monkeypatch.setattr(web, "_help_block", lambda: b"<style>x</style>")
    web._build_page()
    assert web.BUILD != first
    monkeypatch.undo()
    web._build_page()
    assert web.BUILD == first


def test_a_missing_help_file_does_not_break_the_page(monkeypatch, tmp_path):
    monkeypatch.setattr(web, "_help_block", lambda: b"")
    web._build_page()
    assert b"<title>GenoSuv</title>" in web.PAGE
    monkeypatch.undo()
    web._build_page()


# ------------------------------------------------------------------ accessibility and safety of the help code
def test_no_innerhtml_is_used_for_help_text():
    assert "innerHTML" not in HELP_JS and "insertAdjacentHTML" not in HELP_JS and "outerHTML" not in HELP_JS and "document.write" not in HELP_JS
    help_part = CORE_JS[CORE_JS.index("/* ---------- help:"):CORE_JS.index("/* ---------- page assembly")]
    assert "innerHTML" not in help_part and "insertAdjacentHTML" not in help_part


def test_help_controls_carry_the_accessibility_attributes():
    for needle in ("'aria-haspopup': 'dialog'", "'aria-label': 'Help: '", "type: 'button'", "'aria-labelledby'", "role: 'status'", "'aria-live': 'polite'", "showModal", "keydown"):
        assert needle in HELP_JS, needle
    assert "dlg.addEventListener('close'" in HELP_JS and "o.focus()" in HELP_JS          # focus returns to the icon
    css = (DATA / "help.css").read_text(encoding="utf-8")
    assert ":focus-visible" in css and "@media print" in css and "max-width:420px" in css


def test_help_css_uses_the_pages_tokens():
    css = (DATA / "help.css").read_text(encoding="utf-8")
    for tok in ("--card", "--fg", "--line", "--brand", "--mut"):
        assert f"var({tok}" in css
    assert not re.search(r"https?://", css)


# ------------------------------------------------------------------ the dashboards
def test_dashboard_framework_has_per_tab_and_global_help():
    tpl = (DATA / "dashboard" / "template.html").read_text(encoding="utf-8")
    css = (DATA / "dashboard" / "style.css").read_text(encoding="utf-8")
    assert 'id="helpBtn"' in tpl and 'aria-haspopup="dialog"' in tpl
    for needle in ("function tabHelp", "function globalHelp", "function openHelp", "class:'tabhd'", "showModal"):
        assert needle in CORE_JS, needle
    assert "dialog.hlp" in css and ".tabhd" in css
    assert re.search(r"@media print\{[^}]*\.tabhd[^}]*display:none", css.replace("\n", " ")) or ".tabhd,dialog.hlp" in css
    assert "http" not in CORE_JS[CORE_JS.index("/* ---------- help:"):CORE_JS.index("/* ---------- page assembly")].replace("'http://www.w3.org/2000/svg'", "")


@pytest.fixture(scope="module")
def dash(tmp_path_factory):
    sys.path.insert(0, str(Path(__file__).parent))
    import dashrun
    from genosuv import dashboard
    fx = dashrun.make_results(tmp_path_factory.mktemp("helpfx"))
    out = fx["results"].parent / "d.html"
    dashboard.write(fx["results"], out, kind="all")
    return out.read_text(encoding="utf-8"), dashboard.build(fx["results"], kind="all")


def test_every_pack_page_has_what_the_tab_help_needs(dash):
    html, page = dash
    assert "function tabHelp" in html and 'id="helpBtn"' in html
    assert not re.search(r"""(src|href)\s*=\s*["']https?://""", html)
    for pack in page["packs"]:
        assert pack["tabs"], pack["id"]
        for tab in pack["tabs"]:
            assert tab["title"].strip()
            shown = [pid for pid in tab["panels"] if pid in pack["panels"]]
            assert shown, (pack["id"], tab["id"])
            for pid in shown:
                d = pack["panels"][pid]
                assert d["status"] in ("ok", "not_assessed", "insufficient")
                if d["status"] != "ok":
                    assert "need" in d                         # the help says what is missing
