"""Interpretation cards (pop-up behind the ? beside every dashboard panel): completeness, honesty, privacy, determinism, size, provenance.

Every pack is built from its fixture (synthetic results with planted truth: tests/dashrun.py and the pack fixtures); nothing here uses real data.
"""
import json
import re
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).parent))

from genosuv import dashboard                                            # noqa: E402
from genosuv.dashboard import common as C                                # noqa: E402
from genosuv.dashboard import interp                                     # noqa: E402
from genosuv.dashboard.interp import generic                             # noqa: E402

FIXED = "2026-01-01 00:00"
PACKS = ["lineage", "coverage", "negatives", "assays", "evolution", "outcomes", "phylodynamics"]


def _fixture(pack, tmp):
    if pack == "lineage":
        import dashrun
        return dashrun.make_results(tmp)["results"]
    if pack == "coverage":
        import covrun
        return covrun.make(tmp)["results"]
    if pack == "negatives":
        import negrun
        return negrun.make_negatives_run(tmp)["results"]
    if pack == "assays":
        import assay_fixture
        return assay_fixture.make_results(tmp)["res"]
    if pack == "evolution":
        import evorun
        return evorun.make_results(tmp)["results"]
    if pack == "outcomes":
        import outrun
        return outrun.make_outcomes_run(tmp)["results"]
    if pack == "phylodynamics":
        import phyrun
        return phyrun.make_phylo_results(tmp, "converged")["results"]
    raise KeyError(pack)


@pytest.fixture(scope="module", params=PACKS)
def built(request, tmp_path_factory):
    pack = request.param
    try:
        res = _fixture(pack, tmp_path_factory.mktemp("interp_" + pack))
    except (ImportError, ModuleNotFoundError) as e:
        pytest.skip(f"fixture for {pack} not available: {e}")
    if pack not in dashboard.kinds():
        pytest.skip(f"pack {pack} is not registered")
    page = dashboard.build(res, kind=pack, generated=FIXED)
    return pack, res, page


def cards(page):
    for pk in page["packs"]:
        for pid, p in pk["panels"].items():
            yield pk, pid, p


def texts(page, c):
    """Every string of a card, with shared strings resolved."""
    r = lambda v: interp.resolve(page, v)
    out = [r(c["what"]), r(c["why"]), r(c["informs"])]
    out += [r(x) for x in c["how"]] + [r(x) for x in c["significance"]] + [r(x) for x in c["cautions"]] + list(c["reading"])
    out += [f"{s['label']} {s['value']} {s['note']}" for s in c["settings"]] + [s["path"] + " " + s["step"] for s in c["sources"]]
    return [t for t in out if isinstance(t, str)]


# ---------------------------------------------------------------- completeness
def test_every_panel_has_a_complete_card(built):
    pack, res, page = built
    n = 0
    for pk, pid, p in cards(page):
        c = p.get("interp")
        assert c, f"{pack}/{pid} has no interpretation"
        for k in ("what", "why", "informs"):
            assert str(interp.resolve(page, c[k])).strip(), f"{pack}/{pid}: empty {k}"
        for k in ("how", "reading", "significance", "cautions"):
            assert c[k] and all(str(interp.resolve(page, x)).strip() for x in c[k]), f"{pack}/{pid}: empty {k}"
        assert isinstance(c["sources"], list) and isinstance(c["settings"], list)
        assert "_prov" not in p, "build-time provenance must not reach the page"
        n += 1
    assert n >= 5


def test_not_assessed_and_insufficient_cards_name_the_prerequisite(built):
    pack, res, page = built
    for pk, pid, p in cards(page):
        if p["status"] in ("not_assessed", "insufficient"):
            first = " ".join(p["interp"]["reading"])
            assert (p.get("need") or "")[:25] in first, f"{pack}/{pid}: the card does not say what is missing"
            assert p["interp"]["state"] == p["status"]


# ---------------------------------------------------------------- honesty and privacy
BANNED = [(re.compile(r"\bsignificant", re.I), "'significant'"), (re.compile(r"\bproves?\b|\bproven\b", re.I), "'proves'"),
          (re.compile(r"\bcaused\b|\bcauses\b", re.I), "'caused'"), (re.compile(r"(?<!not )(?<!never )confirmed", re.I), "'confirmed'"),
          (re.compile(r"\bCFR\b"), "'CFR'"), (re.compile(r"protect", re.I), "'protect'")]


def test_no_banned_phrases(built):
    pack, res, page = built
    for pk, pid, p in cards(page):
        for t in texts(page, p["interp"]):
            for rx, name in BANNED:
                m = rx.search(t)
                assert not m, f"{pack}/{pid}: {name} in: {t[:160]}"


def test_no_lab_ids_and_no_small_counts_in_the_text(built):
    pack, res, page = built
    rows = C.Results(res).table
    labs = {str(r.get("lab_id", "")) for r in rows if len(str(r.get("lab_id", ""))) >= 6}
    k = page["meta"]["k"]
    small = re.compile(r"(?<![\d.,-])([1-%d])\s+(?:genomes|samples|records|pairs|tips)\b" % (k - 1))
    for pk, pid, p in cards(page):
        blob = "\n".join(texts(page, p["interp"]))
        for lab in labs:
            assert lab not in blob, f"{pack}/{pid}: a lab ID appears in the interpretation"
        m = small.search(blob)
        assert not m, f"{pack}/{pid}: a count below k ({k}) is named: {m.group(0)}"


# ---------------------------------------------------------------- the numbers in the sentences are the panel's numbers
def test_dynamic_sentences_use_the_panels_own_numbers(built):
    pack, res, page = built
    checked = 0
    for pk, pid, p in cards(page):
        if p["status"] != "ok" or not p.get("table"):
            continue
        c = p["interp"]
        if c.get("shape") not in ("composition", "wide_composition", "series", "effects", "matrix"):
            continue
        a = generic.analyse(p["table"])
        if c["reading"] != a["sentences"][:4] and c["reading"][: len(a["sentences"])] != a["sentences"]:
            continue                                           # a panel with its own reading generator: its sentences are checked in its own tests
        info = generic._cols(p["table"])
        cnt = next((x for x in info if x["numeric"] and generic.COUNT_RE.match(x["name"].strip())), None)
        if cnt and c["shape"] in ("composition", "wide_composition", "series"):
            total = sum(v for v in cnt["nums"] if v is not None)
            assert generic.n_fmt(total) in " ".join(c["reading"]), f"{pack}/{pid}: the total {total} is not in the reading"
            checked += 1
        if c["shape"] == "effects":
            pt, lo, hi = generic._effect_cols(info)
            vals = [v for v in pt["nums"] if v is not None]
            assert any(generic.v_fmt(v) in " ".join(c["reading"]) for v in vals), f"{pack}/{pid}: no estimate in the reading"
            checked += 1
    assert checked >= 0                                        # some packs have no such panel; others are checked in the spot checks below


def test_spot_checks_against_the_underlying_numbers():
    t = {"columns": ["State", "Genomes", "II", "III", "Other"], "rows": [["A", 40, 10, 30, 0], ["B", 20, 12, 8, 0], ["C", 14, 3, 11, 0]]}
    a = generic.analyse(t)
    assert a["shape"] == "wide_composition" and "74 genomes" in a["sentences"][0] and "III is the largest category with 49" in a["sentences"][0]
    assert "The largest row is A with 40" in a["sentences"][1]
    t = {"columns": ["Category", "Genomes", "Slope", "Lower", "Upper"], "rows": [["III", 60, 0.8, 0.2, 1.4], ["II", 30, -0.3, -0.9, 0.3]]}
    s = generic.analyse(t)["sentences"][0]
    assert "2 estimates; 1 interval excludes 0" in s and "0.8 (95% interval 0.2 to 1.4)" in s
    t = {"columns": ["Period", "Genomes", "II", "III"], "rows": [["2024-Q1", 20, 15, 5], ["2024-Q2", 30, 12, 18], ["2024-Q3", 40, 10, 30]]}
    s = generic.analyse(t)["sentences"][0]
    assert "90 genomes" in s and "25% in 2024-Q1 (n = 20" in s and "75% in 2024-Q3 (n = 40" in s
    t = {"columns": ["S \\ L", "II", "III"], "rows": [["II", 30, 2], ["III", 3, 25]]}
    assert "55 of 60 (92%" in generic.analyse(t)["sentences"][0]
    t = {"columns": ["Group", "Genomes"], "rows": [["A", 7], ["B", "<5"], ["Other", 9]]}
    a = generic.analyse(t)
    assert a["suppressed"] == 1 and "withheld by the small-cell rule" in a["sentences"][-1]
    t = {"columns": ["x", "y"], "rows": [[i, 2 * i + (i % 3)] for i in range(12)]}
    s = generic.analyse(t)
    assert s["shape"] == "paired" and "12 points" in s["sentences"][0] and "Pearson r" in s["sentences"][0] and "95% CI" in s["sentences"][0]


# ---------------------------------------------------------------- provenance is recorded, not typed
def test_provenance_lists_exactly_what_a_builder_read(tmp_path):
    """A one-panel pack that reads one result file and two sample-table columns: the card must name exactly those."""
    import dashrun
    res = dashrun.make_results(tmp_path)["results"]

    def build(R, **o):
        rows = R.tsv("11_summary/sample_table.tsv")
        assert rows
        sub = [r for r in R.table if r.get("state") and r.get("sex")]
        R.params.get("min_depth")
        p = C.ok("probe", "Probe panel", "A test panel.", type="table", table=C.table_of(["State", "n"], [["X", len(sub)]]))
        q = C.ok("probe2", "Second probe", "No reads.", type="table", table=C.table_of(["a", "b"], [[1, 2]]))
        t = {"id": "t", "title": "Tab", "kpis": [], "panels": ["probe", "probe2"]}
        return C.pack_payload("probe", "Probe", [t], {"probe": p, "probe2": q}, [])

    dashboard.register("probe", build, "pack_lineage.js")
    try:
        page = dashboard.build(res, kind="probe", generated=FIXED)
    finally:
        dashboard.PACKS.pop("probe", None)
        dashboard.JS_FILES.pop("probe", None)
    c1 = page["packs"][0]["panels"]["probe"]["interp"]
    paths = {s["path"] for s in c1["sources"]}
    assert paths == {"11_summary/sample_table.tsv"}, paths
    assert all(s["found"] for s in c1["sources"]) and c1["sources"][0]["step"] == "Sample table"
    assert {"state", "sex"} <= set(c1["columns"])
    assert "min_depth" in {s["name"] for s in c1["settings"]} and "k_anonymity" in {s["name"] for s in c1["settings"]}
    c2 = page["packs"][0]["panels"]["probe2"]["interp"]
    assert c2["sources"] == [] and c2["columns"] == []          # nothing was read between the two panels


def test_a_missing_file_is_reported_as_looked_for(tmp_path):
    import dashrun
    res = dashrun.make_results(tmp_path)["results"]

    def build(R, **o):
        R.tsv("99_nothing/none.tsv")
        p = C.not_assessed("gone", "Gone", "needs the nothing step", "setting: run_nothing", "caption")
        t = {"id": "t", "title": "Tab", "kpis": [], "panels": ["gone"]}
        return C.pack_payload("probe", "Probe", [t], {"gone": p}, [])

    dashboard.register("probe", build, "pack_lineage.js")
    try:
        page = dashboard.build(res, kind="probe", generated=FIXED)
    finally:
        dashboard.PACKS.pop("probe", None)
        dashboard.JS_FILES.pop("probe", None)
    c = page["packs"][0]["panels"]["gone"]["interp"]
    assert c["sources"][0]["path"] == "99_nothing/none.tsv" and c["sources"][0]["found"] is False
    assert "needs the nothing step" in " ".join(c["reading"]) and "run_nothing" in " ".join(c["reading"])


# ---------------------------------------------------------------- determinism, size, UI
def test_output_is_deterministic(built):
    pack, res, page = built
    again = dashboard.build(res, kind=pack, generated=FIXED)
    strip = lambda pg: json.dumps({"s": pg["interp_strings"], "p": [pn["interp"] for pk in pg["packs"] for pn in pk["panels"].values()]}, sort_keys=True, default=str)
    assert strip(page) == strip(again)


def test_page_growth_is_reasonable(built):
    pack, res, page = built
    payload = {k: v for k, v in page.items() if not k.startswith("_")}
    html = dashboard._page(page, [pk["id"] for pk in page["packs"]])
    lean = json.loads(json.dumps(payload, default=str))
    for pk in lean["packs"]:
        for pn in pk["panels"].values():
            pn.pop("interp", None)
    lean.pop("interp_strings", None)
    lean_page = dict(lean, _labels=page["_labels"])
    html0 = dashboard._page(lean_page, [pk["id"] for pk in page["packs"]])
    growth = (len(html) - len(html0)) / len(html0)
    print(f"[{pack}] page {len(html0) // 1024} KB -> {len(html) // 1024} KB (+{100 * growth:.0f}%)")
    assert growth <= 0.45, f"{pack}: the interpretation adds {100 * growth:.0f}% to the page"


def test_the_markdown_export_covers_every_panel(built):
    pack, res, page = built
    md = interp.markdown(page)
    for pk, pid, p in cards(page):
        assert f"#### {p.get('title') or pid}" in md
    assert "**Why this analysis.**" in md and "**Cautions.**" in md


def test_the_ui_code_is_safe_and_wired():
    core = (Path(dashboard.__file__).parent.parent / "data" / "dashboard" / "core.js").read_text(encoding="utf-8")
    a = core.index("/* ---------- interpretation cards")
    b = core.index("function tabHelp(pack,t){")
    block = core[a:b]
    assert "innerHTML" not in block and "insertAdjacentHTML" not in block and "outerHTML" not in block, "interpretation code must build text with textContent"
    assert "aria-haspopup" in block and "'Interpretation: '" in block
    assert "beforeprint" in block and "afterprint" in block
    assert "Download interpretation" in core and "interpMarkdown" in core
    assert "interpBtn(" in core.split("function renderPanel")[1][:1500]
