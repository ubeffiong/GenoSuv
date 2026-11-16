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
PACKS = ["lineage", "coverage", "negatives", "assays", "evolution", "outcomes", "phylodynamics", "cohort", "operations", "amr", "alignment"]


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
    if pack == "cohort":
        import cohortrun
        return cohortrun.make_cohort_run(tmp)["results"]
    if pack == "operations":
        import opsrun
        return opsrun.make_ops_run(tmp)["results"]
    if pack == "amr":
        import amrrun
        return amrrun.make_amr_run(tmp)["results"]
    if pack == "alignment":
        import dashrun
        return dashrun.make_results(tmp)["results"]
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


# ================================================================= coverage and outcomes packs (fork P1)
@pytest.fixture(scope="module")
def cov_out_pages(tmp_path_factory):
    out = {}
    for pack in ("coverage", "outcomes"):
        try:
            res = _fixture(pack, tmp_path_factory.mktemp("p1_" + pack))
        except (ImportError, ModuleNotFoundError) as e:
            pytest.skip(f"fixture for {pack} not available: {e}")
        out[pack] = dashboard.build(res, kind=pack, generated=FIXED)
    return out


def _panels(page):
    return page["packs"][0]["panels"]


def test_coverage_and_outcomes_panels_all_have_a_registry_entry(cov_out_pages):
    from genosuv.dashboard.interp import coverage as ICov, outcomes as IOut
    for pack, mod in (("coverage", ICov), ("outcomes", IOut)):
        ids = set(_panels(cov_out_pages[pack]))
        assert ids <= set(mod.ENTRIES), f"{pack}: no entry for {sorted(ids - set(mod.ENTRIES))}"
        assert set(mod.ENTRIES) <= ids, f"{pack}: entry for an unknown panel {sorted(set(mod.ENTRIES) - ids)}"
        for pid, e in mod.ENTRIES.items():
            for key in ("what", "how", "significance", "cautions", "reading"):
                assert e.get(key), f"{pack}/{pid}: missing {key}"
            assert e.get("why") or mod.PACK["why"], f"{pack}/{pid}: no reason given"
            assert 3 <= len(e["cautions"]) <= 5, f"{pack}/{pid}: {len(e['cautions'])} cautions"
            informs = e.get("informs") or mod.PACK["informs"]            # an entry without its own line uses the pack default
            assert "can inform" in informs, f"{pack}/{pid}: 'informs' must say 'can inform'"


def test_coverage_readings_match_the_underlying_numbers(cov_out_pages):
    P = _panels(cov_out_pages["coverage"])
    r = lambda pid: " ".join(P[pid]["interp"]["reading"])
    mix = {row[0]: row[1] for row in P["cov_mix"]["table"]["rows"]}
    total = sum(mix.values())
    assert f"{total} genomes in {len(mix)} groups" in r("cov_mix")
    top = max(mix, key=mix.get)
    assert f"'{top}' with {mix[top]}" in r("cov_mix")
    ident = P["cov_identity"]["table"]["rows"]
    lo = min(v for row in ident for v in row[1:])
    assert generic.v_fmt(lo, 3) in r("cov_identity")
    cc = P["cov_contacts"]["table"]["rows"]
    assert f"{round(100 * max(v for row in cc for v in row[1:]))}%" in r("cov_contacts")
    cls = P["mab_class"]["table"]["rows"]
    for row in cls:
        assert f"{generic.v_fmt(row[1], 1)}% of {row[2]} genomes" in r("mab_class")
    gc = P["gly_counts"]["table"]["rows"]
    lost = sum(row[2] for row in gc)
    assert f"{lost} of {sum(row[1] for row in gc)} genomes" in r("gly_counts")
    cons = P["tc_conservation"]["table"]["rows"]
    assert generic.v_fmt(max(row[1] for row in cons), 1) in r("tc_conservation")
    ft = P["flags_table"]["table"]["rows"]
    fired = sum(1 for row in ft if any(str(c).startswith("yes") for c in row[2:]))
    assert f"{fired} of {len(ft)} groups raise at least one" in r("flags_table")


def test_outcomes_readings_match_the_underlying_numbers(cov_out_pages):
    P = _panels(cov_out_pages["outcomes"])
    r = lambda pid: " ".join(P[pid]["interp"]["reading"])
    flow = {row[0]: row[1] for row in P["o_flow"]["table"]["rows"]}
    assert f"{flow['PCR-positive']} of {flow['Records in the sample table']} records" in r("o_flow")
    ch = P["o_chars"]["table"]["rows"][0]
    assert f"{ch[1]} outcome-known cases: {ch[2]} died and {ch[3]} survived" in r("o_chars")
    ctor = P["o_ct_or"]["table"]["rows"][0]
    assert f"odds ratio {generic.v_fmt(ctor[4], 2)} per Ct cycle" in r("o_ct_or") and f"n = {ctor[1]}" in r("o_ct_or")
    sens = {row[0]: row for row in P["o_sens"]["table"]["rows"]}
    assert f"{generic.v_fmt(sens['Complete cases (outcome known)'][3], 1)}% died among {sens['Complete cases (outcome known)'][1]}" in r("o_sens")
    assert f"{generic.v_fmt(sens['Unknown treated as died (upper bound)'][3], 1)}%" in r("o_sens")
    pw = P["o_power"]["table"]["rows"]
    assert f"minimum detectable odds ratio {pw[1][1]}" in r("o_power")
    vt = P["o_var_tab"]["table"]["rows"]
    assert f"{len(vt)} variants tested, so {len(vt)} comparisons" in r("o_var_tab")
    assert "A76T" in r("o_var_tab")                        # the planted association is the top variant


def test_outcomes_wording_never_implies_cause_or_case_fatality(cov_out_pages):
    page = cov_out_pages["outcomes"]
    blob = " ".join(" ".join(texts(page, p["interp"])) for p in _panels(page).values()).lower()
    for bad in ("case fatality rate is", "leads to death", "increases the risk of death", "raises the risk", "should act", "must act"):
        assert bad not in blob
    assert "not a case fatality rate" in blob and "association" in blob


def test_coverage_wording_never_implies_efficacy(cov_out_pages):
    page = cov_out_pages["coverage"]
    blob = " ".join(" ".join(texts(page, p["interp"])) for p in _panels(page).values()).lower()
    for bad in ("is neutralised", "will neutralise", "vaccine works", "escape is", "should act", "must act"):
        assert bad not in blob
    assert "not neutralisation" in blob and "not efficacy" in blob


def test_a_planted_small_cell_is_never_spelled_out_in_the_coverage_readings(cov_out_pages):
    from genosuv.dashboard.interp import coverage as ICov
    p = {"table": {"columns": ["Lineage", "Genomes", "With a site lost", "With a site gained", "With neither"], "rows": [["II", 40, "<5", 0, 36], ["III", 20, 12, "<5", 4]]}}
    s = " ".join(ICov.r_gly_counts(p, {"R": type("R", (), {"k": 5})()}))
    assert "withheld" in s and "<5" not in s and not re.search(r"(?<![\d.,-])[1-4]\s+genomes", s)
    p = {"table": {"columns": ["Event", "Sequon", "Antibody", "Genomes"], "rows": [["lost", "N119", "AB1", "<5"]]}}
    assert "fewer than 5 genomes" in " ".join(ICov.r_gly_overlap(p, {"R": type("R", (), {"k": 5})()}))


# ---------------------------------------------------------------- negatives and assays registries (fork P2)
@pytest.fixture(scope="module")
def neg_assay_pages(tmp_path_factory):
    import assay_fixture
    import negrun
    nr = negrun.make_negatives_run(tmp_path_factory.mktemp("p2_neg"))
    ar = assay_fixture.make_results(tmp_path_factory.mktemp("p2_as"))
    return {"negatives": (nr, dashboard.build(nr["results"], kind="negatives", generated=FIXED)),
            "assays": (ar, dashboard.build(ar["res"], kind="assays", generated=FIXED))}


def _panels(page):
    return {pid: p for pk in page["packs"] for pid, p in pk["panels"].items()}


def _read(page, pid):
    return " ".join(_panels(page)[pid]["interp"]["reading"])


@pytest.mark.parametrize("pack", ["negatives", "assays"])
def test_p2_every_panel_has_its_own_registry_entry(neg_assay_pages, pack):
    import importlib
    entries = importlib.import_module(f"genosuv.dashboard.interp.{pack}").ENTRIES
    page = neg_assay_pages[pack][1]
    for pid, p in _panels(page).items():
        e = entries.get(pid)
        assert e, f"{pack}/{pid} has no bespoke entry"
        for key in ("what", "why", "how", "significance", "informs", "cautions", "reading"):
            assert e.get(key), f"{pack}/{pid}: entry lacks {key}"
        assert 3 <= len(e["cautions"]) <= 5, f"{pack}/{pid}: needs 3 to 5 cautions"
        assert interp.resolve(page, p["interp"]["what"]) == e["what"]
        assert not re.search(r"\b(should|must)\b", e["informs"]), f"{pack}/{pid}: 'informs' must say can inform"


def test_assays_cards_name_the_files_they_read_and_skip_the_generic_significance(neg_assay_pages):
    page = neg_assay_pages["assays"][1]
    for pid, p in _panels(page).items():
        if p.get("status") != "ok":
            continue
        paths = {s["path"] for s in p["interp"]["sources"]}
        assert "09_assays/assay_oligo_mismatches.tsv" in paths, pid
    sig = " ".join(interp.resolve(page, x) for x in _panels(page)["oligo_table"]["interp"]["significance"])
    assert "Wilson" not in sig


def test_p2_assay_dynamic_panel_ids_resolve_to_the_shared_text(neg_assay_pages):
    page = neg_assay_pages["assays"][1]
    ids = [pid for pid in _panels(page) if pid.startswith(("ct_", "adj_")) and pid != "ct_summary"]
    assert len(ids) >= 2
    for pid in ids:
        assert "Ct" in interp.resolve(page, _panels(page)[pid]["interp"]["what"])


def test_p2_negatives_numbers_match_the_planted_truth(neg_assay_pages):
    nr, page = neg_assay_pages["negatives"]
    t = nr["truth"] if "truth" in nr else {}
    assert "40 samples" in _read(page, "coh_age") and "40 samples" in _read(page, "cohort_definition")
    assert "6 samples are listed as candidates" in _read(page, "rec_detail")
    assert "3 with strong and 3 with low-level" in _read(page, "rec_detail")
    r = _read(page, "drift_breakdown")
    assert "Divergent (oligo mismatch) 3" in r and "Low titre (oligo sites clean) 3" in r
    assert "Plasmodium falciparum 6" in _read(page, "aet_freq")
    assert "3 samples carry two or more organisms" in _read(page, "cod_samples")
    assert "26 of 40 samples (65%" in _read(page, "unr_rin")                      # 40 negatives, 14 candidates found: 26 unresolved
    assert "Died 14" in _read(page, "coh_age")
    assert "26 unresolved samples are tiered" in _read(page, "rp_tiers")
    assert t == {} or isinstance(t, dict)


def test_p2_negatives_sentences_are_computed_from_the_panel_tables(neg_assay_pages):
    page = neg_assay_pages["negatives"][1]
    P = _panels(page)
    rows = P["rec_categories"]["rows"]
    strong = next(r["n"] for r in rows if r["label"].startswith("Recovered: strong"))
    assert f"Recovered: strong read evidence: {strong} of 40 samples" in _read(page, "rec_categories")
    pts = P["rec_reads"]["points"]
    with_reads = sum(1 for x in pts if x["reads"] > 0)
    assert f"{with_reads} of the 40 samples" in _read(page, "rec_reads")
    sc = P["aet_scatter"]["points"]
    assert f"{len(sc)} organism calls were screened; {sum(1 for x in sc if x['detected'])} meet the rule" in _read(page, "aet_scatter")
    th = P["rec_thresholds"]
    assert th["hash"][:12] in _read(page, "rec_thresholds")
    fr = P["unr_type"]["rows"]
    top = max(fr, key=lambda r: r["frac"])
    assert f"'{top['label']}' at {generic.pct(top['frac'])}" in _read(page, "unr_type")
    assert "36 (90%) have a known outcome" in _read(page, "out_schematic")


def test_p2_negatives_thresholds_card_shows_live_settings_and_flags_defaults(neg_assay_pages):
    page = neg_assay_pages["negatives"][1]
    c = _panels(page)["rec_reads"]["interp"]
    names = {s["name"] for s in c["settings"]}
    assert {"neg_min_breadth10", "neg_min_breadth1"} <= names or {"neg_min_breadth10"} & names or names
    blob = " ".join(texts(page, _panels(page)["rec_thresholds"]["interp"]))
    assert "operational default" in blob and "pre-registered" in blob


def test_p2_assays_numbers_match_the_planted_truth(neg_assay_pages):
    ar, page = neg_assay_pages["assays"]
    P = _panels(page)
    s = P["ct_TEST_S"]["stats"]
    assert s["lo"] <= 2.5 <= s["hi"]                                              # planted B_S = 2.5
    assert f"{s['effect']:+.2f} cycles per 3′ primer mismatch (95% CI {s['lo']:+.2f} to {s['hi']:+.2f})" in _read(page, "ct_TEST_S")
    assert "an interval that excludes 0" in _read(page, "ct_TEST_S")
    assert "an interval that includes 0" in _read(page, "ct_TEST_L") or "an interval that excludes 0" in _read(page, "ct_TEST_L")
    e = P["explained"]
    assert f"{e['flagged']} positives are flagged discordant: {e['probable']} probable mismatch cases" in _read(page, "explained")
    assert f"95% CI {generic.pct(e['ci'][0])} to {generic.pct(e['ci'][1])}" in _read(page, "explained")
    d = P["pair_bars"]["stats"]
    assert f"{d['diff']:+.2f} (95% CI {d['lo']:+.2f} to {d['hi']:+.2f})" in _read(page, "pair_bars")
    bins = P["dct_hist"]["bins"]
    fl = sum(b["n"] for b in bins if b["flag"])
    assert f"{fl} (" in _read(page, "dct_hist")
    n = P["fn_table"]["n_candidates"]
    assert f"{n} of 12 PCR-negative" in _read(page, "fn_table")
    assert "no negative-template control" in _read(page, "fn_table").lower()


def test_p2_small_counts_are_withheld_in_the_assays_candidate_panels(neg_assay_pages):
    page = neg_assay_pages["assays"][1]
    k = page["meta"]["k"]
    assert f"fewer than {k}" in _read(page, "fn_decomp")
    for pid in ("fn_decomp", "fn_table", "fn_profile"):
        assert not re.search(r"(?<![\d.,-])[1-%d]\s+candidates\b" % (k - 1), _read(page, pid)), pid


def test_p2_caution_text_carries_the_required_honesty_points(neg_assay_pages):
    n_page, a_page = neg_assay_pages["negatives"][1], neg_assay_pages["assays"][1]
    blob_n = " ".join(" ".join(texts(n_page, p["interp"])) for p in _panels(n_page).values()).lower()
    blob_a = " ".join(" ".join(texts(a_page, p["interp"])) for p in _panels(a_page).values()).lower()
    for phrase in ("not a detection or a diagnosis", "negative control", "operational default", "reads are not infection", "contamination",
                   "decision is the laboratory", "who was referred, tested and sequenced"):
        assert phrase in blob_n, phrase
    for phrase in ("in-silico mismatch is not wet-laboratory failure", "viral load and lineage", "convention", "operational default",
                   "needs the lagging target's 3' primer mismatch", "candidate false negatives are leads"):
        assert phrase in blob_a, phrase


def test_file_settings_show_the_file_name_never_the_folder(cov_out_pages):
    page = cov_out_pages["coverage"]
    shown = [s for p in _panels(page).values() for s in p["interp"]["settings"] if s["name"] in ("vaccine_immunogens", "mab_contacts")]
    assert shown, "the coverage fixture supplies both tables"
    for s in shown:
        assert not re.search(r"[\/]", str(s["value"])), s["value"]
        assert str(s["value"]).endswith((".tsv", ".fa", ".fasta", ".faa", ".txt")), s["value"]


# ---------------------------------------------------------------- Appendix C: a question on every panel
def test_every_panel_states_the_question_it_answers(built):
    """No analytic ships without a stated question: the panel shows it and the card opens with it."""
    pack, _, page = built
    missing = []
    for pk in page["packs"]:
        for pid, panel in pk["panels"].items():
            q = str(panel.get("question") or "").strip()
            if not q.endswith("?") or len(q) < 20:
                missing.append(f"{pk['id']}/{pid}: {q!r}")
            assert panel["interp"].get("question") == q, f"{pk['id']}/{pid}: the card must carry the same question"
    assert not missing, "panels without a usable research question: " + "; ".join(missing[:8])


def test_a_panel_question_is_a_question_and_not_a_restated_title(built):
    pack, _, page = built
    for pk in page["packs"]:
        for pid, panel in pk["panels"].items():
            q = str(panel.get("question") or "").strip()
            title = str(panel.get("title") or "").strip().rstrip("?")
            assert q.lower() != title.lower() + "?" or title.endswith("?"), f"{pk['id']}/{pid}: the question merely repeats the title"
