"""A panel the builder computes but the page never places is invisible, and nothing else notices.

Each pack is two halves: a Python builder that computes the panels, and a `pack_<kind>.js` that lays them out
in tabs. The page draws what the layout names. Add a panel to the builder and forget the layout, and it is
computed on every run, carried in the file, and shown to nobody - with every test still green, because the
builder's own tests only look at the payload.

That happened twice while the AMR panels were being added. This file is the check: every panel id a pack
declares must appear in its layout, and every id the layout names must be one the pack declares.
"""
from __future__ import annotations

import re
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).parent))

from genosuv import dashboard                                           # noqa: E402

# Pack -> the fixture that gives it enough to build. The ids are declared whatever the data says, so the
# fixture only has to produce a pack, not a full set of ok panels.
PACKS = [
    ("lineage", "dashrun", "make_results", "results"),
    ("coverage", "covrun", "make", "results"),
    ("negatives", "negrun", "make_negatives_run", "results"),
    ("assays", "assay_fixture", "make_results", "res"),
    ("evolution", "evorun", "make_results", "results"),
    ("outcomes", "outrun", "make_outcomes_run", "results"),
    ("phylodynamics", "phyrun", "make_phylo_results", "results"),
    ("cohort", "cohortrun", "make_cohort_run", "results"),
    ("operations", "opsrun", "make_ops_run", "results"),
    ("amr", "amrrun", "make_amr_run", "results"),
    ("alignment", "dashrun", "make_results", "results"),
]
PANEL_ID = re.compile(r"\{\s*id\s*:\s*'([A-Za-z0-9_]+)'")
TABS = re.compile(r"GS\.pack\(\s*\{.*?\btabs\s*:\s*\[(.*?)\]\s*\}\s*\)", re.S)


COMPUTED = "Object.defineProperty"


def layout_ids(kind: str) -> set:
    """Every id named in the pack script's tab list, tab ids included; the caller filters.

    A pack whose panel names depend on the user's own data (the assay pack names a panel per assay) builds its
    layout from the payload at run time instead of listing ids. Those cannot drift apart, so there is nothing
    for this file to check and the test says so rather than pretending to have looked.
    """
    name = dashboard.JS_FILES.get(kind, f"pack_{kind}.js")
    path = Path(dashboard.DATA) / name
    if not path.is_file():
        pytest.skip(f"{name} is not in this checkout")
    text = path.read_text(encoding="utf-8")
    m = TABS.search(text)
    if not m:
        if COMPUTED in text and "tabs" in text:
            pytest.skip(f"{name} builds its layout from the payload, so the two cannot disagree")
        raise AssertionError(f"{name}: no GS.pack({{... tabs: [...]}}) could be found")
    return set(PANEL_ID.findall(m.group(1)))


@pytest.fixture(scope="module", params=PACKS, ids=[p[0] for p in PACKS])
def pack(request, tmp_path_factory):
    import importlib
    kind, module, fn, key = request.param
    try:
        m = importlib.import_module(module)
    except (ImportError, ModuleNotFoundError) as e:
        pytest.skip(f"fixture for {kind} unavailable: {e}")
    maker = getattr(m, fn)
    tmp = tmp_path_factory.mktemp("place_" + kind)
    fx = maker(tmp, "converged") if module == "phyrun" else maker(tmp)
    built = dashboard.build(fx[key], kind=kind, generated="2026-01-01 00:00")
    return kind, built


def test_every_panel_the_builder_computes_is_placed_on_the_page(pack):
    kind, built = pack
    placed = layout_ids(kind)
    for pk in built["packs"]:
        if pk["id"] != kind:
            continue                                                    # a page may carry more than one pack
        tabs = {t["id"] for t in pk["tabs"]}
        declared = {pid for t in pk["tabs"] for pid in t["panels"]}
        missing = sorted(declared - placed)
        assert not missing, (f"{kind}: computed on every run and shown to nobody, because pack_{kind}.js never "
                             f"places them: {missing}")
        unknown = sorted(placed - declared - tabs)
        assert not unknown, f"{kind}: pack_{kind}.js places panels the builder does not declare: {unknown}"


def test_a_panel_is_placed_in_exactly_one_tab(pack):
    """The same panel in two tabs would be drawn twice, with one copy's controls silently shadowing the other."""
    kind, built = pack
    for pk in built["packs"]:
        if pk["id"] != kind:
            continue
        seen: dict = {}
        for tab in pk["tabs"]:
            for pid in tab["panels"]:
                seen.setdefault(pid, []).append(tab["id"])
        twice = {pid: tabs for pid, tabs in seen.items() if len(tabs) > 1}
        assert not twice, f"{kind}: these panels are declared in more than one tab: {twice}"


def test_every_panel_the_builder_returns_is_declared_by_a_tab(pack):
    """A panel computed but named by no tab is the same waste, one step earlier."""
    kind, built = pack
    for pk in built["packs"]:
        if pk["id"] != kind:
            continue
        declared = {pid for t in pk["tabs"] for pid in t["panels"]}
        computed = set(pk["panels"])
        orphans = sorted(computed - declared)
        assert not orphans, f"{kind}: built but named by no tab: {orphans}"
        ghosts = sorted(declared - computed)
        assert not ghosts, f"{kind}: named by a tab but never built: {ghosts}"
