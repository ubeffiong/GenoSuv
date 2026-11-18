"""One rule for the whole dashboard: nothing a page shows may reveal a count the page withheld.

Each pack tests its own masking. This file is the rule the dashboard as a whole cannot break. It walks every
panel of every pack built from the project's fixtures and asks three things of each table and grid:

1. **Nothing names a person.** No sample identifier, laboratory identifier, path, host name or sequence.
2. **A withheld cell stays withheld.** A cell printed as `<k` is never recoverable by subtracting the cells
   around it from a total that is also shown. This is the differencing attack the privacy rules are written
   against, and it is the reason a pooled remainder must itself reach k.
3. **A shown count is either zero or at least k.** A count between 1 and k-1 is never printed anywhere.
"""
import json
import re
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).parent))

from genosuv import dashboard                                            # noqa: E402
from genosuv.dashboard import common as C                                # noqa: E402

FIXED = "2026-01-01 00:00"
# Every pack, with the fixture that gives it something to show.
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
MASK = re.compile(r"^<\s*(\d+)$")
PATHS = re.compile(r"[A-Za-z]:[\\/]|/home/|/Users/|/mnt/|\\\\[A-Za-z0-9]")
# A stretch of sample sequence would be long. A primer or probe from the user's own assay table is short
# and is the subject of its panel, so the line sits above any oligo and below any genome fragment.
SEQUENCE = re.compile(r"^[ACGTN]{60,}$", re.I)
TAB, NL = chr(9), chr(10)


def _build(pack, module, fn, key, tmp):
    import importlib
    m = importlib.import_module(module)
    maker = getattr(m, fn)
    fx = maker(tmp, "converged") if module == "phyrun" else maker(tmp)
    _enrich(pack, fx)
    return dashboard.build(fx[key], kind=pack, generated=FIXED), C.Results(fx[key])


def _enrich(pack: str, fx: dict) -> None:
    """Give the fixtures the optional inputs the newer panels need.

    A panel that reports "not assessed" has no table, so it passes every rule here by having nothing to
    disclose. That is not the same as being safe. These inputs turn the panels that read optional steps - the
    case-count denominators, the structure view, the selection fit and the bacterial elements - into panels
    with real tables, so the four rules below actually look at them.
    """
    import json

    res = Path(fx.get("results", ""))
    if pack in ("lineage", "alignment"):
        run = Path(fx.get("run", res.parent))
        # Reported cases with a place column, so the by-place coverage panel has a denominator to divide by.
        lines = ["date,cases,state"]
        for month in range(1, 13):
            for place, n in (("Bauchi", 60), ("Plateau", 90), ("Gombe", 25), ("Taraba", 10), ("Yobe", 40)):
                lines.append(f"2023-{month:02d}-15,{n},{place}")
        (run / "cases.csv").write_text(NL.join(lines) + NL, encoding="utf-8")
        params_file = run / "params_used.json"
        if params_file.is_file():
            params = json.loads(params_file.read_text(encoding="utf-8"))
            params["case_counts"] = str(run / "cases.csv")
            params_file.write_text(json.dumps(params), encoding="utf-8")
        # A backbone trace, with one residue carried by a small cell so the mask has something to hide.
        d = res / "10_gpc" / "structure"
        d.mkdir(parents=True, exist_ok=True)
        rows = []
        for i in range(1, 41):
            n = "9" if i % 7 == 0 else ("2" if i % 13 == 0 else "")
            f = "0.3" if i % 7 == 0 else ("0.07" if i % 13 == 0 else "")
            rows.append(TAB.join([str(i), str(i + 7), "ALA", f"{i}.0", "0.0", "0.0", n, f]))
        (d / "gpc_structure_trace.tsv").write_text(
            TAB.join(["pos", "res", "name", "x", "y", "z", "n", "f"]) + NL + NL.join(rows) + NL, encoding="utf-8")
        (d / "gpc_structure_status.json").write_text(json.dumps(
            {"chain": "A", "residues": 40, "sites_matched": 8, "sites_unmatched": [], "skipped_insertions": [],
             "offset": 7, "k": 5, "samples": 30, "source": "fixture.pdb"}), encoding="utf-8")
    if pack == "amr":
        import amrrun
        sel = res / "21_gpc_selection"
        sel.mkdir(parents=True, exist_ok=True)
        site_rows = [TAB.join(["FEL", str(amrrun.MARKER_POS), "0.21", "4.80", "22.8", "0.004", "0.01", "positive"]),
                     TAB.join(["MEME", str(amrrun.MARKER_POS), "0.21", "4.80", "22.8", "0.004", "0.01", "not_significant"])]
        (sel / "selection_sites.tsv").write_text(
            TAB.join(["method", "site", "alpha_dS", "beta_dN", "dn_ds", "p", "q", "verdict"]) + NL
            + NL.join(site_rows) + NL, encoding="utf-8")
        (sel / "dnds.tsv").write_text(TAB.join(["region", "start", "end", "dn_ds", "pairs_used"]) + NL
                                      + TAB.join(["synthetic polymerase", "1", "400", "0.42", "100"]) + NL,
                                      encoding="utf-8")
        af = res / "32_amrfinder"
        af.mkdir(parents=True, exist_ok=True)
        (af / "amrfinder_elements.tsv").write_text(
            TAB.join(["symbol", "class", "subtype", "name", "samples", "searched", "share", "complete", "partial",
                      "median_identity", "methods"]) + NL
            + TAB.join(["blaTEM-156", "BETA-LACTAM", "AMR", "class A beta-lactamase", "9", "12", "0.75", "9", "1",
                        "99.8", "ALLELEP (9)"]) + NL, encoding="utf-8")
        (af / "amrfinder_status.json").write_text(json.dumps(
            {"searched": 12, "k": 5, "with_a_hit": 10, "elements_seen": 4, "elements_shown": 1,
             "elements_withheld": 3}), encoding="utf-8")


@pytest.fixture(scope="module", params=PACKS, ids=[p[0] for p in PACKS])
def page(request, tmp_path_factory):
    pack, module, fn, key = request.param
    try:
        built, R = _build(pack, module, fn, key, tmp_path_factory.mktemp("disc_" + pack))
    except (ImportError, ModuleNotFoundError) as e:                      # a fixture that is not in this checkout
        pytest.skip(f"fixture for {pack} unavailable: {e}")
    return pack, built, R


def _tables(panel):
    """Every table-shaped thing a panel carries, whatever key it hangs on."""
    for key, value in panel.items():
        if isinstance(value, dict) and isinstance(value.get("columns"), list) and isinstance(value.get("rows"), list):
            yield key, value


def _cells(table):
    for row in table["rows"]:
        for value in row:
            yield value


# The panels the enrichment above exists to switch on. A rule that silently stops looking at a panel is worse
# than no rule, so this is checked before the rules are applied rather than left to be noticed later.
ENRICHED = {
    "lineage": ("cases_vs_seq", "cases_by_place", "gpc_structure"),
    "amr": ("amr_selection", "amr_bacterial_genes"),
}


def test_the_optional_panels_are_switched_on_so_the_rules_below_look_at_them(page):
    pack, built, R = page
    want = ENRICHED.get(pack)
    if not want:
        pytest.skip(f"{pack} has no optional panel to switch on")
    panels = {pid: p for pk in built["packs"] for pid, p in pk["panels"].items()}
    missing = [pid for pid in want if pid not in panels]
    assert not missing, f"{pack}: the pack no longer has {missing}"
    blocked = {pid: panels[pid].get("need") for pid in want if panels[pid]["status"] != "ok"}
    assert not blocked, f"{pack}: the fixture no longer feeds these panels: {blocked}"
    for pid in want:
        table = panels[pid].get("table") or {}
        assert table.get("rows"), f"{pack}/{pid}: ok with no rows, so the rules have nothing to check"


def test_no_panel_names_a_person_or_a_place_on_disk(page):
    pack, built, R = page
    ids = {str(r.get("sample_id", "")) for r in R.table if r.get("sample_id")}
    labs = {str(r.get("lab_id", "")) for r in R.table if r.get("lab_id")}
    blob = json.dumps(built, default=str)
    leaked_labs = sorted(l for l in labs if l and re.search(r"(?<![\w.\-/])" + re.escape(l) + r"(?![\w.\-/])", blob))
    assert not leaked_labs, f"{pack}: laboratory identifiers on the page: {leaked_labs[:3]}"
    assert not PATHS.search(blob), f"{pack}: a filesystem path reached the page"
    for pk in built["packs"]:
        for pid, panel in pk["panels"].items():
            for key, table in _tables(panel):
                for value in _cells(table):
                    text = str(value)
                    assert not SEQUENCE.match(text), f"{pack}/{pid}.{key}: a nucleotide sequence is in the table"
                    # Only a string cell can be an identifier. In some fixtures the sample ids are bare
                    # numbers, so a count of 110 is not a sample called "110".
                    if isinstance(value, str) and value in ids:
                        assert False, f"{pack}/{pid}.{key}: a sample identifier is in the table"


def test_no_count_of_people_by_a_person_attribute_falls_between_one_and_k(page):
    """The rule the framework states: a count of people by place, period, lineage or another attribute of the
    person is pooled below k. Laboratory measurements of a sample (QC tiers, failure reasons, Ct bands, screen
    results) are explicitly not covered, and neither are counts of things that are not people at all: pairs in
    a distance bin, positions on a genome, or the sample sizes along a rarefaction curve.
    """
    pack, built, R = page
    offenders = []
    for pk in built["packs"]:
        if pk.get("tier") == "internal":
            continue                                                     # operational counts are not counts of people
        for pid, panel in pk["panels"].items():
            for key, table in _tables(panel):
                lower = [str(c).strip().lower() for c in table["columns"]]
                if not any(_is_person_attribute(c) for c in lower):
                    continue                                             # no person attribute in this table at all
                for row in table["rows"]:
                    for col, value in zip(lower, row):
                        if not _counts_people(col) or not isinstance(value, int) or isinstance(value, bool):
                            continue
                        if 0 < value < R.k:
                            offenders.append(f"{pack}/{pid}.{key}[{col}]={value}")
    assert not offenders, "counts of people by a person attribute, between 1 and k-1: " + "; ".join(sorted(offenders)[:8])


def _is_person_attribute(column: str) -> bool:
    """Does this column group people by something about them, rather than by a measurement of their sample?"""
    return any(w == column or w in column for w in
               ("state", "lga", "place", "zone", "period", "quarter", "month", "year", "lineage", "group",
                "clade", "cluster", "outcome", "age", "sex"))


def _counts_people(column: str) -> bool:
    """Is this column a count of people or their samples, rather than of reads, tasks, sites or pairs?"""
    person = ("genome", "sample", "case", "carrier", "record", "patient", "death", "survivor")
    not_person = ("task", "read", "library", "run", "position", "residue", "site", "bin", "pair",
                  "threshold", "origin", "oligo", "window", "call")
    return any(w in column for w in person) and not any(w in column for w in not_person)


def test_a_withheld_cell_cannot_be_recovered_from_the_row_it_sits_in(page):
    """The differencing attack: a masked cell plus a shown total must never leave one unknown."""
    pack, built, R = page
    offenders = []
    for pk in built["packs"]:
        for pid, panel in pk["panels"].items():
            for key, table in _tables(panel):
                total_col = _total_column(table["columns"])
                if total_col is None:
                    continue
                for row in table["rows"]:
                    masked = [i for i, v in enumerate(row) if MASK.match(str(v).strip())]
                    if len(masked) != 1:
                        continue                                        # nothing masked, or more than one unknown
                    parts = [v for i, v in enumerate(row)
                             if i not in masked and i != total_col and isinstance(v, int) and not isinstance(v, bool)]
                    if len(parts) < 2:
                        continue                                        # one subset beside a denominator is not a partition
                    known = sum(parts)
                    total = row[total_col]
                    if isinstance(total, int) and not isinstance(total, bool) and 0 < total - known < R.k:
                        offenders.append(f"{pack}/{pid}.{key}: a masked cell is {total - known} by subtraction")
    assert not offenders, "masked cells recoverable by subtraction: " + "; ".join(sorted(offenders)[:8])


def _total_column(columns: list):
    for i, col in enumerate(columns):
        name = str(col).strip().lower()
        if name in ("total", "genomes", "samples", "cases", "records", "n", "readable genomes", "callable"):
            return i
    return None


def test_every_pack_states_its_small_cell_limit_somewhere(page):
    """A reader must be able to learn what was withheld and why, from the page itself.

    An internal page pools nothing, by design: its counts are of tasks, libraries and gates rather than of
    people. What it owes the reader instead is to say plainly that it is internal."""
    pack, built, R = page
    blob = json.dumps(built, default=str).lower()
    if all(pk.get("tier") == "internal" for pk in built["packs"]):
        assert "internal" in blob, f"{pack}: an internal page must say so"
        return
    assert f"k={R.k}" in blob or "small-cell" in blob or "fewer than k" in blob or "below k" in blob, \
        f"{pack}: the page never says that small counts are withheld"
