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


def _build(pack, module, fn, key, tmp):
    import importlib
    m = importlib.import_module(module)
    maker = getattr(m, fn)
    fx = maker(tmp, "converged") if module == "phyrun" else maker(tmp)
    return dashboard.build(fx[key], kind=pack, generated=FIXED), C.Results(fx[key])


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
