"""The shared table reader behaves as the nine copies did, and no module grows its own copy again."""
import re
from pathlib import Path

from genosuv.core.tsv import read_rows

ROOT = Path(__file__).resolve().parents[1] / "genosuv"
# modules whose readers are deliberately different (banner lines, delimiter sniffing) or that are the reader itself
ALLOW = {"core/tsv.py", "qreport.py", "demuxcompare.py"}


def _w(tmp_path, text, name="t.tsv"):
    p = tmp_path / name
    p.write_text(text, encoding="utf-8")
    return p


def test_plain_and_missing(tmp_path):
    p = _w(tmp_path, "a\tb\n1\t2\n")
    assert read_rows(p) == [{"a": "1", "b": "2"}]
    assert read_rows(tmp_path / "none.tsv") == []
    assert read_rows(_w(tmp_path, "", "e.tsv")) == []


def test_missing_not_ok_raises(tmp_path):
    try:
        read_rows(tmp_path / "none.tsv", missing_ok=False)
    except OSError:
        return
    raise AssertionError("expected OSError")


def test_comments_normalise_bom(tmp_path):
    p = tmp_path / "c.tsv"
    p.write_bytes("﻿# note\n Name \tVal\n x \t y \n".encode("utf-8"))
    assert read_rows(p, comments=True, normalise=True) == [{"name": "x", "val": "y"}]


def test_limit_and_tolerant(tmp_path):
    p = _w(tmp_path, "a\n1\n2\n3\n")
    assert len(read_rows(p, limit=2)) == 2
    assert read_rows(tmp_path / "x", missing_ok=False, tolerant=True) == []


def test_no_module_has_its_own_tsv_reader():
    bad = []
    for f in ROOT.rglob("*.py"):
        rel = f.relative_to(ROOT).as_posix()
        if rel in ALLOW:
            continue
        src = f.read_text(encoding="utf-8", errors="replace")
        for m in re.finditer(r"def (_?read_tsv|_read)\([^)]*\)[^\n]*:\r?\n((?:[ \t]+[^\n]*\r?\n)+)", src):
            if "DictReader" in m.group(2):
                bad.append(f"{rel}:{m.group(1)}")
    assert not bad, f"use genosuv.core.tsv.read_rows instead of: {bad}"


# ---------------------------------------------------------------- Newick, dates and pairwise distance (G7)
import ast
import datetime as dt

from genosuv import evolution, genomes, phylo
from genosuv.core.dates import iso_date
from genosuv.core.distance import pdist_pair, snp_distance
from genosuv.core.newick import parse_newick

# (relative path) -> why this module keeps its own reader on purpose. Adding an entry needs a reason that says how the behaviour differs.
NEWICK_ALLOW = {
    "core/newick.py": "the shared parser, which every other module imports",
    "studyio.py": "lossless dict reader for imported trees: keeps labels and branch lengths as the raw text so the tree can be written back "
                  "unchanged, and raises StudyInputError (phylo's parser returns objects with parent links, strips quotes and raises ValueError)",
}
DATE_NAMES = {"_date", "parse_date", "iso_date", "to_date", "_parse_date"}
DATE_ALLOW = {
    "core/dates.py": "the shared reader, which every other module imports",
    "context.py": "partial dates: 'YYYY' and 'YYYY-MM' are accepted and filled in (July / the 1st)",
    "dashboard/outcomes.py": "accepts four formats (ISO, d/m/Y, m/d/Y, Y/m/d), not only ISO",
    "metadata.py": "day-first workbook dates with Excel serials, ambiguity notes and month-only handling",
    "submission_ncbi.py": "not a parser: reformats the already-coarsened collection_month column for a submission file",
}
DIST_NAMES = {"snp_distance", "_snp_distance", "pdist", "_pdist", "pdist_pair", "hamming", "_hamming", "p_distance", "_p_distance"}
DIST_ALLOW = {
    "core/distance.py": "the shared implementation, which every other module imports",
    "davt/reference.py": "independent reference implementation used to cross-check the DAVT builders; sharing code would defeat the check",
}


def _defs(src):
    for node in ast.walk(ast.parse(src)):
        if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef)):
            yield node


def _scan(names, allow, needle=None, any_of=None):
    bad = []
    for f in ROOT.rglob("*.py"):
        rel = f.relative_to(ROOT).as_posix()
        if rel in allow:
            continue
        src = f.read_text(encoding="utf-8", errors="replace")
        try:
            nodes = list(_defs(src))
        except SyntaxError:
            continue                    # a file that does not parse is another test's failure, not a duplicate
        for node in nodes:
            seg = ast.get_source_segment(src, node) or ""
            if node.name in names and (needle is None or needle in seg) and (any_of is None or any(t in seg for t in any_of)):
                bad.append(f"{rel}:{node.name}")
    return bad


def test_allowlists_carry_reasons():
    for table in (NEWICK_ALLOW, DATE_ALLOW, DIST_ALLOW):
        assert all(len(why) > 20 for why in table.values())
        assert all((ROOT / rel).is_file() for rel in table), "an allowlisted file no longer exists: remove it"


def test_no_module_has_its_own_newick_parser():
    bad = _scan({"parse_newick", "_parse_newick", "read_newick", "_read_newick"}, NEWICK_ALLOW)
    assert not bad, f"use genosuv.core.newick.parse_newick instead of: {bad}"


def test_no_module_has_its_own_iso_date_reader():
    bad = _scan(DATE_NAMES, DATE_ALLOW, any_of=("fromisoformat", "strptime", "re.match", "re.fullmatch"))   # thin wrappers over iso_date are fine
    assert not bad, f"use genosuv.core.dates.iso_date instead of: {bad}"


def test_no_module_has_its_own_pairwise_acgt_distance():
    bad = _scan(DIST_NAMES, DIST_ALLOW, needle='in "ACGT"')
    assert not bad, f"use genosuv.core.distance instead of: {bad}"


def test_phylo_parser_is_the_core_one():
    assert phylo.parse_newick is parse_newick
    assert genomes.snp_distance is snp_distance


def test_iso_date_matches_the_old_readers():
    assert iso_date("2024-03-05T10:00") == dt.date(2024, 3, 5)
    assert iso_date(" 2024-03-05 ") == dt.date(2024, 3, 5)
    assert iso_date(" 2024-03-05", strip=False) is None      # the cohort pack never stripped
    assert iso_date(None) is None and iso_date("") is None and iso_date("2024-13-01") is None


def test_distance_primitives():
    assert snp_distance("ACGTN", "ACGAA") == (1, 4)
    assert pdist_pair("NNNN", "ACGT") == 1.0 and pdist_pair("NNNN", "ACGT", 0.75) == 0.75
    assert evolution._pdist("ACGT", "ACGA") == 0.25
