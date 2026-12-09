"""Shipped literature catalogues: every row is valid, drafted, and backed by a quote that names the substitution."""
import sys
from pathlib import Path

import pytest

from genosuv import amrcatalog as A

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))
import build_literature_catalogue as B  # noqa: E402


@pytest.mark.parametrize("pathogen", ["hbv"])
def test_every_row_has_a_quote_that_names_it(pathogen):
    d = A.DATA / pathogen
    rows = A._read_tsv(d / "markers.tsv")
    quotes: dict = {}
    for q in A._read_tsv(d / "evidence_quotes.tsv"):
        quotes.setdefault(q["marker_id"], []).append(q["quote"])
    usable, problems = A.validate(rows)
    assert problems == [] and len(usable) == len(rows) > 0
    for r in usable:
        assert r["status"] == "draft"
        assert r["marker_id"] in quotes, r["marker_id"]
        assert all(B.holds(q, r["wildtype"], r["position"], r["alt"]) for q in quotes[r["marker_id"]]), r["marker_id"]
        assert "pmc" in r["source"].lower() and r["licence"]


def test_the_quote_check_rejects_a_substitution_the_quote_does_not_name():
    q = "including T184A/C/F/G/I/L/M/S, S202C/G/I, and M250 I/L/V."
    assert B.holds(q, "T", 184, "C") and B.holds(q, "M", 250, "L")
    assert not B.holds(q, "T", 184, "V") and not B.holds(q, "S", 202, "A")
    assert B.holds("either A181 V or T substitutions", "A", 181, "T")
