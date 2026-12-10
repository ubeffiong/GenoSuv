"""One sweep over every public pack: no small count, no sample or lab identifier, no filesystem path reaches the page payload.

A new pack that skips the disclosure rules fails here without anyone remembering to write its privacy test.
"""
import json
import re

import pytest

import cohortrun as CF
from genosuv import dashboard

COUNT_COLUMN = re.compile(r"^(n|count|cases|samples|genomes|carriers|patients|events|deaths)$", re.I)
PATH = re.compile(r"[A-Za-z]:\\|/mnt/[a-z]/|/home/[a-z]|/Users/[A-Za-z]|\\\\[A-Za-z]")


def small_counts(page):
    """(pack, panel, column, value) for every count column cell between 1 and k-1."""
    k = page["meta"]["k"]
    found = []
    for pk in page["packs"]:
        for pid, p in (pk.get("panels") or {}).items():
            t = p.get("table") or {}
            for ci, c in enumerate(t.get("columns") or []):
                if COUNT_COLUMN.match(str(c).strip()):
                    for r in t.get("rows") or []:
                        v = r[ci] if ci < len(r) else None
                        if isinstance(v, int) and not isinstance(v, bool) and 0 < v < k:
                            found.append((pk.get("id"), pid, c, v))
    return found


def public_blob(page):
    return json.dumps({k: v for k, v in page.items() if k != "_labels"})


@pytest.fixture(scope="module")
def page_and_fixture(tmp_path_factory):
    fx = CF.make_cohort_run(tmp_path_factory.mktemp("sweep"))
    return dashboard.build(fx["results"], "all"), fx


def test_no_count_below_k_in_any_public_pack(page_and_fixture):
    page, _ = page_and_fixture
    assert page["meta"]["k"] >= 3
    assert small_counts(page) == []


def test_no_identifier_or_path_in_the_public_payload(page_and_fixture):
    page, fx = page_and_fixture
    blob = public_blob(page)
    assert not PATH.search(blob), PATH.search(blob).group(0)
    assert "LAB/SECRET" not in blob
    for r in fx["rows"]:
        assert r["sample_id"] not in blob
    assert str(fx["results"]) not in blob


def test_internal_packs_are_not_in_the_public_bundle(page_and_fixture):
    page, _ = page_and_fixture
    assert "operations" not in {p.get("id") for p in page["packs"]}


def test_the_detector_itself_catches_a_planted_leak(page_and_fixture):
    page, _ = page_and_fixture
    bad = {"meta": {"k": 5}, "packs": [{"id": "x", "panels": {"p": {"table": {"columns": ["State", "Cases"], "rows": [["A", 2], ["B", 9]]}}}}]}
    assert small_counts(bad) == [("x", "p", "Cases", 2)]
    assert PATH.search(json.dumps({"p": "C:\\Users\\x\\data"})) and PATH.search("/mnt/f/GenoSuvData")
