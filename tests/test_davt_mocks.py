"""The standalone DAVT mock dashboards: generated output is fresh, self-contained, and names only real contract tables."""
import re
import subprocess
import sys
from pathlib import Path

from genosuv.davt import contract

ROOT = Path(__file__).resolve().parent.parent
MOCKS = ROOT / "docs" / "davt" / "mocks"
PLANNED_OK = {"GenomicTreeTips", "GenomicCladeSummary", "GenomicCoverageTrack"}  # keep in step with PLANNED in tools/build_davt_mocks.py


def test_generated_pages_are_fresh():
    r = subprocess.run([sys.executable, str(ROOT / "tools" / "build_davt_mocks.py"), "--check"], capture_output=True, text=True)
    assert r.returncode == 0, r.stdout[:300]


def test_pages_are_self_contained():
    pages = sorted(MOCKS.glob("*.html"))
    assert len(pages) >= 12
    for p in pages:
        t = p.read_text(encoding="utf-8")
        assert not re.search(r"(src|href)=\"https?://", t), p.name
        assert "fetch(" not in t and "XMLHttpRequest" not in t, p.name
        assert "MOCK" in t, p.name


def test_every_table_named_is_in_the_contract():
    names = set()
    for f in (MOCKS / "src" / "pages").glob("*.js"):
        names |= set(re.findall(r"\bGenomic[A-Z][A-Za-z]+\b", f.read_text(encoding="utf-8")))
    unknown = {n for n in names if n not in contract.TABLES} - PLANNED_OK
    assert not unknown, sorted(unknown)
