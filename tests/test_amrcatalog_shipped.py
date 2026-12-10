"""What actually ships in the drug-target catalogue, and what must never ship.

The catalogue is the one place in this project where a wrong number would read as a clinical claim, so the
rows that ship are checked here rather than trusted. Three properties matter, and each is a line somebody
could cross by accident:

* **Nothing ships reviewed.** `write_catalogue` writes `draft` and says review is a person's decision. A
  future change that flipped rows to `reviewed` - or a fetch run with a helpful `--mark-reviewed` added -
  would turn an unchecked download into a clinical-sounding catalogue. The test fails if any shipped row
  says `reviewed` without a human having edited it in.
* **Every row carries its provenance.** A row without a citation and a licence cannot be defended or
  redistributed, and the validator already rejects it; this checks the shipped file really passed that.
* **Only redistributable sources ship.** Two of the four registered sources do not clearly permit
  redistribution. Their rows may be fetched to a folder of the user's choosing and must not appear here.

It also pins the thing a packaging change breaks silently: the catalogue is data, and data ships only if
`pyproject.toml` says so. Without that line the code that reads the rows installs and the rows do not, and
every pathogen quietly drops back to tier C.
"""
from __future__ import annotations

import tomllib
from pathlib import Path

import pytest

from genosuv import amrcatalog as AC

ROOT = Path(__file__).resolve().parent.parent
SHIPPED = sorted(d.name for d in AC.DATA.iterdir() if d.is_dir()) if AC.DATA.is_dir() else []


def test_a_catalogue_ships_at_all():
    """The AMR screen with no catalogue is honest but inert, which is not a shipped feature."""
    assert SHIPPED, ("no drug-target catalogue ships: genosuv/data/amr is empty, so every pathogen is "
                     "tier C and the screen has nothing to look at")


@pytest.mark.parametrize("pathogen", SHIPPED or ["none"])
def test_every_shipped_row_passes_the_validator_it_was_written_by(pathogen):
    if not SHIPPED:
        pytest.skip("no catalogue ships")
    got = AC.load(pathogen)
    usable, problems = AC.validate(got["markers"])
    assert not problems, f"{pathogen}: {problems[:3]}"
    assert len(usable) == len(got["markers"])


@pytest.mark.parametrize("pathogen", SHIPPED or ["none"])
def test_nothing_ships_marked_reviewed(pathogen):
    """Review is a person reading the source, not a step in a download."""
    if not SHIPPED:
        pytest.skip("no catalogue ships")
    got = AC.load(pathogen)
    assert got["reviewed"] == [], (
        f"{pathogen}: {len(got['reviewed'])} row(s) ship as reviewed. If a person really checked them "
        "against the source, say so in SOURCES.md and update this test deliberately.")
    assert len(got["draft"]) == len(got["markers"])


@pytest.mark.parametrize("pathogen", SHIPPED or ["none"])
def test_every_shipped_row_carries_a_citation_and_a_licence(pathogen):
    if not SHIPPED:
        pytest.skip("no catalogue ships")
    got = AC.load(pathogen)
    missing = [r["marker_id"] for r in got["markers"]
               if not str(r.get("source", "")).strip() or not str(r.get("licence", "")).strip()]
    assert not missing, f"{pathogen}: rows without a source or licence: {missing[:5]}"


@pytest.mark.parametrize("pathogen", SHIPPED or ["none"])
def test_a_shipped_catalogue_explains_where_it_came_from(pathogen):
    if not SHIPPED:
        pytest.skip("no catalogue ships")
    got = AC.load(pathogen)
    note = got["sources_note"]
    assert note, f"{pathogen}: no SOURCES.md ships beside the rows"
    for needle in ("Source:", "Licence:", "draft"):
        assert needle in note, f"{pathogen}: SOURCES.md does not say {needle}"
    assert "not resistance" in note, f"{pathogen}: SOURCES.md does not say variation is not resistance"


@pytest.mark.parametrize("pathogen", SHIPPED or ["none"])
def test_a_shipped_catalogue_lifts_the_pathogen_off_the_bottom_tier(pathogen):
    if not SHIPPED:
        pytest.skip("no catalogue ships")
    tier, why = AC.tier_of(pathogen)
    assert tier in ("A", "B"), f"{pathogen}: rows ship and the tier is still {tier} ({why})"
    assert tier == "B", (f"{pathogen}: tier A claims a reviewed catalogue; nothing shipped here is "
                         f"reviewed ({why})")


def test_no_row_from_a_source_that_may_not_be_redistributed_ships():
    """Two of the four registered sources do not clearly permit redistribution."""
    closed = {sid: s for sid, s in AC.SOURCES.items() if not s.get("redistributable")}
    assert closed, "the registry no longer has a non-redistributable source; this test needs rewriting"
    names = {s["name"] for s in closed.values()}
    for pathogen in SHIPPED:
        for row in AC.load(pathogen)["markers"]:
            source = str(row.get("source", ""))
            for name in names:
                assert name not in source, f"{pathogen}: {row['marker_id']} came from {name}"


def test_the_shipped_catalogue_is_declared_as_package_data():
    """Data ships only if pyproject says so; without the line the rows vanish from an install."""
    config = tomllib.loads((ROOT / "pyproject.toml").read_text(encoding="utf-8"))
    patterns = config["tool"]["setuptools"]["package-data"]["genosuv"]
    assert any(p.startswith("data/amr") for p in patterns), (
        "genosuv/data/amr is not in package-data, so a non-editable install would ship the code that reads "
        "the catalogue and none of its rows")


def test_every_shipped_pathogen_is_one_the_registry_knows():
    known = {s["pathogen"] for s in AC.SOURCES.values()}
    for pathogen in SHIPPED:
        # a registered fetchable source, or a literature catalogue whose every row has its quote in evidence_quotes.tsv
        literature = (AC.DATA / pathogen / "evidence_quotes.tsv").is_file()
        assert pathogen in known or literature, (f"a catalogue ships for '{pathogen}' but no registered source covers it "
                                                 "and it has no evidence_quotes.tsv; where did those rows come from?")


def test_a_pathogen_with_no_catalogue_still_says_so_honestly():
    """The empty state has to stay a statement about this build, never about the virus."""
    got = AC.load("measles")
    assert got["markers"] == []
    assert "not a statement that this virus has no" in got["empty_reason"]
    tier, _ = AC.tier_of("measles", got)
    assert tier == "C"
