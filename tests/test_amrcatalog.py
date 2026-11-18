"""A catalogue row is a citable claim, so the fetcher is held to the source rather than to memory.

GenoSuv ships no resistance markers. What it can do is fetch a public list and write it as draft rows, and
this file checks the one parser it has: HIVDB's own mutation list, published by Stanford as `hivdb/hivfacts`
(The Unlicense). The rules being enforced:

* **Nothing is invented.** The parser reads the gene, position and amino acid from the list and the wildtype
  residue from the same release's reference sequence. It never writes an evidence tier the source did not
  state: HIVDB's list names no per-row evidence, so every row is `catalogue_listed`, never `clinical`.
* **A layout change breaks loudly.** A release that drops a file or renames a column raises, instead of
  producing a handful of rows nobody notices are missing.
* **One mutation is one marker.** A mutation listed for two drug classes is one row carrying both, not two
  rows that then collide in validation.
* **Tiers are read off the build.** A pathogen is tier A only when a reviewed row ships for it here.

The parser runs against small fixtures shaped like the real files. One test does reach the network, and is
skipped unless GENOSUV_NETWORK_TESTS is set, so the checked-in suite stays offline.
"""
from __future__ import annotations

import json
import os

import pytest

from genosuv import amrcatalog as A

GENES = [
    {"abstractGene": "PR", "name": "protease", "refSequence": "PQITLWQRPLVTIKIGGQLKEALLDTGADDTVLEEMSLPGRWKPKMIGGIGGFIKVRQYDQILIEICGHKAIGTVLVGPTPVNIIGRNLLTQIGCTLNF"},
    {"abstractGene": "RT", "name": "RT", "refSequence": "PISPIETVPVKLKPGMDGPKVKQWPLTEEKIKALVEICTEMEKEGKISKIGPENPYNTPVFAIKKKDSTKWRKLVDFRELNKRTQDFWEVQLGIPHPAGLKKKKSVTVLDVGDAYFSVPLDEDFRKYTAFTIPSINNETPGIRYQYNVLPQGWKGSPAIFQSSMTKILEPFRKQNPDIVIYQYMDDLYVGSDLEIGQHRTKIEELRQHLLRWGLTTPDKKHQKEPPFLWMGYELHPDKWTVQPIVLPEKDSWTVNDIQKLVGKLNWASQIYPGIKVRQLCKLLRGTKALTEVIPLTEEAELELAENREILKEPVHGVYYDPSKDLIAEIQKQGQGQWTYQIYQEPFKNLKTGKYARMRGAHTNDVKQLTEAVQKITTESIVIWGKTPKFKLPIQKETWETWWTEYWQATWIPEWEFVNTPPLVKLWYQLEKEPIVGAETFYVDGAANRETKLGKAGYVTNRGRQKVVTLTDTTNQKTELQAIYLALQDSGLEVNIVTDSQYALGIIQAQPDQSESELVNQIIEQLIKKEKVYLAWVPAHKGIGGNEQVDKLVSAGIRKVL"},
]
CLASSES = [{"name": "PI", "abstractGene": "PR", "fullName": "Protease Inhibitor"},
           {"name": "NRTI", "abstractGene": "RT", "fullName": "Nucleoside Reverse Transcriptase Inhibitor"},
           {"name": "NNRTI", "abstractGene": "RT", "fullName": "Non-nucleoside Reverse Transcriptase Inhibitor"}]
DRMS = ("drug_class,gene,position,aa\n"
        "PI,PR,30,N\n"
        "NRTI,RT,184,V\n"
        "NRTI,RT,184,I\n"
        "NNRTI,RT,184,I\n"                                           # the same mutation, a second drug class
        "NRTI,RT,67,-\n")


def fake_get(files=None):
    """A `get` that serves the three files the parser reads, so no test touches the network."""
    served = {A.HIVFACTS + "genes_hiv1.json": json.dumps(GENES),
              A.HIVFACTS + "drug-classes_hiv1.json": json.dumps(CLASSES),
              A.HIVFACTS + "drms_hiv1.csv": DRMS}
    served.update(files or {})

    def get(url):
        if url not in served:
            raise FileNotFoundError(url)
        return served[url]
    return get


def test_the_parser_takes_each_field_from_the_file_that_states_it():
    rows = {r["marker_id"]: r for r in A._parse_hivdb(fake_get(), A.SOURCES["hivdb"])}
    assert "PR:D30N" in rows, sorted(rows)                            # position 30 of the protease reference is D
    row = rows["PR:D30N"]
    assert (row["target_id"], row["position"], row["wildtype"], row["alt"]) == ("PR", 30, "D", "N")
    assert row["drug"] == "Protease Inhibitor"
    assert "hivfacts" in row["source"] and "PI" in row["source"]
    assert row["status"] == "draft"


def test_the_parser_never_states_evidence_the_source_did_not():
    rows = A._parse_hivdb(fake_get(), A.SOURCES["hivdb"])
    assert {r["evidence"] for r in rows} == {"catalogue_listed"}
    assert "catalogue_listed" in A.TIERS and "clinical" in A.TIERS
    for r in rows:
        assert "resistant" not in r["effect"].lower()                 # the row says what is listed, not what a drug will do


def test_a_mutation_listed_for_two_drug_classes_is_one_marker_with_both():
    rows = {r["marker_id"]: r for r in A._parse_hivdb(fake_get(), A.SOURCES["hivdb"])}
    both = rows["RT:M184I"]
    assert "Nucleoside" in both["drug"] and "Non-nucleoside" in both["drug"]
    assert "NRTI/NNRTI" in both["source"]
    usable, problems = A.validate(list(rows.values()))
    assert not problems and len(usable) == len(rows)                  # merging is what keeps validation clean


def test_a_deletion_at_a_target_site_is_kept_and_named_as_one():
    rows = {r["marker_id"]: r for r in A._parse_hivdb(fake_get(), A.SOURCES["hivdb"])}
    assert "RT:D67-" in rows
    assert "deletion" in rows["RT:D67-"]["effect"]


def test_a_release_that_changed_shape_raises_rather_than_returning_a_short_list():
    with pytest.raises(ValueError):
        A._parse_hivdb(fake_get({A.HIVFACTS + "genes_hiv1.json": "[]"}), A.SOURCES["hivdb"])
    with pytest.raises(ValueError):
        A._parse_hivdb(fake_get({A.HIVFACTS + "drms_hiv1.csv": "gene,position\nRT,184\n"}), A.SOURCES["hivdb"])


def test_a_position_past_the_end_of_the_protein_is_rejected_by_validation():
    bad = fake_get({A.HIVFACTS + "drms_hiv1.csv": "drug_class,gene,position,aa\nPI,PR,400,N\n"})
    rows = A._parse_hivdb(bad, A.SOURCES["hivdb"])
    assert rows[0]["wildtype"] == ""                                  # nothing is invented for a position off the end
    usable, problems = A.validate(rows, protein_lengths={"PR": 99})
    assert not usable and problems[0]["code"] == "position_out_of_range"


def test_fetch_writes_draft_rows_with_their_licence_and_a_sources_note(tmp_path):
    got = A.fetch("hivdb", get=fake_get(), dest=tmp_path)
    assert got["rows"] and not got["problems"]
    written = (tmp_path / "markers.tsv").read_text(encoding="utf-8")
    head = written.splitlines()[0].split("\t")
    assert head == list(A.COLUMNS)
    assert "draft" in written and "Unlicense" in written
    note = (tmp_path / "SOURCES.md").read_text(encoding="utf-8")
    assert "hivdb/hivfacts" in note or "HIV Drug Resistance Database" in note
    assert "not resistance" in note
    assert "reviewed" not in written.split("\n")[1].split("\t")[A.COLUMNS.index("status")]


def test_an_unregistered_source_is_refused_and_a_parserless_one_says_where_to_look(monkeypatch):
    """Every registered source has a parser today; a future one without must still say where to get it."""
    with pytest.raises(ValueError):
        A.fetch("not-a-source")
    assert set(A.SOURCES) <= set(A._PARSERS), "a registered source has no parser and no test covers it"

    monkeypatch.setitem(A.SOURCES, "future-db", dict(A.SOURCES["hivdb"], name="A Future Database",
                                                     url="https://example.org/future-db"))
    got = A.fetch("future-db", get=lambda *a, **k: (_ for _ in ()).throw(AssertionError("nothing may be fetched")))
    assert got["rows"] == [] and got["problems"][0]["code"] == "no_parser"
    assert "https://example.org/future-db" in got["problems"][0]["message"]


# ---------------------------------------------------------------- tiers, read off the build
def test_the_tier_says_what_this_build_holds_not_what_anyone_remembers(tmp_path, monkeypatch):
    monkeypatch.setattr(A, "DATA", tmp_path)
    tier, why = A.tier_of("hiv-1")
    assert tier == "B" and "fetch-catalogue" in why                   # a parser exists, nothing ships yet
    assert A.tier_of("lassa")[0] == "C"                               # no source registered at all
    A.fetch("hivdb", get=fake_get(), dest=tmp_path / "hiv-1")
    # five listed lines, four markers: RT M184I is listed for two drug classes and merged into one row
    assert A.tier_of("hiv-1") == ("B", "4 sourced row(s) ship for hiv-1, none reviewed yet")
    rows = A._read_tsv(tmp_path / "hiv-1" / "markers.tsv")
    text = (tmp_path / "hiv-1" / "markers.tsv").read_text(encoding="utf-8").replace("\tdraft\t", "\treviewed\t")
    (tmp_path / "hiv-1" / "markers.tsv").write_text(text, encoding="utf-8")
    assert rows and A.tier_of("hiv-1")[0] == "A"                      # a person marked them reviewed


def test_every_profile_gets_a_tier_and_a_reason():
    rows = A.status()
    assert rows and all(r["tier"] in A.TIER_MEANING and r["tier_reason"] for r in rows)
    assert {r["pathogen"] for r in rows if r["tier"] != "C"} >= {"hiv-1", "sars-cov-2"}


@pytest.mark.skipif(not os.environ.get("GENOSUV_NETWORK_TESTS"), reason="set GENOSUV_NETWORK_TESTS to fetch the real release")
def test_the_real_release_still_parses():
    """The one test that reaches Stanford's repository: the format we claim to read is the format published."""
    got = A.fetch("hivdb")
    assert len(got["rows"]) > 100 and not got["problems"]
    lengths = A.protein_lengths()
    usable, problems = A.validate(got["rows"], protein_lengths=lengths)
    assert len(usable) == len(got["rows"]), problems[:3]
