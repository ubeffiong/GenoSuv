"""Two more public sources, parsed against their real shapes rather than a guess.

GenoSuv ships no resistance markers. What it can do is fetch a public list and write it as draft rows, and
each source needs its own parser because each publishes something different. The two added here are chosen
because they say something about a single substitution:

* **CoV-RDB** records substitutions that arose in culture under a named antiviral. Its fold-change tables are
  about whole isolates carrying many substitutions at once, so reading a fold change as belonging to one of
  them would be inventing a claim; the parser leaves those alone and says so.
* **HCV-GLUE** publishes the geno2pheno rule table. Most rules name one substitution; the rest name two
  together, a deletion, or any residue at a position. Those are not markers on their own, so they come back as
  problems rather than being split into something the source never said.

Licences differ, and that decides what may be shipped rather than merely fetched: the HCV rules carry no
stated licence, so they can be fetched to a folder of the user's choosing and are refused a place in the
catalogue GenoSuv distributes.

The offline tests run against fixtures shaped like the real files. Two tests reach the real repositories and
are skipped unless GENOSUV_NETWORK_TESTS is set.
"""
from __future__ import annotations

import json
import os

import pytest

from genosuv import amrcatalog as A

NL = chr(10)
TAB = chr(9)

COMPOUNDS = "drug_name,abbreviation_name" + NL + "Nirmatrelvir,NTV" + NL + "Remdesivir,RDV" + NL
SYNONYMS = "gene,synonym" + NL + "_3CLpro,3CLpro" + NL + "_3CLpro,nsp5" + NL + "PLpro,nsp3" + NL
REF_AA = ("gene,position,amino_acid,codon" + NL
          + "_3CLpro,50,L,CTT" + NL + "_3CLpro,166,E,GAA" + NL + "RdRP,480,F,TTT" + NL)
TREE = json.dumps({"tree": [
    {"path": "tables/invitro_selection_results/alpha22-invitro.csv"},
    {"path": "tables/invitro_selection_results/beta23-invitro.csv"},
    {"path": "tables/rx_fold/ignored-fold.csv"},
]})
ALPHA = ("ref_name,rx_name,backbone,gene,position,amino_acid,section,date_added" + NL
         + "Alpha22,Nirmatrelvir,Wuhan-Hu-1,3CLpro,50,F,Figure 1,2022-01-01" + NL      # a synonym of _3CLpro
         + "Alpha22,NTV,Wuhan-Hu-1,_3CLpro,166,V,Figure 1,2022-01-01" + NL             # the same gene, by abbreviation
         + "Alpha22,Bamlanivimab,Wuhan-Hu-1,S,484,K,Figure 2,2022-01-01" + NL)         # an antibody, not a compound
BETA = ("ref_name,rx_name,backbone,gene,position,amino_acid,section,date_added" + NL
        + "Beta23,Remdesivir,Wuhan-Hu-1,RdRP,480,L,Table 1,2023-01-01" + NL
        + "Beta23,Nirmatrelvir,Wuhan-Hu-1,nsp5,50,F,Table 2,2023-01-01" + NL)          # same marker, second study

HCV = (TAB.join(["Drugs", "Region", "Rule Definitions", "Rule for Subtype", "Predictions", "Reference"]) + NL
       + TAB.join(["Asunaprevir", "NS3", "36A", "1a", "possibly resistant", "McPhee et al. 2012"]) + NL
       + TAB.join(["Boceprevir", "NS3", "36A", "1b", "resistant", "Susser et al. 2009"]) + NL
       + TAB.join(["Daclatasvir", "NS5A", "93H", "1b", "resistant", "Fridell et al. 2011"]) + NL
       + TAB.join(["Asunaprevir", "NS3", "41R and 80R", "1a", "resistant", "A study"]) + NL
       + TAB.join(["Grazoprevir", "NS3", "168any", "1a", "resistant", "Another study"]) + NL
       + TAB.join(["", "", "", "", "", ""]) + NL)


def covdb_get(overrides=None):
    served = {A.COVDB_RAW + "tables/compounds.csv": COMPOUNDS,
              A.COVDB_RAW + "tables/gene_synonyms.csv": SYNONYMS,
              A.COVDB_RAW + "tables/ref_amino_acid.csv": REF_AA,
              A.COVDB_TREE: TREE,
              A.COVDB_RAW + "tables/invitro_selection_results/alpha22-invitro.csv": ALPHA,
              A.COVDB_RAW + "tables/invitro_selection_results/beta23-invitro.csv": BETA}
    served.update(overrides or {})

    def get(url):
        if url not in served:
            raise FileNotFoundError(url)
        return served[url]
    return get


def hcv_get(text=HCV):
    def get(url):
        assert url == A.HCVGLUE_RULES, url
        return text
    return get


# ---------------------------------------------------------------- CoV-RDB
def test_only_antiviral_compounds_are_read_not_antibodies():
    rows = {r["marker_id"]: r for r in A._parse_covdb(covdb_get(), A.SOURCES["cov-rdb"])}
    assert "S:X484K" not in str(rows)                                  # the antibody arm contributes nothing
    assert set(rows) == {"_3CLpro:L50F", "_3CLpro:E166V", "RdRP:F480L"}
    assert all(r["evidence"] == "in_vitro_selection" for r in rows.values())
    assert all(r["status"] == "draft" for r in rows.values())


def test_a_gene_named_two_ways_is_one_gene():
    """3CLpro, nsp5 and _3CLpro are the same gene; without the synonyms the same residue arrives twice."""
    rows = {r["marker_id"]: r for r in A._parse_covdb(covdb_get(), A.SOURCES["cov-rdb"])}
    merged = rows["_3CLpro:L50F"]
    assert merged["target_id"] == "_3CLpro" and merged["wildtype"] == "L"
    assert "Alpha22" in merged["source"] and "Beta23" in merged["source"]   # both studies kept
    assert merged["drug"] == "Nirmatrelvir"                                # one drug, named once


def test_the_abbreviation_of_a_compound_is_recognised():
    rows = {r["marker_id"]: r for r in A._parse_covdb(covdb_get(), A.SOURCES["cov-rdb"])}
    assert rows["_3CLpro:E166V"]["drug"] == "Nirmatrelvir"              # the row said NTV


def test_the_wildtype_comes_from_the_release_not_from_the_marker_name():
    rows = {r["marker_id"]: r for r in A._parse_covdb(covdb_get(), A.SOURCES["cov-rdb"])}
    assert rows["RdRP:F480L"]["wildtype"] == "F" and rows["RdRP:F480L"]["alt"] == "L"
    assert rows["RdRP:F480L"]["position"] == 480


def test_a_release_that_changed_shape_raises_rather_than_returning_a_short_list():
    for broken in ({A.COVDB_RAW + "tables/compounds.csv": "drug_name,abbreviation_name" + NL},
                   {A.COVDB_RAW + "tables/ref_amino_acid.csv": "gene,position,amino_acid" + NL},
                   {A.COVDB_TREE: json.dumps({"tree": [{"path": "tables/rx_fold/x.csv"}]})}):
        with pytest.raises(ValueError):
            A._parse_covdb(covdb_get(broken), A.SOURCES["cov-rdb"])


def test_covdb_rows_pass_validation_against_the_release_lengths():
    rows = A._parse_covdb(covdb_get(), A.SOURCES["cov-rdb"])
    usable, problems = A.validate(rows, protein_lengths={"_3CLpro": 306, "RdRP": 932})
    assert len(usable) == len(rows) and not problems
    short, problems = A.validate(rows, protein_lengths={"_3CLpro": 10, "RdRP": 10})
    assert not short and all(p["code"] == "position_out_of_range" for p in problems)


# ---------------------------------------------------------------- HCV-GLUE
def test_single_substitution_rules_become_markers_and_the_rest_become_problems():
    rows, problems = A._parse_hcvglue(hcv_get(), A.SOURCES["hcv-glue"])
    ids = {r["marker_id"] for r in rows}
    assert ids == {"NS3:X36A", "NS5A:X93H"}
    assert len(problems) == 2
    assert all(p["code"] == "rule_not_a_single_substitution" for p in problems)
    assert any("41R and 80R" in p["message"] for p in problems)
    assert all(p["line"] >= 2 for p in problems)                       # reported with the line it came from


def test_two_rules_for_one_substitution_keep_both_drugs_and_both_studies():
    rows = {r["marker_id"]: r for r in A._parse_hcvglue(hcv_get(), A.SOURCES["hcv-glue"])[0]}
    got = rows["NS3:X36A"]
    assert "Asunaprevir" in got["drug"] and "Boceprevir" in got["drug"]
    assert "McPhee" in got["source"] and "Susser" in got["source"]
    assert "resistant" in got["effect"] and "subtype" in got["effect"]  # the subtype the rule applies to is kept


def test_the_rule_table_states_the_change_not_the_residue_it_replaces():
    rows = A._parse_hcvglue(hcv_get(), A.SOURCES["hcv-glue"])[0]
    assert all(r["wildtype"] == "" for r in rows)                      # not invented from anywhere
    assert all(r["evidence"] == "catalogue_listed" for r in rows)       # the table states no per-row evidence


def test_a_rule_table_with_no_usable_rule_raises():
    only_combinations = (TAB.join(["Drugs", "Region", "Rule Definitions", "Rule for Subtype", "Predictions", "Reference"]) + NL
                         + TAB.join(["X", "NS3", "41R and 80R", "1a", "resistant", "A study"]) + NL)
    with pytest.raises(ValueError):
        A._parse_hcvglue(hcv_get(only_combinations), A.SOURCES["hcv-glue"])


# ---------------------------------------------------------------- influenza
FLU = json.dumps([
    {"mutation_NA": "H275Y", "mutation_PA": "", "mutation_PB2": "", "mutation_PB1": "", "mutation_HA": "",
     "mutation_NP": "", "mutation_M2": "", "strain": "A(H1N1)pdm09", "antiviral_resistance": "Oseltamivir",
     "resistance_level": "HRI", "mutation_origin": "Clinical samples; " + chr(10) + "Reverse Genetics", "references": "['12,', '34']"},
    {"mutation_NA": "H275Y", "mutation_PA": "", "mutation_PB2": "", "mutation_PB1": "", "mutation_HA": "",
     "mutation_NP": "", "mutation_M2": "", "strain": "A(H1N1)", "antiviral_resistance": "Peramivir",
     "resistance_level": "RI", "mutation_origin": "Reverse Genetics", "references": "['56']"},
    {"mutation_NA": "", "mutation_PA": "I38T", "mutation_PB2": "", "mutation_PB1": "", "mutation_HA": "",
     "mutation_NP": "", "mutation_M2": "", "strain": "A(H3N2)", "antiviral_resistance": "Baloxavir",
     "resistance_level": "RI", "mutation_origin": "Serial passaging" + chr(10) + "in the presence of baloxavir", "references": "['7']"},
    {"mutation_NA": "E119D + H275Y", "mutation_PA": "", "mutation_PB2": "", "mutation_PB1": "", "mutation_HA": "",
     "mutation_NP": "", "mutation_M2": "", "strain": "A(H1N1)", "antiviral_resistance": "Oseltamivir",
     "resistance_level": "HRI", "mutation_origin": "Clinical samples", "references": "[]"},
    {"mutation_NA": "E119V", "mutation_PA": "", "mutation_PB2": "", "mutation_PB1": "", "mutation_HA": "T148I",
     "mutation_NP": "", "mutation_M2": "", "strain": "A(H3N2)", "antiviral_resistance": "Oseltamivir",
     "resistance_level": "RI", "mutation_origin": "Clinical samples", "references": "[]"},
    {"mutation_NA": "", "mutation_PA": "", "mutation_PB2": "", "mutation_PB1": "", "mutation_HA": "",
     "mutation_NP": "", "mutation_M2": "", "strain": "", "antiviral_resistance": "", "resistance_level": "",
     "mutation_origin": "", "references": ""},
])


def flu_get(text=FLU):
    def get(url):
        assert url == A.FLU_MUTATIONS, url
        return text
    return get


def test_influenza_records_become_one_marker_per_substitution():
    rows, problems = A._parse_flu(flu_get(), A.SOURCES["flu-resistance"])
    ids = {r["marker_id"] for r in rows}
    assert ids == {"NA:H275Y", "PA:I38T"}
    got = {r["marker_id"]: r for r in rows}["NA:H275Y"]
    assert got["target_id"] == "NA" and got["position"] == 275
    assert got["wildtype"] == "H" and got["alt"] == "Y"
    assert "Oseltamivir" in got["drug"] and "Peramivir" in got["drug"]  # two records, one marker
    assert "12" in got["source"] and "34" in got["source"]


def test_the_evidence_tier_is_read_from_how_the_source_says_it_was_observed():
    rows = {r["marker_id"]: r for r in A._parse_flu(flu_get(), A.SOURCES["flu-resistance"])[0]}
    assert rows["NA:H275Y"]["evidence"] == "clinical"               # seen in clinical samples, by the record
    assert rows["PA:I38T"]["evidence"] == "in_vitro_selection"      # selected by passaging, by the record
    assert all(r["evidence"] in A.TIERS for r in rows.values())


def test_substitutions_seen_together_are_problems_not_markers():
    rows, problems = A._parse_flu(flu_get(), A.SOURCES["flu-resistance"])
    codes = {p["code"] for p in problems}
    assert codes == {"not_a_single_substitution", "substitutions_in_two_genes"}
    assert not any("E119D" in r["marker_id"] for r in rows)
    assert not any(r["marker_id"].startswith("HA:") for r in rows)   # the two-gene record contributes nothing
    assert all(p["line"] >= 1 for p in problems)


def test_the_inhibition_level_is_passed_through_as_the_sources_own_code():
    rows = {r["marker_id"]: r for r in A._parse_flu(flu_get(), A.SOURCES["flu-resistance"])[0]}
    effect = rows["NA:H275Y"]["effect"]
    assert "HRI" in effect and "RI" in effect
    assert "highly reduced" not in effect.lower()                    # never expanded from memory
    assert "resistant" not in effect.lower()


def test_an_influenza_table_that_changed_shape_raises():
    for broken in ("[]", "{}", json.dumps([{"strain": "A(H1N1)"}]), "not json"):
        with pytest.raises(ValueError):
            A._parse_flu(flu_get(broken), A.SOURCES["flu-resistance"])


# ---------------------------------------------------------------- licence and shipping
def test_a_source_without_a_stated_licence_is_fetched_but_never_shipped(tmp_path, monkeypatch):
    monkeypatch.setattr(A, "DATA", tmp_path / "shipped")
    got = A.fetch("hcv-glue", get=hcv_get(), dest=None)
    assert got["rows"] and not any(p["code"] == "not_redistributable" for p in got["problems"])

    refused = A.write_catalogue("hcv", got["rows"], "hcv-glue", dest=None)
    assert refused["written"] == 0
    assert refused["problems"][0]["code"] == "not_redistributable"
    assert not (tmp_path / "shipped" / "hcv" / "markers.tsv").exists()

    mine = tmp_path / "mine"
    written = A.write_catalogue("hcv", got["rows"], "hcv-glue", dest=mine)
    assert written["written"] == len(got["rows"])
    note = (mine / "SOURCES.md").read_text(encoding="utf-8")
    assert "NOT established" in note                                   # the file says it may not be passed on


def test_a_permissive_source_is_written_into_the_shipped_folder(tmp_path, monkeypatch):
    monkeypatch.setattr(A, "DATA", tmp_path / "shipped")
    rows = A._parse_covdb(covdb_get(), A.SOURCES["cov-rdb"])
    written = A.write_catalogue("sars-cov-2", rows, "cov-rdb", dest=None)
    assert written["written"] == len(rows)
    note = (tmp_path / "shipped" / "sars-cov-2" / "SOURCES.md").read_text(encoding="utf-8")
    assert "CC BY-SA 4.0" in note and "permitted by the licence" in note
    assert "not resistance" in note


def test_every_registered_source_states_whether_it_may_be_redistributed():
    for sid, src in A.SOURCES.items():
        assert isinstance(src.get("redistributable"), bool), f"{sid} does not say"
        assert src.get("licence"), f"{sid} has no licence note"
        assert src.get("url") and src.get("format"), f"{sid} does not say where its data come from"


# ---------------------------------------------------------------- the real releases
@pytest.mark.skipif(not os.environ.get("GENOSUV_NETWORK_TESTS"), reason="set GENOSUV_NETWORK_TESTS to fetch the real releases")
def test_the_real_covdb_release_still_parses():
    got = A.fetch("cov-rdb")
    assert len(got["rows"]) > 50 and not got["problems"]
    usable, problems = A.validate(got["rows"], protein_lengths=A.covdb_protein_lengths())
    assert len(usable) == len(got["rows"]), problems[:3]
    assert all(r["wildtype"] for r in got["rows"]), "every row should carry the reference residue"
    drugs = {d.strip() for r in got["rows"] for d in r["drug"].split(",")}
    assert len(drugs) >= 3


@pytest.mark.skipif(not os.environ.get("GENOSUV_NETWORK_TESTS"), reason="set GENOSUV_NETWORK_TESTS to fetch the real releases")
def test_the_real_hcv_rule_table_still_parses():
    got = A.fetch("hcv-glue")
    assert len(got["rows"]) > 50
    assert {r["target_id"] for r in got["rows"]} <= {"NS3", "NS5A", "NS5B"}
    assert any(p["code"] == "rule_not_a_single_substitution" for p in got["problems"])

@pytest.mark.skipif(not os.environ.get("GENOSUV_NETWORK_TESTS"), reason="set GENOSUV_NETWORK_TESTS to fetch the real releases")
def test_the_real_influenza_table_still_parses():
    got = A.fetch("flu-resistance")
    assert len(got["rows"]) > 50
    assert {r["target_id"] for r in got["rows"]} <= set(A.FLU_GENES)
    assert all(r["wildtype"] for r in got["rows"])
    assert any(p["code"] == "substitutions_in_two_genes" for p in got["problems"])
