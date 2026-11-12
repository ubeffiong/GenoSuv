"""Repository and surveillance-system exports.

The point of these tests is not that the files parse: it is that each export refuses what it
must refuse (publishing without consent, identifiable data leaving the system, a DHIS2 payload
built from UIDs nobody supplied) and that an unverifiable schema is flagged rather than
presented as ready.
"""
from __future__ import annotations

import json

import pytest

from genosuv import integration
from genosuv.cli import main
from genosuv.metadata import read_tsv

STRONG_SALT = "a-long-private-test-salt-0123"


def _rows(n=8):
    out = []
    for i in range(n):
        out.append({"sample_id": f"S{i}", "lab_id": f"ATBU/LF/24/{100 + i}", "result": "POSITIVE",
                    "genome_status": "PASS" if i % 4 else "FAIL", "state": "Bauchi", "lga": "Bauchi",
                    "collection_date": "2024-01-15", "sequencing_date": "2024-02-01",
                    "age": 30 + i % 5, "sex": "Male" if i % 2 else "Female",
                    "lineage": "II" if i % 4 else "", "ref_group": "G3",
                    "cluster": "C001" if i % 4 else "singleton",
                    "completeness_S": 0.95, "completeness_L": 0.9,
                    "assay_risk": "NONE", "sequencing_run": "261031"})
    return out


# ---------------------------------------------------------------- consent gates
@pytest.mark.parametrize("fn", [integration.genbank_source_modifiers, integration.pathoplexus_metadata])
def test_repository_exports_refuse_without_the_consent_confirmation(fn):
    with pytest.raises(ValueError, match="consent"):
        fn(_rows(), salt="s")


def test_repository_exports_refuse_without_a_salt():
    with pytest.raises(ValueError, match="salt"):
        integration.genbank_source_modifiers(_rows(), salt="", consent_confirmed=True)


def test_repository_exports_are_no_finer_than_the_public_release():
    """A submission must not disclose more than the agreed release: month dates, state level,
    pseudonymous ids, and no lab id anywhere."""
    rows, _ = integration.genbank_source_modifiers(_rows(), salt=STRONG_SALT, consent_confirmed=True)
    assert rows and all(r["Sequence_ID"].startswith("GS-") for r in rows)
    blob = json.dumps(rows)
    assert "ATBU/LF/24" not in blob and "2024-01-15" not in blob
    assert all(len(r["collection_date"]) in (0, 7) for r in rows)      # YYYY-MM or empty


def test_unverifiable_schemas_are_flagged_not_presented_as_ready():
    for fn in (integration.genbank_source_modifiers, integration.pathoplexus_metadata):
        _, issues = fn(_rows(), salt=STRONG_SALT, consent_confirmed=True)
        assert any("MUST be checked" in i for i in issues)


def test_pathoplexus_leaves_required_authorship_empty_and_says_so():
    rows, issues = integration.pathoplexus_metadata(_rows(), salt=STRONG_SALT, consent_confirmed=True)
    assert all(r["authors"] == "" and r["sequencedByOrganisation"] == "" for r in rows)
    assert any("authors" in i for i in issues)
    assert any("licence" in i or "open and restricted" in i for i in issues)


def test_genbank_reports_sequences_lost_to_privacy_suppression():
    """A date suppressed for privacy is a submission problem, not something to paper over."""
    rows = _rows(4) + [{"sample_id": "X", "lab_id": "L/X", "result": "POSITIVE", "genome_status": "PASS",
                        "state": "Ondo", "collection_date": "2024-09-09", "age": 71, "sex": "Female",
                        "completeness_S": 0.95, "completeness_L": 0.9}]
    out, issues = integration.genbank_source_modifiers(rows, salt=STRONG_SALT, consent_confirmed=True, k=5)
    if any(not r["collection_date"] for r in out):
        assert any("collection date" in i for i in issues)
        assert all(r["note"] for r in out if not r["collection_date"])


# ---------------------------------------------------------------- SORMAS
def test_sormas_rows_carry_the_genomic_result_and_the_lab_key():
    rows, issues = integration.sormas_pathogen_tests(_rows(), lab="ATBU")
    assert rows and rows[0]["sample.labSampleId"].startswith("ATBU/LF/24")
    assert {r["pathogenTest.testResult"] for r in rows} <= {"POSITIVE", "INDETERMINATE"}
    assert any("never be published" in i for i in issues)


def test_sormas_does_not_present_a_failed_genome_as_a_positive_result():
    rows, _ = integration.sormas_pathogen_tests(_rows(), lab="ATBU")
    failed = [r for r in rows if "no interpretable genome" in r["pathogenTest.testResultText"]]
    assert failed and all(r["pathogenTest.testResult"] == "INDETERMINATE" for r in failed)


def test_sormas_never_calls_a_panel_group_a_lineage():
    rows = [dict(r, lineage="") for r in _rows()]
    out, _ = integration.sormas_pathogen_tests(rows, lab="ATBU")
    texts = " ".join(r["pathogenTest.testResultText"] for r in out)
    assert "nearest-reference group" in texts and "lineage G3" not in texts


def test_sormas_warns_when_the_test_date_falls_back_to_collection():
    rows = [{k: v for k, v in r.items() if k != "sequencing_date"} for r in _rows()]
    _, issues = integration.sormas_pathogen_tests(rows, lab="ATBU")
    assert any("overstates" in i for i in issues)


# ---------------------------------------------------------------- DHIS2
def test_dhis2_payload_is_refused_without_a_filled_in_mapping():
    with pytest.raises(ValueError, match="UIDs"):
        integration.dhis2_events(_rows(), integration.dhis2_mapping_template())


def test_dhis2_mapping_template_has_no_invented_uids():
    tpl = integration.dhis2_mapping_template()
    assert tpl and all(r["dhis2_dataElement_uid"] == "" for r in tpl)
    assert {r["genosuv_field"] for r in tpl} >= {"genome_status", "lineage", "cluster"}


def test_dhis2_unmapped_fields_are_reported_and_omitted():
    mapping = integration.dhis2_mapping_template()
    for m in mapping:
        if m["genosuv_field"] == "genome_status":
            m["dhis2_dataElement_uid"] = "abcdefghij1"
            m["dhis2_programStage_uid"] = "stage123456"
    events, issues = integration.dhis2_events(_rows(), mapping, program="prog1234567",
                                              org_units={"Bauchi": "ou123456789"})
    assert events and all(len(e["dataValues"]) == 1 for e in events)
    assert any("no data-element UID for" in i for i in issues)
    assert all(e["orgUnit"] == "ou123456789" for e in events)


def test_dhis2_missing_org_units_are_reported():
    mapping = integration.dhis2_mapping_template()
    mapping[0]["dhis2_dataElement_uid"] = "abcdefghij1"
    _, issues = integration.dhis2_events(_rows(), mapping, program="p")
    assert any("organisation-unit UID" in i for i in issues)


# ---------------------------------------------------------------- CLI
def test_cli_refuses_identifiable_exports_without_the_internal_confirmation(tmp_path):
    from genosuv.metadata import write_tsv
    t = tmp_path / "table.tsv"
    write_tsv(_rows(), t)
    with pytest.raises(SystemExit, match="identifiable"):
        main(["integration-export", str(t), "--system", "sormas", "--outdir", str(tmp_path / "o"),
              "--lab", "ATBU"])


def test_cli_writes_tables_and_an_issues_file(tmp_path):
    from genosuv.metadata import write_tsv
    t = tmp_path / "table.tsv"
    write_tsv(_rows(), t)
    out = tmp_path / "out"
    assert main(["integration-export", str(t), "--system", "genbank", "--outdir", str(out),
                 "--salt", STRONG_SALT, "--confirm-release"]) == 0
    assert read_tsv(out / "genbank_source_modifiers.tsv")
    assert (out / "genbank_source_modifiers.tsv.issues.txt").read_text(encoding="utf-8").strip()


def test_cli_dhis2_round_trip(tmp_path):
    from genosuv.metadata import write_tsv
    t = tmp_path / "table.tsv"
    write_tsv(_rows(), t)
    out = tmp_path / "out"
    main(["integration-export", str(t), "--system", "dhis2-mapping", "--outdir", str(out)])
    mp = out / "dhis2_mapping_template.tsv"
    rows = read_tsv(mp)
    rows[0]["dhis2_dataElement_uid"] = "abcdefghij1"
    write_tsv(rows, mp)
    assert main(["integration-export", str(t), "--system", "dhis2", "--outdir", str(out),
                 "--mapping", str(mp), "--program", "prog1234567", "--confirm-internal"]) == 0
    doc = json.loads((out / "dhis2_events.json").read_text(encoding="utf-8"))
    assert doc["events"] and doc["events"][0]["program"] == "prog1234567"
