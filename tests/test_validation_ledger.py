"""The analysis ledger: a status needs evidence, real-data claims need a source, and unknown is not validated."""
import json
from argparse import Namespace

from genosuv import cli_validation, validation as V


def row(**kw):
    r = {"id": "x", "title": "X", "status": "simulated", "evidence": "tests/test_sharing.py", "date": "2026-12-10"}
    r.update(kw)
    return r


def test_the_shipped_ledger_is_consistent_and_every_evidence_file_exists():
    assert V.ledger() and V.ledger_problems() == []


def test_nothing_in_the_shipped_ledger_claims_real_data_without_a_source():
    for r in V.ledger():
        assert r["status"] != "real_read_validated" or r.get("source")


def test_a_bad_status_a_missing_evidence_file_and_a_repeated_id_are_each_reported():
    probs = V.ledger_problems([row(status="validated"), row(id="y", evidence="tests/no_such_file.py"), row(), row()])
    text = " | ".join(probs)
    assert "status must be one of" in text and "is not a file in the repository" in text and "missing or repeated id" in text


def test_real_read_validated_needs_a_source():
    assert any("needs a `source`" in p for p in V.ledger_problems([row(status="real_read_validated")]))
    assert V.ledger_problems([row(status="real_read_validated", source="public run SRRxxxx, 12 of 12 genomes complete")]) == []


def test_an_analysis_not_in_the_ledger_is_not_validated():
    assert V.ledger_status("no_such_analysis") == "not_validated"
    assert V.ledger_status("sharing_policy") == "simulated"


def test_the_command_checks_prints_and_returns_json(capsys):
    assert cli_validation.cmd_validation(Namespace(check=True, json=False)) == 0
    assert "consistent" in capsys.readouterr().out
    assert cli_validation.cmd_validation(Namespace(check=False, json=True)) == 0
    d = json.loads(capsys.readouterr().out)
    assert d["problems"] == [] and {r["id"] for r in d["analyses"]} >= {"sharing_policy", "disclosure_k_masking"}
    assert sum(len(v) for v in d["profiles"].values()) >= 29
