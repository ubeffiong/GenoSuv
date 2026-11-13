"""ENA sample-metadata draft: consent gate, no direct identifiers, small-cell handling, issues list."""
from __future__ import annotations

import pytest

from genosuv import cli, export

STRONG_SALT = "a-long-private-test-salt-0123"


def _rows(n=8, state="Bauchi"):
    return [{"lab_id": f"ATBU/MOGID/LF/24/{i}", "result": "POSITIVE", "genome_status": "PASS", "state": state,
             "lga": "Toro", "collection_date": f"2024-0{1 + i % 2}-1{i % 9}", "age": 30 + i, "sex": "Male" if i % 2 else "Female",
             "lineage": "", "ref_group": "G3", "completeness_S": 0.97, "completeness_L": 0.95} for i in range(n)]


def test_refuses_without_consent_confirmation_institution_or_salt():
    with pytest.raises(ValueError, match="confirm"):
        export.submission_table(_rows(), "salt", "ATBU")
    with pytest.raises(ValueError, match="institution"):
        export.submission_table(_rows(), "salt", "", consent_confirmed=True)
    with pytest.raises(ValueError, match="salt"):
        export.submission_table(_rows(), "", "ATBU", consent_confirmed=True)


def test_no_direct_identifiers_and_generalised_precision():
    out, issues = export.submission_table(_rows(), STRONG_SALT, "Abubakar Tafawa Balewa University", consent_confirmed=True)
    assert len(out) == 8
    blob = repr(out)
    for forbidden in ("ATBU/MOGID", "Toro", "2024-01-1", "2024-02-1"):
        assert forbidden not in blob, forbidden                       # lab ids, LGA and exact days never leave
    assert all(r["collection date"] in ("2024-01", "2024-02", "restricted access") for r in out)
    assert all(r["sample_alias"].startswith("GS-") and r["isolate"] == r["sample_alias"] for r in out)
    assert all(r["tax_id"] == "11620" and r["host scientific name"] == "Homo sapiens" for r in out)
    assert all(r["geographic location (country and/or sea)"] == "Nigeria" for r in out)
    # the default specimen type is flagged for the submitter to replace
    assert any("replace" in i["problem"] for i in issues)


def test_small_cells_are_withheld_with_the_insdc_term_and_reported():
    rows = _rows(7) + _rows(1, state="Ondo")          # one row alone in its state
    out, issues = export.submission_table(rows, STRONG_SALT, "ATBU", consent_confirmed=True, k=5)
    lonely = [r for r in out if r["geographic location (region and locality)"] == "restricted access"]
    assert lonely, "the one-of-a-kind row must not carry its state"
    assert not any(r["geographic location (region and locality)"] == "Ondo" for r in out)


def test_only_pcr_positive_sequenced_cases_are_included():
    rows = _rows(6)
    rows[0]["result"] = "NEGATIVE"
    rows[1]["genome_status"] = "FAIL"
    out, _ = export.submission_table(rows, STRONG_SALT, "ATBU", consent_confirmed=True)
    assert len(out) == 4


def test_cli_refuses_without_the_flag_and_writes_with_it(tmp_path, capsys):
    from genosuv import metadata
    metadata.write_tsv(_rows(), tmp_path / "t.tsv")
    rc = cli.main(["submission-table", str(tmp_path / "t.tsv"), "--salt", STRONG_SALT, "--institution", "ATBU",
                   "--outdir", str(tmp_path / "o")])
    assert rc == 1 and not (tmp_path / "o" / "ena_sample_metadata.csv").exists()
    assert "REFUSED" in capsys.readouterr().out
    rc = cli.main(["submission-table", str(tmp_path / "t.tsv"), "--salt", STRONG_SALT, "--institution", "ATBU",
                   "--confirm-release", "--outdir", str(tmp_path / "o")])
    assert not rc
    text = (tmp_path / "o" / "ena_sample_metadata.csv").read_text(encoding="utf-8")
    assert text.splitlines()[0].startswith("sample_alias\ttax_id") and "ATBU/MOGID" not in text
    assert (tmp_path / "o" / "ena_submission_issues.tsv").exists()


def test_the_salt_can_come_from_a_file_and_the_file_wins_over_the_environment(tmp_path, monkeypatch):
    from genosuv import export
    f = tmp_path / "salt.txt"
    f.write_text("a-long-private-salt-value\nignored second line\n")
    monkeypatch.setenv("GENOSUV_SALT", "environment-salt-value")
    assert export.resolve_salt(None, str(f)) == "a-long-private-salt-value"
    assert export.resolve_salt("explicit-value", str(f)) == "explicit-value"
    assert export.resolve_salt(None) == "environment-salt-value"
    monkeypatch.setenv("GENOSUV_SALT_FILE", str(f))
    assert export.resolve_salt(None) == "a-long-private-salt-value"
    (tmp_path / "empty.txt").write_text("\n")
    import pytest
    with pytest.raises(ValueError):
        export.resolve_salt(None, str(tmp_path / "empty.txt"))
    with pytest.raises(ValueError):
        export.resolve_salt(None, str(tmp_path / "missing.txt"))
