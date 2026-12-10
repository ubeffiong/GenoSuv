"""Sharing policy: unknown is restricted, consent and embargo withhold records, the ledger is tamper-evident, nothing prints a value."""
import copy
import json
from datetime import date

import pytest

from genosuv import cli_sharing, sharing

TODAY = date(2026, 12, 10)


def policy(**over):
    p = copy.deepcopy(sharing.TEMPLATE)
    p.update(owner="National Reference Lab", terms="Use for public health only; cite the origin.", origin_country="NG")
    p["field_tiers"].update({"secret_note": "national_only"})
    p.update(over)
    return p


def rec(i, consent="yes", embargo="", **kw):
    return {"sample_id": f"S{i}", "state": "Edo", "collection_date": "2026-01-02", "sequence": "ACGT", "host": "human", "consent": consent,
            "embargo_until": embargo, "secret_note": "private", "mystery": "x", **kw}


def test_template_needs_owner_and_terms_and_a_valid_policy_passes():
    assert any(p["field"] == "owner" for p in sharing.validate(sharing.TEMPLATE) if p["level"] == "error")
    assert not [p for p in sharing.validate(policy()) if p["level"] == "error"]
    bad = policy(field_tiers={"x": "public"}, destinations={"d": {"level": "wide"}}, default_embargo="soon")
    f = {p["field"] for p in sharing.validate(bad) if p["level"] == "error"}
    assert {"field_tiers.x", "destinations.d", "default_embargo"} <= f


def test_unlisted_field_is_national_only_and_open_destination_gets_only_open_fields():
    p = policy()
    assert sharing.field_tier("mystery", p) == "national_only"
    shared, withheld = sharing.shareable_fields(list(rec(1)), p, "public_repository")
    assert set(shared) == {"collection_date", "sequence", "host"}
    assert {"sample_id", "state", "mystery", "secret_note"} <= set(withheld)
    assert "sample_id" in sharing.shareable_fields(list(rec(1)), p, "national")[0]


def test_consent_and_embargo_withhold_records_and_are_counted_not_shown():
    recs = [rec(1), rec(2, consent="no"), rec(3, consent=""), rec(4, embargo="2027-06-01"), rec(5, embargo="2026-01-01")]
    pl = sharing.plan(recs, policy(), "public_repository", TODAY)
    assert pl["records_released"] == 2 and pl["withheld_reasons"] == {"consent_unknown": 1, "embargoed": 1, "no_consent": 1}
    assert "S1" not in json.dumps(pl)
    off = sharing.plan(recs, policy(consent_required=False), "public_repository", TODAY)
    assert off["records_released"] == 4 and off["withheld_reasons"] == {"embargoed": 1}


def test_redacted_rows_carry_origin_and_terms_and_no_restricted_field():
    rows = sharing.redact([rec(1)], policy(), "public_repository", TODAY)
    assert rows[0]["origin_country"] == "NG" and rows[0]["terms_sha256"]
    assert not {"sample_id", "state", "secret_note", "mystery"} & set(rows[0])


def test_invalid_policy_or_destination_is_refused():
    assert sharing.plan([rec(1)], sharing.TEMPLATE, "national")["reason"] == "policy_invalid"
    assert sharing.plan([rec(1)], policy(), "nowhere")["reason"] == "unknown_destination"


def test_apply_writes_file_and_ledger_and_refuses_empty_and_aggregate(tmp_path):
    led, out = tmp_path / "l.jsonl", tmp_path / "r.tsv"
    res = sharing.apply([rec(1), rec(2, consent="no")], policy(), "public_repository", out, led, "test", TODAY)
    assert res["ledger_entry"] == 1 and out.read_text().splitlines()[0].startswith("collection_date")
    e = sharing.read_ledger(led)[0]
    assert e["records_released"] == 1 and e["records_withheld"] == 1 and "S1" not in json.dumps(e)
    with pytest.raises(ValueError, match="nothing may be released"):
        sharing.apply([rec(1, consent="no")], policy(), "public_repository", tmp_path / "x.tsv", led, "", TODAY)
    with pytest.raises(ValueError, match="pooled counts"):
        sharing.apply([rec(1)], policy(), "aggregate_report", tmp_path / "y.tsv", led, "", TODAY)
    assert not (tmp_path / "x.tsv").exists() and not (tmp_path / "y.tsv").exists()


def test_ledger_detects_edit_removal_and_reorder(tmp_path):
    led = tmp_path / "l.jsonl"
    for i in range(3):
        sharing.append_ledger(led, {"action": "release", "destination": "d", "records_released": i})
    assert sharing.verify_ledger(led) == {"ok": True, "entries": 3, "broken_at": None}
    lines = led.read_text().splitlines()
    edited = tmp_path / "e.jsonl"
    edited.write_text("\n".join([lines[0], lines[1].replace('"records_released": 1', '"records_released": 9'), lines[2]]) + "\n")
    assert sharing.verify_ledger(edited)["broken_at"] == 2
    removed = tmp_path / "r.jsonl"
    removed.write_text(lines[0] + "\n" + lines[2] + "\n")
    assert not sharing.verify_ledger(removed)["ok"]
    swapped = tmp_path / "s.jsonl"
    swapped.write_text("\n".join([lines[1], lines[0], lines[2]]) + "\n")
    assert not sharing.verify_ledger(swapped)["ok"]


def test_cli_prints_counts_only_and_needs_yes(tmp_path, capsys):
    pol, recs = tmp_path / "p.json", tmp_path / "r.tsv"
    pol.write_text(json.dumps(policy()))
    recs.write_text("sample_id\tstate\tcollection_date\tsequence\thost\tconsent\nSECRET-ID\tEdo\t2026-01-02\tACGT\thuman\tyes\n")
    ns = lambda **k: type("A", (), k)
    base = dict(policy=str(pol), records=str(recs), destination="public_repository")
    assert cli_sharing.cmd_share(ns(sub="plan", **base)) == 0
    out = capsys.readouterr().out
    assert "SECRET-ID" not in out and "1 of 1" in out
    assert cli_sharing.cmd_share(ns(sub="apply", out=str(tmp_path / "o.tsv"), ledger=str(tmp_path / "l"), purpose="", yes=False, **base)) == 21
    assert not (tmp_path / "o.tsv").exists()
    assert cli_sharing.cmd_share(ns(sub="apply", out=str(tmp_path / "o.tsv"), ledger=str(tmp_path / "l"), purpose="", yes=True, **base)) == 0
    assert cli_sharing.cmd_share(ns(sub="ledger", path=str(tmp_path / "l"))) == 0


# ---------------------------------------------------------------- destination formats: only what GenoSuv has been given
def test_a_destination_whose_format_is_not_available_is_refused_with_the_reason_and_writes_nothing(tmp_path):
    p = policy(destinations={"gisaid_upload": {"level": "open", "format": "gisaid"}, "public_repository": {"level": "open"}})
    warns = [x for x in sharing.validate(p) if x["field"] == "destinations.gisaid_upload.format"]
    assert warns and warns[0]["level"] == "warn"                                   # the policy still works for its other destinations
    pl = sharing.plan([rec(1)], p, "gisaid_upload", TODAY)
    assert pl["ok"] is False and pl["reason"] == "format_not_available" and "does not guess" in pl["problems"][0]["message"]
    out = tmp_path / "o.tsv"
    with pytest.raises(ValueError, match="not available"):
        sharing.apply([rec(1)], p, "gisaid_upload", out, tmp_path / "l.jsonl", today=TODAY)
    assert not out.exists() and not (tmp_path / "l.jsonl").exists()
    assert sharing.plan([rec(1)], p, "public_repository", TODAY)["ok"] is True


def test_agari_is_also_not_available_and_an_unknown_format_is_an_error():
    assert sharing.FORMATS["agari"][0] == "not_available"
    bad = policy(destinations={"d": {"level": "open", "format": "excel"}})
    assert any(x["field"] == "destinations.d.format" and x["level"] == "error" for x in sharing.validate(bad))


def test_a_package_format_is_released_through_the_policy_and_the_ledger_records_the_format(tmp_path):
    p = policy(destinations={"ena_out": {"level": "open", "format": "ena"}})
    res = sharing.apply([rec(1), rec(2, consent="")], p, "ena_out", tmp_path / "o.tsv", tmp_path / "l.jsonl", today=TODAY)
    assert res["plan"]["format"] == "ena" and "submit-package" in res["plan"]["format_note"]
    assert sharing.read_ledger(tmp_path / "l.jsonl")[0]["format"] == "ena"
    assert "S2" not in (tmp_path / "o.tsv").read_text() and res["plan"]["records_withheld"] == 1
