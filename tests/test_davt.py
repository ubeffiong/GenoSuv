"""DAVT sharing: contract, schemas, builders, suppression, archive, push client, reference receiver, catalog."""
import argparse
import copy
import glob
import gzip
import json
import os
import random
import re
import sys
import threading
import urllib.request
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).parent))
import dashrun  # noqa: E402

from genosuv import cli_davt, metadata  # noqa: E402
from genosuv.davt import builders, catalog, contract as C, envelope, export, mock, push  # noqa: E402

SALT = "must-never-appear"


@pytest.fixture(scope="module")
def fx(tmp_path_factory):
    return dashrun.make_results(tmp_path_factory.mktemp("davtfx"))


@pytest.fixture(scope="module")
def built(fx, tmp_path_factory):
    out = tmp_path_factory.mktemp("davtout")
    r = export.export(fx["results"], out)
    return out, r


def _env(r):
    return json.loads((Path(r["folder"]) / "envelope.json").read_text(encoding="utf-8"))


# ---------------------------------------------------------------- contract and schemas
def test_the_schemas_on_disk_are_the_ones_the_contract_generates(tmp_path):
    C.export_schemas(tmp_path)
    for p in tmp_path.glob("*.json"):
        assert (C.SCHEMA_DIR / p.name).read_text(encoding="utf-8") == p.read_text(encoding="utf-8"), f"{p.name} is stale: run genosuv davt-catalog --schemas genosuv/data/davt/schema/v1"
    assert {p.name for p in C.SCHEMA_DIR.glob("*.json")} == {p.name for p in tmp_path.glob("*.json")}


def test_naming_keys_and_tiers_follow_the_convention():
    for n, t in C.TABLES.items():
        assert n.startswith("Genomic") and re.fullmatch(r"[A-Za-z]+", n)
        assert all(re.fullmatch(r"[A-Z][A-Za-z0-9]*", c) for c in t.colnames), n
        assert set(t.key) <= set(t.colnames), n
        assert t.colnames[:2] == ["PayloadId", "RunId"]
        assert all(c.desc for c in t.columns)
    assert set(C.PUBLIC_TABLES).isdisjoint(C.RESTRICTED_TABLES)
    assert "GenomicClusterConcordanceSummary" in C.PUBLIC_TABLES and "GenomicContactLinkConcordance" in C.RESTRICTED_TABLES
    assert "future_support" in C.TABLES["GenomicCatalog"].column("Status").enum
    assert "FutureSupportNeeds" in C.TABLES["GenomicCatalog"].colnames


# ---------------------------------------------------------------- the public payload
def test_public_payload_is_valid_versioned_and_archived_immutably(built):
    out, r = built
    env = _env(r)
    assert envelope.validate_envelope(env) == []
    assert env["SchemaVersion"] == C.SCHEMA_VERSION and env["PayloadKind"] == "PublicAggregate" and env["BatchId"].endswith("#1") and env["Supersedes"] is None
    assert re.fullmatch(r"[0-9a-f]{8}-[0-9a-f]{4}-4[0-9a-f]{3}-[89ab][0-9a-f]{3}-[0-9a-f]{12}", env["PayloadId"])
    assert env["KAnonymity"] >= 2 and env["GeoLevel"] == "state" and len(env["ParamsHash"]) == 64
    assert not set(env["Tables"]) & set(C.RESTRICTED_TABLES)
    assert {"GenomicRunSummary", "GenomicLineageByPeriod", "GenomicCatalog", "GenomicSuppressionReport"} <= set(env["Tables"])
    for name, t in env["Tables"].items():                       # CSV copy for every table, with the documented NULL token
        text = (Path(r["folder"]) / f"{name}.csv").read_bytes().decode("utf-8")
        assert text.split("\r\n")[0] == ",".join(C.TABLES[name].colnames)
        assert text.count("\r\n") == len(t["Rows"]) + 1
    assert envelope.verify_archive(r["folder"]) == []
    f = Path(r["folder"]) / "envelope.json"
    assert not os.access(f, os.W_OK) or os.name == "nt"          # read-only (Windows reports it differently)
    with pytest.raises(FileExistsError):
        envelope.archive(env, out)
    assert (out / "CHANGELOG.tsv").read_text(encoding="utf-8").count("\n") == 2


def test_tampering_with_an_archive_is_detected(fx, tmp_path):
    r = export.export(fx["results"], tmp_path)
    p = Path(r["folder"]) / "GenomicRunSummary.csv"
    os.chmod(p, 0o644)
    p.write_text(p.read_text(encoding="utf-8") + "x", encoding="utf-8")
    assert any("GenomicRunSummary.csv" in x for x in envelope.verify_archive(r["folder"]))
    with pytest.raises(push.PushError, match="MANIFEST"):
        push.push(r["folder"], environ={"GENOSUV_DAVT_URL": "https://example.invalid"})


def test_a_second_export_continues_the_batch_chain(fx, tmp_path):
    a = export.export(fx["results"], tmp_path)
    b = export.export(fx["results"], tmp_path)
    ea, eb = _env(a), _env(b)
    assert eb["BatchId"].endswith("#2") and eb["Supersedes"] == ea["PayloadId"] and ea["PayloadId"] != eb["PayloadId"]
    rows = (tmp_path / "CHANGELOG.tsv").read_text(encoding="utf-8").splitlines()
    assert len(rows) == 3 and ea["PayloadId"] in rows[1] and eb["PayloadId"] in rows[2]


def test_no_identifier_salt_or_exact_date_leaves_in_the_public_tier(fx, built):
    out, r = built
    blob = "\n".join(p.read_text(encoding="utf-8") for p in Path(r["folder"]).iterdir() if p.suffix in (".json", ".csv", ".tsv"))
    assert SALT not in blob and "salt" not in blob.lower().replace("salted", "")
    assert not re.search(r"\b20\d\d-\d\d-\d\d\b", json.dumps({n: t["Rows"] for n, t in _env(r)["Tables"].items() if n not in ("GenomicRtEstimates", "GenomicEarlyWarningSignals", "GenomicCatalog", "GenomicDimDate", "GenomicLineageByWeekPlace")}))
    assert "http://" not in blob and "https://" not in blob.replace("https://example.invalid", "")


def test_no_sample_label_or_id_appears_in_any_public_row(fx, built):
    _, r = built
    ids = {str(x["sample_id"]) for x in metadata.read_tsv(fx["table"]) if x.get("sample_id")}
    for name, t in _env(r)["Tables"].items():
        if name == "GenomicCatalog":
            continue
        for row in t["Rows"]:
            for v in row.values():
                assert not (isinstance(v, str) and v in ids and len(v) >= 3 and not v.isalpha()), (name, v)


# ---------------------------------------------------------------- validation failures
def _first_row(env, table="GenomicRunSummary"):
    return env["Tables"][table]["Rows"][0]


def test_the_validator_rejects_what_the_contract_forbids(built):
    _, r = built
    base = _env(r)

    def errs(mut):
        e = copy.deepcopy(base)
        mut(e)
        return envelope.validate_envelope(e)

    assert errs(lambda e: e.pop("PayloadId"))
    assert any("not one of" in x for x in errs(lambda e: e.update(PayloadKind="Other")))
    assert any("does not match" in x for x in errs(lambda e: _first_row(e, "GenomicLineageByPeriod").update(Period="2024-13")))
    assert any("expected integer" in x for x in errs(lambda e: _first_row(e).update(NSamples="many")))
    assert any("missing required" in x for x in errs(lambda e: _first_row(e).pop("Suppressed")))
    assert any("expected boolean" in x for x in errs(lambda e: _first_row(e).update(Suppressed="no")))
    assert any("below the minimum" in x for x in errs(lambda e: e.update(KAnonymity=1)))
    assert any("not one of" in x for x in errs(lambda e: _first_row(e, "GenomicCatalog").update(Status="maybe")))
    assert any("duplicate key" in x for x in errs(lambda e: e["Tables"]["GenomicRunSummary"]["Rows"].append(dict(_first_row(e)))))
    assert any("differ from the envelope" in x for x in errs(lambda e: _first_row(e).update(RunId="other")))
    assert any("major" in x for x in errs(lambda e: e["Tables"]["GenomicRunSummary"].update(TableVersion="2.0.0")))
    assert any("restricted" in x for x in errs(lambda e: e["Tables"].update(GenomicCaseResults={"TableVersion": "1.0.0", "Rows": []})))
    assert any("not one of" in x or "does not match" in x for x in errs(lambda e: e.update(GeoLevel="street")))


def test_later_minor_versions_are_tolerated(built):
    _, r = built
    e = copy.deepcopy(_env(r))
    _first_row(e)["NewColumnFromV11"] = 1
    e["Tables"]["GenomicBrandNewTable"] = {"TableVersion": "1.1.0", "Rows": [{"X": 1}]}
    e["SchemaVersion"] = "1.1.0"
    assert envelope.validate_envelope(e) == []
    e["SchemaVersion"] = "2.0.0"
    assert envelope.validate_envelope(e)


# ---------------------------------------------------------------- suppression (property tests)
def _tiny_results(tmp, seed, k=5, n=None):
    rnd = random.Random(seed)
    res = Path(tmp) / f"r{seed}" / "results"
    (res / "11_summary").mkdir(parents=True)
    states = ["Alpha", "Beta", "Gamma", "Delta", "Epsilon", "Zeta", "Eta"]
    labs = ["I", "II", "III", "IV"]
    rows = []
    for i in range(n or rnd.randint(25, 140)):
        m = rnd.choice(["2024-01", "2024-02", "2024-03", "2024-04"])
        rows.append({"sample_id": f"X{i:04d}", "lab_id": f"LAB{i:05d}", "state": rnd.choices(states, weights=[10, 6, 3, 2, 1, 1, 1])[0],
                     "collection_date": f"{m}-{rnd.randint(1, 28):02d}", "lineage": rnd.choices(labs, weights=[8, 5, 2, 1])[0], "ref_group": "G1",
                     "genome_status": rnd.choices(["PASS", "PARTIAL", "FAIL", "NO_GENOME", "REGION_ONLY"], weights=[10, 3, 2, 1, 1])[0],
                     "sex": rnd.choice(["Male", "Female", ""]), "age": str(rnd.randint(1, 80)), "completeness_S": "0.95", "completeness_L": "0.7"})
    metadata.write_tsv(rows, res / "11_summary" / "sample_table.tsv")
    (res.parent / "params_used.json").write_text(json.dumps({"k_anonymity": k, "geo_level": "state", "salt": SALT}), encoding="utf-8")
    return res, rows


@pytest.mark.parametrize("seed", range(30))
def test_no_small_count_and_no_recoverable_remainder(tmp_path, seed):
    k = 5
    res, rows = _tiny_results(tmp_path, seed, k)
    r = export.export(res, tmp_path / "o")
    env = _env(r)
    t = env["Tables"]
    for name, tab in t.items():
        spec = C.TABLES[name]
        for row in tab["Rows"]:
            for col in spec.columns:
                if col.type == "integer" and col.name.startswith(("N", )) and col.name not in ("NSamples", "NTables", "NPeriods", "MinN") and row.get(col.name) is not None \
                        and name not in ("GenomicSuppressionReport", "GenomicCatalog"):
                    assert row[col.name] == 0 or row[col.name] >= k, (name, col.name, row[col.name])
            if row.get("Suppressed") and name not in ("GenomicRunSummary", "GenomicSegmentSummary", "GenomicFieldCoverage", "GenomicSequencingByPeriodPlace", "GenomicCompletenessByPeriod", "GenomicOutcomeByLineage", "GenomicAssayMismatchSummary", "GenomicSampleFunnel"):
                assert all(row.get(c.name) is None for c in spec.columns if c.name.startswith("N") and c.type == "integer"), (name, row)
    # a month's shown total may differ from the truth only by a remainder of 0 or at least k (so no small cell is recoverable by subtraction)
    for tname, field in (("GenomicLineageByPeriod", "NGenomes"), ("GenomicSequencingByPeriodPlace", "NSequenced")):
        if tname not in t:
            continue
        true = {}
        for x in rows:
            if x["genome_status"] != "NOT_SEQUENCED":
                true[x["collection_date"][:7]] = true.get(x["collection_date"][:7], 0) + 1
        shown = {}
        for row in t[tname]["Rows"]:
            if row[field] is not None:
                shown[row["Period"]] = shown.get(row["Period"], 0) + row[field]
        for p, n in true.items():
            rem = n - shown.get(p, 0)
            assert rem == 0 or rem >= k, (tname, p, rem)
    rs = t["GenomicRunSummary"]["Rows"][0]
    st = {"NPass": ("PASS",), "NPartial": ("PARTIAL", "REGION_ONLY"), "NFail": ("FAIL", "NO_GENOME")}
    true = {f: sum(1 for x in rows if x["genome_status"] in v) for f, v in st.items()}
    hidden = [f for f in true if rs[f] is None]
    if hidden:
        assert rs["Suppressed"] is True and sum(true[f] for f in hidden) >= k            # the hidden cells together are at least k: none is recoverable alone
    assert all(rs[f] == true[f] for f in true if f not in hidden)
    for row in t["GenomicQcFailureReasons"]["Rows"] if "GenomicQcFailureReasons" in t else []:
        assert row["NSamples"] is None or row["NSamples"] >= k
    assert envelope.validate_envelope(env) == []


def test_a_variant_seen_in_fewer_than_k_genomes_is_not_listed(tmp_path):
    res, rows = _tiny_results(tmp_path, 3, 5, 120)
    gp = res / "10_gpc"
    gp.mkdir()
    ids = [r["sample_id"] for r in rows if r["genome_status"] != "NOT_SEQUENCED"]
    muts = [("sample", "pos", "ref", "alt", "type", "epitope")] + [(s, 76, "A", "T", "sub", "") for s in ids[:40]] + [(s, 99, "G", "R", "sub", "") for s in ids[:3]]
    (gp / "gpc_mutations.tsv").write_text("\n".join("\t".join(map(str, m)) for m in muts) + "\n")
    (gp / "gpc_summary.tsv").write_text("sample\tlength\n" + "".join(f"{s}\t451\n" for s in ids))
    r = export.export(res, tmp_path / "o")
    variants = {x["Variant"] for x in _env(r)["Tables"]["GenomicVariantFrequencyByPeriod"]["Rows"]}
    assert variants == {"A76T"}


# ---------------------------------------------------------------- the restricted tier
def test_restricted_needs_explicit_confirmation_and_stays_apart(fx, tmp_path):
    with pytest.raises(export.RestrictedRefused):
        export.export(fx["results"], tmp_path, tier="restricted")
    r = export.export(fx["results"], tmp_path, tier="restricted", confirm_restricted=True)
    env = _env(r)
    assert env["PayloadKind"] == "RestrictedCaseLevel" and set(env["Tables"]) == {"GenomicCaseResults"}
    rows = env["Tables"]["GenomicCaseResults"]["Rows"]
    assert rows and all(x["CaseKeyKind"] == "SampleRef" and x["Joinable"] is False and re.fullmatch(r"S\d{3}", x["CaseKey"]) for x in rows)
    mixed = copy.deepcopy(_env(export.export(fx["results"], tmp_path / "p")))
    mixed["Tables"]["GenomicCaseResults"] = env["Tables"]["GenomicCaseResults"]
    assert any("restricted" in e for e in envelope.validate_envelope(mixed))


def test_restricted_rows_use_the_sormas_key_when_the_table_has_one(fx, tmp_path):
    res = Path(fx["results"])
    rows = metadata.read_tsv(res / "11_summary" / "sample_table.tsv")
    for i, r in enumerate(rows):
        r["sormas_key"] = f"NIE/BAU/24/{i:04d}" if r.get("sample_id") else ""
    metadata.write_tsv(rows, tmp_path / "res" / "11_summary" / "sample_table.tsv")
    (tmp_path / "params_used.json").write_text(json.dumps({"k_anonymity": 5, "sormas_key_kind": "EpidNumber"}))
    r = export.export(tmp_path / "res", tmp_path / "o", tier="restricted", confirm_restricted=True, run_dir=tmp_path)
    got = _env(r)["Tables"]["GenomicCaseResults"]["Rows"]
    assert all(x["Joinable"] and x["CaseKeyKind"] == "EpidNumber" and x["CaseKey"].startswith("NIE/") for x in got)


# ---------------------------------------------------------------- reserved contact tables
def test_contact_tables_are_reserved_and_say_why(built):
    out, r = built
    assert "GenomicClusterConcordanceSummary" not in _env(r)["Tables"]
    notes = (Path(r["folder"]) / "NOTES.tsv").read_text(encoding="utf-8")
    assert "GenomicClusterConcordanceSummary" in notes and "future_support" in notes
    spec = C.TABLES["GenomicContactLinkConcordance"]
    assert spec.tier == C.RESTRICTED and {"SnpDistance", "DaysApart", "ContactLinked", "ContactCategory"} <= set(spec.colnames) and spec.column("ContactLinked").nullable
    sql = (Path(__file__).parent.parent / "docs" / "davt_sormas_extract.sql").read_text(encoding="utf-8")
    assert "FUTURE: contacts" in sql and "PLACEHOLDERS" in sql
    for line in sql.split("FUTURE: contacts", 1)[1].splitlines()[1:]:
        assert not line.strip() or line.lstrip().startswith("--"), line


def test_the_sql_extract_never_selects_an_identifier():
    sql = (Path(__file__).parent.parent / "docs" / "davt_sormas_extract.sql").read_text(encoding="utf-8")
    active = "\n".join(l for l in sql.splitlines() if not l.lstrip().startswith("--"))
    for bad in ("FirstName", "LastName", "Nickname", "PhoneNumber", "Address", "Street", "HouseNumber", "GpsLat", "GpsLong", "BirthDay", "BirthMonth", "PersonId", "PersonUuid"):
        assert bad not in active, bad
    assert "Disease = 'Lassa'" in active


# ---------------------------------------------------------------- push client and reference receiver
@pytest.fixture
def server(tmp_path):
    def start(token=None, fail_first=0):
        srv = mock.make_server(tmp_path / "store", token=token, fail_first=fail_first)
        threading.Thread(target=srv.serve_forever, daemon=True).start()
        return srv
    started = []

    def factory(**kw):
        s = start(**kw)
        started.append(s)
        return s
    yield factory
    for s in started:
        s.shutdown()
        s.server_close()


def _url(srv):
    return f"http://127.0.0.1:{srv.server_address[1]}"


def test_dry_run_sends_nothing_then_send_is_accepted_and_a_replay_is_a_noop(built, server, tmp_path):
    out, r = built
    srv = server()
    env = {"GENOSUV_DAVT_URL": _url(srv)}
    rep = push.push(r["folder"], log_dir=tmp_path, environ=env)
    assert rep["outcome"] == "dry_run" and srv.state["posts"] == 0 and "Nothing was sent" in rep["message"]
    rep = push.push(r["folder"], log_dir=tmp_path, environ=env, send=True)
    assert rep["outcome"] == "sent" and srv.state["posts"] == 1 and len(srv.store.index) == 1
    rep = push.push(r["folder"], log_dir=tmp_path, environ=env, send=True)
    assert rep["outcome"] == "duplicate" and len(srv.store.index) == 1
    assert (tmp_path / "push_log.tsv").read_text(encoding="utf-8").count("\tok\t") == 2


def test_a_server_error_is_retried_but_a_client_error_is_not(built, server, tmp_path):
    out, r = built
    sleeps = []
    srv = server(fail_first=2)
    rep = push.push(r["folder"], log_dir=tmp_path, environ={"GENOSUV_DAVT_URL": _url(srv)}, send=True, sleep=sleeps.append)
    assert rep["outcome"] == "sent" and rep["attempts"] == 3 and sleeps == [1.0, 2.0]
    srv2 = server(token="right-token")
    bad = push.push(r["folder"], log_dir=tmp_path, environ={"GENOSUV_DAVT_URL": _url(srv2), "GENOSUV_DAVT_TOKEN": "wrong-token"}, send=True, sleep=sleeps.append)
    assert bad["outcome"] == "failed" and bad["attempts"] == 1 and "rejected the token" in bad["message"]
    srv3 = server(fail_first=99)
    dead = push.push(r["folder"], log_dir=tmp_path, environ={"GENOSUV_DAVT_URL": _url(srv3)}, send=True, retries=2, sleep=lambda s: None)
    assert dead["outcome"] == "failed" and dead["attempts"] == 3


def test_a_wrong_path_and_a_schema_error_are_reported_not_hidden(built, server, tmp_path):
    out, r = built
    srv = server()
    base = _url(srv)
    assert push.target_url(base).endswith("/v1/payloads")
    env = copy.deepcopy(_env(r))
    _first_row(env, "GenomicLineageByPeriod").update(Period="not-a-month")
    req = urllib.request.Request(base + "/v1/payloads", data=json.dumps(env).encode(), method="POST",
                                 headers={"Content-Type": "application/json", "Idempotency-Key": env["PayloadId"]})
    try:
        urllib.request.urlopen(req)
        assert False, "expected 422"
    except urllib.error.HTTPError as e:
        body = json.loads(e.read())
        assert e.code == 422 and any("Period" in x for x in body["Errors"])
    req = urllib.request.Request(base + "/v1/payloads", data=json.dumps(_env(r)).encode(), method="POST", headers={"Idempotency-Key": "different"})
    try:
        urllib.request.urlopen(req)
        assert False
    except urllib.error.HTTPError as e:
        assert e.code == 400
    req = urllib.request.Request(base + "/v2/payloads", data=b"{}", method="POST")
    try:
        urllib.request.urlopen(req)
        assert False
    except urllib.error.HTTPError as e:
        assert e.code == 404


def test_supersedes_marks_the_earlier_payload_not_current(fx, server, tmp_path):
    srv = server()
    envn = {"GENOSUV_DAVT_URL": _url(srv)}
    a = export.export(fx["results"], tmp_path / "o")
    b = export.export(fx["results"], tmp_path / "o")
    for x in (a, b):
        assert push.push(x["folder"], log_dir=tmp_path, environ=envn, send=True)["outcome"] == "sent"
    cur = {k: v["IsCurrent"] for k, v in srv.store.index.items()}
    assert cur == {a["payload_id"]: False, b["payload_id"]: True}


def test_a_confused_reply_is_treated_as_not_delivered(built, tmp_path):
    from http.server import BaseHTTPRequestHandler, HTTPServer

    class H(BaseHTTPRequestHandler):
        def log_message(self, *a):
            pass

        def do_POST(self):
            self.rfile.read(int(self.headers.get("Content-Length") or 0))
            b = json.dumps({"PayloadId": "someone-else", "Status": "accepted"}).encode()
            self.send_response(201)
            self.send_header("Content-Length", str(len(b)))
            self.end_headers()
            self.wfile.write(b)

    srv = HTTPServer(("127.0.0.1", 0), H)
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    try:
        rep = push.push(built[1]["folder"], log_dir=tmp_path, environ={"GENOSUV_DAVT_URL": f"http://127.0.0.1:{srv.server_address[1]}"}, send=True)
    finally:
        srv.shutdown()
        srv.server_close()
    assert rep["outcome"] == "failed" and "NOT delivered" in rep["message"]


def test_push_refuses_unsafe_addresses_and_missing_settings(built):
    f = built[1]["folder"]
    with pytest.raises(push.PushError, match="not set"):
        push.push(f, environ={})
    with pytest.raises(push.PushError, match="https"):
        push.push(f, environ={"GENOSUV_DAVT_URL": "http://davt.example.invalid"})
    with pytest.raises(push.PushError, match="credentials"):
        push.push(f, environ={"GENOSUV_DAVT_URL": "https://user:pw@davt.example.invalid"})
    assert push.target_url("https://davt.example.invalid/api").endswith("/api/v1/payloads")


def test_restricted_payload_needs_confirmation_its_own_endpoint_and_a_token(fx, tmp_path, server):
    r = export.export(fx["results"], tmp_path / "o", tier="restricted", confirm_restricted=True)
    with pytest.raises(push.PushError, match="confirm-restricted"):
        push.push(r["folder"], environ={"GENOSUV_DAVT_URL": "https://example.invalid"})
    with pytest.raises(push.PushError, match="GENOSUV_DAVT_RESTRICTED_URL"):                    # the public endpoint is never used for it
        push.push(r["folder"], environ={"GENOSUV_DAVT_URL": "https://example.invalid"}, confirm_restricted=True)
    srv = server(token="t-secret")
    with pytest.raises(push.PushError, match="TOKEN"):
        push.push(r["folder"], environ={"GENOSUV_DAVT_RESTRICTED_URL": _url(srv)}, confirm_restricted=True)
    ok = push.push(r["folder"], log_dir=tmp_path, send=True, confirm_restricted=True,
                   environ={"GENOSUV_DAVT_RESTRICTED_URL": _url(srv), "GENOSUV_DAVT_RESTRICTED_TOKEN": "t-secret"})
    assert ok["outcome"] == "sent"
    open_srv = server()                                                                           # a receiver without authentication refuses a restricted payload
    refused = push.push(r["folder"], log_dir=tmp_path, send=True, confirm_restricted=True, sleep=lambda s: None,
                        environ={"GENOSUV_DAVT_RESTRICTED_URL": _url(open_srv), "GENOSUV_DAVT_RESTRICTED_TOKEN": "anything"})
    assert refused["outcome"] == "failed"


def test_the_token_never_reaches_a_log_a_payload_or_the_report(built, server, tmp_path):
    out, r = built
    tok = "tok-9f3c-DO-NOT-LEAK"
    srv = server(token=tok)
    rep = push.push(r["folder"], log_dir=tmp_path, environ={"GENOSUV_DAVT_URL": _url(srv), "GENOSUV_DAVT_TOKEN": tok}, send=True)
    assert rep["outcome"] == "sent"
    bad = push.push(r["folder"], log_dir=tmp_path, environ={"GENOSUV_DAVT_URL": _url(srv), "GENOSUV_DAVT_TOKEN": tok + "x"}, send=True)
    blob = json.dumps(rep) + json.dumps(bad) + (tmp_path / "push_log.tsv").read_text(encoding="utf-8")
    for p in Path(r["folder"]).iterdir():
        if p.suffix in (".json", ".csv", ".tsv"):
            blob += p.read_text(encoding="utf-8")
    assert tok not in blob
    assert "Bearer" not in blob.replace("Bearer ***", "")


def test_a_token_file_must_be_private_on_posix(tmp_path):
    f = tmp_path / "t"
    f.write_text("abc\n")
    env = {"GENOSUV_DAVT_TOKEN_FILE": str(f)}
    if os.name == "posix":
        os.chmod(f, 0o644)
        with pytest.raises(push.PushError, match="chmod 600"):
            push.secret("GENOSUV_DAVT_TOKEN", env)
        os.chmod(f, 0o600)
    assert push.secret("GENOSUV_DAVT_TOKEN", env) == "abc"
    assert push.secret("GENOSUV_DAVT_TOKEN", {"GENOSUV_DAVT_TOKEN": " direct "}) == "direct"


def test_gzip_bodies_are_accepted(built, server):
    srv = server()
    env = _env(built[1])
    body = gzip.compress(json.dumps(env).encode())
    req = urllib.request.Request(_url(srv) + "/v1/payloads", data=body, method="POST",
                                 headers={"Content-Encoding": "gzip", "Idempotency-Key": env["PayloadId"], "Content-Type": "application/json"})
    assert urllib.request.urlopen(req).status == 201


# ---------------------------------------------------------------- catalog
def test_the_catalog_is_valid_and_honest():
    cat = catalog.load()
    assert catalog.validate(cat) == []
    c = catalog.counts(cat)
    assert c["future_support"] >= 4 and c["available"] > 20 and c["not_possible"] > 5 and c["total"] == sum(v for k, v in c.items() if k != "total")
    by = {r["id"]: r for r in cat["analytics"]}
    for i in ("tx-network", "tx-concordance", "tx-pairs", "tx-serial-interval"):
        assert by[i]["status"] == "future_support" and "PLACEHOLDERS" in by[i]["future_support_needs"] and "ContactClassification" in by[i]["future_support_needs"]
    for i in ("env-wastewater", "xb-incidence", "escape-post-rollout"):
        assert by[i]["status"] == "not_possible"
    for r in cat["analytics"]:
        if r["status"] == "available":
            for t in r["davt_tables"]:
                assert t in C.TABLES
        if r["tier"] == "public":
            assert all(C.TABLES[t].tier == "public" for t in r["davt_tables"])


def test_every_available_public_analytic_is_actually_built(built):
    out, r = built
    shipped = set(_env(r)["Tables"])
    optional = {"GenomicRtEstimates", "GenomicEarlyWarningSignals", "GenomicClusterConcordanceSummary", "GenomicNegativesAuditSummary", "GenomicTmrcaSkygrid", "GenomicAssayMismatchSummary"}
    for row in catalog.load()["analytics"]:
        if row["status"] == "available" and row["tier"] == "public":
            for t in row["davt_tables"]:
                assert t in shipped or t in optional, (row["id"], t)


def test_the_catalog_document_is_the_rendered_catalog():
    doc = (Path(__file__).parent.parent / "docs" / "analytics_catalog.md").read_text(encoding="utf-8")
    assert doc == catalog.to_markdown(catalog.load()), "run: genosuv davt-catalog --markdown docs/analytics_catalog.md"
    assert "future_support" in doc and "PLACEHOLDERS" in doc


def test_a_bad_catalog_is_caught():
    cat = catalog.load()
    bad = copy.deepcopy(cat)
    bad["analytics"][0]["status"] = "great"
    bad["analytics"].append(dict(bad["analytics"][1]))
    bad["analytics"].append({"id": "x1", "title": "t", "domain": "d", "audience": "a", "tier": "public", "status": "future_support", "refresh": "r"})
    bad["analytics"].append({"id": "x2", "title": "t", "domain": "d", "audience": "a", "tier": "public", "status": "available", "refresh": "r", "davt_tables": ["GenomicCaseResults"], "since": "1.0.0"})
    errs = catalog.validate(bad)
    assert any("unknown status" in e for e in errs) and any("duplicate id" in e for e in errs)
    assert any("future_support_needs" in e for e in errs) and any("restricted table" in e for e in errs)


# ---------------------------------------------------------------- degradation, CLI, workflow
def test_it_builds_what_it_can_from_a_nearly_empty_folder(tmp_path):
    (tmp_path / "results").mkdir()
    r = export.export(tmp_path / "results", tmp_path / "o")
    assert {"GenomicPipelineVersions", "GenomicCatalog", "GenomicSuppressionReport", "GenomicDimSegment", "GenomicDimLab", "GenomicDataQualityChecks"} <= set(_env(r)["Tables"])
    assert not {"GenomicLineageByPeriod", "GenomicRunSummary", "GenomicDimPlace"} & set(_env(r)["Tables"])
    assert any(s["table"] == "GenomicRunSummary" for s in r["skipped"])


def test_the_real_quick_test_run_builds_without_error_and_without_patient_values(tmp_path):
    hits = glob.glob(r"F:\GenoSuvData\*20261113-023246\results")
    if not hits:
        pytest.skip("the real pilot results are not on this computer")
    r = export.export(hits[0], tmp_path)
    assert envelope.validate_envelope(_env(r)) == [] and "GenomicRunSummary" in r["tables"]
    blob = (Path(r["folder"]) / "envelope.json").read_text(encoding="utf-8")
    ids = {x["sample_id"] for x in metadata.read_tsv(Path(hits[0]) / "11_summary" / "sample_table.tsv") if x.get("sample_id") and len(x["sample_id"]) > 3}
    assert not any(f'"{i}"' in blob for i in ids)


def _cli(*args):
    ap = argparse.ArgumentParser()
    sp = ap.add_subparsers(dest="cmd")
    cli_davt.register(sp)
    a = ap.parse_args(list(args))
    return a.f(a)


def test_the_commands_work_end_to_end(fx, tmp_path, capsys, monkeypatch, server):
    monkeypatch.setenv("GENOSUV_SUBMITTER_NAME", "Ada Obi")                 # DAVT asks who sent a payload: davt-push --send refuses one without
    monkeypatch.setenv("GENOSUV_SUBMITTER_EMAIL", "ada.obi@lab.example.org")
    monkeypatch.setenv("GENOSUV_SUBMITTER_ORGANISATION", "Example Reference Laboratory")
    assert _cli("davt-export", str(fx["results"]), "--out", str(tmp_path / "o")) == 0
    assert "Nothing was sent" in capsys.readouterr().out
    assert _cli("davt-export", str(fx["results"]), "--out", str(tmp_path / "o"), "--tier", "restricted") == 3
    folder = next((tmp_path / "o" / "payloads").iterdir())
    assert _cli("davt-validate", str(folder)) == 0
    srv = server()
    monkeypatch.setenv("GENOSUV_DAVT_URL", _url(srv))
    assert _cli("davt-push", str(tmp_path / "o")) == 0 and srv.state["posts"] == 0
    assert _cli("davt-push", str(tmp_path / "o"), "--send") == 0 and len(srv.store.index) == 1
    monkeypatch.delenv("GENOSUV_DAVT_URL")
    assert _cli("davt-push", str(folder)) == 3
    assert _cli("davt-catalog") == 0


def test_the_workflow_step_builds_only_and_refuses_the_restricted_tier():
    raw = (Path(__file__).parent.parent / "workflows" / "modules" / "davt.nf").read_text(encoding="utf-8")
    nf = "\n".join(l for l in raw.splitlines() if not l.lstrip().startswith("//"))
    assert "process DAVT_EXPORT" in nf and "errorStrategy 'ignore'" in nf
    assert "--tier public" in nf and "davt-push" not in nf and "--send" not in nf and "curl" not in nf and "http" not in nf


# ---------------------------------------------------------------- DAVT endpoint behaviour (schema 1.2.0 push note)
def test_health_check_reads_the_site_root_and_never_posts(server):
    srv = server()
    r = push.health({"GENOSUV_DAVT_URL": _url(srv)})
    assert r["ok"] and r["schema_version"] == C.SCHEMA_VERSION and srv.state["posts"] == 0
    dead = push.health({"GENOSUV_DAVT_URL": "http://127.0.0.1:9"}, timeout=2)
    assert not dead["ok"] and "No answer" in dead["message"]


def test_the_fingerprint_is_checked_before_anything_is_sent(built, tmp_path):
    out, r = built
    env = json.loads((Path(r["folder"]) / "envelope.json").read_text(encoding="utf-8"))
    assert push.fingerprint_problems(env) == []
    bad = dict(env, ParamsHash="xyz", Tables={k: {"Rows": v["Rows"]} for k, v in env["Tables"].items() if k not in push.PROVENANCE})
    p = push.fingerprint_problems(bad)
    assert any("ParamsHash" in x for x in p) and any("provenance" in x for x in p) and any("TableVersion" in x for x in p)


def _fake(monkeypatch, replies):
    seq = list(replies)
    def post(url, body, headers, timeout, ca=None, rh=None):
        code, data, hd = seq.pop(0)
        if rh is not None:
            rh.update({k.lower(): v for k, v in hd.items()})
        return code, json.dumps(data).encode()
    monkeypatch.setattr(push, "_post", post)


def test_429_waits_for_retry_after_and_quarantined_rows_are_reported(built, tmp_path, monkeypatch):
    out, r = built
    env = json.loads((Path(r["folder"]) / "envelope.json").read_text(encoding="utf-8"))
    rows = {n: len(t["Rows"]) for n, t in env["Tables"].items()}
    first = next(iter(rows))
    got = dict(rows); got[first] -= 1
    _fake(monkeypatch, [(429, {}, {"Retry-After": "7"}), (201, {"PayloadId": env["PayloadId"], "Status": "accepted", "RowCounts": got, "Quarantined": 1}, {})])
    waits = []
    rep = push.push(r["folder"], log_dir=tmp_path, environ={"GENOSUV_DAVT_URL": "http://localhost:5000/"}, send=True, sleep=waits.append)
    assert rep["outcome"] == "sent" and waits == [7.0] and rep["quarantined"] == 1 and "quarantined 1 row" in rep["message"]
    got[first] -= 2                                   # a shortfall that the quarantine count does not explain is not delivery
    _fake(monkeypatch, [(201, {"PayloadId": env["PayloadId"], "Status": "accepted", "RowCounts": got, "Quarantined": 1}, {})])
    assert push.push(r["folder"], log_dir=tmp_path, environ={"GENOSUV_DAVT_URL": "http://localhost:5000/"}, send=True)["outcome"] == "failed"


def test_a_ca_bundle_must_exist_and_other_client_errors_are_not_retried(built, tmp_path, monkeypatch):
    out, r = built
    with pytest.raises(push.PushError, match="CA_BUNDLE"):
        push.push(r["folder"], log_dir=tmp_path, environ={"GENOSUV_DAVT_URL": "http://localhost:5000/", "GENOSUV_DAVT_CA_BUNDLE": str(tmp_path / "none.pem")})
    _fake(monkeypatch, [(409, {"Error": "different body"}, {})])
    rep = push.push(r["folder"], log_dir=tmp_path, environ={"GENOSUV_DAVT_URL": "http://localhost:5000/"}, send=True)
    assert rep["outcome"] == "failed" and rep["attempts"] == 1 and "different payload" in rep["message"]


def test_restricted_health_needs_the_restricted_token_and_reports_the_tier(server):
    srv = server(token="t-secret")
    env = {"GENOSUV_DAVT_RESTRICTED_URL": _url(srv), "GENOSUV_DAVT_RESTRICTED_TOKEN": "t-secret"}
    assert push.health(env, restricted=True)["ok"]
    assert not push.health({**env, "GENOSUV_DAVT_RESTRICTED_TOKEN": "wrong"}, restricted=True)["ok"]
    with pytest.raises(push.PushError, match="TOKEN"):
        push.health({"GENOSUV_DAVT_RESTRICTED_URL": _url(srv)}, restricted=True)
    assert not push.health({"GENOSUV_DAVT_URL": _url(srv)})["ok"] is False                      # the public check is unaffected
