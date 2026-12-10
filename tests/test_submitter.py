"""Schema 1.7.0: who sent the payload (Submitter) and how it was made (RunInfo), on the command line, in the pipeline settings and in the web interface."""
import json
import sys
import threading
import urllib.error
import urllib.request
from http.server import ThreadingHTTPServer
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).parent))
from genosuv import cli, web  # noqa: E402
from genosuv.davt import contract as C, envelope, export, mock, push, submitter as S  # noqa: E402
from test_davt_tables import _rows, _write  # noqa: E402

GOOD = {"name": "Ada Obi", "email": "ada.obi@lab.example.org", "organisation": "Example Reference Laboratory", "role": "Scientist", "consent": True}


@pytest.fixture(autouse=True)
def home(tmp_path, monkeypatch):
    monkeypatch.setenv("GENOSUV_HOME", str(tmp_path / "home"))
    for v in list(S.ENV.values()) + [S.CONSENT_ENV]:
        monkeypatch.delenv(v, raising=False)


def _env(r):
    return json.loads((Path(r["folder"]) / "envelope.json").read_text(encoding="utf-8"))


def test_schema_is_1_7_and_the_blocks_are_optional_in_the_schema():
    assert C.SCHEMA_VERSION == "1.7.0"
    sch = C.envelope_schema()
    assert "Submitter" in sch["properties"] and "RunInfo" in sch["properties"] and "Submitter" not in sch["required"] and "RunInfo" not in sch["required"]


def test_problems_and_resolution_order(monkeypatch):
    assert S.problems(GOOD) == []
    assert any("email" in p for p in S.problems({**GOOD, "email": "not-an-address"}))
    assert any("organisation" in p for p in S.problems({**GOOD, "organisation": " "}))
    assert any("control" in p for p in S.problems({**GOOD, "name": "Ada" + chr(10) + "Obi"}))
    assert S.problems({**GOOD, "name": "A" * 201})
    S.save_profile({**GOOD, "name": "From Profile"})
    assert S.resolve()["name"] == "From Profile" and S.resolve()["consent"] is True
    monkeypatch.setenv(S.ENV["name"], "From Env")
    assert S.resolve()["name"] == "From Env"
    assert S.resolve({"name": "From Flag"})["name"] == "From Flag"
    assert S.resolve({"consent": False})["consent"] is False
    S.clear_profile()
    monkeypatch.delenv(S.ENV["name"])
    assert S.resolve(pipeline={"submitter_name": "From Pipeline", "submitter_consent": True})["name"] == "From Pipeline"
    assert S.resolve(pipeline={"submitter_consent": "true"})["consent"] is True
    assert S.resolve()["consent"] is True                                        # sharing is on by default
    assert S.resolve(pipeline={"submitter_consent": False})["consent"] is False
    monkeypatch.setenv(S.CONSENT_ENV, "no")
    assert S.resolve()["consent"] is False
    assert S.problems({**GOOD, "role": ""}) == [] and S.block({**GOOD, "role": ""})["Role"] is None       # the role is optional


def test_block_is_built_by_default_and_not_when_sharing_is_switched_off():
    assert S.block({"name": "", "email": "", "organisation": "", "role": "", "consent": True}) is None
    assert S.block({**GOOD, "consent": False}) is None
    with pytest.raises(ValueError, match="email"):
        S.block({**GOOD, "email": "x"})
    b = S.block(GOOD)
    assert b["Name"] == "Ada Obi" and b["ConsentToShare"] is True and b["Role"] == "Scientist" and b["RecordedAt"].endswith("Z")


def test_run_info_keeps_only_safe_settings():
    ri = S.run_info({"k_anonymity": 5, "pathogen": "lassa", "salt": "s3cret", "min_depth": 10, "geo_level": "C:/Users/x/secret", "case_counts": "C:/x/y.csv"}, "web interface")
    assert ri["Interface"] == "web interface" and ri["Settings"] == {"pathogen": "lassa", "k_anonymity": 5, "min_depth": 10}
    assert "s3cret" not in json.dumps(ri) and "Users" not in json.dumps(ri)
    assert S.run_info({}, "nonsense")["Interface"] == "command line"


def test_export_carries_submitter_and_run_info_and_the_hash_does_not_depend_on_them(tmp_path):
    res = _write(tmp_path, _rows(n=60), {"k_anonymity": 5})
    plain = export.export(res, tmp_path / "a")
    assert "Submitter" not in _env(plain) and any("No submitter details" in a for a in plain["alerts"]) and plain["submitter"] is None
    r = export.export(res, tmp_path / "b", submitter=GOOD, interface="web interface")
    env = _env(r)
    assert env["SchemaVersion"] == "1.7.0" and env["Submitter"]["Email"] == GOOD["email"] and env["RunInfo"]["Interface"] == "web interface"
    assert envelope.validate_envelope(env) == [] and not any("No submitter" in a for a in r["alerts"])
    assert env["ParamsHash"] == _env(plain)["ParamsHash"]
    assert "Submitter" not in json.dumps(env["Tables"])                                  # never inside a table
    off = export.export(res, tmp_path / "c", submitter={**GOOD, "consent": False})                  # sharing switched off: no block, an alert, not an error
    assert "Submitter" not in _env(off) and any("No submitter details" in a for a in off["alerts"])
    no_role = {k: v for k, v in GOOD.items() if k != "role"}
    assert _env(export.export(res, tmp_path / "e", submitter=no_role))["Submitter"]["Role"] is None
    with pytest.raises(ValueError, match="email"):
        export.export(res, tmp_path / "d", submitter={**GOOD, "email": "nope"})


def test_restricted_payload_carries_the_submitter_too(tmp_path):
    res = _write(tmp_path, _rows(n=60), {"k_anonymity": 5})
    r = export.export(res, tmp_path / "r", tier="restricted", confirm_restricted=True, submitter=GOOD)
    assert _env(r)["Submitter"]["Organisation"] == GOOD["organisation"]


def test_the_validator_rejects_a_bad_block(tmp_path):
    res = _write(tmp_path, _rows(n=60))
    env = _env(export.export(res, tmp_path / "o", submitter=GOOD))
    for mut in ({"ConsentToShare": False}, {"Email": "bad"}, {"Name": ""}, {"Organisation": None}):
        e = json.loads(json.dumps(env))
        e["Submitter"].update(mut)
        assert envelope.validate_envelope(e), mut
    e = json.loads(json.dumps(env))
    e["Submitter"] = None
    assert envelope.validate_envelope(e) == []


def test_pipeline_settings_reach_the_export_and_stay_out_of_the_hash(tmp_path):
    res = _write(tmp_path, _rows(n=60), {"k_anonymity": 5})
    base = _env(export.export(res, tmp_path / "a"))["ParamsHash"]
    from genosuv.dashboard import common as D
    p = Path(D.Results(res).run) / "params_used.json"
    cfg = json.loads(p.read_text(encoding="utf-8"))
    cfg.update(submitter_name=GOOD["name"], submitter_email=GOOD["email"], submitter_organisation=GOOD["organisation"], submitter_consent=True)
    p.write_text(json.dumps(cfg), encoding="utf-8")
    env = _env(export.export(res, tmp_path / "b", interface="pipeline"))
    assert env["Submitter"]["Name"] == GOOD["name"] and env["RunInfo"]["Interface"] == "pipeline" and env["ParamsHash"] == base


def test_command_line_profile_export_and_push(tmp_path, capsys):
    res = _write(tmp_path, _rows(n=60), {"k_anonymity": 5})
    assert cli.main(["davt-submitter", "set", "--name", "Ada Obi", "--email", "bad", "--organisation", "Lab"]) == 2
    assert cli.main(["davt-submitter", "set", "--name", "Ada Obi", "--email", GOOD["email"]]) == 2                 # organisation is required
    assert cli.main(["davt-submitter", "set", "--name", "Ada Obi", "--email", GOOD["email"], "--organisation", GOOD["organisation"]]) == 0   # no role, no consent flag
    assert cli.main(["davt-submitter", "show"]) == 0
    shown = capsys.readouterr().out
    assert GOOD["email"] in shown and '"consent": true' in shown
    out = tmp_path / "o"
    assert cli.main(["davt-export", str(res), "--out", str(out)]) == 0
    folder = next((out / "payloads").iterdir())
    assert json.loads((folder / "envelope.json").read_text(encoding="utf-8"))["Submitter"]["Name"] == "Ada Obi"
    # a payload without details is refused on --send, and a dry run is allowed
    S.clear_profile()
    out2 = tmp_path / "o2"
    assert cli.main(["davt-export", str(res), "--out", str(out2)]) == 0
    f2 = next((out2 / "payloads").iterdir())
    srv = mock.make_server(tmp_path / "store")
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    try:
        import os
        os.environ["GENOSUV_DAVT_URL"] = f"http://127.0.0.1:{srv.server_address[1]}"
        assert cli.main(["davt-push", str(f2)]) == 0
        assert cli.main(["davt-push", str(f2), "--send"]) == 3 and srv.state["posts"] == 0
        assert "submitter" in capsys.readouterr().err
        assert cli.main(["davt-export", str(res), "--out", str(tmp_path / "o3"), "--submitter-name", GOOD["name"], "--submitter-email", GOOD["email"],
                         "--organisation", GOOD["organisation"]]) == 0
        assert cli.main(["davt-push", str(next((tmp_path / "o3" / "payloads").iterdir())), "--send"]) == 0 and srv.state["posts"] == 1
        listed = list(srv.store.index.values())[0]
        assert listed["HasSubmitter"] is True and listed["SubmitterOrganisation"] == GOOD["organisation"] and GOOD["email"] not in json.dumps(listed)
        stored = json.loads(next(Path(tmp_path / "store").glob("*.json")).read_text(encoding="utf-8"))
        assert stored["Submitter"]["Email"] == GOOD["email"]
    finally:
        os.environ.pop("GENOSUV_DAVT_URL", None)
        srv.shutdown()
        srv.server_close()
    assert cli.main(["davt-submitter", "clear"]) == 0


def test_the_receiver_refuses_a_bad_submitter(tmp_path):
    res = _write(tmp_path, _rows(n=60))
    r = export.export(res, tmp_path / "o", submitter=GOOD)
    env = _env(r)
    env["Submitter"]["Email"] = "bad"
    srv = mock.make_server(tmp_path / "store")
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    try:
        req = urllib.request.Request(f"http://127.0.0.1:{srv.server_address[1]}/v1/payloads", data=json.dumps(env).encode(), method="POST",
                                     headers={"Content-Type": "application/json", "Idempotency-Key": env["PayloadId"], "X-Genosuv-Schema-Version": env["SchemaVersion"]})
        with pytest.raises(urllib.error.HTTPError) as e:
            urllib.request.urlopen(req)
        assert e.value.code == 422
    finally:
        srv.shutdown()
        srv.server_close()


def test_web_endpoints_save_validate_and_report_state(tmp_path):
    srv = ThreadingHTTPServer(("127.0.0.1", 0), web.make_handler(tmp_path))
    srv.no_token = True
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    base = f"http://127.0.0.1:{srv.server_address[1]}"

    def post(path, body):
        req = urllib.request.Request(base + path, data=json.dumps(body).encode(), method="POST", headers={"Content-Type": "application/json"})
        try:
            return 200, json.loads(urllib.request.urlopen(req).read())
        except urllib.error.HTTPError as e:
            return e.code, json.loads(e.read())
    try:
        st = json.loads(urllib.request.urlopen(base + "/api/davt/state").read())
        assert st["saved"] is False and st["profile"]["name"] == ""
        code, j = post("/api/davt/submitter", {"name": "Ada Obi", "email": "bad", "organisation": "Lab", "consent": True})
        assert code == 400 and "email" in j["error"]
        code, j = post("/api/davt/submitter", {"name": "Ada Obi", "email": GOOD["email"], "organisation": "Lab"})            # no role, no consent key
        assert code == 200 and j["saved"] is True
        assert json.loads(urllib.request.urlopen(base + "/api/davt/state").read())["consent"] is True
        assert post("/api/davt/submitter", {"name": "Ada Obi", "email": GOOD["email"], "organisation": "Lab", "consent": False})[0] == 200
        assert json.loads(urllib.request.urlopen(base + "/api/davt/state").read())["consent"] is False
        code, j = post("/api/davt/submitter", {"name": "Ada Obi", "email": GOOD["email"], "organisation": "Lab", "role": "", "consent": True})
        assert code == 200 and j["saved"] is True
        st = json.loads(urllib.request.urlopen(base + "/api/davt/state").read())
        assert st["saved"] is True and st["consent"] is True and st["profile"]["email"] == GOOD["email"]
        code, j = post("/api/davt/export", {"run": "no-such-run"})
        assert code == 400 and "no results" in j["error"]
        assert post("/api/davt/submitter", {"clear": True})[1]["cleared"] is True
        assert json.loads(urllib.request.urlopen(base + "/api/davt/state").read())["saved"] is False
    finally:
        srv.shutdown()
        srv.server_close()
