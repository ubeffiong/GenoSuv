"""The NCBI API key: stored per user, signed into E-utilities requests only, never returned or logged."""
import json
import threading
import urllib.error
import urllib.request
from http.server import ThreadingHTTPServer

import pytest

from genosuv import ncbi, proc, web, workspace

KEY = "a1b2c3d4e5f6a7b8c9d0e1f2a3b4c5d6e7f8"       # a made-up value of the right shape


@pytest.fixture(autouse=True)
def _home(tmp_path, monkeypatch):
    monkeypatch.setenv("GENOSUV_HOME", str(tmp_path / "home"))
    for n in ncbi.ENV_NAMES:
        monkeypatch.delenv(n, raising=False)


def test_a_key_is_stored_in_the_user_profile_and_can_be_removed(tmp_path):
    assert ncbi.status() == {"set": False, "source": None} and ncbi.get_key() == ""
    ncbi.set_key(KEY)
    assert ncbi.get_key() == KEY and ncbi.status() == {"set": True, "source": "settings"}
    assert (workspace.home_dir() / "ncbi.json").is_file() and str(tmp_path / "home") in str(workspace.home_dir())
    ncbi.clear_key()
    assert ncbi.status()["set"] is False


def test_the_environment_wins_over_the_settings_file(monkeypatch):
    ncbi.set_key(KEY)
    monkeypatch.setenv("NCBI_API_KEY", "z" * 36)
    assert ncbi.get_key() == "z" * 36 and ncbi.source() == "environment"


def test_a_value_that_is_not_a_key_is_refused():
    for bad in ("", "short", "has spaces in it 123456789012345", "x" * 80, "key=" + "a" * 30):
        with pytest.raises(ValueError):
            ncbi.set_key(bad)
    assert not ncbi.status()["set"]


def test_the_key_is_added_to_eutils_urls_only():
    assert "api_key" not in ncbi.sign("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=nuccore")
    ncbi.set_key(KEY)
    u = ncbi.sign("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=nuccore")
    assert f"api_key={KEY}" in u and "tool=genosuv" in u and u.count("?") == 1
    other = "https://www.ebi.ac.uk/ena/portal/api/search?query=x"
    assert ncbi.sign(other) == other                                           # never sent to any other host


def test_the_key_reaches_commands_the_app_starts_and_nothing_else():
    assert "NCBI_API_KEY" not in ncbi.child_env({"A": "1"})
    ncbi.set_key(KEY)
    assert ncbi.child_env({"A": "1"})["NCBI_API_KEY"] == KEY and ncbi.child_env({"A": "1"})["A"] == "1"
    assert web._env()["NCBI_API_KEY"] == KEY


def test_text_that_shows_the_key_is_redacted():
    assert KEY not in proc.redact(f"GET https://eutils/...?db=x&api_key={KEY}&tool=genosuv")
    assert KEY not in proc.redact(f"NCBI_API_KEY={KEY}")


def test_the_web_api_reports_whether_a_key_is_set_and_never_the_key(tmp_path):
    srv = ThreadingHTTPServer(("127.0.0.1", 0), web.make_handler(tmp_path))
    srv.no_token = True
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    base = f"http://127.0.0.1:{srv.server_address[1]}"

    def call(path, body=None):
        req = urllib.request.Request(base + path, data=json.dumps(body).encode() if body is not None else None,
                                     headers={"Content-Type": "application/json"}, method="POST" if body is not None else "GET")
        try:
            with urllib.request.urlopen(req) as r:
                return r.status, r.read().decode()
        except urllib.error.HTTPError as e:
            return e.code, e.read().decode()

    try:
        assert json.loads(call("/api/ncbi")[1]) == {"set": False, "source": None}
        code, text = call("/api/ncbi", {"key": "not a key"})
        assert code == 400 and "NCBI API key" in text
        code, text = call("/api/ncbi", {"key": KEY})
        assert code == 200 and json.loads(text) == {"set": True, "source": "settings"} and KEY not in text
        assert KEY not in call("/api/ncbi")[1] and KEY not in call("/api/setup")[1]
        code, text = call("/api/ncbi", {"clear": True})
        assert json.loads(text)["set"] is False
        assert call("/api/ncbi/test", {})[0] == 200                              # answers (no key: says so) without making a network call
    finally:
        srv.shutdown()


def test_the_page_has_a_card_for_the_key_and_never_asks_the_server_for_it():
    page = (web.Path(web.__file__).parent / "data" / "wizard.html").read_text(encoding="utf-8")
    assert 'id="ncbicard"' in page and 'type="password"' in page
    assert "api/ncbi" in page and "get_key" not in page
