"""Every optional module's output is reachable from the app's Reports list, and the dashboard (which runs scripts) is served isolated from the app."""
import json
import threading
import urllib.request
from http.server import ThreadingHTTPServer
from pathlib import Path

import pytest

from genosuv import dashboard, web

NEW = {
    "results/dashboard.html": "Analytical dashboard", "results/27_quarto/report.html": "Editable report (Quarto)",
    "results/25_denovo/denovo_summary.tsv": "De novo assembly summary", "results/23_beast/beast_status.tsv": "BEAST skygrid status",
    "results/24_transmission/transmission_status.tsv": "Transmission trees status", "results/26_epitopes/glyco_scan.tsv": "Glycosylation sequon scan",
    "results/29_epi_models/rt.tsv": "Effective reproduction number (Rt)", "results/28_submission/validation_report.tsv": "Submission validation report",
    "results/davt/CHANGELOG.tsv": "DAVT payload changelog",
}


def test_each_new_output_is_offered_when_it_exists_and_only_then(tmp_path):
    assert web.run_reports(tmp_path) == []
    for rel in NEW:
        f = tmp_path / rel
        f.parent.mkdir(parents=True, exist_ok=True)
        f.write_text("x", encoding="utf-8")
    got = {r["path"]: r for r in web.run_reports(tmp_path)}
    for rel, title in NEW.items():
        assert rel in got and got[rel]["title"] == title, rel
    assert got["results/dashboard.html"]["interactive"] is True
    assert all(not r["interactive"] for rel, r in got.items() if rel != "results/dashboard.html")


def test_the_catalogue_paths_point_at_files_the_modules_really_write():
    """The names must match what the workflow publishes, or the entry would never show."""
    root = Path(web.__file__).parent.parent / "workflows" / "modules"
    text = "".join(f.read_text(encoding="utf-8") for f in root.glob("*.nf"))
    for rel in ("beast_status.tsv", "transmission_status.tsv", "denovo_summary.tsv", "denovo_decisions.tsv", "glyco_scan.tsv", "27_quarto", "28_submission", "29_epi_models"):
        assert rel in text, rel
    py = (Path(web.__file__).parent / "epimodels.py").read_text(encoding="utf-8")
    for n in ("rt.tsv", "nowcast.tsv", "anomalies.tsv", "seir_scenarios.tsv", "caveats.txt"):
        assert f'"{n}"' in py, n


def test_only_a_page_made_by_the_dashboard_writer_may_run_scripts(tmp_path):
    assert web.is_dashboard_page(b"<!doctype html><html><head><meta http-equiv=\"Content-Security-Policy\" content=\"default-src 'none'; style-src 'unsafe-inline'; "
                                 b"script-src 'unsafe-inline'; img-src data: blob:\">")
    assert not web.is_dashboard_page(b"<!doctype html><html><script>fetch('/api/runs')</script>")
    assert not web.is_dashboard_page(b"<html>script-src 'unsafe-inline'; img-src data: blob:")          # no doctype: not our writer's output
    assert "allow-same-origin" not in web.DASH_CSP and "allow-scripts" in web.DASH_CSP and "default-src 'none'" in web.DASH_CSP


def test_the_server_serves_the_dashboard_isolated_and_any_other_page_inert(tmp_path):
    runs = tmp_path / "runs" / "r1" / "results"
    runs.mkdir(parents=True)
    (runs / "dashboard.html").write_text("<!doctype html><html><head><meta http-equiv=\"Content-Security-Policy\" content=\"default-src 'none'; style-src 'unsafe-inline'; "
                                         "script-src 'unsafe-inline'; img-src data: blob:\"></head><body></body></html>", encoding="utf-8")
    (runs / "other.html").write_text("<!doctype html><script>1</script>", encoding="utf-8")
    (runs / "fake").mkdir()
    (runs / "fake" / "dashboard.html").write_text("<!doctype html><script>fetch('/api/runs')</script>", encoding="utf-8")      # a file merely NAMED dashboard.html
    srv = ThreadingHTTPServer(("127.0.0.1", 0), web.make_handler(tmp_path))
    srv.no_token = True
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    base = f"http://127.0.0.1:{srv.server_address[1]}/files/r1/results/"
    try:
        csp = lambda name: urllib.request.urlopen(base + name).headers.get("Content-Security-Policy")
        assert csp("dashboard.html") == web.DASH_CSP
        assert csp("other.html") == web.FILE_CSP
        assert csp("fake/dashboard.html") == web.FILE_CSP                                     # the name alone earns nothing
    finally:
        srv.shutdown()


# ---------------------------------------------------------------- a sandboxed frame has no cookie: it carries a link signed for one file
def _strict_server(tmp_path):
    run = tmp_path / "runs" / "r1" / "results"
    run.mkdir(parents=True)
    (run / "dashboard.html").write_text("<!doctype html><html><head><meta http-equiv=\"Content-Security-Policy\" content=\"default-src 'none'; style-src 'unsafe-inline'; "
                                        "script-src 'unsafe-inline'; img-src data: blob:\"></head><body>d</body></html>", encoding="utf-8")
    (run / "other.txt").write_text("secret", encoding="utf-8")
    srv = ThreadingHTTPServer(("127.0.0.1", 0), web.make_handler(tmp_path))      # no `no_token`: the real access rules apply
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    return srv, f"http://127.0.0.1:{srv.server_address[1]}"


def _status(url, headers=None):
    import urllib.error
    try:
        r = urllib.request.urlopen(urllib.request.Request(url, headers=headers or {}))
        return r.status, r
    except urllib.error.HTTPError as e:
        return e.code, e


def test_a_signed_link_opens_exactly_one_file_without_the_cookie(tmp_path):
    srv, base = _strict_server(tmp_path)
    try:
        assert _status(base + "/files/r1/results/dashboard.html")[0] == 403                            # no cookie, no key: refused
        code, r = _status(base + "/api/filelink?path=r1/results/dashboard.html", {"X-GenoSuv-Token": web.SESSION_TOKEN})
        assert code == 200
        link = json.loads(r.read())["url"]
        code, r = _status(base + link)
        assert code == 200 and r.headers.get("Content-Security-Policy") == web.DASH_CSP                # opens, and still isolated
        other = link.replace("dashboard.html", "other.txt")
        assert _status(base + other)[0] == 403                                                          # the signature names the file: no other file opens
        assert _status(base + link[:-3] + "000")[0] == 403                                              # a tampered signature fails
        exp = int(time_now()) - 5
        assert _status(base + f"/files/r1/results/dashboard.html?v={exp}.{web.file_sig('/files/r1/results/dashboard.html', exp)}")[0] == 403      # expired
        assert _status(base + "/api/runs?v=1.2")[0] == 403                                               # a link is for files only, never the API
        assert _status(base + "/api/filelink?path=r1/results/dashboard.html")[0] == 403                  # asking for a link needs the key
        assert _status(base + "/api/filelink?path=../x", {"X-GenoSuv-Token": web.SESSION_TOKEN})[0] == 404
    finally:
        srv.shutdown()


def time_now():
    import time
    return time.time()
