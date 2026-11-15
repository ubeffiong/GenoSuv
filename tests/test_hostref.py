"""Host (human) reference download from NCBI: verified, unpacked, never left half-written. A fake NCBI serves a tiny FASTA; nothing is downloaded."""
import gzip
import hashlib
from collections import namedtuple

import pytest

from genosuv import hostref

FASTA = b">chr1\nACGTACGTACGT\n>chr2\nTTGGCCAA\n"
GZ = gzip.compress(FASTA)
STEM = hostref.HOSTS["t2t"]["stem"]


class Resp:
    def __init__(self, data):
        self.data, self.pos = data, 0
        self.headers = {"Content-Length": str(len(data))}

    def read(self, n=-1):
        if n is None or n < 0:
            n, self.pos = len(self.data) - self.pos, self.pos
        b = self.data[self.pos:self.pos + n]
        self.pos += len(b)
        return b

    def __enter__(self):
        return self

    def __exit__(self, *a):
        return False


def fake_ncbi(md5=None, gz=GZ, fail=None):
    sums = f"{md5 or hashlib.md5(gz).hexdigest()}  ./{STEM}.fna.gz\n".encode()

    def opener(req, timeout=0):
        url = req.full_url
        if fail and fail in url:
            raise OSError("connection reset")
        if url.endswith("md5checksums.txt"):
            return Resp(sums)
        assert url.endswith(STEM + ".fna.gz"), url
        return Resp(gz)
    return opener


@pytest.fixture(autouse=True)
def plenty_of_space(monkeypatch):
    du = namedtuple("du", "total used free")
    monkeypatch.setattr(hostref.shutil, "disk_usage", lambda p: du(10**13, 0, 10**13))


def test_downloads_verifies_unpacks_and_removes_the_compressed_copy(tmp_path):
    lines = []
    res = hostref.fetch("t2t", tmp_path / "ref", log=lines.append, opener=fake_ncbi())
    p = tmp_path / "ref" / (STEM + ".fna")
    assert res["path"] == str(p) and not res["reused"] and res["accession"] == "GCF_009914755.1"
    assert p.read_bytes() == FASTA and p.read_bytes()[:1] == b">"          # a plain FASTA: the settings check needs it to start with '>'
    assert (tmp_path / "ref" / (STEM + ".fna.verified")).is_file()
    assert sorted(x.name for x in (tmp_path / "ref").iterdir()) == sorted([STEM + ".fna", STEM + ".fna.verified"])      # no .gz, no .part left behind
    assert any("checksum matches" in s for s in lines)


def test_a_wrong_checksum_deletes_the_download_and_says_so(tmp_path):
    with pytest.raises(hostref.HostRefError, match="does not match NCBI's checksum"):
        hostref.fetch("t2t", tmp_path, log=lambda *_: None, opener=fake_ncbi(md5="0" * 32))
    assert list(tmp_path.iterdir()) == []


def test_a_dropped_connection_keeps_nothing(tmp_path):
    with pytest.raises(hostref.HostRefError, match="download stopped"):
        hostref.fetch("t2t", tmp_path, log=lambda *_: None, opener=fake_ncbi(fail=".fna.gz"))
    assert list(tmp_path.iterdir()) == []


def test_no_internet_for_the_checksum_is_a_plain_message(tmp_path):
    with pytest.raises(hostref.HostRefError, match="could not reach NCBI"):
        hostref.fetch("t2t", tmp_path, log=lambda *_: None, opener=fake_ncbi(fail="md5checksums"))


def test_too_little_disk_space_is_refused_before_downloading(tmp_path, monkeypatch):
    du = namedtuple("du", "total used free")
    monkeypatch.setattr(hostref.shutil, "disk_usage", lambda p: du(10**10, 0, 10**9))
    with pytest.raises(hostref.HostRefError, match="not enough free space"):
        hostref.fetch("t2t", tmp_path, log=lambda *_: None, opener=fake_ncbi(fail="anything"))


def test_a_verified_file_is_reused_not_downloaded_again(tmp_path, monkeypatch):
    (tmp_path / (STEM + ".fna")).write_bytes(FASTA)
    (tmp_path / (STEM + ".fna.verified")).write_text("x")
    monkeypatch.setattr(hostref, "_looks_like_fasta", lambda p: True)
    monkeypatch.setattr(type(tmp_path / "x"), "stat", lambda self, **k: type("S", (), {"st_size": 3_100_000_000, "st_mode": 0o100644})(), raising=False)

    def boom(*a, **k):
        raise AssertionError("must not touch the network")
    res = hostref.fetch("t2t", tmp_path, log=lambda *_: None, opener=boom)
    assert res["reused"] is True


def test_unknown_reference_and_the_option_list():
    with pytest.raises(hostref.HostRefError, match="unknown reference"):
        hostref.fetch("mouse", "x")
    ids = [o["id"] for o in hostref.options()]
    assert ids == ["t2t", "grch38"] and all(o["accession"].startswith("GCF_") for o in hostref.options())


def test_the_cli_command_is_registered_and_reports_the_path(tmp_path, monkeypatch, capsys):
    from genosuv import cli, cli_host
    monkeypatch.setattr(hostref, "fetch", lambda which, dest, **k: {"path": str(tmp_path / "h.fna"), "which": which, "accession": "GCF_x", "bytes": 5, "reused": False})
    assert cli_host.cmd_fetch_host(type("A", (), {"which": "t2t", "dest": str(tmp_path)})) == 0
    assert "HOST_REF=" + str(tmp_path / "h.fna") in capsys.readouterr().out
    import argparse
    ap = argparse.ArgumentParser()
    sp = ap.add_subparsers()
    cli_host.register(sp)
    assert ap.parse_args(["fetch-host", "--dest", str(tmp_path)]).which == "t2t"


def test_the_api_lists_the_choices_and_refuses_bad_requests_without_starting_a_download(tmp_path):
    import json
    import threading
    import urllib.error
    import urllib.request
    from http.server import ThreadingHTTPServer
    from genosuv import web
    srv = ThreadingHTTPServer(("127.0.0.1", 0), web.make_handler(tmp_path))
    srv.no_token = True
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    base = f"http://127.0.0.1:{srv.server_address[1]}"
    try:
        j = json.loads(urllib.request.urlopen(base + "/api/hostref").read())
        assert [o["id"] for o in j["options"]] == ["t2t", "grch38"] and j["have"] == {} and j["dest"].endswith("references")

        def post(body):
            req = urllib.request.Request(base + "/api/hostref", data=json.dumps(body).encode(), method="POST", headers={"Content-Type": "application/json"})
            try:
                return urllib.request.urlopen(req).status, None
            except urllib.error.HTTPError as e:
                return e.code, json.loads(e.read()).get("error", "")
        code, msg = post({"which": "mouse"})
        assert code == 400 and "choose one of" in msg
        code, msg = post({"which": "t2t", "dest": "relative/folder"})
        assert code == 400 and "full path" in msg
        assert not any(v["state"] == "running" and v["label"].startswith("host reference") for v in web.JOBS.values())
    finally:
        srv.shutdown()


def test_the_server_offers_the_download(tmp_path):
    from genosuv import web
    src = open(web.__file__, encoding="utf-8").read()
    assert '"/api/hostref"' in src and "fetch-host" in src
    html = (__import__("pathlib").Path(web.__file__).parent / "data" / "wizard.html").read_text(encoding="utf-8")
    assert "hostfetch" in html and "/api/hostref" in html
