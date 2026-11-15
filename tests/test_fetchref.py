"""NCBI-sourced reference files: the gene-of-interest protein and RefSeq genomes of other organisms (off-target). A fake NCBI answers; nothing goes online."""
import json
import urllib.parse

import pytest

from genosuv import fetchacc, fetchref, pathogens

PROF = pathogens.load("lassa")
PROT = PROF.antigen["protein"]
CDS = (">lcl|NC_004296.1_prot_NP_694869.1_1 [locus_tag=A] [protein=nucleoprotein] [protein_id=NP_694869.1] [location=101..1810] [gbkey=CDS]\n"
       + "MSASKEIKSFLWTQSLRRELSGYCSNIKLQVVKDAQALLHGLDFSEVSNVQRLM\n"
       ">lcl|NC_004296.1_prot_NP_694870.1_2 [locus_tag=B] [protein=glycoprotein precursor] [protein_id=NP_694870.1] [location=1900..3400] [gbkey=CDS]\n"
       + PROT + "\n")


def fake(responses):
    def get(url, **k):
        for key, val in responses.items():
            if key in url:
                if isinstance(val, Exception):
                    raise val
                return val(url) if callable(val) else val
        raise AssertionError("unexpected request: " + url)
    return get


def test_the_protein_is_picked_from_the_genome_record_by_gene_and_length(tmp_path):
    r = fetchref.reference_protein(PROF, tmp_path, get=fake({"fasta_cds_aa": CDS}))
    assert r["protein_id"] == "NP_694870.1" and r["length"] == len(PROT) and r["matches_profile"] is True
    assert "identical" in r["note"]
    text = open(r["path"], encoding="utf-8").read()
    assert text.startswith(">NP_694870.1 glycoprotein precursor") and PROT[:20] in text.replace("\n", "")


def test_a_protein_that_differs_from_the_profile_is_flagged_not_silent(tmp_path):
    other = CDS.replace(PROT, PROT[:-1] + ("A" if PROT[-1] != "A" else "C"))
    r = fetchref.reference_protein(PROF, tmp_path, get=fake({"fasta_cds_aa": other}))
    assert r["matches_profile"] is False and "DIFFERENT" in r["note"]


def test_a_protein_accession_is_fetched_from_the_protein_database(tmp_path):
    seen = []
    r = fetchref.reference_protein(PROF, tmp_path, accession="NP_694870.1",
                                   get=fake({"db=protein": lambda u: seen.append(u) or ">NP_694870.1 glycoprotein\n" + PROT + "\n"}))
    assert r["source"].startswith("NCBI Protein") and "db=protein" in seen[0]


def test_no_matching_protein_and_no_sequence_are_plain_errors(tmp_path):
    with pytest.raises(fetchacc.FetchError, match="matches the gene of interest"):
        fetchref.reference_protein(PROF, tmp_path, get=fake({"fasta_cds_aa": ">x [protein=capsid] [protein_id=Q1]\nMKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQ\n"}))
    with pytest.raises(fetchacc.FetchError, match="no usable|no protein sequence"):
        fetchref.reference_protein(PROF, tmp_path, accession="NP_000001.1", get=fake({"db=protein": ""}))


def test_the_archive_being_unreachable_is_reported(tmp_path):
    with pytest.raises(fetchacc.FetchError, match="could not be reached"):
        fetchref.reference_protein(PROF, tmp_path, get=fake({"fasta_cds_aa": fetchacc.FetchError("the archive could not be reached (URLError); try again")}))


def _search(ids_by_org):
    def f(url):
        term = urllib.parse.unquote(url.split("term=")[1])
        for org, ids in ids_by_org.items():
            if org in term:
                return json.dumps({"esearchresult": {"idlist": ids}})
        return json.dumps({"esearchresult": {"idlist": []}})
    return f


def _summary(url):
    ids = url.split("id=")[1].split(",")
    res = {"uids": ids}
    for i in ids:
        res[i] = {"accessionversion": f"NC_{i}.1", "slen": 120 if i != "999" else 900000, "title": f"virus {i}, complete genome"}
    return json.dumps({"result": res})


def _efetch(url):
    return ">x\n" + "ACGT" * 30 + "\n"


def test_offtarget_genomes_are_collected_with_missing_names_reported(tmp_path):
    get = fake({"esearch.fcgi": _search({"Zaire ebolavirus": ["111"], "Lujo": ["222", "999"]}), "esummary.fcgi": _summary, "efetch.fcgi": _efetch})
    r = fetchref.related_genomes(["Zaire ebolavirus", "Lujo mammarenavirus", "Made Up Virus"], tmp_path, get=get)
    assert [x["accession"] for x in r["records"]] == ["NC_111.1", "NC_222.1"]       # the 900 kb record is not a virus genome: skipped
    assert r["missing"] == ["Made Up Virus"]
    txt = open(r["path"], encoding="utf-8").read()
    assert txt.count(">") == 2 and ">NC_111.1 virus 111, complete genome" in txt


def test_offtarget_refuses_empty_unsafe_or_too_many_names(tmp_path):
    with pytest.raises(fetchacc.FetchError, match="at least one"):
        fetchref.related_genomes(["", "  "], tmp_path, get=fake({}))
    with pytest.raises(fetchacc.FetchError, match="plain organism name"):
        fetchref.related_genomes(["x; rm -rf /"], tmp_path, get=fake({}))
    with pytest.raises(fetchacc.FetchError, match="at most 30"):
        fetchref.related_genomes([f"Virus {i}" for i in range(31)], tmp_path, get=fake({}))
    with pytest.raises(fetchacc.FetchError, match="no RefSeq genome"):
        fetchref.related_genomes(["Made Up Virus"], tmp_path, get=fake({"esearch.fcgi": _search({})}))


def test_the_command_reports_the_file_for_the_page(tmp_path, monkeypatch, capsys):
    from genosuv import cli_host
    monkeypatch.setattr(fetchref, "reference_protein", lambda prof, dest, accession="": {"path": str(tmp_path / "p.faa"), "protein_id": "NP_1", "length": 9,
                                                                                         "source": "NCBI", "matches_profile": True, "note": "identical"})
    a = type("A", (), {"what": "protein", "dest": str(tmp_path), "pathogen": "lassa", "accession": "", "organisms": ""})
    assert cli_host.cmd_fetch_ref(a) == 0
    out = capsys.readouterr().out
    assert "FETCHED_FILE=" + str(tmp_path / "p.faa") in out and "NOTE: identical" in out
    monkeypatch.setattr(fetchref, "related_genomes", lambda *a, **k: (_ for _ in ()).throw(fetchacc.FetchError("no RefSeq genome for any")))
    b = type("A", (), {"what": "offtarget", "dest": str(tmp_path), "pathogen": "", "accession": "", "organisms": "A virus;B virus"})
    assert cli_host.cmd_fetch_ref(b) == 1 and "ERROR: no RefSeq genome" in capsys.readouterr().out


def test_the_api_and_page_offer_both(tmp_path):
    import threading
    import urllib.error
    import urllib.request
    from http.server import ThreadingHTTPServer
    from pathlib import Path
    from genosuv import web
    srv = ThreadingHTTPServer(("127.0.0.1", 0), web.make_handler(tmp_path))
    srv.no_token = True
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    base = f"http://127.0.0.1:{srv.server_address[1]}"
    try:
        j = json.loads(urllib.request.urlopen(base + "/api/fetchref?pathogen=lassa").read())
        assert j["antigen"]["from"] == "NC_004296.1" and "Lujo mammarenavirus" in j["organisms"] and j["dest"].endswith("references")

        def post(body):
            req = urllib.request.Request(base + "/api/fetchref", data=json.dumps(body).encode(), method="POST", headers={"Content-Type": "application/json"})
            try:
                return urllib.request.urlopen(req).status, ""
            except urllib.error.HTTPError as e:
                return e.code, json.loads(e.read()).get("error", "")
        assert post({"what": "x"})[0] == 400
        assert "full path" in post({"what": "protein", "dest": "rel"})[1]
        assert "accession has letters" in post({"what": "protein", "accession": "NP 1; rm"})[1]
        assert "plain organism names" in post({"what": "offtarget", "organisms": "a; $(x)"})[1]
    finally:
        srv.shutdown()
    html = (Path(web.__file__).parent / "data" / "wizard.html").read_text(encoding="utf-8")
    assert "data-nfetch" in html and "refPanel" in html and "/api/fetchref" in html
