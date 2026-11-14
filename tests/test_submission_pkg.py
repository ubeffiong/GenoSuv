"""ENA / Pathoplexus submission package: refusals, privacy, verified field names, validation report, nothing uploaded."""
import json
import re
import urllib.request
import xml.etree.ElementTree as ET
from pathlib import Path

import pytest

from genosuv import cli, submission_pkg as sp
from pubrun import SALT, make_run


@pytest.fixture(scope="module")
def run(tmp_path_factory):
    return make_run(tmp_path_factory.mktemp("subrun"))


@pytest.fixture(autouse=True)
def _no_network(monkeypatch):
    def boom(*a, **k):
        raise AssertionError("the submission package must not touch the network unless --online is given")
    monkeypatch.setattr(urllib.request, "urlopen", boom)


def build(run, out, target="both", **kw):
    args = dict(salt=SALT, confirm_release=True, institution="Test University", fasta=run["fasta"], results_dir=run["results"])
    args.update(kw)
    return sp.build_package(run["table"], out, target, **args)


def full(run, out, **kw):
    base = dict(collector="Doe, Jane", platform="Illumina NextSeq 500", study="PRJEB00001", authors="Okafor, Ngozi; Bello, Musa J.", terms="open",
                pathoplexus_organism="cchf", affiliation="Test University")
    base.update(kw)
    return build(run, out, **base)


def test_refuses_without_consent_weak_salt_or_a_salt_that_does_not_match_the_release(run, tmp_path):
    with pytest.raises(ValueError, match="confirm"):
        build(run, tmp_path / "a", confirm_release=False)
    with pytest.raises(ValueError, match="salt"):
        build(run, tmp_path / "b", salt="short")
    with pytest.raises(ValueError, match="not in public_release_metadata.csv"):
        build(run, tmp_path / "c", salt="another-long-private-salt-value")      # aliases would differ from what was released
    assert not (tmp_path / "a" / "PACKAGE_STATUS.json").exists()


def test_cli_refuses_and_never_uploads(run, tmp_path, capsys):
    rc = cli.main(["submit-package", str(run["table"]), "--outdir", str(tmp_path / "o"), "--salt", SALT])
    assert rc == 1 and "REFUSED" in capsys.readouterr().out and not (tmp_path / "o").exists()
    rc = cli.main(["submit-package", str(run["table"]), "--outdir", str(tmp_path / "o2"), "--salt", SALT, "--confirm-release", "--institution", "T U",
                   "--fasta", str(run["fasta"]), "--results", str(run["results"])])
    out = capsys.readouterr().out
    assert rc == 0 and "Nothing was uploaded" in out
    st = json.loads((tmp_path / "o2" / "PACKAGE_STATUS.json").read_text())
    assert st["uploaded"] is False and st["status"].startswith("NOT READY")


def test_no_patient_level_data_anywhere_in_the_package(run, tmp_path):
    full(run, tmp_path / "p")
    blob = ""
    for f in (tmp_path / "p").rglob("*"):
        if f.is_file():
            blob += f.read_text(encoding="utf-8", errors="replace")
    assert "SYN/DEMO" not in blob                                               # lab ids
    assert not re.search(r"\b20\d\d-\d\d-\d\d\b", blob.replace("2026-11-13", ""))   # no exact dates (only the check date of the docs)
    assert "Toro" not in blob and "Jalingo" not in blob                          # no LGA
    assert not re.search(r"password[\"']?\s*[:=]\s*[\"']?[^\s$\"']", blob, re.I) and SALT not in blob     # credentials appear only as $PLACEHOLDERS; the salt never


def test_ena_samples_follow_the_verified_checklist(run, tmp_path):
    res = full(run, tmp_path / "p")
    t = ET.parse(tmp_path / "p" / "ena" / "samples.xml").getroot()
    samples = t.findall("SAMPLE")
    assert len(samples) == res["targets"]["ena"]["samples"] == 25
    tags = {a.find("TAG").text: a.find("VALUE").text for a in samples[0].find("SAMPLE_ATTRIBUTES")}
    for f in sp.ENA_MANDATORY:
        assert f in tags and tags[f], f                                        # every mandatory ERC000033 field, non-empty
    assert tags["ENA-CHECKLIST"] == "ERC000033"
    assert tags["host subject id"] == tags["isolate"] == samples[0].get("alias") and tags["host subject id"].startswith("GS-")
    assert tags["host sex"] in sp.ENA_VOCAB["host sex"] and tags["host health state"] in sp.ENA_VOCAB["host health state"]
    assert sp.ENA_DATE_RX.match(tags["collection date"])
    assert ET.parse(tmp_path / "p" / "ena" / "submission.xml").getroot().find("ACTIONS/ACTION/ADD") is not None


def test_withheld_sex_uses_the_checklist_term_not_restricted_access():
    rel = [{"sample_alias": "GS-1", "collection_month": "withheld", "region": "withheld", "country": "Nigeria", "sex": "withheld"}]
    rows, issues = sp.ena_sample_rows(rel, "Inst", "Collector", {"taxid": "1", "organism": "X virus"})
    assert rows[0]["host sex"] == "missing: human-identifiable" and rows[0]["collection date"] == "restricted access"
    assert not [i for i in issues if i["level"] == "BLOCKING"]


def test_ena_manifest_has_the_mandatory_fields_and_todo_markers(run, tmp_path):
    full(run, tmp_path / "p", study="", platform="")
    m = next((tmp_path / "p" / "ena" / "manifests").iterdir()).read_text()
    f = dict(line.split("\t", 1) for line in m.strip().splitlines())
    for k in ("STUDY", "SAMPLE", "ASSEMBLYNAME", "ASSEMBLY_TYPE", "COVERAGE", "PROGRAM", "PLATFORM", "FASTA"):
        assert k in f, k
    assert f["ASSEMBLY_TYPE"] == "clone or isolate" and f["STUDY"].startswith("TODO_") and f["PLATFORM"].startswith("TODO_")
    rep = (tmp_path / "p" / "validation_report.tsv").read_text()
    assert "STUDY" in rep and "PLATFORM" in rep and "BLOCKING" in rep           # the gaps are blocking, not silently filled


def test_only_passing_segments_and_samples_are_submitted(run, tmp_path):
    full(run, tmp_path / "p")
    fa = (tmp_path / "p" / "pathoplexus" / "sequences.fasta").read_text()
    ids = re.findall(r"^>(\S+)", fa, re.M)
    assert ids and all(re.fullmatch(r"GS-[0-9A-F]{16}_(S|L)", i) for i in ids)
    meta = [l.split("\t") for l in (tmp_path / "p" / "pathoplexus" / "metadata.tsv").read_text().splitlines()]
    hdr, rows = meta[0], meta[1:]
    assert hdr[:2] == ["id", "fastaIds"] and hdr == list(sp.PPX_MULTI)           # template columns read from pathoplexus.org on 2026-11-13
    for r in rows:
        d = dict(zip(hdr, r))
        assert all(x in ids for x in d["fastaIds"].split()) and d["geoLocCountry"] == "Nigeria" and d["host"] == "Homo sapiens"
    assert len(ids) == sum(len(dict(zip(hdr, r))["fastaIds"].split()) for r in rows)
    # 16 positives had no genome in the demo run and 15 were PCR negative: none of them is in the package
    assert len(rows) == 25


def test_pathoplexus_does_not_list_lassa_so_nothing_is_built_and_it_says_why(run, tmp_path):
    res = build(run, tmp_path / "p", target="pathoplexus")
    t = res["targets"]["pathoplexus"]
    assert t["unsupported"] and "does not list" in t["note"]
    assert (tmp_path / "p" / "pathoplexus" / "NOT_AVAILABLE.txt").is_file() and not (tmp_path / "p" / "pathoplexus" / "metadata.tsv").exists()
    assert "lassa" not in sp.PPX_ORGANISMS and sp.PPX_ORGANISMS["cchf"].startswith("Crimean")
    with pytest.raises(ValueError, match="not a Pathoplexus organism"):
        sp.ppx_slug("lassa")


def test_terms_authors_and_restricted_date_are_blocking_until_chosen(run, tmp_path):
    res = full(run, tmp_path / "p", terms="", authors="not an author list")
    rep = (tmp_path / "p" / "validation_report.tsv").read_text()
    assert "data use terms" in rep and "authors" in rep
    res = full(run, tmp_path / "p2", terms="restricted", restricted_until="")
    assert "restrictedUntil" in (tmp_path / "p2" / "validation_report.tsv").read_text()
    res = full(run, tmp_path / "p3", terms="restricted", restricted_until="2027-05-01")
    assert "dataUseTermsType=RESTRICTED&restrictedUntil=2027-05-01" in (tmp_path / "p3" / "pathoplexus" / "README.md").read_text()


def test_upload_commands_use_placeholders_never_credentials(run, tmp_path):
    full(run, tmp_path / "p")
    ena = (tmp_path / "p" / "ena" / "README.md").read_text()
    ppx = (tmp_path / "p" / "pathoplexus" / "README.md").read_text()
    assert "$WEBIN_USER" in ena and "$WEBIN_PASSWORD" in ena and "-context genome" in ena and "wwwdev.ebi.ac.uk/ena/submit/drop-box/submit/" in ena
    assert "Bearer $TOKEN" in ppx and "metadataFile=@metadata.tsv" in ppx and "sequenceFile=@sequences.fasta" in ppx and "backend.pathoplexus.org/cchf/submit" in ppx
    top = (tmp_path / "p" / "README.md").read_text()
    assert "Nothing has been uploaded" in top and "https://pathoplexus.org/docs/how-to/upload-sequences" in top


def test_withheld_report_and_collapsed_issues(run, tmp_path):
    full(run, tmp_path / "p")
    w = (tmp_path / "p" / "withheld_report.tsv").read_text()
    assert "never part of the package" in w and "not PCR positive" in w
    rep = [l.split("\t") for l in (tmp_path / "p" / "validation_report.tsv").read_text().splitlines()[1:]]
    assert any(r[2].startswith("all ") for r in rep)                             # a gap on every sample is one row, not 25


def test_online_template_is_only_read_when_asked(run, tmp_path, monkeypatch):
    class R:
        def __enter__(self): return self
        def __exit__(self, *a): pass
        def read(self): return ("id\tfastaIds\tgeoLocCountry\tsampleCollectionDate\tauthors\tnewField\n").encode()
    monkeypatch.setattr(urllib.request, "urlopen", lambda *a, **k: R())
    full(run, tmp_path / "p", online=True)
    hdr = (tmp_path / "p" / "pathoplexus" / "metadata.tsv").read_text().splitlines()[0].split("\t")
    assert hdr == ["id", "fastaIds", "geoLocCountry", "sampleCollectionDate", "authors", "newField"]
    assert "live template differs" in (tmp_path / "p" / "validation_report.tsv").read_text()


def test_unreachable_online_template_falls_back_and_says_so(run, tmp_path, monkeypatch):
    def down(*a, **k):
        raise OSError("no network")
    monkeypatch.setattr(urllib.request, "urlopen", down)
    full(run, tmp_path / "p", online=True)
    assert "could not read the live template" in (tmp_path / "p" / "validation_report.tsv").read_text()
    assert (tmp_path / "p" / "pathoplexus" / "metadata.tsv").read_text().splitlines()[0].split("\t") == list(sp.PPX_MULTI)
