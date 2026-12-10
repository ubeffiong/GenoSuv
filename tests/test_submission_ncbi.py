"""NCBI BioSample / GenBank source-modifier files: data-file provenance, required-field refusal, consent refusal, no identifiers, pseudonyms."""
import csv
import json
import re

import pytest

from genosuv import cli, submission_ncbi as sn
from pubrun import SALT, make_run

FULL = dict(collected_by="Test University Lab", host_disease="Lassa fever", isolation_source="serum", lat_lon="9.08 N 7.40 E")


@pytest.fixture(scope="module")
def run(tmp_path_factory):
    return make_run(tmp_path_factory.mktemp("ncbirun"))


def build(run, out, **kw):
    a = dict(salt=SALT, confirm_release=True, k=3, fasta=run["fasta"], results_dir=run["results"], **FULL)
    a.update(kw)
    return sn.build_package(run["table"], out, **a)


def tsv(path):
    with open(path, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


@pytest.mark.parametrize("name", ["ncbi_biosample_pathogen_cl", "ncbi_biosample_virus", "ncbi_genbank_source"])
def test_every_column_records_requirement_url_and_date(name):
    spec = sn.load_spec(name)
    assert spec["columns"] and spec["retrieved"] == "2026-12-10"
    for c in spec["columns"]:
        assert c["requirement"] in ("mandatory", "optional", "one_of") and c["doc_url"].startswith("https://") and c["retrieved"] == "2026-12-10"
    assert sum(c["requirement"] == "mandatory" for c in sn.load_spec("ncbi_biosample_pathogen_cl")["columns"]) == 7      # as the page states
    assert sum(c["requirement"] == "mandatory" for c in sn.load_spec("ncbi_biosample_virus")["columns"]) == 4


def test_validator_names_the_missing_required_fields():
    spec = sn.load_spec("ncbi_biosample_pathogen_cl")
    probs = sn.validate_row({"collection date": "2024-03"}, spec)
    assert any("'host disease' is mandatory" in p for p in probs) and any("at least one of 'strain', 'isolate'" in p for p in probs)
    ok = {c["name"]: "x" for c in spec["columns"]}
    assert sn.validate_row(ok, spec) == []


def test_samples_with_withheld_dates_are_left_out_and_if_all_are_withheld_it_refuses(run, tmp_path):
    res = build(run, tmp_path / "o")
    assert 0 < res["samples"] < 25 and any("left out" in i["problem"] for i in res["issues"])      # k=3: most dates are suppressed
    with pytest.raises(sn.SubmissionRefused, match="collection date"):
        build(run, tmp_path / "p", k=5)                                                           # k=5 suppresses every date in the demo run


def test_refuses_without_consent_with_a_weak_salt_or_a_mismatched_release(run, tmp_path):
    with pytest.raises(sn.SubmissionRefused, match="confirm"):
        build(run, tmp_path / "a", confirm_release=False)
    with pytest.raises(sn.SubmissionRefused, match="salt"):
        build(run, tmp_path / "b", salt="short")
    with pytest.raises(sn.SubmissionRefused, match="not in public_release_metadata.csv"):
        build(run, tmp_path / "c", salt="another-long-private-salt-value")
    assert not (tmp_path / "a").exists() and not (tmp_path / "b").exists()


def test_missing_required_fields_refuse_and_nothing_is_written(run, tmp_path):
    with pytest.raises(sn.SubmissionRefused) as e:
        build(run, tmp_path / "o", collected_by="", lat_lon="")
    assert "collected by" in str(e.value) and "latitude and longitude" in str(e.value)
    assert not (tmp_path / "o").exists()


def test_draft_writes_files_marked_not_ready(run, tmp_path):
    res = build(run, tmp_path / "o", host_disease="", draft=True)
    assert res["status"].startswith("NOT READY") and (tmp_path / "o" / "validation_report.tsv").exists()
    assert "host disease" in (tmp_path / "o" / "validation_report.tsv").read_text()


def test_complete_package_uses_pseudonyms_and_matches_the_spec(run, tmp_path):
    res = build(run, tmp_path / "o")
    assert res["status"] == "READY" and res["uploaded"] is False
    bs = tsv(tmp_path / "o" / "biosample_pathogen-cl.tsv")
    spec = sn.load_spec("ncbi_biosample_pathogen_cl")
    assert len(bs) == res["samples"] > 0
    for c in spec["columns"]:
        if c["requirement"] == "mandatory":
            assert c["name"] in bs[0] and all(r[c["name"]] for r in bs), c["name"]
    assert all(re.fullmatch(r"GS-[0-9A-F]{16}", r["isolate"]) for r in bs)
    src = tsv(tmp_path / "o" / "genbank_source_modifiers.tsv")
    assert list(src[0])[0] == "Sequence_ID"
    ids = re.findall(r"^>(\S+)", (tmp_path / "o" / "sequences.fasta").read_text(), re.M)
    assert ids == [r["Sequence_ID"] for r in src] and all(re.fullmatch(r"GS-[0-9A-F]{16}_(S|L)", i) for i in ids)
    assert all(r["segment"] in ("S", "L") for r in src)
    assert "never uploads" in (tmp_path / "o" / "README.txt").read_text()


def test_virus_package_does_not_need_pathogen_fields(run, tmp_path):
    res = build(run, tmp_path / "v", package="virus", collected_by="", host_disease="", lat_lon="")
    assert res["status"] == "READY"
    assert "host disease" not in tsv(tmp_path / "v" / "biosample_virus.tsv")[0]


def test_no_patient_level_data_or_secrets_in_any_file(run, tmp_path):
    build(run, tmp_path / "o")
    blob = "".join(f.read_text(encoding="utf-8", errors="replace") for f in (tmp_path / "o").rglob("*") if f.is_file())
    assert "SYN/DEMO" not in blob and SALT not in blob
    assert not re.search(r"\b20\d\d-\d\d-\d\d\b", blob.replace("2026-12-10", ""))       # no exact dates (only the documentation retrieval date)
    assert "Toro" not in blob and "Jalingo" not in blob


def test_cli_refuses_without_consent_and_gisaid_is_unverified(run, tmp_path, capsys):
    rc = cli.main(["submit-ncbi", str(run["table"]), "--outdir", str(tmp_path / "x"), "--salt", SALT])
    assert rc == 1 and "REFUSED" in capsys.readouterr().out
    assert sn.UNVERIFIED_TARGETS["gisaid"].startswith("unverified")
    assert not list(sn.DATA_DIR.glob("*gisaid*"))
