"""repair: lossless fixes are applied to a COPY and logged; ambiguous problems are reported, never guessed."""
import json

import pytest

from genosuv import repair, seqio


def _w(tmp_path, name, data: bytes):
    p = tmp_path / name
    p.write_bytes(data)
    return p


def test_fasta_bom_crlf_blank_and_spaces_are_fixed_on_a_copy_and_readable(tmp_path):
    raw = b"\xef\xbb\xbf>a one\r\nAC GT\r\n\r\nACGT\r\n>b\r\nTTTT\r\n"
    p = _w(tmp_path, "x.fasta", raw)
    r = repair.repair_file(p)
    assert r.ok and r.repaired and len(r.fixes) >= 3
    assert p.read_bytes() == raw                                  # the original is never touched
    assert seqio.read_fasta(r.repaired) == {"a": "ACGTACGT", "b": "TTTT"}
    assert json.load(open(r.repaired + ".repair.json"))["usable"] is True


def test_fasta_ambiguity_is_reported_not_guessed(tmp_path):
    r = repair.repair_file(_w(tmp_path, "d.fasta", b">a\nACGT\n>a\nAC\n"))
    assert not r.ok and any("already used" in x for x in r.problems) and not r.repaired
    assert any("not nucleotides" in x for x in repair.repair_file(_w(tmp_path, "p.fasta", b">a\nMKLVIQ*\n")).problems)
    assert any("before any" in x for x in repair.repair_file(_w(tmp_path, "n.fasta", b"ACGT\n")).problems)


def test_table_repairs_and_refusals(tmp_path):
    r = repair.repair_file(_w(tmp_path, "m.csv", b"\xef\xbb\xbf sample , date\r\nS1,2026-01-01\r\n,\r\nS2\r\n"), required=("sample",))
    assert r.ok and r.repaired
    assert open(r.repaired).read() == "sample,date\nS1,2026-01-01\nS2,\n"
    bad = repair.repair_file(_w(tmp_path, "r.csv", b"a,b\n1,2,3\n"))
    assert any("row 2" in x for x in bad.problems)
    assert any("missing required" in x for x in repair.repair_file(_w(tmp_path, "q.csv", b"a,b\n1,2\n"), required=("sample",)).problems)
    assert any("same name" in x for x in repair.repair_file(_w(tmp_path, "s.csv", b"a,A\n1,2\n")).problems)


def test_encoding_json_and_unusable_files(tmp_path):
    r = repair.repair_file(_w(tmp_path, "e.tsv", "name\tn\nZo\u00eb\t1\n".encode("cp1252")))
    assert r.ok and any("Windows-1252" in x for x in r.fixes) and "Zo\u00eb" in open(r.repaired, encoding="utf-8").read()
    j = repair.repair_file(_w(tmp_path, "t.json", b'{"a": [1, 2,], "b": 1,}'))
    assert j.ok and json.loads(open(j.repaired).read()) == {"a": [1, 2], "b": 1}
    assert not repair.repair_file(_w(tmp_path, "u.json", b'{"a": ')).ok
    assert any("empty" in x for x in repair.repair_file(_w(tmp_path, "z.fasta", b"  \n")).problems)
    assert any("binary" in x for x in repair.repair_file(_w(tmp_path, "b.tsv", b"a\x00b\x00")).problems)
    assert any("gzip" in x for x in repair.repair_file(_w(tmp_path, "g.fasta", b"\x1f\x8b\x08\x00")).problems)
    assert any("not found" in x for x in repair.repair_file(tmp_path / "none.fasta").problems)


def test_clean_file_needs_nothing_and_path_cleaning(tmp_path):
    p = _w(tmp_path, "ok.fasta", b">a\nACGT\n")
    r = repair.repair_file(p)
    assert r.ok and not r.fixes and not r.repaired and not (tmp_path / "_repaired").exists()
    assert repair.clean_path('  "C:\\a b\\c.fa" ') == "C:\\a b\\c.fa" and repair.clean_path("'x'") == "x"
    assert repair.clean_path("file:///C:/a/b") == "C:/a/b"
    path, msg = repair.ensure_usable(p)
    assert path == str(p) and msg == ""
    with pytest.raises(ValueError):
        repair.ensure_usable(_w(tmp_path, "w.fasta", b">a\n>a\n"))


def test_seqio_reads_bom_and_names_the_problem(tmp_path):
    assert seqio.read_fasta(_w(tmp_path, "bom.fa", b"\xef\xbb\xbf>a\nAC\n")) == {"a": "AC"}   # the first record used to vanish
    for data, word in ((b">\nAC\n", "no name"), (b"AC\n>a\nAC\n", "before any"), (b">a\nAC\n>a\nGT\n", "duplicate")):
        with pytest.raises(ValueError, match=word):
            seqio.read_fasta(_w(tmp_path, "bad.fa", data))


def test_cli_cleans_pasted_paths_and_reports_user_errors(tmp_path, capsys):
    from argparse import Namespace
    from genosuv import cli
    from genosuv.core.errors import UserError
    seen = {}
    def f(a):
        seen["p"] = a.results
        raise UserError("this input is wrong; do X")
    a = Namespace(f=f, cmd="demo", results=' "C:\runs\a b" ')
    assert cli._guarded(a) == 1 and seen["p"] == "C:\runs\a b"
    err = capsys.readouterr().err
    assert "had stray spaces" in err and "do X" in err and "Traceback" not in err


def test_metadata_reads_a_windows_1252_export_without_losing_names(tmp_path):
    from genosuv import metadata
    p = tmp_path / "m.csv"
    p.write_bytes("sample_id;name\r\nS1;Zo\u00eb\r\n".encode("cp1252"))
    assert metadata.read_table(p) == [{"sample_id": "S1", "name": "Zo\u00eb"}]



def test_tab_table_with_bars_in_the_header_keeps_its_tabs(tmp_path):
    head = "\t".join(["sample"] + [f"breadth_10X_MK1{i}.1|LG7|L" for i in range(6)])
    row = "\t".join(["a"] + ["0.1"] * 6)
    r = repair.repair_file(_w(tmp_path, "mapstats.tsv", (head + "\n" + row + "\n").encode()))
    assert r.ok and not r.fixes and not r.repaired      # a real mapstats header: tabs, many bars; nothing to fix


def test_uniform_crlf_is_not_a_repair_but_mixed_endings_are(tmp_path):
    assert not repair.repair_file(_w(tmp_path, "a.tsv", b"a\tb\r\n1\t2\r\n")).fixes
    assert any("mixed" in x for x in repair.repair_file(_w(tmp_path, "b.tsv", b"a\tb\r\n1\t2\n3\t4\n")).fixes)


def test_illumina_sample_sheet_is_not_read_as_one_table(tmp_path):
    ok = repair.repair_file(_w(tmp_path, "SampleSheet.csv", b"[Header],,\r\nRunName,x,\r\n[Reads],,\r\n151,,\r\n[Data],,\r\nSample_ID,index\r\nS1,AAAA\r\n"))
    assert ok.ok and not ok.fixes
    bad = repair.repair_file(_w(tmp_path, "S2.csv", b"[Header],,\nRunName,x,\n"))
    assert any("[Data]" in x for x in bad.problems)
