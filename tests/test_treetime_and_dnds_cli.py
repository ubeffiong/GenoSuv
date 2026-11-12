"""TreeTime output parsing, its cross-check against clock-signal, and the dN/dS command.

Both existed only as unreachable code before: `dnds` was imported by nothing outside the
tests, and the pipeline's TREETIME process wrote a directory no later stage opened.
"""
from __future__ import annotations

import json

from genosuv import treetime
from genosuv.cli import main
from genosuv.metadata import read_tsv
from genosuv.seqio import CODON, write_fasta

SENSE = sorted(c for c, aa in CODON.items() if aa != "*")


def _clock_dir(tmp_path, rate="4.5e-04", root="2018.21"):
    d = tmp_path / "treetime_S"
    d.mkdir(parents=True, exist_ok=True)
    (d / "molecular_clock.txt").write_text(
        f"Root-to-Tip regression:\n --rate:\t{rate}\n --r^2:  0.78\n --root date: {root}\n", encoding="utf-8")
    (d / "dates.tsv").write_text(
        "#node\tdate\tnumeric date\tnumeric date confidence\n"
        f"NODE_0000\t2018-03-15\t{root}\t[2017.80, 2018.60]\n"
        "S1|S\t2023-05-14\t2023.36\t[2023.36, 2023.36]\n", encoding="utf-8")
    return d


def test_molecular_clock_fields_are_parsed(tmp_path):
    d = _clock_dir(tmp_path)
    got = treetime.parse_molecular_clock(d / "molecular_clock.txt")
    assert got["rate_subs_per_site_per_year"] == 4.5e-4
    assert got["r2"] == 0.78 and got["root_date"] == 2018.21


def test_unrecognised_clock_file_says_so_rather_than_reporting_no_clock(tmp_path):
    f = tmp_path / "molecular_clock.txt"
    f.write_text("TreeTime v9: some future wording nobody here has seen\n", encoding="utf-8")
    got = treetime.parse_molecular_clock(f)
    assert got["fields_found"] == 0 and "by hand" in got["note"]


def test_dates_keep_their_confidence_interval(tmp_path):
    rows = treetime.parse_dates(_clock_dir(tmp_path) / "dates.tsv")
    root = [r for r in rows if r["node"].startswith("NODE")][0]
    assert root["ci_low"] == 2017.80 and root["ci_high"] == 2018.60
    assert root["is_tip"] == 0 and [r for r in rows if r["is_tip"]][0]["node"] == "S1|S"


def test_missing_output_is_reported_not_silently_empty(tmp_path):
    summary, dates = treetime.summarise(tmp_path / "nothing_here")
    assert summary[0]["status"] == "NO_OUTPUT" and dates == []


def test_agreement_flags_a_rate_or_root_disagreement(tmp_path):
    d = _clock_dir(tmp_path)
    agree = treetime.summarise(d, {"verdict": "TEMPORAL_SIGNAL",
                                   "rate_subs_per_site_per_year": 5.0e-4, "tmrca_year": 2018.5})[0][1]
    assert agree["status"] == "CHECKED"
    disagree = treetime.summarise(d, {"verdict": "TEMPORAL_SIGNAL",
                                      "rate_subs_per_site_per_year": 5.0e-5, "tmrca_year": 2008.0})[0][1]
    assert disagree["status"] == "DISAGREE"
    assert "rate" in disagree["note"] and "root" in disagree["note"]


def test_no_temporal_signal_means_the_estimates_must_not_be_reported(tmp_path):
    out = treetime.summarise(_clock_dir(tmp_path), {"verdict": "WEAK_OR_NO_SIGNAL"})[0][1]
    assert out["status"] == "NO_TEMPORAL_SIGNAL" and "do not report" in out["note"]


def test_unchecked_when_no_clock_signal_is_supplied(tmp_path):
    out = treetime.summarise(_clock_dir(tmp_path))[0][1]
    assert out["status"] == "UNCHECKED"


def test_treetime_summary_command_writes_tables(tmp_path):
    d = _clock_dir(tmp_path)
    clock = tmp_path / "clock.json"
    clock.write_text(json.dumps({"verdict": "TEMPORAL_SIGNAL",
                                 "rate_subs_per_site_per_year": 5.0e-4, "tmrca_year": 2018.5}), encoding="utf-8")
    out = tmp_path / "out"
    assert main(["treetime-summary", str(d), "--clock", str(clock), "--outdir", str(out)]) == 0
    rows = read_tsv(out / "treetime_summary.tsv")
    assert rows[0]["analysis"] == "TreeTime" and rows[1]["status"] == "CHECKED"
    assert len(read_tsv(out / "treetime_dates.tsv")) == 2


def _codon_alignment(n=6, codons=60, seed=5):
    import random
    rnd = random.Random(seed)
    base = "".join(rnd.choice(SENSE) for _ in range(codons))
    aln = {}
    for i in range(n):
        out = []
        for k in range(0, len(base), 3):
            out.append(rnd.choice(SENSE) if rnd.random() < 0.05 else base[k:k + 3])
        aln[f"S{i}|S"] = "".join(out)
    return aln


def test_dn_ds_command_reports_whole_alignment_and_regions(tmp_path):
    aln = _codon_alignment()
    f = tmp_path / "codon.aln.fasta"
    write_fasta(aln, f)
    (tmp_path / "regions.tsv").write_text("region\tstart\tend\nGP1\t1\t90\nGP2\t91\t180\n", encoding="utf-8")
    out = tmp_path / "out"
    assert main(["dn-ds", str(f), "--outdir", str(out), "--regions", str(tmp_path / "regions.tsv")]) == 0
    rows = read_tsv(out / "dnds.tsv")
    assert [r["region"] for r in rows] == ["whole_alignment", "GP1", "GP2"]
    assert float(rows[0]["dn_ds"]) > 0 and int(rows[0]["pairs_used"]) > 0
    assert "caveat" in rows[0] and rows[0]["caveat"]


def test_dn_ds_excludes_reference_sequences_by_default(tmp_path):
    aln = _codon_alignment(n=4)
    aln["AC1|II|S"] = next(iter(aln.values()))          # a reference: 3-field id
    f = tmp_path / "codon.aln.fasta"
    write_fasta(aln, f)
    out = tmp_path / "out"
    main(["dn-ds", str(f), "--outdir", str(out)])
    assert int(read_tsv(out / "dnds.tsv")[0]["n_sequences"]) == 4


def test_dn_ds_refuses_an_out_of_frame_region(tmp_path):
    aln = _codon_alignment(n=4)
    f = tmp_path / "codon.aln.fasta"
    write_fasta(aln, f)
    (tmp_path / "regions.tsv").write_text("region\tstart\tend\nbad\t1\t50\n", encoding="utf-8")
    out = tmp_path / "out"
    main(["dn-ds", str(f), "--outdir", str(out), "--regions", str(tmp_path / "regions.tsv")])
    bad = [r for r in read_tsv(out / "dnds.tsv") if r["region"] == "bad"][0]
    assert bad["dn_ds"] == "" and "multiple of 3" in bad["note"]
