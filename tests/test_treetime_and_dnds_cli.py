"""TreeTime output parsing, its cross-check against clock-signal, and the dN/dS command.

Both existed only as unreachable code before: `dnds` was imported by nothing outside the
tests, and the pipeline's TREETIME process wrote a directory no later stage opened.

The TreeTime fixtures follow the formats TreeTime really writes (treetime/CLI_io.py and
treetime/utils.py). An earlier fixture invented a 'numeric date confidence' column and a
'--root date:' line, which is why the parser passed its tests and could not read real output.
"""
from __future__ import annotations

import json

from genosuv import treetime
from genosuv.cli import main
from genosuv.metadata import read_tsv
from genosuv.seqio import CODON, write_fasta

SENSE = sorted(c for c, aa in CODON.items() if aa != "*")

ROOT = 2018.21


def _clock_dir(tmp_path, rate="4.500e-04", confidence=False, seg="S"):
    """A TreeTime output directory in the real format. With confidence=True the file starts with the
    comment line TreeTime writes and carries 'lower bound' / 'upper bound' columns."""
    d = tmp_path / f"treetime_{seg}"
    d.mkdir(parents=True, exist_ok=True)
    (d / "molecular_clock.txt").write_text(
        f"Root-Tip-Regression:\n --rate:\t{rate}\n --r^2:  \t0.78\n", encoding="utf-8")
    if confidence:
        head = ("#Lower and upper bound delineate the 90% max posterior region\n"
                "#node\tdate\tnumeric date\tlower bound\tupper bound\n")
        rows = (f"NODE_0000000\t2018-03-15\t{ROOT:f}\t2017.800000\t2018.600000\n"
                "95.2/100\t2019-06-01\t2019.416000\t2019.100000\t2019.700000\n"
                "S1|S\t2023-05-14\t2023.360000\t2023.360000\t2023.360000\n"
                "S2|S\t2023-08-01\t2023.580000\t2023.580000\t2023.580000\n"
                "S3|S\t--\t--\t--\t--\n")
    else:
        head = "#node\tdate\tnumeric date\n"
        rows = (f"NODE_0000000\t2018-03-15\t{ROOT:f}\n95.2/100\t2019-06-01\t2019.416000\n"
                "S1|S\t2023-05-14\t2023.360000\nS2|S\t2023-08-01\t2023.580000\nS3|S\t--\t--\n")
    (d / "dates.tsv").write_text(head + rows, encoding="utf-8")
    return d


def test_molecular_clock_fields_are_parsed(tmp_path):
    d = _clock_dir(tmp_path)
    got = treetime.parse_molecular_clock(d / "molecular_clock.txt")
    assert got["rate_subs_per_site_per_year"] == 4.5e-4 and got["r2"] == 0.78
    assert "root_date" not in got, "molecular_clock.txt never contains a root date"
    (d / "mc2.txt").write_text("Root-Tip-Regression:\n --rate:\t4.500e-04 +/- 1.20e-05 (one std-dev)\n"
                               " --chi^2:\t1.20\n --r^2:  \t0.78\n", encoding="utf-8")
    assert treetime.parse_molecular_clock(d / "mc2.txt")["rate_sd"] == 1.2e-5


def test_unrecognised_clock_file_says_so_rather_than_reporting_no_clock(tmp_path):
    f = tmp_path / "molecular_clock.txt"
    f.write_text("TreeTime v9: some future wording nobody here has seen\n", encoding="utf-8")
    got = treetime.parse_molecular_clock(f)
    assert got["fields_found"] == 0 and "by hand" in got["note"]


def test_dates_with_confidence_are_read_past_the_comment_line(tmp_path):
    """Was: the first '#' line was taken as the header, so with --confidence it was the comment and
    every row was garbage with no error; and the interval columns were looked up under a name TreeTime
    never writes, so the interval was always empty."""
    rows = treetime.parse_dates(_clock_dir(tmp_path, confidence=True) / "dates.tsv")
    root = [r for r in rows if r["node"] == "NODE_0000000"][0]
    assert root["numeric_date"] == ROOT and root["ci_low"] == 2017.8 and root["ci_high"] == 2018.6
    assert [r["node"] for r in rows if r["is_tip"]] == ["S1|S", "S2|S", "S3|S"]
    assert len(rows) == 5


def test_dates_without_confidence_have_no_interval(tmp_path):
    rows = treetime.parse_dates(_clock_dir(tmp_path) / "dates.tsv")
    assert all(r["ci_low"] is None and r["ci_high"] is None for r in rows)
    summary, _ = treetime.summarise(_clock_dir(tmp_path))
    assert "no confidence interval" in summary[0]["ci_note"]
    with_ci, _ = treetime.summarise(_clock_dir(tmp_path, confidence=True))
    assert with_ci[0]["ci_note"] == "" and with_ci[0]["time_tree_root_ci_low"] == 2017.8


def test_support_labels_are_not_counted_as_tips(tmp_path):
    """IQ-TREE support values ('95.2/100') can survive as internal node names."""
    d = _clock_dir(tmp_path)
    rows = treetime.parse_dates(d / "dates.tsv")
    assert [r["is_tip"] for r in rows if r["node"] == "95.2/100"] == [0]
    by_set = treetime.parse_dates(d / "dates.tsv", tips={"S1|S", "S2|S", "S3|S"})
    assert sum(r["is_tip"] for r in by_set) == 3


def test_outlier_filtered_nodes_are_not_counted_as_dated(tmp_path):
    summary, dates = treetime.summarise(_clock_dir(tmp_path, confidence=True), tips={"S1|S", "S2|S", "S3|S"})
    assert summary[0]["n_nodes_dated"] == 4 and summary[0]["n_nodes_filtered"] == 1
    assert summary[0]["n_tips_dated"] == 2


def test_missing_output_is_reported_not_silently_empty(tmp_path):
    summary, dates = treetime.summarise(tmp_path / "nothing_here")
    assert summary[0]["status"] == "NO_OUTPUT" and dates == []


def test_agreement_flags_a_rate_or_root_disagreement(tmp_path):
    d = _clock_dir(tmp_path)
    agree = treetime.summarise(d, {"verdict": "TEMPORAL_SIGNAL", "r2": 0.8, "n_tips": 40,
                                   "rate_subs_per_site_per_year": 5.0e-4, "tmrca_year": 2018.5})[0][1]
    assert agree["status"] == "CHECKED" and agree["clock_signal_r2"] == 0.8 and agree["treetime_r2"] == 0.78
    disagree = treetime.summarise(d, {"verdict": "TEMPORAL_SIGNAL",
                                      "rate_subs_per_site_per_year": 5.0e-5, "tmrca_year": 2008.0})[0][1]
    assert disagree["status"] == "DISAGREE"
    assert "rate" in disagree["note"] and "different quantities" in disagree["note"]


def test_no_temporal_signal_means_the_estimates_must_not_be_reported(tmp_path):
    summary, _ = treetime.summarise(_clock_dir(tmp_path), {"verdict": "WEAK_OR_NO_SIGNAL"})
    assert summary[1]["status"] == "NO_TEMPORAL_SIGNAL" and "do not report" in summary[1]["note"]
    assert summary[0]["reportable"] == "no"


def test_lack_of_power_is_not_reported_as_absence_of_signal(tmp_path):
    """Was: INSUFFICIENT_TIPS / NO_DATE_VARIATION produced 'the data show no temporal signal'."""
    for verdict in ("INSUFFICIENT_TIPS", "NO_DATE_VARIATION", "NO_VARIATION"):
        summary, _ = treetime.summarise(_clock_dir(tmp_path), {"verdict": verdict, "note": "only 6 tips"})
        assert summary[1]["status"] == "CLOCK_SIGNAL_NOT_TESTABLE", verdict
        assert "lack of power" in summary[1]["note"] and "no signal" not in summary[1]["status"].lower()
        assert summary[0]["reportable"] == "no"


def test_unchecked_when_no_clock_signal_is_supplied(tmp_path):
    summary, _ = treetime.summarise(_clock_dir(tmp_path))
    assert summary[1]["status"] == "UNCHECKED" and summary[0]["reportable"] == "unchecked"


def test_treetime_summary_command_writes_tables(tmp_path):
    d = _clock_dir(tmp_path, confidence=True)
    clock = tmp_path / "clock.json"
    clock.write_text(json.dumps({"verdict": "TEMPORAL_SIGNAL",
                                 "rate_subs_per_site_per_year": 5.0e-4, "tmrca_year": 2018.5}), encoding="utf-8")
    out = tmp_path / "out"
    assert main(["treetime-summary", str(d), "--clock", str(clock), "--outdir", str(out)]) == 0
    rows = read_tsv(out / "treetime_summary.tsv")
    assert rows[0]["analysis"] == "TreeTime" and rows[1]["status"] == "CHECKED"
    assert len(read_tsv(out / "treetime_dates.tsv")) == 5


def test_segment_summaries_merge_into_one_table_with_one_header(tmp_path):
    """Was: `cat` of two per-segment files left a second header row in the middle of the table, no
    segment column, and columns that differ between a parsed and a failed segment."""
    merged = tmp_path / "treetime_summary.tsv"
    ok = _clock_dir(tmp_path, seg="S", confidence=True)
    failed = tmp_path / "treetime_L"
    failed.mkdir()
    for seg, d in (("S", ok), ("L", failed)):
        assert main(["treetime-summary", str(d), "--segment", seg, "--outdir", str(d),
                     "--append-to", str(merged)]) == 0
    text = merged.read_text(encoding="utf-8").splitlines()
    assert sum(1 for l in text if l.startswith("segment\t")) == 1, "exactly one header"
    rows = read_tsv(merged)
    assert [r["segment"] for r in rows] == ["S", "S", "L"] and rows[2]["status"] == "NO_OUTPUT"
    assert "rate_subs_per_site_per_year" in rows[0] and rows[2]["rate_subs_per_site_per_year"] == ""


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


def test_dn_ds_prints_the_primary_estimate_and_the_polymorphism_caveat(tmp_path, capsys):
    """Was: the headline was the mean of per-pair ratios that the caveat calls 'comparison only'."""
    f = tmp_path / "codon.aln.fasta"
    write_fasta(_codon_alignment(), f)
    main(["dn-ds", str(f), "--outdir", str(tmp_path / "out")])
    text = capsys.readouterr().out
    rows = read_tsv(tmp_path / "out" / "dnds.tsv")
    assert f"dN/dS={rows[0]['dn_ds']} (ratio of mean dN to mean dS)" in text
    assert "polymorphism, not divergence" in text


def test_dn_ds_excludes_reference_sequences_by_default(tmp_path):
    aln = _codon_alignment(n=4)
    aln["AC1|II|S"] = next(iter(aln.values()))          # a reference: 3-field id
    f = tmp_path / "codon.aln.fasta"
    write_fasta(aln, f)
    out = tmp_path / "out"
    main(["dn-ds", str(f), "--outdir", str(out)])
    assert int(read_tsv(out / "dnds.tsv")[0]["n_sequences"]) == 4


def test_dn_ds_refuses_a_bad_region(tmp_path):
    """Was: only the LENGTH was checked, so 'start 2, end 7' (a shifted frame) and a region running
    past the alignment were analysed and reported under their own coordinates."""
    aln = _codon_alignment(n=4)
    f = tmp_path / "codon.aln.fasta"
    write_fasta(aln, f)
    (tmp_path / "regions.tsv").write_text(
        "region\tstart\tend\nbad_len\t1\t50\nshifted\t2\t7\npast_end\t1\t900\nok\t1\t30\n", encoding="utf-8")
    out = tmp_path / "out"
    main(["dn-ds", str(f), "--outdir", str(out), "--regions", str(tmp_path / "regions.tsv")])
    by = {r["region"]: r for r in read_tsv(out / "dnds.tsv")}
    assert by["bad_len"]["dn_ds"] == "" and "multiple of 3" in by["bad_len"]["note"]
    assert by["shifted"]["dn_ds"] == "" and "first base of a codon" in by["shifted"]["note"]
    assert by["past_end"]["dn_ds"] == "" and "outside the alignment" in by["past_end"]["note"]
    ok_note = by["ok"].get("note", "")
    assert "outside" not in ok_note and "first base" not in ok_note and "multiple of 3" not in ok_note, \
        "an in-frame region inside the alignment must be analysed (it may still have no usable dS)"


def test_dn_ds_on_a_non_codon_alignment_does_not_crash_the_step(tmp_path, capsys):
    """Was: a ValueError traceback, which under Nextflow -ue failed the whole GPC_SELECTION process
    after HyPhy had finished, so the HyPhy results were never published."""
    f = tmp_path / "bad.aln.fasta"
    write_fasta({"a|S": "ACGTACGTAC", "b|S": "ACGTACGTAA"}, f)            # 10 bases: not a multiple of 3
    out = tmp_path / "out"
    assert main(["dn-ds", str(f), "--outdir", str(out)]) == 0
    row = read_tsv(out / "dnds.tsv")[0]
    assert row["dn_ds"] == "" and "not computed" in row["note"]
