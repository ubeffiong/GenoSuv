"""Demultiplexer gaps closed in the third audit round: Undetermined FASTQ, OverrideCycles
(masks, trims, UMI refusal), v1 sample sheets, run number in the header, no-call quality.

Everything runs against the simulated BCL run from test_demux, whose truth is known per cluster.
"""
from __future__ import annotations

import gzip
from pathlib import Path

import pytest
from test_demux import _fq, _make_run

from genosuv import demux, samplesheet

COMP = str.maketrans("ACGT", "TGCA")
V2_HEAD = "[Header]\nFileFormatVersion,2\n\n[BCLConvert_Settings]\n{oc}\n[BCLConvert_Data]\n"


def _sheet_rows(root: Path):
    lines = (root / "sheet.csv").read_text().splitlines()[2:]
    return [l.split(",") for l in lines if l]


def _headers(p):
    with gzip.open(p, "rt") as f:
        L = f.read().split("\n")
    return [L[i] for i in range(0, len(L) - 1, 4)]


# ---------------------------------------------------------------- Undetermined FASTQ
@pytest.mark.parametrize("flip", [False, True])
def test_undetermined_reads_are_written_with_the_observed_index(tmp_path, flip):
    """Was: Undetermined reads were counted in the reports but never written, so reads that failed
    to assign (a mis-oriented i5, a wrong index) could not be inspected or re-assigned."""
    root = tmp_path / "run"
    truth = _make_run(root, flip)
    out = tmp_path / "out"
    r = demux.demux(root, root / "sheet.csv", out, workers=1, log=lambda *_: None)
    und = [t for t in truth if t[0] is None and t[3]]
    assert r["undetermined"] == len(und) > 0
    assert _fq(out / "Undetermined_R1.fastq.gz") == [t[1] for t in und]
    assert _fq(out / "Undetermined_R2.fastq.gz") == [t[2] for t in und]
    # observed index in the header, i5 in SAMPLE-SHEET orientation whatever the run wrote
    h = _headers(out / "Undetermined_R1.fastq.gz")
    assert all(x.endswith(" 1:N:0:TTTTTT+GGGGGG") for x in h), h[:2]
    # every passing cluster is either in a sample file or in Undetermined
    total = sum(len(_fq(out / f"S{k}_R1.fastq.gz")) for k in range(5)) + len(_fq(out / "Undetermined_R1.fastq.gz"))
    assert total == sum(1 for t in truth if t[3])


def test_undetermined_can_be_switched_off_and_resume_notices(tmp_path):
    root = tmp_path / "run"
    _make_run(root, False)
    out = tmp_path / "out"
    demux.demux(root, root / "sheet.csv", out, workers=1, log=lambda *_: None, write_undetermined=False)
    assert not (out / "Undetermined_R1.fastq.gz").exists()
    # asking for them afterwards is a different job: it must not be skipped as "already complete"
    msgs = []
    demux.demux(root, root / "sheet.csv", out, workers=1, log=msgs.append, write_undetermined=True)
    assert (out / "Undetermined_R1.fastq.gz").exists()
    assert not any("already complete" in m for m in msgs)


def test_run_number_not_lane_is_in_the_fastq_header(tmp_path):
    """Was: the second header field (run number) held the lane."""
    root = tmp_path / "run"
    _make_run(root, False)
    out = tmp_path / "out"
    demux.demux(root, root / "sheet.csv", out, workers=1, log=lambda *_: None)
    first = _headers(out / "S0_R1.fastq.gz")[0]
    assert first.startswith("@INS:1:FC1:1:1101:"), first      # instrument:RUN NUMBER:flowcell:lane:tile


# ---------------------------------------------------------------- v1 sample sheets
def test_a_v1_sheet_demultiplexes_like_the_v2_sheet(tmp_path):
    """Was: only [BCLConvert_Data] was read, so the v1 sheet a NextSeq 500 writes natively was
    rejected as having no samples."""
    root = tmp_path / "run"
    truth = _make_run(root, False)
    rows = _sheet_rows(root)
    v1 = "[Header]\nIEMFileVersion,4\n\n[Reads]\n20\n20\n\n[Data]\nLane,Sample_ID,Sample_Name,index,index2\n" + \
         "\n".join(f"1,{a},{a},{b},{c}" for a, b, c in rows) + "\n"
    (root / "v1.csv").write_text(v1)
    out = tmp_path / "out"
    demux.demux(root, root / "v1.csv", out, workers=1, log=lambda *_: None)
    for k in range(5):
        exp = [t for t in truth if t[0] == f"S{k}" and t[3]]
        assert _fq(out / f"S{k}_R1.fastq.gz") == [t[1] for t in exp]


def test_v1_sheet_unit_behaviour():
    ss = samplesheet.SampleSheet.parse(
        "[Header]\nExperiment Name,E1\n[Data]\nLane,Sample_ID,index,index2\n1,A,ACGTAC,TTGCAA\n2,B,GGGGGG,CCCCCC\n")
    assert ss.format() == "v1"
    rows = ss.data_rows()
    assert rows[0]["Index"] == "ACGTAC" and rows[0]["Index2"] == "TTGCAA" and rows[1]["Lane"] == "2"
    ri = {"run_id": "R", "flowcell": "F", "instrument": "I", "reads": [
        {"number": 1, "cycles": 145, "indexed": False}, {"number": 2, "cycles": 8, "indexed": True},
        {"number": 3, "cycles": 8, "indexed": True}, {"number": 4, "cycles": 145, "indexed": False}]}
    v2 = samplesheet.upgrade_to_v2(ss, ri)
    assert v2.format() == "v2" and v2.settings("BCLConvert_Settings")["OverrideCycles"] == "Y145;I6N2;I6N2;Y145"
    assert [r["Sample_ID"] for r in v2.data_rows()] == ["A", "B"] and v2.data_rows()[1]["Lane"] == "2"
    assert samplesheet.repair(ss, ri).format() == "v2"          # repair() converts a v1 sheet
    assert not [i for i in samplesheet.validate(ss, ri) if i.code == "NO_DATA"]


# ---------------------------------------------------------------- OverrideCycles
def _sheet_with(root: Path, oc: str, indexes=None):
    rows = _sheet_rows(root)
    body = "".join(f"{a},{(indexes[a][0] if indexes else b)},{(indexes[a][1] if indexes else c)}\n" for a, b, c in rows)
    (root / "oc.csv").write_text(V2_HEAD.format(oc=f"OverrideCycles,{oc}\n" if oc else "") + "Sample_ID,Index,Index2\n" + body)
    return root / "oc.csv"


def test_n_trim_removes_leading_read_cycles(tmp_path):
    """OverrideCycles N2Y18: the first 2 cycles of read 1 are skipped, as BCL Convert does."""
    root = tmp_path / "run"
    truth = _make_run(root, False)
    sheet = _sheet_with(root, "N2Y18;I6;I6;Y20")
    out = tmp_path / "out"
    demux.demux(root, sheet, out, workers=1, log=lambda *_: None)
    exp = [t for t in truth if t[0] == "S0" and t[3]]
    assert _fq(out / "S0_R1.fastq.gz") == [t[1][2:] for t in exp]
    assert _fq(out / "S0_R2.fastq.gz") == [t[2] for t in exp]


def test_index_masking_uses_only_the_i_cycles(tmp_path):
    """I4N2: compare 4 index bases and ignore the last 2, so a sample index of 4 bases assigns reads
    correctly. Was: an index shorter than the index read raised an IndexError."""
    root = tmp_path / "run"
    truth = _make_run(root, False)
    rows = _sheet_rows(root)
    short = {a: (b[:4], c[:4]) for a, b, c in rows}
    if len({v for v in short.values()}) < 5:
        pytest.skip("simulated 4-base prefixes collide")
    sheet = _sheet_with(root, "Y20;I4N2;I4N2;Y20", short)
    out = tmp_path / "out"
    demux.demux(root, sheet, out, mismatches=0, workers=1, log=lambda *_: None)
    for k in range(5):
        exp = [t for t in truth if t[0] == f"S{k}" and t[3] and t[4] == 0]     # mm=0: the planted i1 mismatch is undetermined
        assert _fq(out / f"S{k}_R1.fastq.gz") == [t[1] for t in exp]


def test_a_short_index_without_override_is_masked_automatically(tmp_path):
    root = tmp_path / "run"
    _make_run(root, False)
    rows = _sheet_rows(root)
    short = {a: (b[:4], c[:4]) for a, b, c in rows}
    if len({v for v in short.values()}) < 5:
        pytest.skip("simulated 4-base prefixes collide")
    sheet = _sheet_with(root, "", short)
    msgs = []
    demux.demux(root, sheet, tmp_path / "out", mismatches=0, workers=1, log=msgs.append)
    assert any("I4N2" in m for m in msgs), msgs


def test_umi_cycles_are_refused_not_silently_kept_as_sequence(tmp_path):
    root = tmp_path / "run"
    _make_run(root, False)
    sheet = _sheet_with(root, "U4Y16;I6;I6;Y20")
    with pytest.raises(ValueError, match="UMI"):
        demux.demux(root, sheet, tmp_path / "out", workers=1, log=lambda *_: None)


def test_index_longer_than_its_read_is_an_error_not_a_truncation(tmp_path):
    root = tmp_path / "run"
    _make_run(root, False)
    rows = _sheet_rows(root)
    long_ = {a: (b + "AA", c) for a, b, c in rows}
    sheet = _sheet_with(root, "", long_)
    with pytest.raises(ValueError, match="only 6 cycles"):
        demux.demux(root, sheet, tmp_path / "out", workers=1, log=lambda *_: None)


def test_override_that_disagrees_with_the_run_is_refused(tmp_path):
    root = tmp_path / "run"
    _make_run(root, False)
    sheet = _sheet_with(root, "Y21;I6;I6;Y20")
    with pytest.raises(ValueError, match="adds up to"):
        demux.demux(root, sheet, tmp_path / "out", workers=1, log=lambda *_: None)


def test_sheet_index_must_match_the_override_width(tmp_path):
    root = tmp_path / "run"
    _make_run(root, False)
    sheet = _sheet_with(root, "Y20;I4N2;I4N2;Y20")          # sheet indexes are still 6 bases
    with pytest.raises(ValueError, match="uses 4"):
        demux.demux(root, sheet, tmp_path / "out", workers=1, log=lambda *_: None)


# ---------------------------------------------------------------- sheet validation / repair with masks
RI = {"run_id": "R", "flowcell": "F", "instrument": "I", "reads": [
    {"number": 1, "cycles": 145, "indexed": False}, {"number": 2, "cycles": 10, "indexed": True},
    {"number": 3, "cycles": 10, "indexed": True}, {"number": 4, "cycles": 145, "indexed": False}]}


def _v2(oc, i1="ACGTACGTAC", i2="TTGCAATTGC"):
    return samplesheet.SampleSheet.parse(
        f"[BCLConvert_Settings]\nOverrideCycles,{oc}\n[BCLConvert_Data]\nSample_ID,Index,Index2\nA,{i1},{i2}\n")


def test_a_masked_override_is_valid_and_is_not_overwritten_by_repair():
    """Was: the exact-string test flagged 'Y145;I8N2;I8N2;Y145' as a cycle mismatch and repair()
    replaced it with the plain geometry, destroying the user's masks."""
    ss = _v2("Y145;I8N2;I8N2;Y145", "ACGTACGT", "TTGCAATT")
    assert not [i for i in samplesheet.validate(ss, RI) if i.code == "CYCLE_MISMATCH"]
    assert samplesheet.repair(ss, RI).settings("BCLConvert_Settings")["OverrideCycles"] == "Y145;I8N2;I8N2;Y145"


def test_wrong_totals_are_flagged_and_repaired_from_the_index_lengths():
    ss = _v2("Y151;I10;I10;Y151", "ACGTACGT", "TTGCAATT")           # 151-cycle reads on a 145-cycle run, 8-base indexes
    assert [i for i in samplesheet.validate(ss, RI) if i.code == "CYCLE_MISMATCH"]
    fixed = samplesheet.repair(ss, RI).settings("BCLConvert_Settings")["OverrideCycles"]
    assert fixed == "Y145;I8N2;I8N2;Y145"                           # the index read has 10 cycles, the index 8
    assert samplesheet.override_totals(fixed) == [145, 10, 10, 145]


def test_override_parser_rejects_garbage():
    for bad in ("Y145;I10;I10", "Y145;Q10;I10;Y145", "Y;I10;I10;Y145"):
        try:
            r = samplesheet.parse_override_cycles(bad)
            assert len(r) != 4 or bad == "Y145;I10;I10"    # a short list parses; the demux refuses its length
        except ValueError:
            pass
    with pytest.raises(ValueError):
        samplesheet.parse_override_cycles("Y145;Q10;I10;Y145")


# ---------------------------------------------------------------- quality accounting
def test_no_calls_count_as_q2_in_the_quality_metrics():
    """Was: FASTQ wrote a no-call as Q2 but the metrics counted it as Q0."""
    import numpy as np
    st = demux.Stats()
    st.add_q(1, 0, 1, np.array([[0, 32 << 2]], np.uint8))       # one no-call, one Q32
    y, q30, qsum = st.q[(1, 0, 1)]
    assert y == 2 and q30 == 1 and qsum == 2 + 32
