import gzip
import pytest
import json
import random
import struct
import zlib
from pathlib import Path

import numpy as np

from genosuv import demux

COMP = str.maketrans("ACGT", "TGCA")
EOF_BLOCK = bytes.fromhex("1f8b08040000000000ff0600424302001b0003000000000000000000")


def bgzf(data: bytes, block: int = 40) -> bytes:
    """Real BGZF framing (gzip members with the BC extra field); tiny blocks exercise block-range reads."""
    out = b""
    for i in range(0, len(data), block):
        chunk = data[i:i + block]
        c = zlib.compressobj(6, zlib.DEFLATED, -15)
        body = c.compress(chunk) + c.flush()
        out += (bytes.fromhex("1f8b08040000000000ff060042430200") + struct.pack("<H", 18 + len(body) + 8 - 1 - 0)
                + body + struct.pack("<II", zlib.crc32(chunk), len(chunk)))
    return out + EOF_BLOCK


def _make_run(root: Path, flip_i5: bool, hop: bool = False):
    rnd = random.Random(3)
    R, I = 20, 6
    cycles = R + I + I + R
    bc = root / "Data/Intensities/BaseCalls/L001"
    bc.mkdir(parents=True)
    (root / "RunInfo.xml").write_text(
        f'<RunInfo><Run Id="RUN1" Number="1"><Flowcell>FC1</Flowcell><Instrument>INS</Instrument><Reads>'
        f'<Read Number="1" NumCycles="{R}" IsIndexedRead="N" /><Read Number="2" NumCycles="{I}" IsIndexedRead="Y" />'
        f'<Read Number="3" NumCycles="{I}" IsIndexedRead="Y" /><Read Number="4" NumCycles="{R}" IsIndexedRead="N" />'
        f'</Reads></Run></RunInfo>')
    samples = []
    while len(samples) < 5:
        i1 = "".join(rnd.choice("ACGT") for _ in range(I)); i2 = "".join(rnd.choice("ACGT") for _ in range(I))
        if all(sum(a != b for a, b in zip(i1, s[1])) > 2 for s in samples):  # well separated, so 1-mm calls are unambiguous
            samples.append(("S%d" % len(samples), i1, i2))
    (root / "sheet.csv").write_text("[BCLConvert_Data]\nSample_ID,Index,Index2\n"
                                    + "\n".join(f"{a},{b},{c}" for a, b, c in samples) + "\n")
    tiles, n_all = [(1101, 300), (1102, 200)], 500
    mat = np.zeros((cycles, n_all), np.uint8)
    pf = np.array([0 if c % 17 == 0 else 1 for c in range(n_all)], np.uint8)
    truth = []
    for c in range(n_all):
        k = c % 6                         # 5 = undetermined
        if k < 5:
            sid, i1, i2 = samples[k]
            if c % 11 == 0:               # one mismatch in i1
                i1 = ("A" if i1[0] != "A" else "C") + i1[1:]
        elif hop:                         # index hopping: the i7 of sample 0 with the i5 of sample 1
            sid, i1, i2 = None, samples[0][1], samples[1][2]
        else:
            sid, i1, i2 = None, "TTTTTT", "GGGGGG"
        i2w = i2.translate(COMP)[::-1] if flip_i5 else i2
        r1 = "".join(rnd.choice("ACGT") for _ in range(R)); r2 = "".join(rnd.choice("ACGT") for _ in range(R))
        for j, ch in enumerate(r1 + i1 + i2w + r2):
            mat[j, c] = "ACGT".index(ch) | (32 << 2)
        truth.append((sid, r1, r2, bool(pf[c]), 1 if (k < 5 and c % 11 == 0) else 0, sid is None and hop))
    for j in range(cycles):
        (bc / f"{j + 1:04d}.bcl.bgzf").write_bytes(bgzf(struct.pack("<I", n_all) + mat[j].tobytes()))
    (bc / "s_1.bci").write_bytes(b"".join(struct.pack("<II", t, n) for t, n in tiles))
    (bc / "s_1.filter").write_bytes(struct.pack("<3I", 0, 3, n_all) + pf.tobytes())
    return truth


def _fq(p):
    with gzip.open(p, "rt") as f:
        L = f.read().split("\n")
    return [L[i + 1] for i in range(0, len(L) - 1, 4)]


def test_demux_matches_truth_both_orientations(tmp_path):
    for flip in (False, True):
        for workers in (1, 2):             # 2 workers splits the two tiles; merged order must stay the same
            root = tmp_path / f"run{flip}{workers}"
            truth = _make_run(root, flip)
            out = tmp_path / f"out{flip}{workers}"
            r = demux.demux(root, root / "sheet.csv", out, workers=workers, log=lambda *_: None)
            assert r["i2_revcomp"] == flip
            for k in range(5):
                exp = [t for t in truth if t[0] == f"S{k}" and t[3]]
                assert _fq(out / f"S{k}_R1.fastq.gz") == [t[1] for t in exp]
                assert _fq(out / f"S{k}_R2.fastq.gz") == [t[2] for t in exp]
            assert r["undetermined"] == sum(1 for t in truth if t[0] is None and t[3])


def test_table_ambiguity_and_exact_priority():
    t = [np.array([0, 0, 0, 0], np.int64), np.array([0, 0, 0, 1], np.int64)]   # distance-1 apart (l1=2,l2=2)
    tab = demux.build_table(t, 2, 2, 1)
    def key(c):
        k = 0
        for v in c:
            k = (k << 3) | v
        return np.array([k], np.int64)
    assert demux.lookup(tab, key([0, 0, 0, 0]))[0] == 0      # exact beats 1-mismatch of the other sample
    assert demux.lookup(tab, key([0, 0, 0, 1]))[0] == 1
    assert demux.lookup(tab, key([0, 0, 0, 2]))[0] == -1     # equidistant (1) from both -> ambiguous
    assert demux.lookup(tab, key([3, 3, 3, 3]))[0] == -1


def test_resume_after_crash_and_completed_skip(tmp_path):
    import pytest
    root = tmp_path / "run"
    truth = _make_run(root, True)
    out = tmp_path / "out"
    # worker 0 dies after writing tile #1 (second tile) but before its checkpoint
    with pytest.raises(Exception, match="simulated crash"):
        demux.demux(root, root / "sheet.csv", out, workers=1, log=lambda *_: None, _crash=(1, 0))
    assert (out / "_w000" / "checkpoint.json").exists() and not (out / "S0_R1.fastq.gz").exists()
    r = demux.demux(root, root / "sheet.csv", out, workers=1, log=lambda *_: None)      # resume
    assert r["resumed_tiles"] == 1                                                      # tile 0 was not redone
    for k in range(5):
        exp = [t for t in truth if t[0] == f"S{k}" and t[3]]
        assert _fq(out / f"S{k}_R1.fastq.gz") == [t[1] for t in exp]                    # identical to an uninterrupted run
        assert _fq(out / f"S{k}_R2.fastq.gz") == [t[2] for t in exp]
    assert not list(out.glob("_w*")) and not list(out.glob("*.part"))
    msgs = []
    demux.demux(root, root / "sheet.csv", out, workers=1, log=msgs.append)              # already complete -> skipped
    assert any("already complete" in m for m in msgs)
    # changed settings invalidate the checkpoint/marker (no silent reuse of stale output)
    msgs.clear()
    demux.demux(root, root / "sheet.csv", out, workers=1, mismatches=0, log=msgs.append)
    assert not any("already complete" in m for m in msgs)


def _csv(p):
    import csv
    with open(p, encoding="utf-8") as f:
        return list(csv.DictReader(f))


def test_illumina_style_reports_match_planted_truth(tmp_path):
    root = tmp_path / "run"
    truth = _make_run(root, True, hop=True)
    out = tmp_path / "out"
    r = demux.demux(root, root / "sheet.csv", out, workers=2, log=lambda *_: None)           # 2 workers: stats are merged across them
    rep = out / "Reports"
    for name in ("Demultiplex_Stats.csv", "Quality_Metrics.csv", "Top_Unknown_Barcodes.csv", "Index_Hopping_Counts.csv", "demux_run_summary.json"):
        assert (rep / name).exists(), name
    pf = [t for t in truth if t[3]]
    ds = {row["SampleID"]: row for row in _csv(rep / "Demultiplex_Stats.csv")}
    for k in range(5):
        mine = [t for t in pf if t[0] == f"S{k}"]
        row = ds[f"S{k}"]
        assert int(row["# Reads"]) == len(mine)
        assert int(row["# Perfect Index Reads"]) == sum(1 for t in mine if t[4] == 0)             # exact index
        assert int(row["# One Mismatch Index Reads"]) == sum(1 for t in mine if t[4] == 1)        # the planted i1 errors
        assert int(row["# Two Mismatch Index Reads"]) == 0
        assert abs(float(row["% Reads"]) - 100 * len(mine) / len(pf)) < 1e-4
    und = sum(1 for t in pf if t[0] is None)
    assert int(ds["Undetermined"]["# Reads"]) == und and r["report"]["undetermined"] == und
    # quality: every planted base is Q32, so yield = reads x 20 cycles, 100% Q30, mean 32
    qm = _csv(rep / "Quality_Metrics.csv")
    for row in qm:
        n = int(ds[row["SampleID"]]["# Reads"])
        assert int(row["Yield"]) == n * 20 and (n == 0 or (float(row["% Q30"]) == 100.0 and float(row["Mean Quality Score (PF)"]) == 32.0))
    # the unknown barcodes: all undetermined reads share one (hopped) pair, reported in SAMPLE-SHEET orientation
    unk = _csv(rep / "Top_Unknown_Barcodes.csv")
    sheet = [l.split(",") for l in (root / "sheet.csv").read_text().splitlines()[2:]]
    assert len(unk) == 1 and int(unk[0]["# Reads"]) == und and unk[0]["index"] == sheet[0][1] and unk[0]["index2"] == sheet[1][2]
    # index hopping: i7 of S0 with i5 of S1 (an unexpected combination) is counted
    hop = [x for x in _csv(rep / "Index_Hopping_Counts.csv") if not x["SampleID"]]
    assert len(hop) == 1 and int(hop[0]["# Reads"]) == und and hop[0]["index"] == sheet[0][1] and hop[0]["index2"] == sheet[1][2]
    summ = json.loads((rep / "demux_run_summary.json").read_text())["lanes"]["1"]
    assert summ["hopped_reads"] == und and summ["pct_q30"] == 100.0 and summ["pf_clusters"] == len(pf)
    assert 0 < summ["pct_one_mismatch"] < 20 and summ["pct_perfect_index"] + summ["pct_one_mismatch"] == pytest.approx(100.0, abs=1e-3)


def test_reports_survive_crash_and_resume(tmp_path):
    """Statistics are part of the checkpoint: a resumed run reports the same numbers as an uninterrupted one."""
    root = tmp_path / "run"
    _make_run(root, False, hop=True)
    a, b = tmp_path / "a", tmp_path / "b"
    demux.demux(root, root / "sheet.csv", a, workers=1, log=lambda *_: None)
    with pytest.raises(Exception, match="simulated crash"):
        demux.demux(root, root / "sheet.csv", b, workers=1, log=lambda *_: None, _crash=(1, 0))
    demux.demux(root, root / "sheet.csv", b, workers=1, log=lambda *_: None)
    for name in ("Demultiplex_Stats.csv", "Quality_Metrics.csv", "Top_Unknown_Barcodes.csv", "Index_Hopping_Counts.csv"):
        assert (a / "Reports" / name).read_text() == (b / "Reports" / name).read_text(), name
