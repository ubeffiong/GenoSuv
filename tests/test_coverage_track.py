"""Schema 1.6.0: the coverage track (depth per 100 bp bin), with planted truth."""
import gzip
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
from genosuv.davt import contract as C, export  # noqa: E402
from test_davt_tables import _rows, _write  # noqa: E402

REF = "NC_X|Lassa|S"
TAB = chr(9)


def _env(r):
    return json.loads((Path(r["folder"]) / "envelope.json").read_text(encoding="utf-8"))


def _windows(res, rows, n_genomes, dip_from=2, covered_in_dip=2):
    """100 bp windows over a 500 bp reference. Bin 2 and 3 (0-based) are covered in only `covered_in_dip` genomes."""
    d = Path(res) / "04_consensus"
    d.mkdir(exist_ok=True)
    for i, r in enumerate(rows[:n_genomes]):
        lines = []
        for b in range(5):
            depth = 250.0 if (b < dip_from or i < covered_in_dip) else 0.0
            lines.append(TAB.join([REF, str(b * 100), str(b * 100 + 100), str(depth)]))
        with gzip.open(d / f"{r['sample_id']}.coverage_windows.bed.gz", "wt", encoding="utf-8") as fh:
            fh.write(chr(10).join(lines) + chr(10))


def test_table_is_public_and_marked_1_6():
    t = C.TABLES["GenomicCoverageTrack"]
    assert t.tier == C.PUBLIC and t.version == "1.6.0" and C.SCHEMA_VERSION == "1.8.0"


def test_track_has_bins_median_and_withholds_small_covered_counts(tmp_path):
    rows = _rows(n=60)
    res = _write(tmp_path, rows, {"k_anonymity": 5})
    _windows(res, rows, 40, dip_from=2, covered_in_dip=2)
    env = _env(export.export(res, tmp_path / "o"))
    t = env["Tables"]["GenomicCoverageTrack"]["Rows"]
    assert [x["BinStart"] for x in t] == [1, 101, 201, 301, 401] and t[0]["BinEnd"] == 100 and {x["Reference"] for x in t} == {REF}
    assert all(x["NGenomes"] == 40 for x in t)
    assert t[0]["NCovered10x"] == 40 and t[0]["MedianDepth"] == 250.0 and t[0]["Suppressed"] is False
    for x in t[2:]:                                                           # 2 of 40 covered: 1 to k-1, withheld not sent
        assert x["NCovered10x"] is None and x["MedianDepth"] == 0.0 and x["Caveat"]
    for x in t:
        assert x["NCovered10x"] is None or x["NCovered10x"] >= 5
        assert 40 - (x["NCovered10x"] or 40) in (0,) or 40 - (x["NCovered10x"] or 40) >= 5


def test_complement_is_also_hidden(tmp_path):
    rows = _rows(n=60)
    res = _write(tmp_path, rows, {"k_anonymity": 5})
    _windows(res, rows, 40, dip_from=2, covered_in_dip=38)                     # 2 not covered: the complement is small
    t = _env(export.export(res, tmp_path / "o"))["Tables"]["GenomicCoverageTrack"]["Rows"]
    assert all(x["NCovered10x"] is None for x in t[2:])


def test_fewer_than_k_genomes_or_no_files_is_a_skip_with_the_reason(tmp_path):
    rows = _rows(n=60)
    res = _write(tmp_path, rows, {"k_anonymity": 5})
    r = export.export(res, tmp_path / "o")
    assert "GenomicCoverageTrack" not in r["tables"] and any(s["table"] == "GenomicCoverageTrack" and "coverage_windows" in s["reason"] for s in r["skipped"])
    _windows(res, rows, 3)
    r2 = export.export(res, tmp_path / "o2")
    assert "GenomicCoverageTrack" not in r2["tables"]
