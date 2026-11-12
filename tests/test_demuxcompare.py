import csv
import shutil
from pathlib import Path

import pytest
from test_demux import _make_run

from genosuv import demux, demuxcompare as C

COMP = str.maketrans("ACGTN", "TGCAN")


@pytest.fixture
def sides(tmp_path):
    """Ours (real demux of a simulated run) and a stand-in for Illumina's output made from the same truth (Reports at the root, like
    the downloaded/normalised BCL Convert folder)."""
    root = tmp_path / "run"
    _make_run(root, True, hop=True)
    ours = tmp_path / "ours"
    demux.demux(root, root / "sheet.csv", ours, workers=1, log=lambda *_: None)
    ill = tmp_path / "ill"
    shutil.copytree(ours, ill, ignore=shutil.ignore_patterns("demux_*", "basespace*", "Reports"))
    for f in (ours / "Reports").glob("*.csv"):
        shutil.copy2(f, ill / f.name)
    return ours, ill, tmp_path


def rewrite(path: Path, fn):
    with open(path, encoding="utf-8", newline="") as f:
        rows = list(csv.DictReader(f))
    names = list(rows[0].keys())
    rows = fn(rows) or rows
    with open(path, "w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=names)
        w.writeheader()
        w.writerows(rows)


def by_name(res):
    return {c["name"]: c for c in res["checks"]}


def test_identical_output_agrees_on_every_check(sides):
    ours, ill, tmp = sides
    res = C.run(ours, ill, tmp / "cmp", deep=20, min_reads=1)
    c = by_name(res)
    assert res["verdict"] == "AGREE", [x for x in res["checks"] if x["status"] in ("warn", "fail")]
    assert c["Total assigned reads"]["status"] == "pass" and c["Read identity (first 20 reads per sample)"]["status"] == "pass"
    assert c["Quality (% Q30, mean score)"]["status"] == "pass" and c["Most frequent unknown barcodes (top 10)"]["status"] == "pass"
    assert c["Index mismatch composition"]["status"] == "pass" and c["Index hopping (informational)"]["status"] == "info"
    md = (tmp / "cmp" / "demux_comparison.md").read_text()
    assert "Verdict: AGREE" in md and "| Check |" in md and (tmp / "cmp" / "demux_comparison.json").exists()


def test_count_differences_are_detected_and_graded(sides):
    ours, ill, tmp = sides

    def bump(rows):
        for r in rows:
            if r["SampleID"] == "S0":
                r["# Reads"] = str(int(r["# Reads"]) * 2)           # Illumina "found" twice as many reads for one sample
    rewrite(ill / "Demultiplex_Stats.csv", bump)
    res = C.full_compare(ours, ill, min_reads=1)
    c = by_name(res)
    assert res["outliers"] == ["S0"] and c["Per-sample read counts"]["status"] in ("warn", "fail")
    assert c["Total assigned reads"]["status"] == "fail" and res["verdict"] == "DIFFERENT"


def test_quality_and_mismatch_differences(sides):
    ours, ill, tmp = sides

    def worse(rows):
        for r in rows:
            r["YieldQ30"] = str(int(int(r["Yield"]) * 0.8))         # Illumina reports 80% Q30 instead of 100%
    rewrite(ill / "Quality_Metrics.csv", worse)
    c = by_name(C.full_compare(ours, ill, min_reads=1))
    assert c["Quality (% Q30, mean score)"]["status"] == "fail"

    def shift(rows):
        for r in rows:
            if r["SampleID"] != "Undetermined":
                r["# Perfect Index Reads"], r["# One Mismatch Index Reads"] = "0", r["# Reads"]
    rewrite(ill / "Demultiplex_Stats.csv", shift)
    assert by_name(C.full_compare(ours, ill, min_reads=1))["Index mismatch composition"]["status"] in ("warn", "fail")


def test_unknown_barcode_orientation_is_recognised(sides):
    ours, ill, tmp = sides
    rewrite(ill / "Top_Unknown_Barcodes.csv", lambda rows: [dict(r, index2=r["index2"].translate(COMP)[::-1]) for r in rows] and None)
    # rewrite() returns rows unchanged when fn returns None, so apply the reverse-complement explicitly:
    with open(ill / "Top_Unknown_Barcodes.csv", encoding="utf-8", newline="") as f:
        rows = list(csv.DictReader(f))
    for r in rows:
        r["index2"] = r["index2"].translate(COMP)[::-1]
    with open(ill / "Top_Unknown_Barcodes.csv", "w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader(); w.writerows(rows)
    res = C.full_compare(ours, ill, min_reads=1)
    assert res["unknown"]["index2_reverse_complemented_to_match"] is True
    assert by_name(res)["Most frequent unknown barcodes (top 10)"]["status"] == "pass"


def test_missing_reports_are_skipped_not_failed_and_reads_can_differ(sides):
    ours, ill, tmp = sides
    for n in ("Quality_Metrics.csv", "Top_Unknown_Barcodes.csv", "Index_Hopping_Counts.csv"):
        (ill / n).unlink()
    res = C.full_compare(ours, ill, deep=5, min_reads=1)
    c = by_name(res)
    assert c["Quality (% Q30, mean score)"]["status"] == "skipped" and c["Most frequent unknown barcodes (top 10)"]["status"] == "skipped"
    # skipped checks are not agreement: a comparison missing half its evidence says so
    assert res["verdict"] == "INCOMPLETE" and res["skipped_checks"]
    # sequence differences are caught by the read-identity check
    import gzip
    f = ill / "S1_R1.fastq.gz"
    txt = gzip.open(f, "rt").read().split("\n")
    txt[1] = "N" * len(txt[1])
    f.write_bytes(gzip.compress("\n".join(txt).encode()))
    c = by_name(C.full_compare(ours, ill, deep=5, min_reads=1))
    assert c["Read identity (first 5 reads per sample)"]["status"] in ("warn", "fail")
    # no Illumina stats at all is an explicit error, not a silent pass
    (ill / "Demultiplex_Stats.csv").unlink()
    with pytest.raises(FileNotFoundError):
        C.full_compare(ours, ill)


def test_empty_or_truncated_report_files_are_tolerated(sides):
    ours, ill, tmp = sides
    (ill / "Quality_Metrics.csv").write_text("")                         # a truncated download
    (ill / "Top_Unknown_Barcodes.csv").write_text("Lane,index,index2,# Reads\n")   # header only
    res = C.full_compare(ours, ill, min_reads=1)
    c = by_name(res)
    assert c["Quality (% Q30, mean score)"]["status"] == "skipped" and c["Most frequent unknown barcodes (top 10)"]["status"] == "skipped"
    assert res["verdict"] == "INCOMPLETE"
