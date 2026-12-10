"""Nanopore read filtering on planted reads: window, mean quality (error-probability based), damaged files, gzip, stats."""
import gzip

import pytest

from genosuv import cli_nanopore, nanopore


def fq(reads):
    return "".join(f"@{n}\n{s}\n+\n{q}\n" for n, s, q in reads)


def read(n, length, qchar):
    return (n, "A" * length, qchar * length)


def test_mean_quality_uses_error_probability_not_the_average_of_numbers():
    assert nanopore.mean_quality("I" * 50) == pytest.approx(40, abs=0.01)
    # half Q40, half Q2: the average of the numbers is 21, but the mean error is dominated by the bad half
    mixed = "I" * 25 + "#" * 25
    assert nanopore.mean_quality(mixed) < 6 and nanopore.mean_quality("") == 0.0


def test_filter_window_and_quality_counts_each_read_once(tmp_path):
    src, dst = tmp_path / "in.fastq", tmp_path / "out.fastq"
    src.write_text(fq([read("ok", 500, "5"), read("short", 100, "5"), read("long", 9000, "5"), read("bad", 500, "#"), read("ok2", 800, "5")]))
    c = nanopore.filter_fastq(src, dst, 200, 5000, 10)
    assert c == {"reads_in": 5, "kept": 2, "too_short": 1, "too_long": 1, "low_quality": 1, "bases_in": 500 + 100 + 9000 + 500 + 800, "bases_kept": 1300}
    assert [ln for ln in dst.read_text().splitlines() if ln.startswith("@")] == ["@ok", "@ok2"]
    assert nanopore.filter_fastq(src, tmp_path / "all.fastq", 1, 0, 0)["kept"] == 5          # max_len 0 = no limit


def test_gzip_in_and_out_and_empty_input(tmp_path):
    src = tmp_path / "in.fastq.gz"
    with gzip.open(src, "wt") as f:
        f.write(fq([read("a", 300, "5")]))
    dst = tmp_path / "out.fastq.gz"
    assert nanopore.filter_fastq(src, dst)["kept"] == 1 and gzip.open(dst, "rt").read().startswith("@a")
    empty = tmp_path / "e.fastq"
    empty.write_text("")
    assert nanopore.filter_fastq(empty, tmp_path / "eo.fastq")["reads_in"] == 0


def test_damaged_files_and_bad_windows_are_refused(tmp_path):
    cut = tmp_path / "cut.fastq"
    cut.write_text("@a\nACGT\n+\nIIII\n@b\nACGT\n+\n")
    with pytest.raises(ValueError, match="middle of a record"):
        nanopore.filter_fastq(cut, tmp_path / "o")
    mism = tmp_path / "m.fastq"
    mism.write_text("@a\nACGT\n+\nII\n")
    with pytest.raises(ValueError, match="lengths differ"):
        nanopore.filter_fastq(mism, tmp_path / "o")
    for bad in ((0, 0, 10), (500, 100, 10), (200, 0, 99), (200, -1, 10)):
        with pytest.raises(ValueError):
            nanopore.validate_window(*bad)


def test_cli_writes_stats_and_returns_codes(tmp_path, capsys):
    src, dst, st = tmp_path / "in.fastq", tmp_path / "o.fastq.gz", tmp_path / "s.tsv"
    src.write_text(fq([read("a", 400, "5"), read("b", 50, "5")]))
    ns = lambda **k: type("A", (), {"sample": "S1", "src": str(src), "dst": str(dst), "stats": str(st), "min_len": 200, "max_len": 0, "min_q": 10.0, **k})
    assert cli_nanopore.cmd_filter(ns()) == 0
    head, row = st.read_text().splitlines()
    assert dict(zip(head.split("\t"), row.split("\t")))["kept"] == "1" and "kept 1 of 2" in capsys.readouterr().out
    assert cli_nanopore.cmd_filter(ns(src=str(tmp_path / "missing.fastq"))) == 2
    assert cli_nanopore.cmd_filter(ns(min_len=0)) == 2


def test_n50():
    assert nanopore.n50([100, 200, 300, 400]) == 300 and nanopore.n50([]) == 0
