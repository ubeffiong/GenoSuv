import gzip
import importlib.util
from pathlib import Path

spec = importlib.util.spec_from_file_location("salvage_fastq", Path(__file__).resolve().parent.parent / "tools" / "salvage_fastq.py")
sf = importlib.util.module_from_spec(spec)
spec.loader.exec_module(sf)


def _fq(n):
    return b"".join(b"@r%d\nACGT\n+\nIIII\n" % i for i in range(n))


def test_truncated_pair_is_trimmed_to_equal_whole_reads(tmp_path):
    full = gzip.compress(_fq(5000))
    cut1, cut2 = full[:-300], gzip.compress(_fq(5000))[:-900]       # both cut, at different points
    (tmp_path / "S_R1.fastq.gz").write_bytes(cut1)
    (tmp_path / "S_R2.fastq.gz").write_bytes(cut2)
    res = sf.run(tmp_path, tmp_path / "out", jobs=1)
    n = res[0]["reads"]
    assert 0 < n < 5000
    for m in ("R1", "R2"):
        data = gzip.open(tmp_path / "out" / f"S_{m}.fastq.gz", "rb").read()      # must decompress cleanly
        assert data.count(b"\n") == 4 * n and data == _fq(n)


def test_intact_pair_is_kept_whole(tmp_path):
    for m in ("R1", "R2"):
        (tmp_path / f"S_{m}.fastq.gz").write_bytes(gzip.compress(_fq(100)))
    assert sf.run(tmp_path, tmp_path / "out", jobs=1)[0]["reads"] == 100
