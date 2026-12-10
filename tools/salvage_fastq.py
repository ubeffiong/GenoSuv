"""Recover the complete reads from truncated paired FASTQ.gz files (for example from an interrupted demultiplex).

Keeps every whole 4-line record that can be decompressed, drops the cut-off tail, then trims both mates to the same number of reads so
the pair stays in step. Writes new files; the inputs are never changed. Prints counts only.

    python tools/salvage_fastq.py IN_DIR OUT_DIR [--jobs 4]
"""
import argparse
import gzip
import zlib
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path


def read_records(path):
    """Yield complete (4-line) records; stop quietly at a truncated or damaged end."""
    buf = []
    try:
        with gzip.open(path, "rb") as fh:
            for line in fh:
                buf.append(line)
                if len(buf) == 4:
                    if not line.endswith(b"\n") and False:
                        break
                    yield b"".join(buf)
                    buf = []
    except (EOFError, zlib.error, OSError):
        pass


def salvage_pair(r1: Path, r2: Path, o1: Path, o2: Path) -> dict:
    a = read_records(r1)
    b = read_records(r2)
    n = 0
    with gzip.open(o1, "wb", compresslevel=1) as w1, gzip.open(o2, "wb", compresslevel=1) as w2:
        for x, y in zip(a, b):
            if not (x.endswith(b"\n") and y.endswith(b"\n")):
                break
            w1.write(x)
            w2.write(y)
            n += 1
    return {"pair": r1.name.rsplit("_R1", 1)[0], "reads": n}


def _job(args):
    return salvage_pair(*args)


def run(src: Path, dst: Path, jobs: int = 4) -> list:
    dst.mkdir(parents=True, exist_ok=True)
    work = []
    for r1 in sorted(src.glob("*_R1.fastq.gz")):
        r2 = r1.with_name(r1.name.replace("_R1", "_R2"))
        if r2.exists():
            work.append((r1, r2, dst / r1.name, dst / r2.name))
    if jobs <= 1:
        return [_job(w) for w in work]
    with ProcessPoolExecutor(max_workers=jobs) as ex:
        return list(ex.map(_job, work))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("src")
    ap.add_argument("dst")
    ap.add_argument("--jobs", type=int, default=4)
    a = ap.parse_args()
    res = run(Path(a.src), Path(a.dst), a.jobs)
    print(f"{len(res)} pairs written; reads kept: min {min(r['reads'] for r in res)}, total {sum(r['reads'] for r in res)}")
