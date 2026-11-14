"""Shared helper for the publishing-module tests: a small but complete synthetic run (sample table, surveillance, release, consensus, extra module folders)."""
import json
import struct
import zlib
from pathlib import Path

from genosuv.cli import main
from genosuv.demo import make_demo

SALT = "a-long-private-test-salt-0123"


def _png(path: Path):
    def chunk(t, d):
        c = struct.pack(">I", len(d)) + t + d
        return c + struct.pack(">I", zlib.crc32(t + d) & 0xffffffff)
    raw = b"\x00\xff\x00\x00"
    path.write_bytes(b"\x89PNG\r\n\x1a\n" + chunk(b"IHDR", struct.pack(">IIBBBBB", 1, 1, 8, 2, 0, 0, 0)) + chunk(b"IDAT", zlib.compress(raw)) + chunk(b"IEND", b""))


def make_run(tmp: Path, n: int = 40, seed: int = 3) -> dict:
    """tmp/run/{params_used.json, results/...}. Returns paths."""
    demo = tmp / "demo"
    make_demo(demo, n=n, seed=seed)
    run, res = tmp / "run", tmp / "run" / "results"
    prep = res / "00_prepare"
    main(["prepare", "--run-dir", str(demo), "--samplesheet", str(demo / "SampleSheet.csv"), "--metadata", str(demo / "metadata.xlsx"), "--outdir", str(prep)])
    main(["consensus-qc", str(demo / "consensus.fasta"), "--out", str(res / "05_genome_qc" / "consensus_qc.tsv")])
    main(["lineage", str(demo / "consensus.fasta"), "--refs", str(demo / "refs.fasta"), "--out", str(res / "05_genome_qc" / "lineage.tsv")])
    main(["assays", str(demo / "consensus.fasta"), "--assays", str(demo / "assays.tsv"), "--outdir", str(res / "09_assays")])
    main(["summarize", "--metadata", str(prep / "metadata.clean.tsv"), "--crosswalk", str(prep / "crosswalk.tsv"),
          "--consensus-qc", str(res / "05_genome_qc" / "consensus_qc.tsv"), "--lineage", str(res / "05_genome_qc" / "lineage.tsv"),
          "--assay-summary", str(res / "09_assays" / "assay_summary.tsv"), "--run-id", "DEMO", "--out", str(res / "11_summary" / "sample_table.tsv")])
    table = res / "11_summary" / "sample_table.tsv"
    main(["surveillance", str(table), "--outdir", str(res / "12_surveillance")])
    main(["export", str(table), "--outdir", str(res / "13_exports" / "release"), "--salt", SALT])
    (res / "04_consensus").mkdir(parents=True, exist_ok=True)
    (res / "04_consensus" / "all.consensus.fasta").write_text((demo / "consensus.fasta").read_text())
    # extra module folders the report must discover
    (res / "20_treetime").mkdir(parents=True)
    (res / "20_treetime" / "treetime_summary.tsv").write_text("segment\tn_tips\trate\troot_date\nS\t20\t0.0006\t2021.3\nL\t20\t0.0005\t2020.9\n")
    (res / "26_epitopes").mkdir(parents=True)
    (res / "26_epitopes" / "epitope_calls.tsv").write_text("sample_id\tlab_id\tpeptide\tic50\n" + "".join(f"{100 + i}\tSYN/DEMO/LF/24/{100 + i}\tAAAAAAAAA\t{50 + i}\n" for i in range(12)))
    _png(res / "20_treetime" / "clock.png")
    (res / "20_treetime" / "tree.svg").write_text('<svg xmlns="http://www.w3.org/2000/svg" width="40" height="20"><rect width="40" height="20" fill="#2a6fdb"/></svg>')
    run.mkdir(exist_ok=True)
    (run / "params_used.json").write_text(json.dumps({"run_treetime": True, "k_anonymity": 5, "salt": "must-never-appear-in-a-report", "max_cpus": 2}))
    (res / "pipeline_info").mkdir(exist_ok=True)
    (res / "pipeline_info" / "VERSIONS.txt").write_text("# packages\nfastp 0.23.4 h1\nminimap2 2.28 h2\niqtree 2.3.4 h3\ngenosuv_rev=abc1234\n")
    return {"run": run, "results": res, "table": table, "fasta": res / "04_consensus", "demo": demo}
