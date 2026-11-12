import io
import random
import subprocess
import sys
import urllib.request
from pathlib import Path

import pytest

from genosuv import concordance, isnv, modeling, refs

ROOT = Path(__file__).resolve().parents[1]


def test_firth_finite_under_perfect_separation_and_ridge_not_needed():
    X = [[0.0]] * 20 + [[1.0]] * 20
    y = [0.0] * 20 + [1.0] * 20                     # complete separation: ordinary MLE diverges
    f = modeling.firth(X, y, ["x"])
    assert 1 < f["x"]["odds_ratio"] < 1e6 and f["x"]["coef"] == f["x"]["coef"]
    assert f["x"]["p"] < 0.05


def test_firth_matches_truth_without_separation():
    rnd = random.Random(8)
    X, y = [], []
    for _ in range(600):
        x = rnd.random() < 0.5
        X.append([1.0 if x else 0.0])
        y.append(1.0 if rnd.random() < (0.7 if x else 0.3) else 0.0)
    f = modeling.firth(X, y, ["x"])
    assert 3.0 < f["x"]["odds_ratio"] < 8.0         # true OR = 5.44


def test_isnv_primer_site_masking(tmp_path):
    from genosuv.simulate import _vcf
    _vcf(tmp_path / "s.vcf", "REF", [(15, "A", "G", [540, 60], [270, 30], [270, 30]),
                                     (80, "A", "G", [540, 60], [270, 30], [270, 30])])
    bed = tmp_path / "primers.bed"
    bed.write_text("# comment\nREF\t10\t30\nOTHER\t0\t500\n")
    rows = isnv.call_vcf(tmp_path / "s.vcf", "s", primer_sites=isnv.load_primer_bed(bed))
    st = {r["pos"]: (r["status"], r["reason"]) for r in rows}
    assert st[15] == ("FILTERED", "primer_site") and st[80][0] == "PASS"
    assert isnv.call_vcf(tmp_path / "s.vcf", "s")[0]["status"] == "PASS"          # without BED it passes


def test_lineage_label_normalisation_and_concordance():
    assert [concordance._norm(x) for x in ("Lineage II", "II", "lineage_2g", "3", "VII", "IV-a")] == \
        ["II", "II", "II", "III", "VII", "IV"]
    internal = [{"genome": f"{i}|S", "segment": "S", "lineage": l} for i, l in (("a", "II"), ("b", "III"), ("c", "I"))]
    external = [{"seqName": "a", "clade": "2g"}, {"seqName": "b", "clade": "II"}, {"seqName": "d", "clade": "IV"}]
    rep = concordance.compare(internal, external, "seqName", "clade")
    assert rep["n"] == 2 and rep["accuracy"] == 0.5
    assert rep["only_internal"] == ["c"] and rep["only_external"] == ["d"]


def test_training_table_never_invents_labels():
    seqs = {"AB1.1 x": "A" * 400, "AB2": "A" * 400, "AB3": "A" * 10}
    rows, dropped = concordance.training_table(seqs, {"AB1": "II", "AB3": "III"})
    assert [r["id"] for r in rows] == ["AB1"]
    assert {d["id"]: d["reason"] for d in dropped} == {"AB2": "no_curated_label", "AB3": "too_short"}


def test_fetch_genbank_parsing_batching_and_no_identifier_leak(monkeypatch):
    urls = []

    class Resp(io.BytesIO):
        def __enter__(self):
            return self

        def __exit__(self, *a):
            return False

    def fake(url, timeout=0):
        urls.append(url)
        ids = url.split("id=")[1].split("&")[0].split("%2C")
        return Resp("".join(f">{i}.1 Lassa virus\nACGT\nACGT\n" for i in ids).encode())

    monkeypatch.setattr(urllib.request, "urlopen", fake)
    out = refs.fetch_genbank([f"AB{i}" for i in range(5)], batch=2)
    assert len(urls) == 3 and len(out) == 5 and out["AB0.1"] == "ACGTACGT"
    assert all("email=" not in u for u in urls)                       # nothing identifying unless the user passes it
    refs.fetch_genbank(["AB9"], email="user@example.org")
    assert "email=user%40example.org" in urls[-1]


def test_nextflow_wiring_lint():
    r = subprocess.run([sys.executable, str(ROOT / "tools" / "nf_lint.py"), str(ROOT)], capture_output=True, text=True)
    assert r.returncode == 0, r.stdout[-2000:]
