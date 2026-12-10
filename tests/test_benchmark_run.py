"""The benchmark harness plans and collects; it runs nothing. Tests use synthetic folders only."""
import json

import pytest

from genosuv import benchmark_run as B, pathogens


def _w(p, text):
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(text, encoding="utf-8")
    return p


def test_shipped_datasets_are_valid_and_never_invent_accessions():
    ds = B.datasets()
    assert {d["class"] for d in ds.values()} == set(B.CLASSES)
    for d in ds.values():
        assert d["pathogen"] in pathogens.ids()
        assert d["accessions"] == [] and d["to_fill"] and d["accession_query"], d["id"]
        assert not any(p.get("command_verified") for p in d["reference_pipelines"]), "no command has been verified"


def test_a_bad_dataset_lists_every_problem():
    with pytest.raises(B.BenchmarkError) as ex:
        B.validate_dataset({"id": "x", "pathogen": "lassa", "class": "bogus", "accessions": [], "reference_pipelines": [{"name": "a"}]})
    msg = str(ex.value)
    assert "class must be" in msg and "to_fill" in msg and "no command and no 'manual'" in msg and "is_ours" in msg


def test_plan_writes_scripts_that_refuse_to_run_without_their_inputs(tmp_path):
    d = B.load_dataset("sars2-illumina-amplicon")
    got = B.plan(d, tmp_path / "p", {"fastq_dir": "/data/reads"})
    assert set(got["scripts"]) == {"run_genosuv.sh", "run_viralrecon.sh"} and set(got["manual"]) == {"insaflu", "viralflow"}
    gs = (tmp_path / "p" / "run_genosuv.sh").read_text(encoding="utf-8")
    assert 'FASTQ_DIR="${FASTQ_DIR:-/data/reads}"' in gs and ': "${GENOSUV_OUT:?set GENOSUV_OUT' in gs and 'PATHOGEN="${PATHOGEN:-sars-cov-2}"' in gs
    assert "{" not in gs.replace("${", "").replace("}", "") and "\r" not in gs and "NO - check" in gs
    md = (tmp_path / "p" / "plan.md").read_text(encoding="utf-8")
    assert "Do not proceed until you have filled and verified" in md and "UNVERIFIED" in md and "not accuracy" in md
    tm = json.loads((tmp_path / "p" / "manifest.template.json").read_text(encoding="utf-8"))
    assert set(tm["references"]) == {"viralrecon", "insaflu", "viralflow"}


def _manifest(tmp_path, **over):
    _w(tmp_path / "o.fa", ">s1\nACGTACGT\n>s2\nACGTACGA\n")
    _w(tmp_path / "t.fa", ">s1\nACGTACGT\n>s2\nACGTACGT\n")
    _w(tmp_path / "o.vcf", "##f\n#CHROM\tPOS\tID\tREF\tALT\n1\t5\t.\tA\tG\n")
    _w(tmp_path / "t.vcf", "##f\n#CHROM\tPOS\tID\tREF\tALT\n1\t5\t.\tA\tG\n1\t7\t.\tG\tT\n")
    _w(tmp_path / "o_lin.tsv", "sample\tlineage\ns1\tB.1\ns2\tB.2\n")
    _w(tmp_path / "t_lin.tsv", "name\tclade\ns1\tB.1\ns2\tB.1\n")
    m = {"dataset": "sars2-illumina-amplicon",
         "ours": {"consensus": "o.fa", "vcf": "o.vcf", "lineage": "o_lin.tsv", "seconds": 100},
         "references": {"viralrecon": {"consensus": "t.fa", "vcf": "t.vcf", "lineage": "t_lin.tsv", "id_col": "name", "label_col": "clade", "seconds": 300}}}
    m.update(over)
    return _w(tmp_path / "manifest.json", json.dumps(m))


def test_collect_writes_the_comparison_with_every_disagreement(tmp_path):
    got = B.collect(_manifest(tmp_path), tmp_path / "res")
    assert got["references"] == ["viralrecon"]
    tsv = (tmp_path / "res" / "21_benchmark" / "pipeline_comparison.tsv").read_text(encoding="utf-8").splitlines()
    assert tsv[0].split("\t") == ["sample", "metric", "ours", "theirs", "value", "note"]
    metrics = {l.split("\t")[1]: l.split("\t") for l in tsv[1:]}
    assert "disagreement_mismatch" in metrics and "discordant_variant_only_theirs" in metrics and "lineage_disagreement" in metrics
    assert metrics["lineage_agreement"][4] == "0.5" and metrics["runtime_seconds"][4] == "3"
    j = json.loads((tmp_path / "res" / "21_benchmark" / "pipeline_comparison.json").read_text(encoding="utf-8"))
    assert j["neither_is_truth"] and j["comparisons"]["viralrecon"]["variants"]["only_theirs"] == 1


def test_two_references_are_kept_apart_by_a_sample_prefix(tmp_path):
    m = json.loads(_manifest(tmp_path).read_text(encoding="utf-8"))
    m["references"]["insaflu"] = {"consensus": "t.fa"}
    _w(tmp_path / "manifest.json", json.dumps(m))
    B.collect(tmp_path / "manifest.json", tmp_path / "res")
    text = (tmp_path / "res" / "21_benchmark" / "pipeline_comparison.tsv").read_text(encoding="utf-8")
    assert "viralrecon / s2" in text and "insaflu / s2" in text


def test_manifest_errors_are_all_reported_clearly(tmp_path):
    p = _manifest(tmp_path, ours={"consensus": "missing.fa", "seconds": -3, "bogus": 1},
                  references={"viralrecon": {}, "nope": {"vcf": "t.vcf"}})
    with pytest.raises(B.BenchmarkError) as ex:
        B.read_manifest(p)
    m = str(ex.value)
    for frag in ("ours.consensus: file not found", "ours.seconds: must be a positive number", "ours: unknown key 'bogus'",
                 "references.viralrecon: nothing to compare", "references.nope: not a reference pipeline"):
        assert frag in m, frag
    (tmp_path / "bad.json").write_text("{", encoding="utf-8")
    with pytest.raises(B.BenchmarkError, match="cannot read as JSON"):
        B.read_manifest(tmp_path / "bad.json")
    with pytest.raises(B.BenchmarkError, match="'ours'.*required"):
        B.read_manifest(_w(tmp_path / "m2.json", json.dumps({"dataset": "sars2-illumina-amplicon", "references": {"viralrecon": {"seconds": 5}}})))


def test_missing_lineage_column_is_a_clear_error(tmp_path):
    m = json.loads(_manifest(tmp_path).read_text(encoding="utf-8"))
    m["references"]["viralrecon"]["label_col"] = "nope"
    _w(tmp_path / "manifest.json", json.dumps(m))
    with pytest.raises(B.BenchmarkError, match="no column nope"):
        B.collect(tmp_path / "manifest.json", tmp_path / "res")


def test_cli_registered_and_collects(tmp_path, capsys):
    from genosuv import cli
    import argparse
    ap = argparse.ArgumentParser()
    from genosuv import cli_benchmark
    cli_benchmark.register(ap.add_subparsers())
    a = ap.parse_args(["benchmark-plan", "--collect", str(_manifest(tmp_path)), "--results-dir", str(tmp_path / "r")])
    assert a.f(a) == 0 and (tmp_path / "r" / "21_benchmark" / "pipeline_comparison.tsv").exists()
    a = ap.parse_args(["benchmark-plan", "--collect", str(tmp_path / "none.json"), "--results-dir", str(tmp_path / "r")])
    assert a.f(a) == 2
    assert cli.main(["benchmark-plan", "--list"]) == 0           # registered in the real CLI
    assert "sars2-illumina-amplicon" in capsys.readouterr().out
