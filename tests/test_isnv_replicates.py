"""Replicate-aware iSNV filtering: a minor allele must be seen again in a repeat library of the same specimen (G18)."""
from argparse import Namespace
import csv
import pytest
from genosuv import cli_extra, isnv, wizard
from genosuv.dashboard import evolution


def row(sample, pos, alt, af, status="PASS", reason=""):
    return {"sample": sample, "chrom": "S", "pos": pos, "ref": "A", "alt": alt, "depth": 1000, "alt_reads": int(af * 1000), "alt_freq": af, "status": status, "reason": reason}


def test_confirmed_calls_stay_and_unconfirmed_ones_are_filtered():
    by = {"A1": [row("A1", 10, "G", 0.12), row("A1", 20, "T", 0.05), row("A1", 30, "C", 0.30)],
          "A2": [row("A2", 10, "G", 0.15), row("A2", 20, "T", 0.04, "FILTERED", "low_frequency"), row("A2", 30, "C", 0.60)]}
    summ = isnv.apply_replicates(by, {"A1": "p1", "A2": "p1"})
    st = {(r["sample"], r["pos"]): (r["status"], r["reason"], r.get("replicate_support")) for rows in by.values() for r in rows}
    assert st[("A1", 10)] == ("PASS", "", "2/2") and st[("A2", 10)] == ("PASS", "", "2/2")
    assert st[("A1", 20)] == ("FILTERED", "not_replicated", "1/2")         # only this library passed it
    assert st[("A1", 30)][1] == "not_replicated"                           # present, but 0.30 vs 0.60 is not the same frequency
    assert st[("A2", 30)][1] == "not_replicated"
    assert st[("A2", 20)] == ("FILTERED", "low_frequency", "")             # an earlier filter's reason is kept
    g = summ[0]
    assert (g["libraries"], g["confirmed"], g["not_replicated"]) == (2, 2, 3)


def test_samples_without_a_group_and_single_member_groups_are_untouched():
    by = {"S1": [row("S1", 5, "G", 0.1)], "S2": [row("S2", 5, "G", 0.1)], "S3": [row("S3", 7, "T", 0.2)]}
    summ = isnv.apply_replicates(by, {"S3": "solo"})
    assert all(r["status"] == "PASS" and "replicate_support" not in r for rows in by.values() for r in rows)
    assert summ[0]["libraries"] == 1 and "not a replicate group" in summ[0]["note"]


def test_three_libraries_and_min_replicates():
    by = {k: [row(k, 10, "G", f)] for k, f in (("a", 0.10), ("b", 0.12), ("c", 0.50))}
    isnv.apply_replicates(by, {"a": "g", "b": "g", "c": "g"}, min_replicates=3)
    assert by["a"][0]["reason"] == "not_replicated"                        # only 2 of 3 agree, 3 are required
    by = {k: [row(k, 10, "G", f)] for k, f in (("a", 0.10), ("b", 0.12), ("c", 0.50))}
    isnv.apply_replicates(by, {"a": "g", "b": "g", "c": "g"}, min_replicates=2)
    assert by["a"][0]["status"] == "PASS" and by["b"][0]["status"] == "PASS" and by["c"][0]["reason"] == "not_replicated"


def test_a_min_replicates_of_one_still_needs_a_confirmation():
    by = {"a": [row("a", 10, "G", 0.1)], "b": []}
    isnv.apply_replicates(by, {"a": "g", "b": "g"}, min_replicates=1)
    assert by["a"][0]["reason"] == "not_replicated"


def test_notes_are_left_alone():
    by = {"a": [{"sample": "a", "chrom": "", "pos": 0, "ref": "", "alt": "", "depth": 0, "alt_reads": 0, "alt_freq": "", "status": "NOTE", "reason": "x"}], "b": []}
    isnv.apply_replicates(by, {"a": "g", "b": "g"})
    assert by["a"][0]["status"] == "NOTE"


def test_the_replicate_table_is_validated(tmp_path):
    ok = tmp_path / "r.tsv"
    ok.write_text("sample\tgroup\nA1\tp1\nA2\tp1\n", encoding="utf-8")
    assert isnv.read_replicates(ok) == {"A1": "p1", "A2": "p1"}
    bad = tmp_path / "bad.tsv"
    bad.write_text("id\tpatient\nA1\tp1\n", encoding="utf-8")
    with pytest.raises(ValueError, match="needs the columns"):
        isnv.read_replicates(bad)
    csvf = tmp_path / "r.csv"
    csvf.write_text("Sample,Group\nA1,p1\n", encoding="utf-8")
    assert isnv.read_replicates(csvf) == {"A1": "p1"}


VCF = """##fileformat=VCFv4.2
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{s}
S\t10\t.\tA\tG\t50\t.\t.\tGT:AD:ADF:ADR\t0:{ref},{alt}:{rf},{af}:{rr},{ar}
"""


def _vcf(path, name, alt):
    ref = 1000 - alt
    path.write_text(VCF.format(s=name, ref=ref, alt=alt, rf=ref // 2, af=alt // 2, rr=ref - ref // 2, ar=alt - alt // 2), encoding="utf-8")


def test_the_command_writes_the_summary_and_the_cascade_shows_the_reason(tmp_path):
    _vcf(tmp_path / "A1.vcf", "A1", 120)
    _vcf(tmp_path / "A2.vcf", "A2", 140)
    _vcf(tmp_path / "B1.vcf", "B1", 100)                                    # B1 has no repeat: stays
    (tmp_path / "rep.tsv").write_text("sample\tgroup\nA1\tp\nA2\tp\n", encoding="utf-8")
    out = tmp_path / "out"
    cli_extra.cmd_isnv(Namespace(vcf=[str(tmp_path / f"{n}.vcf") for n in ("A1", "A2", "B1")], primer_bed=None, outdir=str(out), table=None, min_depth=100, min_af=0.03,
                                 min_alt=5, replicates=str(tmp_path / "rep.tsv"), min_replicates=2, replicate_tolerance=0.10))
    rows = list(csv.DictReader(open(out / "isnv_calls.tsv", encoding="utf-8"), delimiter="\t"))
    assert {r["sample"] for r in rows} == {"A1", "A2", "B1"} and all(r["status"] == "PASS" for r in rows)
    rep = list(csv.DictReader(open(out / "isnv_replicates.tsv", encoding="utf-8"), delimiter="\t"))
    assert rep[0]["confirmed"] == "2" and rep[0]["not_replicated"] == "0"
    # now a repeat that disagrees
    _vcf(tmp_path / "A2.vcf", "A2", 400)
    cli_extra.cmd_isnv(Namespace(vcf=[str(tmp_path / f"{n}.vcf") for n in ("A1", "A2")], primer_bed=None, outdir=str(out), table=None, min_depth=100, min_af=0.03,
                                 min_alt=5, replicates=str(tmp_path / "rep.tsv"), min_replicates=2, replicate_tolerance=0.10))
    rows = list(csv.DictReader(open(out / "isnv_calls.tsv", encoding="utf-8"), delimiter="\t"))
    assert {r["reason"] for r in rows if r["sample"] == "A1"} == {"not_replicated"}
    assert "not_replicated" in evolution.CASCADE and "not_replicated" in evolution.CASCADE_TEXT


def test_it_is_a_page_setting_and_a_workflow_parameter():
    assert wizard.PARAM_BY_ID["isnv_replicates"]["target"] == "nf" and wizard.PARAM_BY_ID["isnv_replicate_tolerance"]["default"] == 0.10
    from pathlib import Path
    root = Path(__file__).resolve().parent.parent
    assert "isnv_replicates" in (root / "workflows" / "nextflow.config").read_text(encoding="utf-8")
    assert "--replicates" in (root / "workflows" / "modules" / "extras.nf").read_text(encoding="utf-8")
    assert "isnv_replicates" in (root / "workflows" / "main.nf").read_text(encoding="utf-8")


def test_no_minority_alleles_still_writes_the_calls_table(tmp_path):
    """Real deep SARS-CoV-2 runs gave zero iSNVs; isnv_calls.tsv was then not written and HAPLOTYPE_LINK, which reads it by name, failed."""
    (tmp_path / "Z1.vcf").write_text("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tZ1\n", encoding="utf-8")
    out = tmp_path / "out"
    cli_extra.cmd_isnv(Namespace(vcf=[str(tmp_path / "Z1.vcf")], primer_bed=None, outdir=str(out), table=None, min_depth=100, min_af=0.03,
                                 min_alt=5, replicates=None, min_replicates=2, replicate_tolerance=0.10))
    text = (out / "isnv_calls.tsv").read_text(encoding="utf-8")
    assert text.strip().split("\t") == list(isnv.CALL_COLUMNS)
    from genosuv import haplotype
    assert haplotype.load_sites(out / "isnv_calls.tsv") == []
