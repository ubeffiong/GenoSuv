"""IUPAC consensus caller: synthetic data only."""
import json
import re
from pathlib import Path

import pytest

from genosuv import consensus_iupac as C

ROOT = Path(__file__).resolve().parent.parent


def mp(chrom, pos, ref, bases):
    return f"{chrom}\t{pos}\t{ref}\t{len(bases)}\t{bases}\t{'I' * len(bases)}"


def call(lines, **kw):
    counts, _ = C.parse_mpileup(lines)
    return C.call_consensus(counts, **kw)["consensus"]["c"]


@pytest.mark.parametrize("ref,minor,code", [("A", "G", "R"), ("C", "T", "Y"), ("C", "G", "S"), ("A", "T", "W"), ("G", "T", "K"), ("A", "C", "M")])
def test_two_base_codes(ref, minor, code):
    s = "." * 60 + minor * 40
    assert call([mp("c", 1, ref, s)]) == code


def test_three_base_codes():
    # 40 A, 30 C, 30 G -> V; reference is T so no kept base is the reference
    s = "A" * 40 + "C" * 30 + "G" * 30
    assert call([mp("c", 1, "T", s)]) == "V"
    assert call([mp("c", 1, "A", "." * 40 + "C" * 30 + "T" * 30)]) == "H"
    assert call([mp("c", 1, "C", "." * 40 + "G" * 30 + "T" * 30)]) == "B"
    assert call([mp("c", 1, "A", "." * 40 + "G" * 30 + "T" * 30)]) == "D"


def test_four_bases_is_n():
    assert call([mp("c", 1, "A", "." * 25 + "C" * 25 + "G" * 25 + "T" * 25)]) == "N"


def test_below_maf_keeps_major_and_above_changes():
    assert call([mp("c", 1, "A", "." * 85 + "G" * 15)]) == "A"       # 15% < default 0.2
    assert call([mp("c", 1, "A", "." * 75 + "G" * 25)]) == "R"
    assert call([mp("c", 1, "A", "." * 85 + "G" * 15)], min_maf=0.1) == "R"


def test_minor_depth_floor():
    # 25% minor but only 3 reads: below the default floor of 5
    assert call([mp("c", 1, "A", "." * 9 + "G" * 3)], min_depth=10) == "A"
    assert call([mp("c", 1, "A", "." * 9 + "G" * 3)], min_depth=10, min_minor_depth=3) == "R"


def test_low_depth_is_n_never_reference():
    out = call([mp("c", 1, "A", "." * 4), mp("c", 3, "C", ".")])
    assert out == "NNN"        # pos 1 low depth, pos 2 absent, pos 3 low depth


def test_unresolved_never_reference_base():
    # every unresolved site (low depth, no data, four-way mix, deletion+base) must not carry the reference base
    lines = [mp("c", 1, "A", "." * 3), mp("c", 3, "A", "." * 25 + "C" * 25 + "G" * 25 + "T" * 25), mp("c", 4, "A", "." * 50 + "*" * 50)]
    out = call(lines)
    assert out == "NNNN"


def test_deletions():
    assert call([mp("c", 1, "A", "*" * 50)]) == "-"
    assert call([mp("c", 1, "A", "." * 50 + "*" * 50)]) == "N"
    assert call([mp("c", 1, "A", "." * 95 + "*" * 5)]) == "A"       # 5% deletion ignored


def test_mpileup_syntax_consumed():
    # read start marker + mapq, end marker, and an insertion string must not be counted as bases
    s = "^].^]." + "." * 6 + "$" + ".+3ACG" + ",,,"
    counts, _ = C.parse_mpileup([mp("c", 1, "A", s)])
    assert counts["c"][1] == [12, 0, 0, 0, 0]
    counts, _ = C.parse_mpileup([mp("c", 1, "A", "..-2CT..")])
    assert counts["c"][1] == [4, 0, 0, 0, 0]
    counts, _ = C.parse_mpileup([mp("c", 1, "N", "...ACG")])
    assert counts["c"][1] == [1, 1, 1, 0, 0]    # '.' on an N reference is not counted


def test_case_and_strand():
    assert call([mp("c", 1, "a", "," * 30 + ".." * 15 + "g" * 20 + "G" * 20)]) == "R"


def test_vcf_ad():
    vcf = ["##fileformat=VCFv4.2", "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts",
           "c\t1\t.\tA\tG\t50\t.\t.\tGT:AD:DP\t0:60,40:100",
           "c\t2\t.\tC\t<*>\t.\t.\t.\tGT:AD\t0:50,0",
           "c\t3\t.\tA\tAT\t.\t.\t.\tAD\t60,40",
           "c\t4\t.\tA\tC,G\t.\t.\t.\tAD\t40,30,30",
           "c\t5\t.\tA\t.\t.\t.\t.\tGT\t0"]
    counts, notes = C.parse_vcf(vcf)
    res = C.call_consensus(counts)["consensus"]["c"]
    assert res[0] == "R" and res[1] == "C" and res[3] == "V"
    assert res[2] == "A"                       # indel allele not counted: major base only, 60 reads
    assert len(res) == 4                       # the record without AD adds no position
    assert notes["skipped_indel_alleles"] == 1 and notes["skipped_no_ad"] == 1


def test_gap_positions_and_length():
    counts, _ = C.parse_mpileup([mp("c", 2, "A", "." * 20), mp("c", 5, "C", "." * 20)])
    res = C.call_consensus(counts, lengths={"c": 7})
    assert res["consensus"]["c"] == "NANNCNN"
    assert res["summary"]["no_data_N"] == 5


def test_empty_and_bad_input():
    counts, notes = C.parse_mpileup(["", "# comment", "garbage line"])
    assert counts == {} and notes["bad_lines"] == 1
    assert C.call_consensus({})["consensus"] == {}
    with pytest.raises(ValueError):
        C.call_consensus({"c": {0: [10, 0, 0, 0, 0]}})
    for bad in ({"min_maf": 0}, {"min_maf": 0.6}, {"min_minor_depth": 0}, {"min_depth": 0}):
        with pytest.raises(ValueError):
            C.call_consensus({"c": {1: [10, 0, 0, 0, 0]}}, **bad)


def test_two_contigs_and_sites_table():
    counts, _ = C.parse_mpileup([mp("a", 1, "A", "." * 50 + "G" * 50), mp("b", 1, "C", "." * 100)])
    res = C.call_consensus(counts)
    assert res["consensus"] == {"a": "R", "b": "C"}
    assert res["sites"][0]["call"] == "R" and res["sites"][0]["G"] == 50


def test_iupac_codes_cover_bases():
    assert len(C.IUPAC) == 10
    assert C.CODE_TO_BASES["R"] == "AG" and C.CODE_TO_BASES["V"] == "ACG"


def test_simulation_planted_mixtures_and_false_positives():
    rec = C.validate_on_simulation(depths=(20, 200), vafs=(0.05, 0.5), n_sites=200)
    assert rec["status"] == "validated on simulation only"
    by = {(r["depth"], r["vaf"]): r for r in rec["results"]}
    assert by[(200, 0.5)]["sensitivity"] > 0.98
    assert by[(20, 0.5)]["sensitivity"] > 0.9
    assert by[(200, 0.05)]["sensitivity"] < 0.1           # below the default maf, not called by design
    assert by[(200, 0.0)]["false_positive_rate"] < 0.01
    assert "simulated" in rec["note"].lower() and json.dumps(rec)
    assert "validated on simulation only" in C.validation_markdown(rec)


def test_run_writes_files(tmp_path):
    src = tmp_path / "x.mpileup"
    src.write_text(mp("c", 1, "A", "." * 50 + "G" * 50) + "\n" + mp("c", 2, "C", "." * 3) + "\n")
    res = C.run(src, outdir=tmp_path / "o")
    assert (tmp_path / "o" / "consensus_iupac.fasta").read_text().splitlines() == [">c", "RN"]
    assert (tmp_path / "o" / "consensus_iupac.sites.tsv").read_text().count("\n") == 2
    assert json.loads((tmp_path / "o" / "consensus_iupac.summary.json").read_text())["status"] == C.STATUS
    assert res["summary"]["iupac"] == 1


def test_cli(tmp_path, capsys):
    from genosuv import cli
    src = tmp_path / "x.mpileup"
    src.write_text(mp("c", 1, "A", "." * 50 + "G" * 50) + "\n")
    assert cli.main(["consensus-iupac", str(src), "--outdir", str(tmp_path / "o")]) == 0
    assert "validated on simulation only" in capsys.readouterr().out
    assert cli.main(["consensus-iupac"]) == 2
    assert cli.main(["consensus-iupac", str(src), "--min-maf", "0.9"]) == 2


# ---------------------------------------------------------------- duplicate marking
def test_markdup_refused_for_amplicon():
    assert C.check_markdup(False, "primers.bed") is False
    assert C.check_markdup(True, None) is True
    assert C.check_markdup(True, "NO_FILE") is True
    with pytest.raises(ValueError, match="amplicon"):
        C.check_markdup(True, "primers.bed")
    assert C.check_markdup(True, "primers.bed", override=True) is True


def test_workflow_wiring():
    nf = (ROOT / "workflows/modules/processes.nf").read_text()
    assert "ToolArgs.markDuplicates(params)" in nf
    assert "samtools fixmate -m" in nf and "samtools markdup" in nf
    tools = (ROOT / "workflows/lib/ToolArgs.groovy").read_text()
    assert "static boolean markDuplicates" in tools and "mark_duplicates_amplicon_override" in tools
    cfg = (ROOT / "workflows/nextflow.config").read_text()
    assert re.search(r"mark_duplicates\s*=\s*false", cfg) and re.search(r"iupac_min_maf\s*=\s*0\.2", cfg)


def test_params_declared_default_off():
    from genosuv import wizard
    d = {p["id"]: p for p in wizard.PARAMS}
    assert d["mark_duplicates"]["default"] is False and d["mark_duplicates_amplicon_override"]["default"] is False
    assert d["iupac_min_maf"]["default"] == 0.2 and d["iupac_min_minor_depth"]["default"] == 5
