import subprocess
import sys
from pathlib import Path

import pytest

from genosuv import assays, crosswalk, genomes, gpc, metadata, pathogen, samplesheet, seqio, stats
from genosuv.cli import main
from genosuv.demo import make_demo


@pytest.fixture(scope="module")
def demo(tmp_path_factory):
    d = tmp_path_factory.mktemp("demo")
    make_demo(d, n=30, seed=3)
    return d


def test_samplesheet_cycle_mismatch_detected_and_repaired(demo):
    ss = samplesheet.SampleSheet.read(demo / "SampleSheet.csv")
    ri = samplesheet.read_run_info(demo / "RunInfo.xml")
    codes = {i.code for i in samplesheet.validate(ss, ri)}
    assert "CYCLE_MISMATCH" in codes and "READS_MISMATCH" in codes
    fixed = samplesheet.repair(ss, ri)
    assert fixed.settings("BCLConvert_Settings")["OverrideCycles"] == "Y145;I10;I10;Y145"
    codes2 = {i.code for i in samplesheet.validate(fixed, ri) if i.level == "ERROR"}
    assert not codes2
    # roundtrip stays parseable
    again = samplesheet.SampleSheet.parse(fixed.to_text())
    assert len(again.table("BCLConvert_Data")) == len(ss.table("BCLConvert_Data"))


def test_duplicate_index_and_id_flagged():
    txt = "[BCLConvert_Settings]\nOverrideCycles,Y10\n[BCLConvert_Data]\nSample_ID,Index,Index2\na,AAAAAAAAAA,CCCCCCCCCC\nb,AAAAAAAAAA,CCCCCCCCCC\na,GGGGGGGGGG,TTTTTTTTTT\n"
    codes = {i.code for i in samplesheet.validate(samplesheet.SampleSheet.parse(txt))}
    assert {"DUP_INDEX", "DUP_SAMPLE_ID"} <= codes


def test_metadata_xlsx_roundtrip_and_dates(demo):
    recs, warns = metadata.load(demo / "metadata.xlsx")
    assert len(recs) == 30
    r = recs[0]
    assert r["onset_date"].startswith("2024")
    assert r["result"] in ("POSITIVE", "NEGATIVE")
    assert all(x["ct_gpc"] == "" for x in recs if x["result"] == "NEGATIVE")
    assert metadata.qc(recs) == [] or all("problems" in q for q in metadata.qc(recs))


def test_crosswalk_rules():
    meta = [{"key": "057", "lab_id": "X/22/057"}, {"key": "866", "lab_id": "X/22/866"},
            {"key": "7304", "lab_id": "X/25/7304"}, {"key": "8250", "lab_id": "X/25/8250"},
            {"key": "8250", "lab_id": "X/24/8250"}]
    cw = crosswalk.build(["57", "866", "7304", "8250", "123"], meta)
    by = {r["sample_id"]: r for r in cw["rows"]}
    assert by["57"]["match"] == "canonical" and by["57"]["lab_id"] == "X/22/057"
    assert by["866"]["match"] == "exact"
    assert by["8250"]["match"] == "ambiguous"
    assert cw["unmatched_sheet"] == ["123"]


def test_consensus_qc_and_lineage(demo):
    g = seqio.read_fasta(demo / "consensus.fasta")
    qc = genomes.consensus_qc(g)
    assert {r["status"] for r in qc} <= {"PASS", "PARTIAL", "FAIL"}
    lin = genomes.lineage_screen(g, seqio.read_fasta(demo / "refs.fasta"))
    assert all(r["lineage"] in ("II", "III") for r in lin)   # demo samples drawn from II/III only


def test_assay_mismatch_scoring():
    oligo = "ACGTACGTACGTACGTACGT"
    target = "TTTT" + oligo + "TTTT"
    r = assays.score_oligo("F", oligo, target)
    assert r["mismatches"] == 0 and r["start"] == 5
    mm3 = target[:4] + oligo[:-1] + "A" + "TTTT"          # 3' terminal mismatch (last base T->A)
    r2 = assays.score_oligo("F", oligo, mm3.replace("ACGTACGTACGTACGTACGA", "ACGTACGTACGTACGTACGA"))
    assert r2["mismatches"] == 1 and "*" in r2["positions"] and r2["weighted"] == assays.THREE_PRIME_WEIGHT
    internal = oligo[:3] + "A" + oligo[4:]
    r3 = assays.score_oligo("F", oligo, "TTTT" + internal + "TTTT")
    assert r3["mismatches"] == 1 and "*" not in r3["positions"]
    # reverse primer maps on opposite strand
    r4 = assays.score_oligo("R", seqio.revcomp(oligo), target)
    assert r4["mismatches"] == 0
    # IUPAC degenerate base accepted
    r5 = assays.score_oligo("F", "ACGTRCGT", "TTACGTACGTTT")
    assert r5["mismatches"] == 0
    # Ns are unknown, not mismatches
    r6 = assays.score_oligo("F", oligo, "TTTT" + oligo[:5] + "N" + oligo[6:] + "TTTT")
    assert r6["mismatches"] == 0


def test_assays_on_demo(demo):
    g = seqio.read_fasta(demo / "consensus.fasta")
    rows = assays.evaluate(g, assays.load_assays(demo / "assays.tsv"))
    summ = assays.assay_summary(rows)
    assert summ and all(s["risk"] in ("NONE", "LOW-MODERATE", "HIGH", "UNCALLABLE", "UNCERTAIN",
                                      "SITE_NOT_LOCATED") for s in summ)
    # an oligo that could not be fully called must never be summarised as a clean assay
    for s_ in summ:
        if s_["uncertain"] or s_["uncallable"] or s_["site_not_located"]:
            assert s_["risk"] != "NONE"
    # lineage-II-derived oligos: some lineage-III (12% divergent) genomes should have mismatches
    assert any(s["mismatches"] > 0 for s in summ)


def test_cluster_union_find():
    aln = {"a": "ACGTACGTAC", "b": "ACGTACGTAT", "c": "TTTTTTTTTT", "d": "TTTTTTTTTA"}
    pairs = genomes.distance_matrix(aln)
    lab = genomes.cluster(list(aln), pairs, 1)
    assert lab["a"] == lab["b"] and lab["c"] == lab["d"] and lab["a"] != lab["c"]


def test_gpc_extraction_and_mutations(demo):
    ref = (demo / "ref_gpc.faa").read_text().strip()
    g = seqio.read_fasta(demo / "consensus.fasta")
    s = next(v for k, v in g.items() if k.endswith("|S"))
    r = gpc.extract_gpc(s, ref)
    assert r and len(r["protein"]) > 400
    muts = gpc.mutations("MKAVNKS", "MKAVQKS")
    assert muts == [{"pos": 5, "ref": "N", "alt": "Q", "type": "sub"}]
    assert gpc.glycosites("MNASNPT") == ({2}, set())         # NAS yes, NPT no
    # an unknown residue in the sequon is uncertain, never a confident site or a lost one
    assert gpc.glycosites("MNXSNPT") == (set(), {2})
    ind = gpc.mutations("MKAVLLKS", "MKAVKS")                 # deletion handled by alignment
    assert any(m["type"] == "del" for m in ind)


def test_stats_known_values():
    assert stats.fisher_exact(1, 9, 11, 3)["p"] < 0.01
    mw = stats.mann_whitney([1, 2, 3, 4, 5], [6, 7, 8, 9, 10])
    assert mw["p"] < 0.02
    sp = stats.spearman(list(range(20)), list(range(20)))
    assert sp["rho"] == pytest.approx(1.0) and sp["p"] < 0.01


def test_pathogen_rule_with_ntc(tmp_path):
    def rep(path, unclassified, root, taxon_reads):
        lines = [f"0\t{unclassified}\t{unclassified}\tU\t0\tunclassified",
                 f"0\t{root}\t0\tR\t1\troot",
                 f"0\t{taxon_reads}\t{taxon_reads}\tS\t11\t  Yellow fever virus"]
        path.write_text("\n".join(lines) + "\n")
        return pathogen.parse_kraken_report(path)
    s1 = rep(tmp_path / "s1.txt", 900000, 100000, 500)
    ntc = rep(tmp_path / "ntc.txt", 900000, 100000, 20)       # contaminant-level in the NTC
    s2 = rep(tmp_path / "s2.txt", 900000, 100000, 30)
    rows = pathogen.call({"s1": s1, "ntc": ntc, "s2": s2}, ["Yellow fever virus"], ntc_ids=["ntc"])
    det = {r["sample"]: r["detected"] for r in rows}
    assert det == {"s1": 1, "s2": 0}


def test_cli_end_to_end(demo, tmp_path):
    prep = tmp_path / "prep"
    main(["prepare", "--run-dir", str(demo), "--samplesheet", str(demo / "SampleSheet.csv"),
          "--metadata", str(demo / "metadata.xlsx"), "--outdir", str(prep)])
    assert (prep / "SampleSheet.fixed.csv").exists() and (prep / "prepare_report.html").exists()
    cw = metadata.read_tsv(prep / "crosswalk.tsv")
    assert any(r["match"] == "none" for r in cw)             # the injected '9999'
    main(["consensus-qc", str(demo / "consensus.fasta"), "--out", str(tmp_path / "cqc.tsv")])
    main(["lineage", str(demo / "consensus.fasta"), "--refs", str(demo / "refs.fasta"), "--out", str(tmp_path / "lin.tsv")])
    main(["assays", str(demo / "consensus.fasta"), "--assays", str(demo / "assays.tsv"), "--outdir", str(tmp_path / "as")])
    main(["gpc", str(demo / "consensus.fasta"), "--ref-protein", str(demo / "ref_gpc.faa"), "--outdir", str(tmp_path / "gpc")])
    main(["summarize", "--metadata", str(prep / "metadata.clean.tsv"), "--crosswalk", str(prep / "crosswalk.tsv"),
          "--consensus-qc", str(tmp_path / "cqc.tsv"), "--lineage", str(tmp_path / "lin.tsv"),
          "--assay-summary", str(tmp_path / "as" / "assay_summary.tsv"), "--run-id", "DEMO",
          "--out", str(tmp_path / "table.tsv")])
    rows = metadata.read_tsv(tmp_path / "table.tsv")
    assert len(rows) >= 30
    main(["surveillance", str(tmp_path / "table.tsv"), "--outdir", str(tmp_path / "surv")])
    main(["report", str(tmp_path / "table.tsv"), "--out", str(tmp_path / "report.html"), "--run-id", "DEMO"])
    main(["export", str(tmp_path / "table.tsv"), "--outdir", str(tmp_path / "exp"), "--salt", "a-long-private-test-salt-0123"])
    pub = (tmp_path / "exp" / "public_release_metadata.csv").read_text()
    assert "SYN/DEMO" not in pub and "onset" not in pub       # no identifiers/dates leak
    assert "<svg" in (tmp_path / "report.html").read_text()


def test_a_cycle_mismatch_the_repair_fixes_is_reported_as_repaired_not_as_an_error(demo, tmp_path):
    prep = tmp_path / "prep"
    main(["prepare", "--run-dir", str(demo), "--samplesheet", str(demo / "SampleSheet.csv"), "--metadata", str(demo / "metadata.xlsx"), "--outdir", str(prep)])
    lines = (prep / "samplesheet_issues.txt").read_text(encoding="utf-8").splitlines()
    assert any(l.startswith("[REPAIRED] CYCLE_MISMATCH") and "SampleSheet.fixed.csv" in l for l in lines)
    assert any(l.startswith("[REPAIRED] READS_MISMATCH") for l in lines)
    assert not any(l.startswith("[ERROR] CYCLE_MISMATCH") or l.startswith("[ERROR] READS_MISMATCH") for l in lines)
    # the original is untouched, and the repaired copy is clean
    assert "151" in (demo / "SampleSheet.csv").read_text() or "145" in (demo / "SampleSheet.csv").read_text()
    fixed = samplesheet.SampleSheet.parse((prep / "SampleSheet.fixed.csv").read_text(encoding="utf-8"))
    assert not [i for i in samplesheet.validate(fixed, samplesheet.read_run_info(demo / "RunInfo.xml")) if i.level == "ERROR"]
    # --strict no longer fails a run whose only findings were repaired
    assert main(["prepare", "--run-dir", str(demo), "--samplesheet", str(demo / "SampleSheet.csv"), "--metadata", str(demo / "metadata.xlsx"),
                 "--outdir", str(tmp_path / "prep2"), "--strict"]) == 0
