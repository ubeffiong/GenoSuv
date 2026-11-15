"""De novo assembly step: who gets assembled, the assembler command lines, placing contigs on the panel, and (where the tools are
installed, e.g. in WSL/Linux with the genosuv-denovo environment) a real SPAdes / MEGAHIT run on simulated divergent reads."""
import random
import shutil
import subprocess
from pathlib import Path

import pytest

from genosuv import denovo, pathogens
from genosuv.readsim import simulate_sample
from genosuv.seqio import read_fasta, revcomp, write_fasta

DATA = Path(__file__).parent / "data"
REFS = DATA / "refs.fasta"


def mutate(seq: str, rate: float, rnd: random.Random) -> str:
    out = list(seq)
    for i in range(len(out)):
        if rnd.random() < rate:
            out[i] = rnd.choice([b for b in "ACGT" if b != out[i]])
    return "".join(out)


# ---------------------------------------------------------------- who needs it
def test_decide_divergent_complete_and_never():
    full = {"A|S": "ACGT" * 850, "A|L": "ACGT" * 1800}                   # 3400 / 7200 called bases
    d = denovo.decide("A", full, {"total_reads": 1000, "mapped_reads": 900}, "divergent")
    assert d["decision"] == "no" and "complete enough" in d["reasons"]
    poor = {"B|S": "ACGT" * 850, "B|L": "N" * 7200}                      # the L segment is all N
    d = denovo.decide("B", poor, {"total_reads": 1000, "mapped_reads": 900}, "divergent")
    assert d["decision"] == "yes" and "L 0%" in d["reasons"] and "S 100%" not in d["reasons"]
    d = denovo.decide("C", full, {"total_reads": 1000, "mapped_reads": 50}, "divergent", min_mapped=0.2)
    assert d["decision"] == "yes" and "5% of reads mapped" in d["reasons"]
    assert denovo.decide("D", poor, None, "never")["decision"] == "no"
    assert denovo.decide("E", full, None, "all")["decision"] == "yes"
    assert denovo.decide("F", poor, None, "all", has_reads=False)["decision"] == "no"     # nothing to assemble
    assert denovo.decide("G", {}, None, "divergent")["decision"] == "yes"                 # no genome at all
    with pytest.raises(ValueError):
        denovo.decide("H", full, None, "sometimes")


# ---------------------------------------------------------------- command lines
def test_assembler_commands_are_argument_lists():
    c = denovo.assembler_command("spades", "r1.fq", "r2.fq", "out", 4, 8, rnaviral=True)
    assert c[:2] == ["spades.py", "--rnaviral"] and c[c.index("-1") + 1] == "r1.fq" and c[c.index("-2") + 1] == "r2.fq" and "-s" not in c
    c = denovo.assembler_command("spades", "r1.fq", None, "out", rnaviral=False)
    assert "--rnaviral" not in c and c[c.index("-s") + 1] == "r1.fq" and "-2" not in c
    c = denovo.assembler_command("megahit", "r1.fq", "r2.fq", "out", 2)
    assert c[0] == "megahit" and c[c.index("-o") + 1] == "out" and c[c.index("-t") + 1] == "2"
    assert denovo.assembler_command("megahit", "r1.fq", None, "out")[-2:] == ["-r", "r1.fq"]
    with pytest.raises(ValueError):
        denovo.assembler_command("velvet", "r1", "r2", "o")


class FakeRun:
    """Stands in for subprocess.run: SPAdes fails, MEGAHIT writes a contig."""
    def __init__(self, spades_ok=False, contig="ACGT" * 200):
        self.calls, self.spades_ok, self.contig = [], spades_ok, contig

    def __call__(self, cmd, **kw):
        self.calls.append(cmd)
        out = Path(cmd[cmd.index("-o") + 1]) if "-o" in cmd else None
        if cmd[0] == "spades.py" and "--help" in cmd:
            return subprocess.CompletedProcess(cmd, 0, "usage: --rnaviral ...", "")
        if cmd[0] == "spades.py":
            if not self.spades_ok:
                return subprocess.CompletedProcess(cmd, 1, "", "SPAdes crashed")
            out.mkdir(parents=True)
            (out / "contigs.fasta").write_text(">NODE_1\n" + self.contig + "\n")
        elif cmd[0] == "megahit":
            out.mkdir(parents=True)
            (out / "final.contigs.fa").write_text(">k141_1\n" + self.contig + "\n>k141_2\nACGT\n")
        return subprocess.CompletedProcess(cmd, 0, "", "")


def test_spades_failure_falls_back_to_megahit_and_short_contigs_are_dropped(tmp_path, monkeypatch):
    monkeypatch.setattr(denovo.shutil, "which", lambda x: "/usr/bin/" + x)
    run = FakeRun(spades_ok=False)
    res = denovo.assemble("r1.fq", "r2.fq", tmp_path, "spades", min_contig=500, runner=run, log=lambda *_: None)
    assert res["assembler"] == "megahit" and list(res["contigs"]) == ["k141_1"] and "spades failed" in res["fallback_reason"]
    assert any(c[0] == "megahit" for c in run.calls)
    res = denovo.assemble("r1.fq", "r2.fq", tmp_path, "spades", runner=FakeRun(spades_ok=True), log=lambda *_: None)
    assert res["assembler"] == "spades --rnaviral" and res["fallback_reason"] == ""


def test_the_assembler_works_on_local_disk_not_in_the_run_folder_and_contigs_are_copied_back(tmp_path, monkeypatch):
    """SPAdes hung (uninterruptible, unkillable) writing its many small files to a Windows drive mounted in WSL: it must never work inside the run folder."""
    monkeypatch.setattr(denovo.shutil, "which", lambda x: "/usr/bin/" + x)
    run = FakeRun(spades_ok=True)
    work = tmp_path / "run" / "work"
    res = denovo.assemble("r1.fq", "r2.fq", work, "spades", runner=run, log=lambda *_: None)
    outs = [Path(c[c.index("-o") + 1]) for c in run.calls if "-o" in c]
    assert outs and all(work not in o.parents for o in outs), outs
    assert all(not o.exists() for o in outs)                                   # the scratch folder is removed afterwards
    assert res["contigs"] and (work / "spades" / "contigs.fasta").is_file()    # only the contigs come back to the run folder


def test_no_assembler_installed_is_a_reason_not_a_crash(tmp_path, monkeypatch):
    monkeypatch.setattr(denovo.shutil, "which", lambda x: None)
    res = denovo.assemble("r1.fq", "r2.fq", tmp_path, "spades", runner=FakeRun(), log=lambda *_: None)
    assert res["contigs"] == {} and "not installed" in res["fallback_reason"]


# ---------------------------------------------------------------- placing contigs on the panel
def paf(q, qlen, strand, t, tlen, ts, te, ident=0.95):
    n = te - ts
    return {"q": q, "qlen": qlen, "qs": 0, "qe": qlen, "strand": strand, "t": t, "tlen": tlen, "ts": ts, "te": te, "match": int(n * ident), "alnlen": n}


def test_annotate_statuses_orientation_and_unplaced():
    refs = read_fasta(REFS)
    prof = pathogens.active()
    s_len, l_len = 3400, 7200
    s_contig = "ACGT" * 850
    contigs = {"c_s": s_contig, "c_l": "ACGT" * 700, "c_l2": "ACGT" * 100, "junk": "ACGT" * 300}      # L is only 39% covered
    hits = [paf("c_s", 3400, "-", "REF_III|III|S", s_len, 0, 3400), paf("c_l", 2800, "+", "REF_IV|IV|L", l_len, 0, 2800, 0.9),
            paf("c_l2", 400, "+", "REF_IV|IV|L", l_len, 3000, 3400)]
    rows, fasta = denovo.annotate("X", contigs, refs, hits, "spades", min_cover=0.5, prof=prof, refbased={"S": 0.2, "L": 0.0})
    by = {r["segment"]: r for r in rows}
    assert by["S"]["status"] == "complete" and by["S"]["nearest_reference"] == "REF_III|III|S" and by["S"]["reference_coverage"] == 1.0
    assert fasta["X|S"] == revcomp(s_contig)                                   # a minus-strand contig is written in reference orientation
    assert by["L"]["status"] == "fragment" and "X|L" not in fasta               # below min_cover: reported, not written as a genome
    assert by["L"]["contigs_in_segment"] == 2 and "fragmented" in by["L"]["note"] and by["L"]["unplaced_contigs"] == 1
    assert by["L"]["refbased_completeness"] == 0.0
    rows, fasta = denovo.annotate("Y", {}, refs, [], "megahit", prof=prof)
    assert {r["status"] for r in rows} == {"not_assembled"} and fasta == {}
    rows, fasta = denovo.annotate("Z", {"c": "A" * 3400}, refs, [paf("c", 3400, "+", "REF_II|II|S", s_len, 0, 2000)], "spades", min_cover=0.5, prof=prof)
    assert {r["segment"]: r["status"] for r in rows}["S"] == "partial" and "Z|S" in fasta


def test_run_sample_decision_only_when_not_needed_and_merge(tmp_path, monkeypatch):
    monkeypatch.setattr(denovo.shutil, "which", lambda x: "/usr/bin/" + x)
    r1 = tmp_path / "r1.fq"
    r1.write_text("@a\nACGT\n+\nIIII\n")
    good = tmp_path / "good.fa"
    good.write_text(">G|S\n" + "ACGT" * 850 + "\n>G|L\n" + "ACGT" * 1800 + "\n")
    fl = tmp_path / "fl.txt"
    fl.write_text("1000 + 0 in total (QC-passed reads + QC-failed reads)\n900 + 0 mapped (90.00% : N/A)\n")
    out = tmp_path / "o"
    res = denovo.run_sample("G", str(r1), None, str(good), str(fl), str(REFS), out, runner=FakeRun(), log=lambda *_: None)
    assert res["decision"]["decision"] == "no" and not (out / "G.denovo_summary.tsv").exists()
    bad = tmp_path / "bad.fa"
    bad.write_text(">B|S\n" + "N" * 3400 + "\n")
    # the fake assembler's contig does not align to anything (the aligner is replaced): everything stays 'not_assembled'
    monkeypatch.setattr(denovo, "run_minimap2", lambda *a, **k: [])
    res = denovo.run_sample("B", str(r1), None, str(bad), str(fl), str(REFS), out, runner=FakeRun(), min_contig=100, log=lambda *_: None)
    assert res["decision"]["decision"] == "yes" and {r["status"] for r in res["rows"]} == {"not_assembled"}
    assert not (out / "B.assembly").exists()                                   # scratch removed
    m = denovo.merge(out, tmp_path / "merged")
    assert m == {"decisions": 2, "assembled": 1, "genomes": 0}
    assert (tmp_path / "merged" / "denovo_summary.tsv").exists() and (tmp_path / "merged" / "denovo_README.txt").exists()


def test_cli_select_prints_yes_or_no_and_writes_the_decision(tmp_path, capsys):
    from genosuv.cli import main
    r1 = tmp_path / "r1.fq"
    r1.write_text("@a\nACGT\n+\nIIII\n")
    bad = tmp_path / "bad.fa"
    bad.write_text(">B|S\n" + "N" * 3400 + "\n")
    assert main(["denovo-select", "--sample", "B", "--consensus", str(bad), "--reads", str(r1), "--outdir", str(tmp_path)]) == 0
    assert capsys.readouterr().out.strip() == "yes"
    assert denovo.read_tsv(tmp_path / "B.denovo_decision.tsv")[0]["decision"] == "yes"
    main(["denovo-select", "--sample", "B", "--consensus", str(bad), "--reads", str(r1), "--when", "never", "--outdir", str(tmp_path)])
    assert capsys.readouterr().out.strip() == "no"
    empty = tmp_path / "empty.fq"
    empty.write_text("")
    main(["denovo-select", "--sample", "B", "--consensus", str(bad), "--reads", str(empty), "--outdir", str(tmp_path)])
    assert capsys.readouterr().out.strip() == "no"                                  # no reads: nothing to assemble


# ---------------------------------------------------------------- the real tools
HAVE = all(shutil.which(t) for t in ("spades.py", "megahit", "minimap2"))


def simulate_divergent(tmp: Path, rate: float, depth: float = 120.0):
    rnd = random.Random(7)
    refs = read_fasta(REFS)
    truth = {"S": mutate(refs["REF_III|III|S"], rate, rnd), "L": mutate(refs["REF_III|III|L"], rate, rnd)}
    r1, r2 = tmp / "d_R1.fastq.gz", tmp / "d_R2.fastq.gz"
    simulate_sample({"S": truth["S"], "L": truth["L"]}, depth, r1, r2, random.Random(3), duplicate_rate=0.0)
    cons = tmp / "d.consensus.fasta"
    cons.write_text(">D|S\n" + "N" * 3000 + "ACGT" * 100 + "\n>D|L\n" + "N" * 7200 + "\n")           # what the mapping route managed: little
    fl = tmp / "d.flagstat"
    fl.write_text("10000 + 0 in total (QC-passed reads + QC-failed reads)\n1500 + 0 mapped (15.00% : N/A)\n")
    return r1, r2, cons, fl, truth


@pytest.mark.skipif(not HAVE, reason="needs spades.py, megahit and minimap2 on PATH (the genosuv-denovo environment)")
@pytest.mark.parametrize("assembler", ["spades", "megahit"])
def test_real_assemblers_recover_a_divergent_sample(tmp_path, assembler):
    r1, r2, cons, fl, truth = simulate_divergent(tmp_path, 0.08)
    res = denovo.run_sample("D", str(r1), str(r2), str(cons), str(fl), str(REFS), tmp_path / "out", assembler=assembler, min_contig=300,
                            threads=2, mem_gb=4, log=lambda *_: None)
    assert res["decision"]["decision"] == "yes"
    by = {r["segment"]: r for r in res["rows"]}
    assert by["S"]["status"] in ("complete", "partial") and by["L"]["status"] in ("complete", "partial"), by
    assert by["S"]["nearest_reference"] == "REF_III|III|S" and by["L"]["nearest_reference"] == "REF_III|III|L"
    # the assembled genome really is the simulated one (not just "something that aligned"): most 21-mers of the truth are in it
    def kmers(x):
        return {x[i:i + 21] for i in range(len(x) - 20)}
    for seg in ("S", "L"):
        g = res["fasta"][f"D|{seg}"]
        share = len(kmers(truth[seg]) & kmers(g)) / len(kmers(truth[seg]))
        assert share > 0.85, (seg, share)
        assert abs(len(g) - len(truth[seg])) < 0.1 * len(truth[seg])


def test_a_hung_assembler_is_stopped_and_reported_not_waited_for():
    import sys
    import time
    from genosuv import denovo
    t = time.time()
    r = denovo.run_with_timeout([sys.executable, "-c", "import time; time.sleep(60)"], 1)
    assert r.returncode == 124 and "TIMED OUT" in r.stderr and time.time() - t < 20
    ok = denovo.run_with_timeout([sys.executable, "-c", "print('hi')"], 30)
    assert ok.returncode == 0 and "hi" in ok.stdout


def test_the_reads_are_copied_to_local_disk_once_and_cleaned_up_after(tmp_path, monkeypatch):
    """SPAdes re-reads its input for hours; on a Windows drive seen from WSL one lost request then stalls it for good. One copy up front, removed afterwards."""
    import tempfile
    r1, r2 = tmp_path / "a_R1.fq", tmp_path / "a_R2.fq"
    r1.write_text("@a\nACGT\n+\nIIII\n")
    r2.write_text("@a\nACGT\n+\nIIII\n")
    monkeypatch.setattr(denovo.shutil, "which", lambda x: None)               # no assembler installed: the copy still happens first, then the reason is reported
    before = {p.name for p in Path(tempfile.gettempdir()).glob("gs_in_*")}
    lines = []
    res = denovo.assemble(str(r1), str(r2), tmp_path / "w", "spades", log=lines.append)           # the default runner is the real one
    assert any("copied to local disk" in l for l in lines) and "not installed" in res["fallback_reason"]
    assert {p.name for p in Path(tempfile.gettempdir()).glob("gs_in_*")} == before                # the copies are gone
    monkeypatch.setattr(denovo, "COPY_LIMIT_BYTES", 5)                                            # reads too big to copy safely are used where they are
    lines.clear()
    denovo.assemble(str(r1), str(r2), tmp_path / "w2", "spades", log=lines.append)
    assert not any("copied to local disk" in l for l in lines)
