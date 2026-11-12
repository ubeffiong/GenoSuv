import gzip
import json
import random
from pathlib import Path

import pytest

from genosuv import inputs as I, metadata

DATA = Path(__file__).parent / "data"
RND = random.Random(5)


def fq(path: Path, n=20, length=50, name="r", gz=None, q="I"):
    recs = "".join(f"@{name}{i}\n{''.join(RND.choice('ACGT') for _ in range(length))}\n+\n{q * length}\n" for i in range(n))
    gz = path.name.endswith(".gz") if gz is None else gz
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(gzip.compress(recs.encode()) if gz else recs.encode())
    return path


def fa(path: Path, recs: dict):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("".join(f">{h}\n{s}\n" for h, s in recs.items()))
    return path


def seq(n):
    return "".join(RND.choice("ACGT") for _ in range(n))


def by_id(man):
    return {s["id"]: s for s in man["samples"]}


def test_common_fastq_naming_styles_pairs_lanes_and_single_end(tmp_path):
    d = tmp_path / "reads"
    for lane in ("L001", "L002"):                                                    # Illumina, two lanes
        for m in (1, 2):
            fq(d / f"A_S1_{lane}_R{m}_001.fastq.gz")
    for m in (1, 2):
        fq(d / f"B_R{m}.fastq.gz")                                                   # plain R1/R2
        fq(d / f"C_{m}.fastq.gz")                                                    # SRA style
        fq(d / f"D.R{m}.fq", gz=False)                                               # dot style, uncompressed
    fq(d / "E.fastq.gz")                                                             # single-end
    fq(d / "F_R1.fastq.gz")                                                          # R1 without a mate
    fq(d / "G_S3_L001_I1_001.fastq.gz"); fq(d / "Undetermined_S0_L001_R1_001.fastq.gz")      # not samples
    man = I.detect_input(d)
    s = by_id(man)
    assert man["kind"] == "fastq" and man["layout"] == "mixed"
    assert set(s) == {"A", "B", "C", "D", "E", "F"}
    assert s["A"]["paired"] and len(s["A"]["r1"]) == 2 and len(s["A"]["r2"]) == 2 and s["A"]["lanes"] == 2          # lanes grouped, in lane order
    assert s["A"]["r1"][0].endswith("L001_R1_001.fastq.gz") and s["A"]["r1"][1].endswith("L002_R1_001.fastq.gz")
    assert s["B"]["paired"] and s["C"]["paired"] and s["D"]["paired"] and not s["D"]["gz"]
    assert not s["E"]["paired"] and not s["F"]["paired"] and not s["F"]["r2"]
    assert any("F: found R1 but no mate" in w for w in man["warnings"])
    assert sorted(man["ignored"]) == ["G_S3_L001_I1_001.fastq.gz", "Undetermined_S0_L001_R1_001.fastq.gz"]
    assert s["A"]["peek"]["r1"]["len_mean"] == 50 and s["A"]["peek"]["r1"]["phred"] == "Phred+33"


def test_numeric_mates_need_the_other_mate(tmp_path):
    d = tmp_path / "x"
    fq(d / "plate_1.fastq.gz")                                                       # looks like a mate but has no _2: one single-end sample
    man = I.detect_input(d)
    assert [s["id"] for s in man["samples"]] == ["plate_1"] and not man["samples"][0]["paired"]


def test_unsafe_and_duplicate_names_are_fixed_and_recorded(tmp_path):
    d = tmp_path / "x"
    for m in (1, 2):
        fq(d / f"patient 7 (ATBU#22)_R{m}.fastq.gz")
        fq(d / f"sub" / f"patient 7 (ATBU#22)_R{m}.fastq.gz")                       # the same name in another folder
    man = I.detect_input(d)
    ids = sorted(s["id"] for s in man["samples"])
    assert ids == ["patient_7_ATBU_22", "patient_7_ATBU_22_2"] or len(set(ids)) == 2
    assert all(__import__("re").fullmatch(r"[A-Za-z0-9_.-]+", i) for i in ids)
    assert man["id_changes"] and any("both called" in w for w in man["warnings"])
    assert I.sanitise_id("  a b/c ") == "a_b_c" and I.sanitise_id("!!!") == "sample"


def test_bad_files_are_described_not_crashed_on(tmp_path):
    d = tmp_path / "x"
    (d).mkdir()
    (d / "fa_R1.fastq.gz").write_bytes(gzip.compress(b">seq\nACGT\n"))                # FASTA content in a .fastq name
    (d / "fa_R2.fastq.gz").write_bytes(gzip.compress(b">seq\nACGT\n"))
    (d / "empty_R1.fastq.gz").write_bytes(gzip.compress(b"")); (d / "empty_R2.fastq.gz").write_bytes(gzip.compress(b""))
    (d / "broken_R1.fastq.gz").write_bytes(b"not gzip at all"); (d / "broken_R2.fastq.gz").write_bytes(b"not gzip at all")
    fq(d / "p64_R1.fastq.gz", q="h"); fq(d / "p64_R2.fastq.gz", q="h")                # quality chars all >= 'h'
    (d / "mismatch_R1.fastq.gz").write_bytes(gzip.compress(b"@a1\nACGT\n+\nIIII\n"))
    (d / "mismatch_R2.fastq.gz").write_bytes(gzip.compress(b"@zzz1\nACGT\n+\nIIII\n"))
    man = I.detect_input(d)
    w = " | ".join(man["warnings"])
    assert "not a valid FASTQ record" in w and "no reads (empty file)" in w and "cannot read" in w
    assert "different names" in w                                                      # R1/R2 not in the same order
    assert len(man["samples"]) == 5                                                    # everything is listed; the problems are warnings


def test_interleaved_hint(tmp_path):
    d = tmp_path / "x"
    d.mkdir()
    (d / "il.fastq").write_text("@r1/1\nACGT\n+\nIIII\n@r1/2\nACGT\n+\nIIII\n@r2/1\nACGT\n+\nIIII\n@r2/2\nACGT\n+\nIIII\n")
    assert any("interleaved" in w for w in I.detect_input(d)["warnings"])


def test_detect_bcl_mixed_unknown_and_missing(tmp_path):
    run = tmp_path / "run"
    (run / "Data" / "Intensities" / "BaseCalls").mkdir(parents=True)
    (run / "RunInfo.xml").write_text("<RunInfo/>")
    (run / "Lassa_SampleSheet.csv").write_text("x")
    assert I.detect_input(run)["kind"] == "bcl" and I.detect_input(run)["sheets"]
    m = tmp_path / "mix"
    fq(m / "a_R1.fastq.gz"); fq(m / "a_R2.fastq.gz"); fa(m / "g.fasta", {"g": seq(3400)})
    d = I.detect_input(m)
    assert d["kind"] == "mixed" and d["n_fastq"] == 2 and d["n_fasta"] == 1
    assert I.detect_input(m, kind="fasta")["kind"] == "fasta" and I.detect_input(m, kind="fastq")["kind"] == "fastq"
    empty = tmp_path / "e"
    empty.mkdir()
    (empty / "notes.txt").write_text("hi")
    assert I.detect_input(empty)["kind"] == "unknown"
    with pytest.raises(ValueError, match="does not exist"):
        I.detect_input(tmp_path / "nope")
    single = fq(tmp_path / "solo.fastq.gz")                                            # a single file is accepted too
    assert [s["id"] for s in I.detect_input(single)["samples"]] == ["solo"]


def test_fasta_segments_and_samples(tmp_path):
    d = tmp_path / "g"
    s_, l_ = seq(3400), seq(7300)
    fa(d / "LF-01.fasta", {"LF-01 segment S": s_, "LF-01 segment L": l_})            # one file = one sample, two segments (header tokens)
    fa(d / "LF-02.fa", {"x": seq(3300), "y": seq(7200)})                              # segments told apart by length only
    fa(d / "many.fasta", {"A|S": seq(3400), "A|L": seq(7300), "B|S": seq(3500), "C_L": seq(7100)})   # a multi-FASTA with several samples
    fa(d / "odd.fasta", {"other virus": seq(1500)})                                    # neither segment
    fa(d / "dup.fasta", {"D_S": seq(3000), "D S": seq(3500)})                         # two S records: the longest wins
    man = I.detect_input(d)
    s = by_id(man)
    assert man["kind"] == "fasta" and {"LF-01", "LF-02", "A", "B", "C", "D"} <= set(s)
    assert [r["segment"] for r in s["LF-01"]["records"]] == ["S", "L"] and [r["segment"] for r in s["LF-02"]["records"]] == ["S", "L"]
    assert {r["segment"] for r in s["A"]["records"]} == {"S", "L"} and [r["segment"] for r in s["B"]["records"]] == ["S"]
    assert "odd" not in s and any("neither an S nor an L" in w for w in man["warnings"])
    assert [r["length"] for r in s["D"]["records"]] == [3500] and any("only the longest" in w for w in man["warnings"])
    pub = I.public(man)
    assert "seq" not in json.dumps(pub)                                                # sequences are not copied into saved manifests


def test_staging_reads_links_merges_and_never_touches_originals(tmp_path):
    d = tmp_path / "src"
    for lane in ("L001", "L002"):
        for m in (1, 2):
            fq(d / f"A_S1_{lane}_R{m}_001.fastq.gz", name=f"{lane}m{m}_")
    for m in (1, 2):
        fq(d / f"B_R{m}.fastq.gz")
    fq(d / "E.fastq")
    man = I.detect_input(d, peek=False)
    before = {p.name: p.read_bytes() for p in d.iterdir()}
    st = I.stage_reads(man, tmp_path / "out", log=lambda *_: None)
    out = tmp_path / "out" / "reads"
    names = sorted(p.name for p in out.iterdir())
    assert names == ["A_R1.fastq.gz", "A_R2.fastq.gz", "B_R1.fastq.gz", "B_R2.fastq.gz", "E_R1.fastq"]
    r = gzip.open(out / "A_R1.fastq.gz", "rt").read()
    assert r.count("@L001m1_") == 20 and r.count("@L002m1_") == 20 and r.index("@L001m1_") < r.index("@L002m1_")     # lanes merged in order, valid gzip
    assert st["methods"].get("merged") == 2 and sum(v for k, v in st["methods"].items() if k != "merged") == 3
    assert {p.name: p.read_bytes() for p in d.iterdir()} == before                  # the user's files are untouched
    assert (out / "B_R1.fastq.gz").read_bytes() == (d / "B_R1.fastq.gz").read_bytes()
    # a copy-only mode works and a mix of gz and plain lanes is refused clearly
    I.stage_reads(man, tmp_path / "out2", link="copy", log=lambda *_: None)
    assert (tmp_path / "out2" / "reads" / "B_R1.fastq.gz").read_bytes() == (d / "B_R1.fastq.gz").read_bytes()
    bad = {"samples": [{"id": "X", "r1": [str(d / "B_R1.fastq.gz"), str(d / "E.fastq")], "r2": []}]}
    with pytest.raises(ValueError, match="mix gzipped and plain"):
        I.stage_reads(bad, tmp_path / "out3")


def test_staging_genomes(tmp_path):
    d = tmp_path / "g"
    fa(d / "LF-01.fasta", {"LF-01 S": seq(3400), "LF-01 L": seq(7300)})
    man = I.detect_input(d)
    I.stage_genomes(man, tmp_path / "out")
    text = (tmp_path / "out" / "consensus" / "LF-01.consensus.fasta").read_text()
    heads = [l for l in text.splitlines() if l.startswith(">")]
    assert heads == [">LF-01|S", ">LF-01|L"] and all(len(l) <= 70 for l in text.splitlines() if not l.startswith(">"))


def test_metadata_any_format_any_columns_or_none(tmp_path):
    csvp = tmp_path / "m.csv"
    csvp.write_text("Isolate;Patient age;State;PCR result;Date collected\nLF-01;34;bauchi;Positive;2022-03-04\nLF-02;7;taraba;Negative;05/03/2022\n")
    g = metadata.guess_mapping(["Isolate", "Patient age", "State", "PCR result", "Date collected"])
    assert g["mapping"]["State"] == "state" and g["mapping"]["PCR result"] == "result" and g["mapping"]["Patient age"] == "age"
    assert g["mapping"]["Date collected"] == "collection_date" and g["mapping"]["Isolate"] == "lab_id"
    recs, warns, info = metadata.load_flexible(csvp)                                   # semicolon-delimited, guessed mapping
    assert [r["result"] for r in recs] == ["POSITIVE", "NEGATIVE"] and recs[0]["age"] == 34.0 and recs[0]["state"] == "Bauchi"
    # the user can correct the guess
    other = tmp_path / "o.tsv"
    other.write_text("Name\tNote\nLF-01\tx\nLF-02\ty\n")
    with pytest.raises(ValueError, match="which column holds the sample id"):
        metadata.load_flexible(other)
    recs, warns, info = metadata.load_flexible(other, {"Name": "lab_id"})
    assert [r["lab_id"] for r in recs] == ["LF-01", "LF-02"] and any("no result" in w for w in warns) and recs[0]["result"] == "UNKNOWN"
    assert "Note" in info["unmapped"]
    recs, _, info = metadata.load_flexible(csvp, {"State": ""})                         # '' = ignore this column
    assert "state" not in recs[0] or recs[0]["state"] == ""
    xl, _, _ = metadata.load_flexible(DATA / "metadata.xlsx")                           # the old xlsx path still works through the flexible loader
    assert len(xl) > 5
    assert metadata.load(DATA / "metadata.xlsx")[0][0]["lab_id"] == xl[0]["lab_id"]    # strict loader unchanged


def test_prepare_writes_the_same_files_as_the_bcl_path(tmp_path):
    d = tmp_path / "reads"
    for sid in ("LF-01", "LF-02", "LF-03"):
        for m in (1, 2):
            fq(d / f"{sid}_R{m}.fastq.gz")
    man = I.detect_input(d)
    csvp = tmp_path / "m.csv"
    csvp.write_text("sample,result,state\nLF-01,positive,Bauchi\nLF-02,negative,Taraba\nLF-09,positive,Gombe\n")
    out = tmp_path / "out"
    r = I.prepare(man, out, csvp)
    prep = out / "prepare"
    for f in ("metadata.clean.tsv", "metadata_qc.tsv", "crosswalk.tsv", "sample_id_map.tsv", "input_manifest.json", "prepare_report.html"):
        assert (prep / f).exists(), f
    assert r["samples"] == 3 and r["unmatched_sequenced"] == ["LF-03"] and r["unmatched_metadata"] == ["LF-09"]
    assert [row["match"] for row in metadata.read_tsv(prep / "crosswalk.tsv") if row["sample_id"] == "LF-01"] == ["exact"]
    # no metadata at all: a minimal record per sample, everything matches, no noisy consistency report
    r2 = I.prepare(man, tmp_path / "out2")
    recs = metadata.read_tsv(tmp_path / "out2" / "prepare" / "metadata.clean.tsv")
    assert sorted(x["lab_id"] for x in recs) == ["LF-01", "LF-02", "LF-03"] and {x["result"] for x in recs} == {"UNKNOWN"}
    assert r2["unmatched_sequenced"] == [] and not (tmp_path / "out2" / "prepare" / "metadata_qc.tsv").exists()
    assert "FASTQ input: 3 sample(s)" in (prep / "prepare_report.html").read_text()
