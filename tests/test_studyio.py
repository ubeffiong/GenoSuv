"""Starting a study from a ready alignment or tree, and the example cohorts."""
import json
import random
from pathlib import Path

import pytest

from genosuv import cohorts, pathogens, studyio


@pytest.fixture(autouse=True)
def _covid():
    prev = pathogens._ACTIVE["id"]
    pathogens.set_active("sars-cov-2")
    yield
    pathogens._ACTIVE["id"] = prev


def _aln(path: Path, names, width=60, seed=1, header=lambda n: n):
    rng = random.Random(seed)
    base = "".join(rng.choice("ACGT") for _ in range(width))
    with open(path, "w") as f:
        for i, n in enumerate(names):
            s = list(base)
            s[i % width] = "A" if s[i % width] != "A" else "C"
            f.write(f">{header(n)}\n{''.join(s)}\n")


def test_an_alignment_is_renamed_unaligned_into_genomes_and_given_metadata(tmp_path):
    d = tmp_path / "in"
    d.mkdir()
    _aln(d / "alignment.fasta", ["s1 some description", "s2", "s3", "s4"])
    out = tmp_path / "out"
    res = studyio.import_study(out, alignment_dir=d)
    assert res["samples"] == 4
    aln = (out / "alignments" / "G.aln.fasta").read_text()
    assert ">s1|G\n" in aln and ">s4|G\n" in aln and "some description" not in aln
    assert (out / "consensus" / "s2.consensus.fasta").read_text().startswith(">s2|G\n")
    assert "-" not in (out / "consensus" / "s2.consensus.fasta").read_text()
    meta = (out / "prepare" / "metadata.clean.tsv").read_text()
    assert "s1" in meta and (out / "prepare" / "crosswalk.tsv").exists()
    assert (out / "consensus_qc.placeholder.tsv").read_text().startswith("genome\tsegment")


def test_unequal_lengths_are_refused_with_the_counts(tmp_path):
    d = tmp_path / "in"
    d.mkdir()
    (d / "x.fasta").write_text(">a\nACGTACGT\n>b\nACGTAC\n>c\nACGTACGT\n")
    with pytest.raises(studyio.StudyInputError, match="different lengths"):
        studyio.import_study(tmp_path / "o", alignment_dir=d)


def test_repeated_names_and_odd_characters_are_refused(tmp_path):
    d = tmp_path / "in"
    d.mkdir()
    (d / "x.fasta").write_text(">a one\nACGT\n>a two\nACGT\n")
    with pytest.raises(studyio.StudyInputError, match="used by two sequences"):
        studyio.import_study(tmp_path / "o", alignment_dir=d)
    (d / "x.fasta").write_text(">a\nACGT\n>b\nAC9T\n")
    with pytest.raises(studyio.StudyInputError, match="not nucleotides"):
        studyio.import_study(tmp_path / "o2", alignment_dir=d)


def test_a_segment_pathogen_needs_the_file_named_for_its_segment(tmp_path):
    pathogens.set_active("lassa")
    d = tmp_path / "in"
    d.mkdir()
    _aln(d / "mystery.fasta", ["a", "b", "c"])
    with pytest.raises(studyio.StudyInputError, match="which segment"):
        studyio.import_study(tmp_path / "o", alignment_dir=d)
    (d / "mystery.fasta").rename(d / "L.aln.fasta")
    _aln(d / "S.aln.fasta", ["a", "b", "c"], seed=2)
    res = studyio.import_study(tmp_path / "o2", alignment_dir=d)
    assert {r["segment"] for r in res["rows"] if r["kind"] == "alignment"} == {"S", "L"}
    assert (tmp_path / "o2" / "consensus" / "a.consensus.fasta").read_text().count(">") == 2


def test_a_tree_is_checked_renamed_and_keeps_its_branch_lengths(tmp_path):
    d = tmp_path / "t"
    d.mkdir()
    (d / "x.nwk").write_text("((s1:0.1,s2:0.2)0.95:0.05,(s3:0.1,'s4 x':0.3):0.02,s5:0.4);")
    res = studyio.import_study(tmp_path / "o", tree_dir=d)
    t = (tmp_path / "o" / "trees" / "G.treefile").read_text()
    assert "s1|G:0.1" in t and "s4|G:0.3" in t and "0.95:0.05" in t
    assert res["samples"] == 5


def test_a_tree_that_is_not_a_tree_or_has_too_few_tips_is_refused(tmp_path):
    d = tmp_path / "t"
    d.mkdir()
    for text, why in (("(a,b", "not a Newick"), ("(a,b);", "at least 3 tips"), ("(a,(b,b),c);", "appears twice")):
        (d / "x.nwk").write_text(text)
        with pytest.raises(studyio.StudyInputError, match=why):
            studyio.import_study(tmp_path / "o", tree_dir=d)


def test_a_tree_and_an_alignment_must_describe_the_same_sequences(tmp_path):
    a, t = tmp_path / "a", tmp_path / "t"
    a.mkdir(), t.mkdir()
    _aln(a / "x.aln.fasta", ["s1", "s2", "s3"])
    (t / "x.nwk").write_text("((s1:1,s2:1):1,s9:1,s3:1);")
    with pytest.raises(studyio.StudyInputError, match="no sequence in the G alignment"):
        studyio.import_study(tmp_path / "o", alignment_dir=a, tree_dir=t)
    (t / "x.nwk").write_text("((s1:1,s2:1):1,s3:1,s3b:0);".replace("s3b", "s2x"))
    with pytest.raises(studyio.StudyInputError):
        studyio.import_study(tmp_path / "o2", alignment_dir=a, tree_dir=t)


def test_metadata_in_any_layout_is_matched_to_the_names(tmp_path):
    d = tmp_path / "in"
    d.mkdir()
    _aln(d / "x.aln.fasta", ["s1", "s2", "s3"])
    m = tmp_path / "m.tsv"
    m.write_text("Sample ID\tCollection Date\tState\ns1\t2021-02-01\tOsun\ns2\t2021-03-01\tLagos\n")
    res = studyio.import_study(tmp_path / "o", alignment_dir=d, metadata=m)
    meta = (tmp_path / "o" / "prepare" / "metadata.clean.tsv").read_text()
    assert "2021-02-01" in meta and "Osun" in meta
    assert "s3" in res["unmatched_sequenced"] or any("s3" in str(x) for x in res["unmatched_sequenced"])


# ---------------------------------------------------------------- cohorts
def _fake_ncbi(n=60):
    uids = [str(1000 + i) for i in range(n)]

    def get(url, timeout=0):
        if "esearch" in url:
            return json.dumps({"esearchresult": {"idlist": uids}})
        if "esummary" in url:
            res = {"uids": []}
            for u in uids:
                if u in url:
                    i = int(u) - 1000
                    res["uids"].append(u)
                    res[u] = {"accessionversion": f"MZ{100000 + i}.1", "slen": 29800,
                              "subtype": "country|collection_date|strain", "subname": f"{'Nigeria: Osun' if i % 7 else 'Ghana'}|2020-{1 + i % 12:02d}-{1 + i % 28:02d}|isolate {i}"}
            return json.dumps({"result": res})
        return ">x\n" + "ACGT" * 7450 + "\n"
    return get


def test_a_cohort_is_an_even_spread_of_dated_records_with_provenance(tmp_path):
    r = cohorts.fetch("sars-cov-2-nigeria", tmp_path, n=10, get=_fake_ncbi(), pause=lambda: None)
    assert r["n"] == 10 and len(list((tmp_path / "genomes").glob("*.fasta"))) == 10
    meta = (tmp_path / "metadata.tsv").read_text().splitlines()
    assert meta[0] == "sample_id\tcollection_date\tcountry\tstate\tstrain" and len(meta) == 11
    assert all("Ghana" not in m for m in meta)                                     # records from another country are dropped
    info = json.loads((tmp_path / "cohort.json").read_text())
    assert info["cohort"] == "sars-cov-2-nigeria" and len(info["accessions"]) == 10 and "GenBank" in info["source"]
    dates = [m.split("\t")[1] for m in meta[1:]]
    assert dates == sorted(dates) and dates[0] <= "2020-02" and dates[-1] >= "2020-11"


def test_an_unknown_cohort_or_an_empty_result_is_an_error(tmp_path):
    with pytest.raises(ValueError, match="unknown cohort"):
        cohorts.fetch("nope", tmp_path)
    with pytest.raises(ValueError, match="usable record"):
        cohorts.fetch("sars-cov-2-nigeria", tmp_path, get=lambda u, timeout=0: json.dumps({"esearchresult": {"idlist": []}}), pause=lambda: None)


def test_the_spread_keeps_the_earliest_and_latest_and_never_repeats():
    rows = [{"acc": f"A{i}", "date": f"2020-{1 + i // 4:02d}-{1 + i % 4:02d}"} for i in range(40)]
    pick = cohorts.pick_spread(rows, 8)
    assert pick[0] == rows[0] and pick[-1] == rows[-1] and len({p["acc"] for p in pick}) == len(pick) == 8
    assert cohorts.pick_spread(rows, 100) == sorted(rows, key=lambda r: (r["date"], r["acc"]))


def test_the_cohort_metadata_is_read_back_with_dates_and_places(tmp_path):
    from genosuv import metadata
    cohorts.fetch("sars-cov-2-nigeria", tmp_path, n=8, get=_fake_ncbi(), pause=lambda: None)
    recs, _, info = metadata.load_flexible(tmp_path / "metadata.tsv")
    assert info["mapping"].get("collection_date") == "collection_date" and info["mapping"].get("state") == "state"
    assert all(r["collection_date"] for r in recs) and all(r["state"] == "Osun" for r in recs)


def test_a_month_precision_date_is_used_as_the_15th_and_flagged_a_bare_year_is_not_guessed():
    from genosuv import metadata
    notes = []
    assert str(metadata.parse_date("2020-04", notes, "collection_date")) == "2020-04-15" and "month precision" in notes[0]
    assert metadata.parse_date("2020", [], "collection_date") is None
    assert metadata.parse_date("2020-13", [], "collection_date") is None


def test_common_header_spellings_are_recognised():
    from genosuv import metadata
    m = metadata._map_columns(["Sample ID", "collection_date", "Date Collected", "Province"])
    assert m["Sample ID"] == "lab_id" and m["collection_date"] == "collection_date" and m["Province"] == "state"


def test_the_cohort_pathogen_has_a_profile():
    for c in cohorts.describe():
        pathogens.load(c["pathogen"])
