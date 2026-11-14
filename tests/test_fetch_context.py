"""Fetching a chosen isolate by accession, and public context genomes for a tree (NCBI/ENA stubbed; real calls are made by hand)."""
import gzip
import io
import json
from datetime import date
from pathlib import Path

import pytest

from genosuv import context, fetchacc, pathogens

NUC = "ACGT" * 7476                                  # 29904 bases


# ---------------------------------------------------------------- accessions
@pytest.mark.parametrize("acc,kind", [("MZ021680.1", "genome"), ("MZ021680", "genome"), ("NC_045512.2", "genome"), ("OQ052976.1", "genome"),
                                      ("SRR1234567", "run"), ("err1234567", "run"), ("DRR1229455", "run"),
                                      ("SRX123456", "group"), ("PRJNA916503", "group"), ("PRJEB48985", "group")])
def test_accessions_are_recognised(acc, kind):
    assert fetchacc.classify(acc) == kind


@pytest.mark.parametrize("bad", ["", "hello", "12345", "SRR", "MZ", "http://x.org/a", "MZ021680.1; rm -rf /"])
def test_anything_else_is_refused_with_a_hint(bad):
    with pytest.raises(fetchacc.FetchError, match="GenBank nucleotide accession"):
        fetchacc.classify(bad)


def _ncbi(summary, fasta=NUC):
    def get(url, timeout=0):
        if "esummary" in url:
            return json.dumps({"result": summary})
        if "efetch" in url and "nuccore" in url:
            return ">x desc\n" + fasta + "\n"
        raise AssertionError(url)
    return get


SUM = {"uids": ["1"], "1": {"accessionversion": "MZ021680.1", "organism": "Severe acute respiratory syndrome coronavirus 2", "taxid": 2697049,
                            "subtype": "country|collection_date|host|strain", "subname": "Nigeria: Osun State|2021-02-09|Homo sapiens|isolate A"}}


def test_a_genome_is_fetched_with_what_the_submitter_recorded(tmp_path):
    r = fetchacc.fetch(["MZ021680.1"], tmp_path, pathogen=pathogens.load("sars-cov-2"), get=_ncbi(SUM))
    assert r["kind"] == "fasta" and r["n"] == 1 and r["warnings"] == []
    assert (tmp_path / "genomes" / "MZ021680_1.fasta").read_text().startswith(">MZ021680_1\n")
    row = (tmp_path / "metadata.tsv").read_text().splitlines()
    assert row[0].startswith("sample_id\tcollection_date\tcountry\tstate") and "2021-02-09\tNigeria\tOsun State" in row[1]
    assert json.loads((tmp_path / "fetch.json").read_text())["items"][0]["accession"] == "MZ021680.1"


def test_a_record_of_another_organism_is_flagged_not_silently_accepted(tmp_path):
    r = fetchacc.fetch(["MZ021680.1"], tmp_path, pathogen=pathogens.load("lassa"), get=_ncbi(SUM))
    assert any("does not look like" in w for w in r["warnings"])


def test_an_unknown_accession_and_an_empty_sequence_are_errors(tmp_path):
    with pytest.raises(fetchacc.FetchError, match="no such record"):
        fetchacc.fetch(["MZ000000.1"], tmp_path, get=_ncbi({"uids": []}))
    with pytest.raises(fetchacc.FetchError, match="no sequence"):
        fetchacc.fetch(["MZ021680.1"], tmp_path, get=_ncbi(SUM, fasta=""))


def test_genomes_and_reads_cannot_be_mixed(tmp_path):
    with pytest.raises(fetchacc.FetchError, match="once for each"):
        fetchacc.fetch(["MZ021680.1", "SRR1234567"], tmp_path)


def _fastq(n):
    return "".join(f"@r{i}\nACGTACGTAC\n+\nIIIIIIIIII\n" for i in range(n)).encode()


class _Resp(io.BytesIO):
    def __enter__(self):
        return self

    def __exit__(self, *a):
        return False


def _opener(n=500):
    def op(url, timeout=0):
        return _Resp(gzip.compress(_fastq(n)))
    return op


def _ena(layout="PAIRED", urls=("ftp.sra.ebi.ac.uk/vol1/SRR123/SRR1234567/SRR1234567_1.fastq.gz", "ftp.sra.ebi.ac.uk/vol1/SRR123/SRR1234567/SRR1234567_2.fastq.gz"), platform="ILLUMINA"):
    def get(url, timeout=0):
        if "ena/portal" in url:
            return json.dumps([{"run_accession": "SRR1234567", "fastq_ftp": ";".join(urls), "library_layout": layout, "sample_accession": "SAMN1",
                                "read_count": "100000", "instrument_platform": platform}])
        return "<BioSampleSet/>"
    return get


def test_a_paired_run_is_downloaded_as_a_pair_and_limited_to_the_first_reads(tmp_path):
    r = fetchacc.fetch(["SRR1234567"], tmp_path, max_pairs=200, get=_ena(), opener=_opener(500))
    assert r["kind"] == "fastq" and r["n"] == 1
    for n in ("R1", "R2"):
        lines = gzip.open(tmp_path / "reads" / f"SRR1234567_{n}.fastq.gz", "rt").read().splitlines()
        assert len(lines) == 800                                          # 200 reads of 4 lines each: both files the same count
    assert any("first 200" in w for w in r["warnings"])


def test_a_single_end_run_gets_one_file(tmp_path):
    g = _ena("SINGLE", ("ftp.sra.ebi.ac.uk/vol1/SRR123/SRR1234567/SRR1234567.fastq.gz",))
    r = fetchacc.fetch(["SRR1234567"], tmp_path, get=g, opener=_opener(50))
    assert (tmp_path / "reads" / "SRR1234567_R1.fastq.gz").exists() and not (tmp_path / "reads" / "SRR1234567_R2.fastq.gz").exists()
    assert r["items"][0]["layout"] == "single-end"


def test_long_read_and_missing_runs_are_refused_with_the_reason(tmp_path):
    with pytest.raises(fetchacc.FetchError, match="long-read"):
        fetchacc.fetch(["SRR1234567"], tmp_path, get=_ena(platform="OXFORD_NANOPORE"), opener=_opener())
    with pytest.raises(fetchacc.FetchError, match="no FASTQ files"):
        fetchacc.fetch(["SRR1234567"], tmp_path, get=_ena(urls=()), opener=_opener())
    with pytest.raises(fetchacc.FetchError, match="no such run"):
        fetchacc.fetch(["SRR1234567"], tmp_path, get=lambda u, timeout=0: "[]", opener=_opener())


def test_unequal_pair_lengths_are_an_error_not_a_silent_mismatch(tmp_path):
    calls = {"n": 0}

    def op(url, timeout=0):
        calls["n"] += 1
        return _Resp(gzip.compress(_fastq(100 if calls["n"] == 1 else 60)))
    with pytest.raises(fetchacc.FetchError, match="different numbers of reads"):
        fetchacc.fetch(["SRR1234567"], tmp_path, get=_ena(), opener=op)


# ---------------------------------------------------------------- context
def _rows():
    out = []
    for i in range(40):
        out.append({"acc": f"MZ{100000 + i}.1", "segment": "G", "date": f"2021-{1 + i % 12:02d}-{1 + i % 27:02d}", "country": "Nigeria" if i % 2 else "Ghana",
                    "state": "", "strain": f"s{i}", "len": 29800 + i, "taxid": "2697049"})
    return out


def test_scoring_prefers_the_same_country_and_the_nearest_dates():
    focal = {"midpoint": date(2021, 3, 15), "countries": ["Nigeria"], "span_days": 30}
    ranked = context.score(_rows(), focal, {"G": 29903})
    assert ranked[0]["country"] == "Nigeria" and abs((context._date(ranked[0]["date"]) - focal["midpoint"]).days) < 120
    assert all(a["score"] >= b["score"] for a, b in zip(ranked, ranked[1:]))
    far = [r for r in ranked if r["country"] == "Ghana" and r["date"] > "2021-10"][0]
    assert ranked.index(far) > ranked.index(ranked[0])


def test_the_query_uses_the_profile_taxon_length_window_place_and_years():
    t = context.build_term(pathogens.load("sars-cov-2"), "G", ["Nigeria"], "2020", "2022")
    assert "txid2697049[Organism:exp]" in t and "27809:31996[SLEN]" in t and '"Nigeria"[Geographic Location]' in t and "2020:2022[PDAT]" in t
    with pytest.raises(fetchacc.FetchError):
        context.build_term(pathogens.load("other"), "G")


def test_strategies_return_n_distinct_rows_and_unknown_ones_are_refused():
    focal = {"midpoint": date(2021, 6, 1), "countries": ["Nigeria"]}
    ranked = context.score(_rows(), focal)
    for s in ("closest", "temporal_uniform", "geographic_weighted"):
        got = context.choose(ranked, 10, s)
        assert len(got) == 10 and len({r["acc"] for r in got}) == 10
    assert context.choose(ranked, 100, "closest") == ranked
    with pytest.raises(fetchacc.FetchError):
        context.choose(ranked, 5, "nope")
    t = context.choose(ranked, 8, "temporal_uniform")
    dates = sorted(r["date"] for r in t)
    assert dates[0] <= "2021-02" and dates[-1] >= "2021-11"


def test_max_diversity_spreads_over_distinct_sequences():
    import random
    rng = random.Random(3)
    base = "".join(rng.choice("ACGT") for _ in range(600))
    seqs, rows = {}, []
    for i in range(12):
        s = list(base)
        for k in range(i * 3):
            s[(k * 17) % 600] = "A" if s[(k * 17) % 600] != "A" else "C"
        seqs[f"A{i}"] = "".join(s)
        rows.append({"acc": f"A{i}"})
    got = context.diverse(rows, seqs, 4)
    assert got[0]["acc"] == "A0" and len(got) == 4 and "A11" in {r["acc"] for r in got}


def test_a_genome_with_too_many_ambiguous_bases_is_not_usable_context():
    assert context.clean("ACGT" * 100) and not context.clean("N" * 40 + "ACGT" * 90) and not context.clean("")


def _fake(n=30):
    uids = [str(10 + i) for i in range(n)]
    seq = "".join("ACGT"[(i * 7 + (i // 3)) % 4] for i in range(29800))

    def get(url, timeout=0):
        if "esearch" in url:
            return json.dumps({"esearchresult": {"idlist": uids}})
        if "esummary" in url:
            res = {"uids": []}
            for u in uids:
                if u in url.split("id=")[1].split(","):
                    i = int(u) - 10
                    res["uids"].append(u)
                    res[u] = {"accessionversion": f"MZ{200000 + i}.1", "slen": 29800, "taxid": 2697049, "subtype": "country|collection_date|strain",
                              "subname": f"Nigeria: Osun|2021-{1 + i % 12:02d}-10|s{i}"}
            return json.dumps({"result": res})
        accs = url.split("id=")[1].split(",")
        out = []
        for a in accs:
            i = int(a[2:].split(".")[0]) - 200000
            s = list(seq)
            s[i * 11] = "A" if s[i * 11] != "A" else "C"                 # each record differs by one base, so none is a duplicate
            if i % 5 == 0:
                s[:3000] = "N" * 3000                                      # a fifth are mostly N
            out.append(f">{a} SARS-CoV-2\n" + "".join(s) + "\n")
        return "".join(out)
    return get


def test_the_context_set_is_filtered_labelled_and_documented(tmp_path):
    prof = pathogens.load("sars-cov-2")
    rows = [{"collection_date": "2021-03-01", "country": "Nigeria"}, {"collection_date": "2021-04-01", "country": "Nigeria"}]
    man = context.build(prof, tmp_path, 10, "closest", rows, exclude=["MZ200001.1"], get=_fake(), pause=lambda: None)
    ids = [x[1:].split()[0] for x in (tmp_path / "context.fasta").read_text().splitlines() if x.startswith(">")]
    assert len(ids) == 10 and all(i.endswith("|context|G") for i in ids)               # three-part ids: the pipeline treats them as references
    assert "MZ200001_1|context|G" not in ids                                           # the user's own isolate is left out
    assert man["segments"]["G"]["dropped"] > 0                                         # the mostly-N records were dropped
    assert man["countries_filter"] == ["Nigeria"] and man["since"] == "2020" and man["until"] == "2022"
    assert len(man["fasta_sha256"]) == 64 and man["accessions"][0].startswith("MZ")
    meta = (tmp_path / "context_metadata.tsv").read_text().splitlines()
    assert meta[0].startswith("sample_id\tsegment") and len(meta) == 11


def test_nothing_usable_is_an_error_not_an_empty_file(tmp_path):
    prof = pathogens.load("sars-cov-2")
    with pytest.raises(fetchacc.FetchError, match="no public genomes matched"):
        context.build(prof, tmp_path, 5, get=lambda u, timeout=0: json.dumps({"esearchresult": {"idlist": []}}), pause=lambda: None)


def test_context_genomes_join_the_tree_but_are_never_samples(tmp_path):
    from genosuv import cli
    g = tmp_path / "g.fasta"
    g.write_text("".join(f">s{i}|G\n" + "ACGT" * 7476 + "\n" for i in range(4)))
    c = tmp_path / "c.fasta"
    c.write_text("".join(f">MZ{i}_1|context|G\n" + "ACGT" * 7476 + "\n" for i in range(6)))
    prev = pathogens._ACTIVE["id"]
    pathogens.set_active("sars-cov-2")
    try:
        _tree_input_cases(cli, tmp_path, g, c)
    finally:
        pathogens._ACTIVE["id"] = prev


def _tree_input_cases(cli, tmp_path, g, c):
    if True:
        assert cli.main(["--pathogen", "sars-cov-2", "tree-input", "--genomes", str(g), "--context", str(c), "--outdir", str(tmp_path / "o"), "--min-samples", "3"]) == 0
    status = (tmp_path / "o" / "tree_input_status.tsv").read_text().splitlines()[1].split("\t")
    assert status[1] == "1" and status[2] == "4" and status[3] == "6" and "context genome" in status[4]
    fa = (tmp_path / "o" / "G.fasta").read_text()
    assert fa.count(">") == 10 and fa.count("|context|") == 6
    # context alone can never make a tree: the samples are what the tree is for
    only = tmp_path / "none.fasta"
    only.write_text(">s0|G\n" + "ACGT" * 7476 + "\n")
    cli.main(["--pathogen", "sars-cov-2", "tree-input", "--genomes", str(only), "--context", str(c), "--outdir", str(tmp_path / "o2"), "--min-samples", "3"])
    assert not (tmp_path / "o2" / "G.fasta").exists()


def test_fetching_again_into_the_same_folder_replaces_the_earlier_files(tmp_path):
    (tmp_path / "genomes").mkdir()
    (tmp_path / "genomes" / "OLD_1.fasta").write_text(">OLD_1\nACGT\n")
    fetchacc.fetch(["MZ021680.1"], tmp_path, get=_ncbi(SUM))
    assert [p.name for p in (tmp_path / "genomes").glob("*.fasta")] == ["MZ021680_1.fasta"]
