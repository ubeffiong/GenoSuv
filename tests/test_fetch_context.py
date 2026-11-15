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


# ---------------------------------------------------------------- multi-select settings, places, previews
def test_stage_and_place_settings_are_multi_selects_that_only_accept_their_choices():
    from genosuv import wizard
    assert wizard.PARAM_BY_ID["stages"]["kind"] == "multi" and wizard.PARAM_BY_ID["skip_stages"]["kind"] == "multi"
    assert {"tree", "clusters", "treetime"} <= {o["v"] for o in wizard.PARAM_BY_ID["stages"]["options"]}
    P = wizard.validate_params({"stages": ["tree", "clusters", "tree"], "skip_stages": "report,dashboard"})
    assert P["stages"] == "tree,clusters" and P["skip_stages"] == "report,dashboard"
    with pytest.raises(ValueError, match="not one of the choices"):
        wizard.validate_params({"stages": "tree,rm -rf"})
    cc = wizard.validate_params({"context_country": "@west_africa,Nigeria,Cabo Verde"})["context_country"]
    assert cc == "@west_africa,Nigeria,Cabo Verde"                                   # a typed-in place is allowed for this setting
    for bad in ("@nowhere", "x'y", "$(id)", "a|b"):
        with pytest.raises(ValueError):
            wizard.validate_params({"context_country": bad})


def test_an_empty_multi_select_sends_nothing_to_nextflow():
    from genosuv import wizard
    args = wizard.nf_args(wizard.validate_params({}), str)
    assert "--stages" not in args and "--skip_stages" not in args and "--context_country" not in args
    args = wizard.nf_args(wizard.validate_params({"stages": "tree,clusters"}), str)
    assert args[args.index("--stages") + 1] == "tree,clusters"


def test_place_groups_expand_and_unknown_ones_are_refused():
    got = context.expand_countries(["@west_africa", "Kenya"], ["Chad"])
    assert "Nigeria" in got and "Kenya" in got and "Chad" not in got
    assert context.expand_countries(["@samples"], ["Chad", "Niger"]) == ["Chad", "Niger"]
    assert context.expand_countries(["@any", "Nigeria"], []) is None
    assert context.expand_countries([], []) is None
    assert set(context.REGIONS["west_africa"]) <= set(context.REGIONS["africa"])
    with pytest.raises(fetchacc.FetchError, match="unknown place group"):
        context.expand_countries(["@mars"])


def test_the_time_window_follows_the_samples_unless_dates_are_given(tmp_path):
    prof = pathogens.load("sars-cov-2")
    seen = {}
    real = context.candidates

    def spy(p, countries, since, until, **kw):
        seen.update(countries=countries, since=since, until=until)
        return real(p, countries, since, until, **kw)
    context.candidates = spy
    try:
        rows = [{"collection_date": "2021-03-01", "country": "Nigeria"}, {"collection_date": "2022-04-01", "country": "Ghana"}]
        context.build(prof, tmp_path / "a", 5, "closest", rows, get=_fake(), pause=lambda: None, window="wide")
        assert (seen["since"], seen["until"]) == ("2019", "2024") and seen["countries"] == ["Ghana", "Nigeria"]
        context.build(prof, tmp_path / "b", 5, "closest", rows, countries=["@west_africa"], get=_fake(), pause=lambda: None, window="any")
        assert (seen["since"], seen["until"]) == (None, None) and "Senegal" in seen["countries"]
        context.build(prof, tmp_path / "c", 5, "closest", rows, countries=["@any"], since="2020", until="2021", get=_fake(), pause=lambda: None)
        assert seen["countries"] is None and (seen["since"], seen["until"]) == ("2020", "2021")
    finally:
        context.candidates = real
    with pytest.raises(fetchacc.FetchError, match="unknown time window"):
        context.build(prof, tmp_path / "d", 5, window="never")


def test_the_page_job_for_context_reads_the_new_settings_and_refuses_bad_ones(tmp_path):
    from genosuv import wizard
    base = {"kind": "fetch_context", "run_name": "t", "pathogen": "sars-cov-2"}
    run, steps = wizard.build_plan(dict(base, params={"context_n": 30, "context_strategy": "temporal_uniform", "context_country": "@africa,Nigeria",
                                                       "context_window": "wide", "context_since": "2020"}), tmp_path)
    argv = steps[0]["argv"]
    assert argv[argv.index("--n") + 1] == "30" and argv[argv.index("--strategy") + 1] == "temporal_uniform" and argv[argv.index("--window") + 1] == "wide"
    assert argv.count("--country") == 2 and "@africa" in argv and argv[argv.index("--since") + 1] == "2020"
    for bad in ({"context_since": "20x0"}, {"context_country": "a;b"}, {"context_strategy": "nope"}):
        with pytest.raises(ValueError):
            wizard.build_plan(dict(base, params=bad), tmp_path)


def test_a_preview_offers_read_counts_that_fit_the_run_and_a_place_for_context():
    def get(url, timeout=0):
        if "ena/portal" in url:
            return json.dumps([{"run_accession": "SRR1234567", "library_layout": "PAIRED", "read_count": "400000", "base_count": str(400000 * 300),
                                "instrument_platform": "ILLUMINA", "library_strategy": "AMPLICON", "sample_accession": "SAMN1", "scientific_name": "x"}])
        return ("<BioSampleSet><BioSample><Attributes><Attribute harmonized_name=\"geo_loc_name\">Nigeria: Osun</Attribute>"
                "<Attribute harmonized_name=\"collection_date\">2021-05-03</Attribute></Attributes></BioSample></BioSampleSet>")
    pv = fetchacc.preview("SRR1234567", pathogens.load("sars-cov-2"), get=get)
    pairs = [c["pairs"] for c in pv["pair_choices"]]
    assert pairs[-1] == 0 and all(0 < p < 400000 for p in pairs[:-1]) and pairs == sorted(pairs[:-1]) + [0]
    assert pv["pair_choices"][0]["depth"] == 100 and pv["layout"] == "paired" and pv["suggest"]["countries"] == ["Nigeria"]
    assert (pv["suggest"]["since"], pv["suggest"]["until"]) == ("2020", "2022")
    g = fetchacc.preview("MZ021680.1", pathogens.load("lassa"), get=_ncbi(SUM))
    assert g["kind"] == "genome" and g["pathogen_ok"] is False and g["suggest"]["countries"] == ["Nigeria"]


# ---------------------------------------------------------------- find an isolate without knowing its accession
def _search_stub(genomes=True):
    def get(url, timeout=0):
        if "esearch" in url:
            return json.dumps({"esearchresult": {"count": "42", "idlist": ["1", "2", "3"]}})
        if "esummary" in url:
            res = {"uids": ["1", "2", "3"]}
            for i, d in zip("123", ("2020-05-01", "2022-03-09", "")):
                res[i] = {"accessionversion": f"MZ00000{i}.1", "slen": 29800, "organism": "SARS-CoV-2", "subtype": "country|collection_date|strain",
                          "subname": f"Nigeria: Osun|{d}|s{i}"}
            return json.dumps({"result": res})
        if "ena/portal" in url:
            return json.dumps([{"run_accession": "SRR1", "collection_date": "2021-04-01", "country": "Nigeria: Ogun", "read_count": "300000", "base_count": str(300000 * 300),
                                "library_strategy": "AMPLICON", "scientific_name": "x"},
                               {"run_accession": "SRR2", "collection_date": "2019", "country": "Nigeria", "read_count": "50000", "base_count": "10000000", "library_strategy": "WGS"},
                               {"run_accession": "SRR3", "collection_date": "", "country": "Nigeria", "read_count": "50000", "base_count": "10000000", "library_strategy": "WGS"}])
        raise AssertionError(url)
    return get


def test_genomes_can_be_found_newest_first_without_knowing_an_accession():
    r = fetchacc.search(pathogens.load("sars-cov-2"), "genome", "Nigeria", "2020", "2023", 10, get=_search_stub())
    assert [x["accession"] for x in r["rows"]] == ["MZ000002.1", "MZ000001.1", "MZ000003.1"] and "42 public genome records" in r["note"]
    assert r["rows"][0]["country"] == "Nigeria" and r["rows"][0]["place"] == "Osun" and r["rows"][0]["detail"] == "29,800 bases"


def test_runs_can_be_found_with_their_depth_and_filtered_by_year():
    r = fetchacc.search(pathogens.load("sars-cov-2"), "reads", "Nigeria", "2020", "2022", 10, get=_search_stub())
    assert [x["accession"] for x in r["rows"]] == ["SRR1"]                         # 2019 and undated runs are outside the years asked for
    assert "300,000 read pairs" in r["rows"][0]["detail"] and "amplicon" in r["rows"][0]["detail"] and "x of the genome" in r["rows"][0]["detail"]
    allrows = fetchacc.search(pathogens.load("sars-cov-2"), "reads", "", "", "", 10, get=_search_stub())["rows"]
    assert {x["accession"] for x in allrows} == {"SRR1", "SRR2", "SRR3"}


def test_a_search_with_no_result_says_what_to_change_and_bad_input_is_refused():
    empty = lambda url, timeout=0: json.dumps({"esearchresult": {"count": "0", "idlist": []}})
    r = fetchacc.search(pathogens.load("sars-cov-2"), "genome", "Atlantis", get=empty)
    assert r["rows"] == [] and "widen" in r["note"]
    for kw in (dict(kind="plasmids"), dict(since="20"), dict(until="soon")):
        with pytest.raises(fetchacc.FetchError):
            fetchacc.search(pathogens.load("sars-cov-2"), **{"kind": "genome", **kw}, get=empty)
    with pytest.raises(fetchacc.FetchError, match="no NCBI taxon"):
        fetchacc.search(pathogens.load("other"), "genome", get=empty)


def test_a_country_cannot_smuggle_query_syntax_into_the_search():
    seen = {}

    def get(url, timeout=0):
        seen["u"] = url
        return json.dumps({"esearchresult": {"count": "0", "idlist": []}})
    fetchacc.search(pathogens.load("sars-cov-2"), "genome", 'Nigeria" OR 1=1 --;<script>', get=get)
    from urllib.parse import unquote
    term = unquote(seen["u"]).split("term=")[1]
    chunk = term.split("(")[1].split("[Geographic")[0]                       # the country part of the query
    assert chunk.count('"') == 2 and chunk.startswith('"Nigeria OR') and not set(chunk) & set("<>;=")     # one quoted phrase: nothing breaks out of it
