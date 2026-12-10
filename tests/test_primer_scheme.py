"""ARTIC-style primer scheme loader: layout, BED rules, amplicon derivation, checksummed fetch (offline)."""
import hashlib
import json

import pytest

from genosuv import cli, primer_scheme as ps

REF = ">MN908947.3 test\n" + "ACGT" * 300 + "\n"
BED6 = ("MN908947.3\t30\t54\tnCoV-2019_1_LEFT\t1\t+\n"
        "MN908947.3\t385\t410\tnCoV-2019_1_RIGHT\t1\t-\n"
        "MN908947.3\t320\t342\tnCoV-2019_2_LEFT\t2\t+\n"
        "MN908947.3\t322\t344\tnCoV-2019_2_LEFT_alt0\t2\t+\n"
        "MN908947.3\t704\t726\tnCoV-2019_2_RIGHT\t2\t-\n")


def scheme(tmp_path, bed=BED6, legacy=True):
    d = tmp_path / "s"
    d.mkdir()
    (d / ("nCoV-2019.primer.bed" if legacy else "primer.bed")).write_text(bed)
    (d / ("nCoV-2019.reference.fasta" if legacy else "reference.fasta")).write_text(REF)
    return d


@pytest.mark.parametrize("legacy", [True, False])
def test_both_documented_layouts_load(tmp_path, legacy):
    sc = ps.load_scheme(_mk(tmp_path, legacy))
    assert len(sc.primers) == 5 and sc.pools() == [1, 2] and sc.reference is not None


def _mk(tmp_path, legacy):
    d = tmp_path / ("L" if legacy else "N")
    d.mkdir()
    (d / ("nCoV-2019.primer.bed" if legacy else "primer.bed")).write_text(BED6)
    (d / ("nCoV-2019.reference.fasta" if legacy else "reference.fasta")).write_text(REF)
    return d


def test_amplicon_coordinates_exclude_and_include_primers(tmp_path):
    sc = ps.load_scheme(scheme(tmp_path))
    a = {x["amplicon"]: x for x in ps.amplicons(sc)}
    assert (a[1]["insert_start"], a[1]["insert_end"], a[1]["start"], a[1]["end"]) == (54, 385, 30, 410)      # matches the scheme's own insert.bed rule
    assert (a[2]["insert_start"], a[2]["insert_end"]) == (344, 704)                                          # the alt primer moves the inner edge
    assert sc.primer_sites()[0] == ("MN908947.3", 30, 54)


def test_seven_column_file_with_header_comment(tmp_path):
    bed = "# artic-bed-version v3.0\n" + "".join(l.rstrip("\n") + "\tACGTACGT\n" for l in BED6.splitlines(True))
    sc = ps.load_scheme(scheme(tmp_path, bed))
    assert sc.bed_version == "v3.0" and sc.primers[0].seq == "ACGTACGT"


@pytest.mark.parametrize("line,msg", [
    ("MN908947.3\t30\t54\tx_1_LEFT\t1\t*", "strand"),
    ("MN908947.3\t54\t30\tx_1_LEFT\t1\t+", "chromStart < chromEnd"),
    ("MN908947.3\t30\t54\tx_1_LEFT\tpool1\t+", "integers"),
    ("MN908947.3\t30\t54\tx_1_LEFT\t0\t+", "positive integer"),
    ("MN908947.3\t30\t54\tx_1_LEFT\t1", "6 tab-separated"),
    ("MN908947.3\t30\t54\tx_1_RIGHT\t1\t+", "LEFT is +"),
    ("MN908947.3\t30\t54\tx_1_LEFT\t1\t+\tAC GT", "primer sequence"),
])
def test_bed_rules_refuse_with_a_clear_message(tmp_path, line, msg):
    with pytest.raises(ps.SchemeError, match=msg):
        ps.load_scheme(scheme(tmp_path, line + "\n"))


def test_contig_must_exist_in_the_reference_and_missing_bed_is_refused(tmp_path):
    d = scheme(tmp_path)
    (d / "nCoV-2019.reference.fasta").write_text(">other\nACGT\n")
    with pytest.raises(ps.SchemeError, match="not in"):
        ps.load_scheme(d)
    with pytest.raises(ps.SchemeError, match="no primer.bed"):
        ps.load_scheme(tmp_path)


def test_unpaired_amplicon_is_reported_not_invented(tmp_path):
    sc = ps.load_scheme(scheme(tmp_path, "MN908947.3\t30\t54\tx_1_LEFT\t1\t+\n"))
    assert ps.amplicons(sc) == [] and any("no RIGHT" in p for p in sc.problems)


def test_amplicon_stats_flag_dropouts(tmp_path):
    sc = ps.load_scheme(scheme(tmp_path))
    depth = {"MN908947.3": [0] * 54 + [100] * 331 + [0] * 400}
    st = {r["amplicon"]: r for r in ps.amplicon_stats(sc, depth)}
    assert st[1]["mean_depth"] == 100 and not st[1]["dropout"] and st[2]["dropout"]


def fake_net(files):
    return lambda url: files[url]


def test_fetch_legacy_verifies_the_manifest_sha256_and_records_provenance(tmp_path):
    bed, ref = BED6.encode(), REF.encode()
    pu, ru = "https://github.com/artic-network/primer-schemes/raw/master/nCoV-2019/V3/nCoV-2019.primer.bed", "https://github.com/artic-network/primer-schemes/raw/master/nCoV-2019/V3/nCoV-2019.reference.fasta"
    man = {"schemes": {"sars-cov-2": {"aliases": ["ncov"], "primer_urls": {"3": pu}, "reference_urls": {"3": ru},
                                      "primer_sha256_checksums": {"3": hashlib.sha256(bed).hexdigest()}, "reference_sha256_checksums": {"3": hashlib.sha256(ref).hexdigest()}}}}
    net = fake_net({ps.LEGACY_MANIFEST_URL: json.dumps(man).encode(), pu: bed, ru: ref})
    d = ps.fetch_scheme("ncov", "3", tmp_path / "cache", opener=net)
    prov = json.loads((d / "scheme_provenance.json").read_text())
    assert prov["files"]["primer.bed"]["sha256"] == hashlib.sha256(bed).hexdigest() and prov["retrieved"] == "2026-12-10"
    assert len(ps.load_scheme(d).primers) == 5
    net2 = fake_net({ps.LEGACY_MANIFEST_URL: json.dumps(man).encode(), pu: bed + b"x", ru: ref})
    with pytest.raises(ps.SchemeError, match="does not match"):
        ps.fetch_scheme("ncov", "3", tmp_path / "c2", opener=net2)
    assert not (tmp_path / "c2" / "legacy" / "sars-cov-2" / "3" / "primer.bed").exists()


def test_fetch_quicklab_checks_md5_and_only_official_hosts_are_contacted(tmp_path):
    bed, ref = BED6.encode(), REF.encode()
    base = "https://raw.githubusercontent.com/quick-lab/primerschemes/main/primerschemes/artic-x/400/v1.0.0/"
    idx = {"primerschemes": {"artic-x": {"400": {"v1.0.0": {"primer_bed_url": base + "primer.bed", "primer_bed_md5": hashlib.md5(bed).hexdigest(),
                                                               "reference_fasta_url": base + "reference.fasta", "reference_fasta_md5": hashlib.md5(ref).hexdigest()}}}}}
    d = ps.fetch_scheme("artic-x", "v1.0.0", tmp_path, source="quick-lab", length="400",
                        opener=fake_net({ps.QUICKLAB_INDEX_URL: json.dumps(idx).encode(), base + "primer.bed": bed, base + "reference.fasta": ref}))
    assert "sha256" in json.loads((d / "scheme_provenance.json").read_text())["files"]["primer.bed"]
    with pytest.raises(ps.SchemeError, match="refusing to fetch"):
        ps._get("https://example.org/primer.bed")
    with pytest.raises(ps.SchemeError, match="refusing to fetch"):
        ps._get("http://github.com/x")


def test_cli_validates_and_writes_the_amplicon_table(tmp_path, capsys):
    d = scheme(tmp_path)
    rc = cli.main(["primer-scheme", str(d), "--amplicons", str(tmp_path / "amp.tsv")])
    out = capsys.readouterr().out
    assert rc == 0 and "5 primers, 2 amplicons" in out and "--primer-bed" in out
    assert (tmp_path / "amp.tsv").read_text().splitlines()[0].startswith("chrom\tamplicon")
    (d / "nCoV-2019.primer.bed").write_text("bad\n")
    assert cli.main(["primer-scheme", str(d)]) == 1
