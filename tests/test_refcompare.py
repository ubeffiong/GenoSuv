import gzip
import json

from genosuv import refcompare as rc


def _fa(path, d):
    path.write_text("".join(f">{k}\n{v}\n" for k, v in d.items()), encoding="utf-8")
    return path


def test_identity_n_and_iupac(tmp_path):
    #            12345678901
    a = _fa(tmp_path / "a.fa", {"s1": "ACGTNACGTRA"})
    b = _fa(tmp_path / "b.fa", {"s1": "ACGANNCGTAA"})
    s = rc.consensus_agreement(a, b)["samples"][0]
    # pos4 T/A mismatch; pos5 N/N skipped; pos6 A/N ours called; pos10 R/A iupac vs base
    assert s["positions_both_acgt"] == 8 and s["mismatches"] == 1
    assert abs(s["identity"] - 7 / 8) < 1e-12
    assert s["called_ours_n_theirs"] == 1 and s["called_theirs_n_ours"] == 0
    assert s["iupac_vs_base"] == 1 and s["iupac_positions"][0]["pos"] == 10
    assert s["mismatch_positions"] == [{"pos": 4, "ours": "T", "theirs": "A"}]
    assert s["truncated"] is False


def test_length_mismatch_and_unmatched(tmp_path):
    a = _fa(tmp_path / "a.fa", {"s1": "ACGT", "x": "AC"})
    b = _fa(tmp_path / "b.fa", {"s1": "ACG", "y": "AC"})
    r = rc.consensus_agreement(a, b)
    assert r["samples"][0] == {"sample": "s1", "status": "length_mismatch", "ours_length": 4, "theirs_length": 3}
    assert r["only_ours"] == ["x"] and r["only_theirs"] == ["y"]


def test_truncation_flag(tmp_path):
    a = _fa(tmp_path / "a.fa", {"s": "A" * 300})
    b = _fa(tmp_path / "b.fa", {"s": "C" * 300})
    s = rc.consensus_agreement(a, b)["samples"][0]
    assert s["mismatches"] == 300 and len(s["mismatch_positions"]) == 200 and s["truncated"] is True


def _vcf(path, lines, gz=False):
    text = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n" + "".join(l + "\n" for l in lines)
    if gz:
        with gzip.open(path, "wt", encoding="utf-8") as fh:
            fh.write(text)
    else:
        path.write_text(text, encoding="utf-8")
    return path


def test_vcf_multiallelic_gz_filters(tmp_path):
    o = _vcf(tmp_path / "o.vcf.gz", ["c\t10\t.\tA\tG,T\t.\tPASS\tAF=0.9,0.1",
                                     "c\t20\t.\tAT\tA\t.\tPASS\tAF=0.8",
                                     "c\t30\t.\tC\tT\t.\tLowQual\tAF=0.9"], gz=True)
    t = _vcf(tmp_path / "t.vcf", ["c\t10\t.\tA\tG\t.\tPASS\tAF=0.5", "c\t40\t.\tG\tA\t.\tPASS\t."])
    r = rc.variant_concordance(o, t)
    assert (r["n_ours"], r["n_theirs"], r["shared"], r["only_ours"], r["only_theirs"]) == (3, 2, 1, 2, 1)
    assert abs(r["precision_vs_theirs"] - 1 / 3) < 1e-12 and abs(r["recall_vs_theirs"] - 1 / 2) < 1e-12
    assert abs(r["jaccard"] - 1 / 4) < 1e-12
    assert {"chrom": "c", "pos": 20, "ref": "AT", "alt": "A"} in r["only_ours_variants"]
    r2 = rc.variant_concordance(o, t, pass_only=False)
    assert r2["n_ours"] == 4
    r3 = rc.variant_concordance(o, t, min_af=0.5)  # drops ours T@10 (0.1) and theirs pos40 (no AF)
    assert (r3["n_ours"], r3["n_theirs"], r3["shared"]) == (2, 1, 1)


def test_empty_vcf(tmp_path):
    e = _vcf(tmp_path / "e.vcf", [])
    r = rc.variant_concordance(e, e)
    assert r["shared"] == 0 and r["jaccard"] is None and r["precision_vs_theirs"] is None


def test_no_shared_samples_and_missing_inputs(tmp_path):
    a = _fa(tmp_path / "a.fa", {"x": "ACGT"})
    b = _fa(tmp_path / "b.fa", {"y": "ACGT"})
    res = rc.compare(ours_consensus=a, theirs_consensus=b)
    rows = rc.rows_of(res)
    m = {r["metric"]: r for r in rows}
    assert m["consensus_agreement"]["value"] == "not assessed" and "no sample name" in m["consensus_agreement"]["note"]
    assert m["variant_concordance"]["value"] == "not assessed" and "needs both" in m["variant_concordance"]["note"]
    assert m["lineage_concordance"]["value"] == "not assessed"
    assert m["runtime_seconds"]["value"] == "not assessed"
    assert res["neither_is_truth"] is True


def test_lineage_disagreement_kept_and_roundtrip(tmp_path):
    a = _fa(tmp_path / "a.fa", {"s1": "ACGT"})
    b = _fa(tmp_path / "b.fa", {"s1": "ACGT"})
    ol = tmp_path / "o.tsv"
    tl = tmp_path / "t.tsv"
    ol.write_text("sample\tlineage\ns1\tB.1\ns2\tA\ns3\tC\n", encoding="utf-8")
    tl.write_text("sample\tlineage\ns1\tB.1\ns2\tB\ns4\tC\n", encoding="utf-8")
    res = rc.compare(ours_consensus=a, theirs_consensus=b, ours_lineage=ol, theirs_lineage=tl,
                     ours_seconds=10.0, theirs_seconds=30.0, theirs_name="viralrecon")
    li = res["lineage"]
    assert li["n"] == 2 and li["agree"] == 1 and li["agreement"] == 0.5
    assert li["off_diagonal"] == [{"ours": "A", "theirs": "B", "n": 1}]
    assert li["only_ours"] == ["s3"] and li["only_theirs"] == ["s4"]
    out = rc.write(tmp_path / "o", res)
    lines = (tmp_path / "o" / "pipeline_comparison.tsv").read_text(encoding="utf-8").splitlines()
    assert lines[0].split("\t") == ["sample", "metric", "ours", "theirs", "value", "note"]
    rows = [dict(zip(lines[0].split("\t"), l.split("\t"))) for l in lines[1:]]
    assert len(rows) == out["rows"]
    dis = [r for r in rows if r["metric"] == "lineage_disagreement"]
    assert len(dis) == 1 and dis[0]["sample"] == "s2" and dis[0]["ours"] == "A" and dis[0]["theirs"] == "B"
    assert "neither pipeline is truth" in dis[0]["note"]
    rt = [r for r in rows if r["metric"] == "runtime_seconds"][0]
    assert rt["ours"] == "10" and rt["theirs"] == "30" and rt["value"] == "3"
    j = json.loads((tmp_path / "o" / "pipeline_comparison.json").read_text(encoding="utf-8"))
    assert j["neither_is_truth"] is True and j["theirs_name"] == "viralrecon"
