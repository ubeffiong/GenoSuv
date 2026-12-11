"""Schema 1.4.0: link coverage, cluster rule summary (public) and case pairs (restricted), with planted truth."""
import json
import random
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
from genosuv import metadata  # noqa: E402
from genosuv.davt import contract as C, export  # noqa: E402
from test_davt_tables import _rows, _write  # noqa: E402


def _env(r):
    return json.loads((Path(r["folder"]) / "envelope.json").read_text(encoding="utf-8"))


def _setup(tmp, link=True, ids=True):
    rows = _rows(n=60)
    for i, r in enumerate(rows):
        if ids and i % 4:
            r["epid_number"], r["lab_number"] = f"NIG-BAU-BAU-23-{i:03d}", f"LAB{i}"
        r["collection_date"] = f"2023-{(i % 12) + 1:02d}-10"
    res = _write(tmp, rows, {"link_rate": 0.05, "link_slack_days": 30} if link else None)
    rnd = random.Random(7)
    base = "".join(rnd.choice("ACGT") for _ in range(100))
    fa = []
    seqs = {}
    for i, r in enumerate(rows):
        s = list(base)
        for p in rnd.sample(range(100), 25):                       # a diverse background: any two genomes differ at ~45 sites
            s[p] = rnd.choice([x for x in "ACGT" if x != s[p]])
        seqs[r["sample_id"]] = "".join(s)
    a, b = rows[1]["sample_id"], rows[2]["sample_id"]
    seqs[b] = seqs[a]                                              # two cases with the same genome, collected the same month
    rows[2]["collection_date"] = rows[1]["collection_date"][:8] + "15"
    metadata.write_tsv(rows, res / "11_summary" / "sample_table.tsv")
    for r in rows:
        fa.append(f">{r['sample_id']}|x\n{seqs[r['sample_id']]}\n")
    (res / "07_phylo").mkdir(exist_ok=True)
    (res / "07_phylo" / "S.aln.fasta").write_text("".join(fa), encoding="utf-8")
    return res, rows


def test_new_tables_are_marked_1_4(tmp_path):
    assert C.SCHEMA_VERSION == "1.8.0"
    for n in ("GenomicLinkCoverage", "GenomicClusterRuleSummary"):
        assert C.TABLES[n].version == "1.4.0"
    assert "GenomicCasePairs" not in C.TABLES                      # DAVT accepts only two restricted tables
    assert C.TABLES["GenomicCaseResults"].version == "1.5.0"


def test_link_coverage_counts_and_hides_small_with_without_counts(tmp_path):
    res, rows = _setup(tmp_path)
    cov = _env(export.export(res, tmp_path / "o"))["Tables"]["GenomicLinkCoverage"]["Rows"]
    shown = [x for x in cov if x["NSequenced"]]
    assert shown and all(x["NSequenced"] >= 5 for x in shown)
    for x in shown:
        for f in ("NWithEpid", "NWithLabNumber"):
            v = x[f]
            assert v is None or v == 0 or (v >= 5 and x["NSequenced"] - v >= 5) or v == x["NSequenced"]
    assert sum(x["NWithEpid"] or 0 for x in shown) <= sum(1 for r in rows if r.get("epid_number"))


def test_no_columns_means_a_skip_with_the_reason_not_an_error(tmp_path):
    res, _ = _setup(tmp_path, ids=False)
    r = export.export(res, tmp_path / "o")
    assert "GenomicLinkCoverage" not in r["tables"] and any(s["table"] == "GenomicLinkCoverage" and "EPID" in s["reason"] for s in r["skipped"])


def test_rule_summary_needs_a_rate_and_withholds_small_pair_counts(tmp_path):
    res, _ = _setup(tmp_path, link=False)
    r = export.export(res, tmp_path / "o")
    assert "GenomicClusterRuleSummary" not in r["tables"] and any("link_rate" in s["reason"] for s in r["skipped"])
    res2, _ = _setup(tmp_path / "b")
    row = _env(export.export(res2, tmp_path / "b" / "o"))["Tables"]["GenomicClusterRuleSummary"]["Rows"][0]
    assert row["NSamples"] == 60 and row["NPairsTested"] == 60 * 59 // 2 and row["RatePerSitePerYear"] == 0.05
    assert row["NSupported"] is None                                   # one supported pair is two identifiable cases: withheld, never 1


def test_close_pairs_go_in_the_concordance_table_with_the_agreed_thresholds(tmp_path):
    res, rows = _setup(tmp_path)
    seqs = {}
    from genosuv import seqio
    aln = seqio.read_fasta(str(res / "07_phylo" / "S.aln.fasta"))
    # plant: case 3 differs from case 1 by 8 SNPs and is 20 days away (kept); case 5 differs by 8 SNPs but is 300 days away (dropped by the 180-day limit);
    # case 6 differs by 12 SNPs (dropped by the 10-SNP limit)
    base = aln[f"{rows[1]['sample_id']}|x"]

    def mutate(s, n):
        out = list(s)
        for p in range(n):
            out[p] = "A" if out[p] != "A" else "C"
        return "".join(out)
    plant = {3: (8, "2023-01-30"), 5: (8, "2023-12-31"), 6: (12, "2023-01-12")}
    for i, (n, d) in plant.items():
        aln[f"{rows[i]['sample_id']}|x"] = mutate(base, n)
        rows[i]["collection_date"] = d
    rows[1]["collection_date"] = "2023-01-10"
    rows[2]["collection_date"] = "2023-01-15"
    metadata.write_tsv(rows, res / "11_summary" / "sample_table.tsv")
    (res / "07_phylo" / "S.aln.fasta").write_text("".join(">" + k + chr(10) + v + chr(10) for k, v in aln.items()), encoding="utf-8")
    env = _env(export.export(res, tmp_path / "o", tier="restricted", confirm_restricted=True))
    assert set(env["Tables"]) == {"GenomicCaseResults", "GenomicContactLinkConcordance"}     # the only two tables DAVT accepts in a restricted payload
    pairs = env["Tables"]["GenomicContactLinkConcordance"]["Rows"]
    key = lambda i: rows[i]["epid_number"]
    got = {(p["PairKeyA"], p["PairKeyB"]): p for p in pairs}
    ident = got[tuple(sorted([key(1), key(2)]))]
    assert ident["SnpDistance"] == 0 and ident["DaysApart"] == 5 and ident["PairKeyKind"] == "EpidNumber" and ident["ContactLinked"] is None
    assert got[tuple(sorted([key(1), key(3)]))]["SnpDistance"] == 8
    assert tuple(sorted([key(1), key(5)])) not in got and tuple(sorted([key(1), key(6)])) not in got
    assert all(p["PairKeyA"] < p["PairKeyB"] and p["SnpDistance"] <= 10 and p["DaysApart"] <= 180 for p in pairs)
    pub = _env(export.export(res, tmp_path / "p"))["Tables"]
    assert "GenomicContactLinkConcordance" not in pub and "NIG-BAU-BAU-23-" not in json.dumps(pub)


def test_pairs_of_unlinked_cases_are_not_sent(tmp_path):
    res, _ = _setup(tmp_path, ids=False)
    r = export.export(res, tmp_path / "o", tier="restricted", confirm_restricted=True)
    assert "GenomicContactLinkConcordance" not in r["tables"] and any("EPID" in s["reason"] for s in r["skipped"])
