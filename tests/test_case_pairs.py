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
    assert C.SCHEMA_VERSION == "1.4.0"
    for n in ("GenomicLinkCoverage", "GenomicClusterRuleSummary", "GenomicCasePairs"):
        assert C.TABLES[n].version == "1.4.0"
    assert C.TABLES["GenomicCasePairs"].tier == C.RESTRICTED and C.TABLES["GenomicCaseResults"].version == "1.2.0"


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


def test_the_close_pair_reaches_the_restricted_tier_only(tmp_path):
    res, rows = _setup(tmp_path)
    pairs = _env(export.export(res, tmp_path / "o", tier="restricted", confirm_restricted=True))["Tables"]["GenomicCasePairs"]["Rows"]
    assert len(pairs) == 1
    p = pairs[0]
    assert p["Verdict"] == "supported" and p["SnpDistance"] == 0 and p["DaysApart"] == 5 and p["CaseKeyA"] < p["CaseKeyB"]
    assert p["JoinableA"] and p["JoinableB"] and p["CaseKeyA"].startswith("NIG-BAU-BAU-23-")
    pub = _env(export.export(res, tmp_path / "p"))["Tables"]
    assert "GenomicCasePairs" not in pub and "NIG-BAU-BAU-23-" not in json.dumps(pub)
