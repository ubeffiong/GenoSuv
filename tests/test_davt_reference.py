"""The DAVT cookbook: the ANSI SQL (executed in SQLite) must equal the pure-Python reference on a synthetic bundle with planted facts, and the reference must equal the planted truth.

What is executed here: every ANSI recipe, the generated ANSI DDL, a Python mirror of the load procedure, the conformed views.
What is NOT executed here: the T-SQL (translated; no SQL Server was available). The T-SQL files are only checked textually, and every one says so in its header.
"""
import copy
import json
import re
from pathlib import Path

import pytest

from genosuv.davt import catalog, cookbook, ddl, reference as R, reference_sormas as RS, selfcheck as S, sqlgen
from genosuv.davt.cookbook import docs

REPO = Path(__file__).resolve().parent.parent


@pytest.fixture(scope="module")
def bundle():
    return S.build()


@pytest.fixture(scope="module")
def con(bundle):
    c = S.connect()
    S.load(c, bundle)
    S.create_views(c)
    return c


@pytest.fixture(scope="module")
def ctx(bundle):
    return R.Ctx(bundle)


def rows_of(fn, ctx):
    cols, rows = fn(ctx)
    return [dict(zip(cols, r)) for r in rows]


# ---------------------------------------------------------------- SQL equals reference
def test_every_ansi_recipe_equals_the_reference(bundle):
    res = S.verify(bundle)
    assert len(res) >= 55
    bad = [(rid, d) for rid, ok, d, n in res if not ok]
    assert not bad, bad
    assert all(n > 0 for _, _, _, n in res), "a recipe that returns nothing proves nothing: the bundle must exercise it"


def test_every_executable_recipe_has_a_reference_and_every_reference_a_recipe():
    ids = {r.id for r in cookbook.analytic_recipes()}
    assert ids == set(R.REFERENCE) - set()  # methods outside SQL are not registered as recipes


# ---------------------------------------------------------------- the reference equals the planted truth
def test_coverage_equals_the_planted_counts(bundle, ctx):
    t = bundle["truth"]
    seq = {}
    for s in bundle["samples"]:
        if not s["orphan"]:
            seq[(s["month"], s["place"])] = seq.get((s["month"], s["place"]), 0) + 1
    want = {}
    for (m, p), n in seq.items():
        rep = t["reported"].get((m, p))
        if n >= S.K and rep and rep >= S.K:
            want[(m, p)] = (n, rep)
    got = {(r["Period"], r["Place"]): (r["NSequenced"], r["NCases"]) for r in rows_of(RS.coverage_share_of_cases, ctx)}
    assert want and got == want
    for r in rows_of(RS.coverage_share_of_cases, ctx):
        assert 0 <= r["CoverageLo"] <= r["Coverage"] <= r["CoverageHi"] <= 1


def test_a_place_with_cases_and_no_sequencing_is_reported_as_such(bundle, ctx):
    ondo = next(r for r in rows_of(RS.equity_sequencing_place, ctx) if r["Place"] == "Ondo")
    assert ondo["NCases"] == sum(n for (m, p), n in bundle["truth"]["reported"].items() if p == "Ondo")
    assert ondo["NSequencedVisible"] == 0 and ondo["Status"] == "no genomes sequenced"
    plateau = next(r for r in rows_of(RS.equity_sequencing_place, ctx) if r["Place"] == "Plateau")
    assert plateau["Status"] == "lower bound"      # its small months are pooled, so coverage is only a lower bound


def test_delay_percentiles_equal_the_planted_delays(bundle, ctx):
    d = bundle["truth"]["delay"]
    got = {r["Period"]: (r["N"], r["MedianDays"], r["P90Days"]) for r in rows_of(RS.time_onset_to_sample, ctx)}
    want = {m: (len(v), S.nearest_rank(v, 50), S.nearest_rank(v, 90)) for m, v in d["onset_to_sample"].items() if len(v) >= S.K}
    assert want and got == want
    got = {(r["LabFacility"], r["Metric"]): (r["N"], r["MedianDays"], r["P90Days"]) for r in rows_of(RS.lab_turnaround, ctx)}
    want = {(lab, m): (len(v), S.nearest_rank(v, 50), S.nearest_rank(v, 90)) for m, labs in d["lab"].items() for lab, v in labs.items()}
    assert got == want
    assert got[("Lab-B", "collection_to_receipt")][1] > got[("Lab-A", "collection_to_receipt")][1]     # the planted slow laboratory


def test_the_planted_lineage_shift_is_recovered(bundle, ctx):
    by = {}
    for s in bundle["samples"]:
        a = by.setdefault(s["month"], [0, 0])
        a[0] += 1
        a[1] += 1 if s["lineage"] == "III" else 0
    got = {r["Period"]: r["Share"] for r in rows_of(R.lineage_by_month, ctx) if r["Label"] == "III"}
    for m, (n, k) in by.items():
        assert got[m] == pytest.approx(k / n, abs=1e-6)
    months = sorted(got)
    assert got[months[0]] < 0.3 and got[months[-1]] > 0.5


def test_sormas_data_traps_are_handled(bundle, ctx):
    t = bundle["truth"]
    cases = ctx.lassa_cases()
    ids = [c["CaseId"] for c in cases]
    assert len(ids) == len(set(ids))                                       # one row per case: duplicates collapsed to the latest
    assert not set(t["deleted"]) & set(ids)                                # soft-deleted cases are gone
    assert set(t["restored"]) <= set(ids)                                  # a restored case is back
    assert all(c["Disease"] == "Lassa" for c in cases)
    by = {c["CaseId"]: c for c in cases}
    for cid in t["duplicates"]:
        if cid in by:
            want = {"DECEASED", "RECOVERED", "UNKNOWN"}
            assert by[cid]["CaseOutcome"] in want and by[cid]["CaseOutcome"] == t["final_outcome"][cid] and by[cid]["IngestedAt"].startswith("2026-05")   # the late update won
    null_onset = [c for c in cases if c["DateOfOnset"] is None]
    assert null_onset and all(c["EpiDate"] == c["DateOfReport"] for c in null_onset)


def test_unmatched_places_and_orphan_genomes(bundle, ctx):
    rows = rows_of(RS.dq_sormas_id_match, ctx)
    orphans = {}
    for s in bundle["samples"]:
        if s["orphan"]:
            orphans[s["run"]] = orphans.get(s["run"], 0) + 1
    for r in rows:
        assert r["NMatched"] == r["NResults"] - orphans.get(r["RunId"], 0)
        assert r["ShareMatched"] < 1
    up = {(r["Issue"], r["Place"]): r["NCases"] for r in rows_of(R.unmatched_places, ctx)}
    assert ("genomic_unmatched", S.ORPHAN_PLACE) in up
    assert up[("sormas_without_genomic", "Ondo")] == sum(n for (m, p), n in bundle["truth"]["reported"].items() if p == "Ondo")


def test_date_errors_are_counted_and_kept_out_of_delays(bundle, ctx):
    t = bundle["truth"]
    r = {x["RuleName"]: x for x in rows_of(RS.dq_date_consistency, ctx)}
    assert r["sample_before_onset"]["NViolations"] == len([1 for _, deleted in t["date_violations"] if not deleted]) > 0
    assert r["onset_after_report"]["NViolations"] == 0
    assert all(v >= 0 for v in sum(t["delay"]["onset_to_sample"].values(), []))


# ---------------------------------------------------------------- loading
def test_a_superseded_payload_is_not_current_and_loading_twice_changes_nothing(bundle):
    c = S.connect()
    S.load(c, bundle)
    a1, a2 = S.PAYLOAD_IDS["A1"], S.PAYLOAD_IDS["A2"]
    assert c.execute("SELECT COUNT(*) FROM GenomicLineageByPeriod WHERE PayloadId = ? AND IsCurrent = 1", (a1,)).fetchone()[0] == 0
    n2 = len(S.rows_of(bundle["envelopes"]["A2"], "GenomicLineageByPeriod"))
    assert c.execute("SELECT COUNT(*) FROM GenomicLineageByPeriod WHERE PayloadId = ? AND IsCurrent = 1", (a2,)).fetchone()[0] == n2
    before = c.execute("SELECT COUNT(*) FROM GenomicLineageByPeriod").fetchone()[0]
    assert S.load_payload(c, bundle["envelopes"]["A2"]) == "duplicate"
    assert c.execute("SELECT COUNT(*) FROM GenomicLineageByPeriod").fetchone()[0] == before


def test_an_older_payload_arriving_late_does_not_take_over(bundle):
    c = S.connect()
    S.load(c, bundle)
    late = copy.deepcopy(bundle["envelopes"]["A1"])
    late["PayloadId"] = "00000000-0000-4000-8000-0000000000a9"
    for t in late["Tables"].values():
        for r in t["Rows"]:
            r["PayloadId"] = late["PayloadId"]
    assert S.load_payload(c, late) == "accepted"
    cur = c.execute("SELECT DISTINCT PayloadId FROM GenomicRunSummary WHERE RunId = ? AND IsCurrent = 1", (S.RUN_A,)).fetchall()
    assert cur == [(S.PAYLOAD_IDS["A2"],)]


def test_a_small_cell_that_slipped_through_is_quarantined_not_loaded(bundle):
    env = copy.deepcopy(bundle["envelopes"]["B1"])
    env["PayloadId"] = "00000000-0000-4000-8000-0000000000e1"
    env["RunId"] = "RUN-TEST"
    rows = env["Tables"]["GenomicQcFailureReasons"]["Rows"]
    rows.append({**rows[0], "Reason": "too small", "NSamples": 3, "Suppressed": False, "Pooled": False})
    for t in env["Tables"].values():
        for r in t["Rows"]:
            r["PayloadId"], r["RunId"] = env["PayloadId"], env["RunId"]
    c = S.connect()
    S.load(c, bundle)
    assert S.load_payload(c, env) == "accepted"
    assert c.execute("SELECT NQuarantined FROM IngestLog WHERE PayloadId = ?", (env["PayloadId"],)).fetchone()[0] >= 1
    assert c.execute("SELECT COUNT(*) FROM GenomicQcFailureReasons WHERE PayloadId = ? AND Reason = 'too small'", (env["PayloadId"],)).fetchone()[0] == 0
    assert c.execute("SELECT COUNT(*) FROM IngestQuarantine WHERE PayloadId = ? AND TableName = 'GenomicQcFailureReasons'", (env["PayloadId"],)).fetchone()[0] == 1


# ---------------------------------------------------------------- methods outside SQL
def test_wilson_interval_known_values():
    lo, hi = R.wilson(5, 10)
    assert (lo, hi) == (pytest.approx(0.2366, abs=2e-3), pytest.approx(0.7634, abs=2e-3))
    lo, hi = R.wilson(0, 10)
    assert lo == pytest.approx(0.0, abs=1e-9) and hi == pytest.approx(0.2775, abs=2e-3)
    assert R.wilson(0, 0) == (None, None)


def test_the_sql_wilson_equals_the_python_wilson(con):
    for x, n in ((0, 10), (3, 7), (50, 120), (1, 1)):
        got = con.execute(sqlgen.render("SELECT {WLO:%d,%d}, {WHI:%d,%d}" % (x, n, x, n), "ansi")).fetchone()
        lo, hi = R.wilson(x, n)
        assert got[0] == pytest.approx(lo, abs=1e-12) and got[1] == pytest.approx(hi, abs=1e-12)


def test_rt_cori_recovers_a_known_growth_rate():
    g = 1.3                                                     # weekly growth factor of the planted series
    counts = [100 * g ** t for t in range(14)]
    est = RS.rt_cori(counts, si_mean=8.0, si_sd=4.0, window=3)
    shape, scale = (8.0 / 4.0) ** 2, 4.0 ** 2 / 8.0
    w = [max(RS._gamma_cdf(7 * s, shape, scale) - RS._gamma_cdf(7 * (s - 1), shape, scale), 0) for s in range(1, 15)]
    tot = sum(w)
    w = [x / tot for x in w]
    r_true = 1.0 / sum(w[s - 1] * g ** (-s) for s in range(1, 15))       # Euler-Lotka for a geometric series
    last = est[-1]
    assert last[1] == pytest.approx(r_true, rel=0.08) and last[2] <= r_true * 1.02 and last[3] >= r_true * 0.98
    flat = RS.rt_cori([100.0] * 14, window=3)
    assert flat[-1][1] == pytest.approx(1.0, abs=0.1)


def test_poisson_upper_and_nowcast():
    assert RS.poisson_upper(10) == 15 and RS.poisson_upper(1) == 3 and RS.poisson_upper(0) == 0
    n = RS.nowcast_counts([6, 10, 12], [0.5, 0.9, 1.0])
    assert n[0] == (6, 12.0) and n[2] == (12, 12.0)


def test_the_sunday_start_epi_week_follows_the_mmwr_rule():
    import datetime as dt
    assert S.epi_week_sun(dt.date(2025, 1, 1)) == ("2025-SW01", dt.date(2024, 12, 29))
    assert S.epi_week_sun(dt.date(2024, 12, 28)) == ("2024-SW52", dt.date(2024, 12, 22))
    assert S.iso_week(dt.date(2025, 1, 1))[0] == "2025-W01" and S.iso_week(dt.date(2024, 12, 30))[0] == "2025-W01"


# ---------------------------------------------------------------- generated files
def test_the_ddl_runs_and_the_tsql_is_generated_from_the_dictionary(tmp_path):
    import sqlite3
    ddl.write_all(tmp_path / "a", "ansi")
    con = sqlite3.connect(":memory:")
    con.executescript((tmp_path / "a" / "01_tables.sql").read_text(encoding="utf-8"))
    names = {r[0] for r in con.execute("SELECT name FROM sqlite_master WHERE type = 'table'")}
    assert {t["name"] for t in ddl._tables()} <= names and {"IngestLog", "IngestQuarantine", "IngestTableCounts"} <= names
    for mon in (tmp_path / "a" / "02_monitoring.sql").read_text(encoding="utf-8").split(";"):
        if mon.strip() and ("SELECT" in mon):
            con.execute(mon).fetchall()
    ddl.write_all(tmp_path / "t", "tsql")
    proc = (tmp_path / "t" / "04_load_procedure.sql").read_text(encoding="utf-8")
    res = (tmp_path / "t" / "05_load_restricted_procedure.sql").read_text(encoding="utf-8")
    pub = [t["name"] for t in ddl._tables() if t["tier"] == "public"]
    assert all(f"OPENJSON(@Json, '$.Tables.{n}.Rows')" in proc for n in pub)
    assert "GenomicCaseResults" not in proc and "GenomicCaseResults" in res
    for must in ("CREATE OR ALTER PROCEDURE genomics.usp_LoadPayload", "ISJSON(@Json)", "SET XACT_ABORT ON", "Idempotency-Key must equal the PayloadId", "IngestQuarantine", "IsCurrent = 0"):
        assert must in proc
    assert "[Rule]" in (tmp_path / "t" / "02_payload_tables.sql").read_text(encoding="utf-8")     # reserved words are bracketed
    assert "NOT EXECUTED" in proc.splitlines()[0]
    perms = (tmp_path / "t" / "00_permissions.sql").read_text(encoding="utf-8")
    assert "DENY  SELECT ON SCHEMA::genomics_restricted TO genomics_analyst" in perms


FORBIDDEN_IN_TSQL = ["julianday", "substr(", "LIMIT ", " || ", "datetime('now')", "AUTOINCREMENT"]


def test_tsql_files_are_marked_translated_and_hold_no_sqlite_only_constructs(tmp_path):
    cookbook.write_sql(tmp_path)
    files = sorted((tmp_path / "tsql").rglob("*.sql"))
    assert len(files) >= 60
    for f in files:
        text = f.read_text(encoding="utf-8")
        assert text.startswith("-- TRANSLATED FOR SQL SERVER, NOT EXECUTED"), f.name
        body = "\n".join(l for l in text.splitlines() if not l.startswith("--"))
        for bad in FORBIDDEN_IN_TSQL:
            assert bad not in body, f"{f.name} contains {bad!r}"
        assert not re.search(r"SUM\(\s*CASE WHEN EXISTS", body), f"{f.name}: SQL Server forbids a subquery inside an aggregate"
        assert not re.search(r"\bAS\s+(Rule|Rank|Check|Key|Order|User|Index)\b", body), f"{f.name}: unbracketed reserved word as an alias"
        assert "genomics." in body or "genomics_restricted." in body or "dbo." in body, f.name
    for f in sorted((tmp_path / "ansi").rglob("*.sql")):
        text = f.read_text(encoding="utf-8")
        assert text.startswith("-- ANSI / SQLite dialect. Executed in tests")
        assert "genomics." not in text and "dbo." not in text
    day = (tmp_path / "tsql" / "analytics" / "time_onset_to_sample.sql").read_text(encoding="utf-8")
    assert "DATEDIFF(day" in day and "CONVERT(char(7)" in day
    view = (tmp_path / "tsql" / "views" / "vw_SormasLassaCases.sql").read_text(encoding="utf-8")
    assert "CREATE OR ALTER VIEW genomics.vw_SormasLassaCases AS" in view and "\nGO\n" in view


def test_the_macro_expansion_is_total_and_strict():
    for r in cookbook.REGISTRY.values() if cookbook.load_all() else []:
        if r.kind == "internal":
            continue
        for d in ("ansi", "tsql"):
            assert not re.search(r"\{[A-Z_]+(:[^{}]*)?\}", r.render(d)), r.id
    with pytest.raises(ValueError):
        sqlgen.render("SELECT {NOPE}", "ansi")


def test_the_catalog_points_every_computable_analytic_at_a_recipe():
    cat = catalog.load()
    assert catalog.validate(cat) == []
    assert cat["catalog_version"].split(".")[:2] == ["1", "2"] and cat["cookbook_version"]
    ids = set(cookbook.REGISTRY)
    for r in cat["analytics"]:
        for x in r["cookbook_ref"]:
            assert x in ids, (r["id"], x)
        if r["status"] in ("available", "needs_sormas"):
            assert r["cookbook_ref"], r["id"]
        else:
            assert r["cookbook_doc"].endswith("appendix-b-blocked-or-future-analytics")
    n = len([r for r in cat["analytics"] if r["status"] in ("available", "needs_sormas")])
    assert n == 82


def _same(a: Path, b: Path):
    assert a.is_file(), f"{a} is missing: regenerate with the command named in docs/davt/README.md"
    assert a.read_text(encoding="utf-8").replace("\r\n", "\n") == b.read_text(encoding="utf-8").replace("\r\n", "\n"), f"{a} is stale: regenerate it"


def test_the_committed_sql_docs_and_testdata_are_fresh(tmp_path):
    cookbook.write_sql(tmp_path / "sql")
    for f in sorted((tmp_path / "sql").rglob("*.sql")):
        _same(REPO / "sql" / f.relative_to(tmp_path / "sql"), f)
    ddl.write_all(tmp_path / "ddl_t", "tsql")
    ddl.write_all(tmp_path / "ddl_a", "ansi")
    for f in sorted((tmp_path / "ddl_t").glob("*.sql")):
        _same(REPO / "sql" / "tsql" / "ingest" / f.name, f)
    for f in sorted((tmp_path / "ddl_a").glob("*.sql")):
        _same(REPO / "sql" / "ansi" / "ddl" / f.name, f)
    (tmp_path / "cb.md").write_text(docs.generate(), encoding="utf-8")
    _same(REPO / "docs" / "davt" / "03_analytics_cookbook.md", tmp_path / "cb.md")
    (tmp_path / "cat.md").write_text(catalog.to_markdown(catalog.load()), encoding="utf-8")
    _same(REPO / "docs" / "analytics_catalog.md", tmp_path / "cat.md")
    S.write(tmp_path / "bundle")
    want = json.loads((REPO / "docs" / "davt" / "testdata" / "MANIFEST.json").read_text(encoding="utf-8"))["files"]
    got = json.loads((tmp_path / "bundle" / "MANIFEST.json").read_text(encoding="utf-8"))["files"]
    assert got == want, "the committed self-check manifest is stale: regenerate docs/davt/testdata"
    for f in sorted((tmp_path / "bundle" / "expected").glob("*.csv")):
        _same(REPO / "docs" / "davt" / "testdata" / "expected" / f.name, f)


def test_the_docs_exist_and_tell_the_truth_about_what_was_executed():
    d = REPO / "docs" / "davt"
    for n in ("README.md", "01_ingestion.md", "02_sormas_joins.md", "03_analytics_cookbook.md", "04_governance_disclosure.md"):
        assert (d / n).is_file(), n
    text = "\n".join((d / n).read_text(encoding="utf-8") for n in ("README.md", "01_ingestion.md", "02_sormas_joins.md", "03_analytics_cookbook.md"))
    assert "not executed" in text.lower() and "SQLite" in text
    assert not re.search(r"(?i)\bT-SQL\b[^.\n]{0,60}\b(was|were|has been|have been) (executed|tested|run) (on|against) SQL Server", text)


def test_the_cli_commands(tmp_path, capsys):
    from genosuv import cli
    assert cli.main(["davt-ddl", "--dialect", "ansi", "--out", str(tmp_path / "d")]) == 0
    assert cli.main(["davt-selfcheck", "--out", str(tmp_path / "b"), "--verify"]) == 0
    out = capsys.readouterr().out
    assert "every recipe matches" in out and (tmp_path / "b" / "expected").is_dir()


def test_the_future_contacts_view_is_a_comment_only_placeholder():
    p = REPO / "sql" / "tsql" / "views" / "FUTURE_contacts_placeholder.sql"
    text = p.read_text(encoding="utf-8")
    assert "NOT ACTIVE, NOT EXECUTABLE" in text and "PLACEHOLDER" in text
    assert all(l.startswith("--") or not l.strip() for l in text.splitlines()), "a placeholder must contain no executable statement"
