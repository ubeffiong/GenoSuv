"""The restricted SQL recipes (sql/tsql/restricted), executed on SQL Server LocalDB against a mock SORMAS table with planted truth.
Skipped when sqlcmd or LocalDB is not available. Creates and drops a scratch database; touches nothing else."""
import datetime as dt
import json
import math
import os
import shutil
import subprocess
import sys
import uuid
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).parent))
from genosuv import metadata  # noqa: E402
from genosuv.davt import export  # noqa: E402
from test_davt_tables import _rows, _write  # noqa: E402

REPO = Path(__file__).parent.parent
SERVER = r"(localdb)\MSSQLLocalDB"
pytestmark = pytest.mark.skipif(not shutil.which("sqlcmd"), reason="sqlcmd (SQL Server tools) is not installed")


def _run(db, sql=None, file=None, tmp=None):
    cmd = ["sqlcmd", "-S", SERVER, "-E", "-C", "-b", "-s", "|", "-W"] + (["-d", db] if db else [])
    cmd += ["-i", str(file)] if file else ["-Q", sql]
    p = subprocess.run(cmd, capture_output=True, text=True, encoding="utf-8", errors="replace", timeout=300)
    assert p.returncode == 0, (p.stdout + p.stderr)[:1500]
    return p.stdout


def _table(out):
    lines = [x for x in out.splitlines() if x.strip() and not x.startswith("(") and not set(x.strip()) <= set("-|")]
    hdr = [h.strip() for h in lines[0].split("|")]
    return [dict(zip(hdr, [v.strip() for v in ln.split("|")])) for ln in lines[1:]]


def _sq(v):
    return "NULL" if v is None else "N'" + str(v).replace("'", "''") + "'"


@pytest.fixture(scope="module")
def world(tmp_path_factory):
    tmp = tmp_path_factory.mktemp("rec")
    db = "GenoSuvRecipes_" + uuid.uuid4().hex[:8]
    try:
        _run(None, f"CREATE DATABASE {db}")
    except AssertionError:
        pytest.skip("SQL Server LocalDB is not available")
    for f in ("01_ingest_tables", "02_payload_tables", "03_restricted_tables", "04_load_procedure", "05_load_restricted_procedure", "00_permissions"):
        _run(db, file=REPO / "sql" / "tsql" / "ingest" / f"{f}.sql")
    rows = _rows(n=120)
    for i, r in enumerate(rows):
        r["lab_number"] = f"LAB{i:03d}"
        if i % 4:
            r["epid_number"] = f"NIG-BAU-BAU-23-{i:03d}"
    res = _write(tmp, rows)
    # SORMAS: cases 0..99 exist (100..119 are not in SORMAS); planted anomalies
    sorm = []
    for i, r in enumerate(rows[:100]):
        d = dt.date.fromisoformat(r["collection_date"])
        died = (i % 5 in (0, 1)) if r["lineage"] == "III" else (i % 10 == 0)
        sorm.append({"CaseId": i + 1, "Epid": r.get("epid_number") or f"NIG-OTH-{i:03d}", "Disease": "Lassa", "Report": d + dt.timedelta(days=3),
                     "Sex": ["Male", "Female"][(i // 2) % 2], "AgeGroup": f"{(int(r['age']) // 20) * 20}+", "Outcome": "Deceased" if died else "Recovered", "Class": "Confirmed",
                     "Sample": r["lab_number"], "Collected": d, "Test": "Positive"})
    sorm[7 - 0]["Epid"] = "NIG-BAU-BAU-23-XXX"                   # row 7: its EPID is not in SORMAS (the sheet says ...-007)
    sorm[11]["Disease"] = "Measles"                              # row 11: the EPID belongs to a case of another disease
    sorm[13]["Test"] = "Negative"                                # row 13: a genome for a negative case
    sorm[14]["Collected"] = sorm[14]["Collected"] + dt.timedelta(days=70)    # row 14: collection month differs
    sorm[10]["Sample"], sorm[9]["Sample"] = "LAB009", "LAB010"   # rows 9 and 10: EPID and lab number point at each other's case
    ddl = ("CREATE TABLE dbo.SORMASIndividualCases (CaseId INT, EpidNumber NVARCHAR(64), Disease NVARCHAR(32), DateOfReport DATE, DateOfOnset DATE, Sex NVARCHAR(16), "
           "AgeGroup NVARCHAR(16), CaseOutcome NVARCHAR(32), CaseClassification NVARCHAR(32), FieldSampleNumber NVARCHAR(64), DateSampleCollected DATE, "
           "PathogenTestResult NVARCHAR(32), IsDeleted BIT NOT NULL DEFAULT 0);\n")
    ins = "".join(f"INSERT dbo.SORMASIndividualCases (CaseId, EpidNumber, Disease, DateOfReport, Sex, AgeGroup, CaseOutcome, CaseClassification, FieldSampleNumber, DateSampleCollected, "
                  f"PathogenTestResult) VALUES ({s['CaseId']}, {_sq(s['Epid'])}, {_sq(s['Disease'])}, '{s['Report']}', {_sq(s['Sex'])}, {_sq(s['AgeGroup'])}, {_sq(s['Outcome'])}, "
                  f"{_sq(s['Class'])}, {_sq(s['Sample'])}, '{s['Collected']}', {_sq(s['Test'])});\n" for s in sorm)
    f = tmp / "sormas.sql"
    f.write_text(ddl + ins, encoding="utf-8")
    _run(db, file=f)
    r = export.export(res, tmp / "o", tier="restricted", confirm_restricted=True)
    j = (Path(r["folder"]) / "envelope.json").read_text(encoding="utf-8")
    pid = json.loads(j)["PayloadId"]
    f = tmp / "load.sql"
    f.write_text("SET NOCOUNT ON;\nDECLARE @j NVARCHAR(MAX) = N'" + j.replace("'", "''") + f"';\nEXEC genomics_restricted.usp_LoadRestrictedPayload @Json=@j, @IdempotencyKey=N'{pid}';\n", encoding="utf-8")
    out = _run(db, file=f)
    assert "accepted" in out and _table(out)[0]["NQuarantined"] == "0"
    _run(db, file=REPO / "sql" / "tsql" / "restricted" / "00_linked_cases.sql")
    yield {"db": db, "rows": rows, "sorm": sorm}
    try:
        _run(None, f"ALTER DATABASE {db} SET SINGLE_USER WITH ROLLBACK IMMEDIATE; DROP DATABASE {db}")
    except AssertionError:
        pass


def _recipe(world, name, sub=None):
    text = (REPO / "sql" / "tsql" / "restricted" / name).read_text(encoding="utf-8")
    for a, b in (sub or {}).items():
        text = text.replace(a, b)
    f = Path(os.environ.get("TEMP", ".")) / f"recipe_{uuid.uuid4().hex[:6]}.sql"
    f.write_text(text, encoding="utf-8")
    try:
        return _table(_run(world["db"], file=f))
    finally:
        f.unlink(missing_ok=True)


def test_match_rate_follows_epid_first_then_lab_number_and_withholds_small_counts(world):
    got = {r["CollectionMonth"]: r for r in _recipe(world, "01_link_match_rate.sql")}
    rows, sorm = world["rows"], world["sorm"]
    exp = {}
    for i, r in enumerate(rows):
        m = r["collection_date"][:7]
        e = exp.setdefault(m, {"n": 0, "linked": 0})
        e["n"] += 1
        s = sorm[i] if i < 100 else None
        epid = r.get("epid_number")
        by_epid = s is not None and epid and s["Epid"] == epid and s["Disease"] == "Lassa"
        by_lab = False
        if not by_epid and s is not None or (s is None):
            matches = [x for x in sorm if x["Sample"] == r["lab_number"] and x["Disease"] == "Lassa"]
            by_lab = len({x["CaseId"] for x in matches}) == 1 and not by_epid
        e["linked"] += bool(by_epid or by_lab)
    assert set(got) == set(exp)
    for m, e in exp.items():
        g = got[m]
        assert int(g["NResults"]) == e["n"]
        hidden = e["n"] < 5 or 0 < e["linked"] < 5 or 0 < e["n"] - e["linked"] < 5
        if g["Withheld"] == "0":
            assert int(g["NLinked"]) == e["linked"], (m, g, e)
        else:
            assert g["NLinked"] == "NULL" and g["ShareLinked"] == "NULL"
        assert (g["Withheld"] == "1") or not hidden


def test_exceptions_list_the_planted_problems(world):
    ex = _recipe(world, "02_reconciliation_exceptions.sql")
    by = {}
    for e in ex:
        by.setdefault(e["ExceptionType"], set()).add(e["CaseKey"])
    rows = world["rows"]
    assert "NIG-BAU-BAU-23-007" in by["EPID_NOT_IN_SORMAS"]
    assert "NIG-BAU-BAU-23-011" in by["NOT_A_LASSA_CASE"]
    assert "NIG-BAU-BAU-23-013" in by["GENOME_FOR_NEGATIVE_CASE"]
    assert "NIG-BAU-BAU-23-014" in by["COLLECTION_MONTH_DIFFERS"]
    assert {"NIG-BAU-BAU-23-009", "NIG-BAU-BAU-23-010"} <= by["EPID_AND_LAB_NUMBER_DISAGREE"]
    assert {r.get("epid_number") for r in rows[100:] if r.get("epid_number")} <= by["EPID_NOT_IN_SORMAS"]      # the 20 results that never reached SORMAS


def test_adjusted_outcome_matches_a_python_mantel_haenszel(world):
    got = _recipe(world, "03_outcome_by_lineage_adjusted.sql")[0]
    strata = {}
    rows, sorm = world["rows"], world["sorm"]
    linked = []
    for i, r in enumerate(rows):
        s = sorm[i] if i < 100 else None
        epid = r.get("epid_number")
        c = s if (s and epid and s["Epid"] == epid and s["Disease"] == "Lassa") else None
        if c is None:
            m = [x for x in sorm if x["Sample"] == r["lab_number"] and x["Disease"] == "Lassa"]
            if len({x["CaseId"] for x in m}) == 1 and not (s and epid and s["Epid"] == epid and s["Disease"] == "Lassa"):
                c = m[0]
        if c is not None and r["genome_status"] in ("PASS", "PARTIAL"):
            linked.append((r["lineage"], c))
    for lin, c in linked:
        k = (c["AgeGroup"], c["Sex"])
        t = strata.setdefault(k, [0, 0, 0, 0])
        died = c["Outcome"] == "Deceased"
        exposed = lin == "III"
        t[(0 if died else 1) if exposed else (2 if died else 3)] += 1
    R = S = PR = PSQR = QS = 0.0
    for a, b, c_, d in strata.values():
        n = a + b + c_ + d
        R += a * d / n
        S += b * c_ / n
        PR += (a + d) / n * (a * d / n)
        PSQR += (a + d) / n * (b * c_ / n) + (b + c_) / n * (a * d / n)
        QS += (b + c_) / n * (b * c_ / n)
    orr = R / S
    se = math.sqrt(PR / (2 * R * R) + PSQR / (2 * R * S) + QS / (2 * S * S))
    assert float(got["MantelHaenszelOR"]) == pytest.approx(orr, rel=1e-3)
    assert float(got["Lo95"]) == pytest.approx(math.exp(math.log(orr) - 1.96 * se), rel=1e-3)
    assert float(got["Hi95"]) == pytest.approx(math.exp(math.log(orr) + 1.96 * se), rel=1e-3)
    assert orr > 1                                               # the planted truth: lineage III is associated with death
    assert int(got["NExposed"]) + int(got["NOther"]) == len([1 for lin, c in linked if c["Outcome"] in ("Deceased", "Recovered")])


def test_sequenced_vs_all_cases_counts_match(world):
    got = {r["ReportMonth"]: r for r in _recipe(world, "04_sequenced_vs_all_cases.sql")}
    sorm = world["sorm"]
    by = {}
    for s in sorm:
        if s["Disease"] != "Lassa":
            continue
        by.setdefault(str(s["Report"])[:7], []).append(s)
    assert set(got) == set(by)
    for m, cs in by.items():
        g = got[m]
        assert int(g["NCases"]) == len(cs)
        if g["Withheld"] == "0":
            assert int(g["NDeadAll"]) == sum(c["Outcome"] == "Deceased" for c in cs)
        else:
            assert g["NSequenced"] == "NULL"
