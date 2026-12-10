"""Schema 1.5.0 and 1.6.0 payloads loaded by the generated T-SQL load procedures on SQL Server LocalDB (scratch database, dropped afterwards)."""
import json
import sys
import uuid
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).parent))
from genosuv.davt import export  # noqa: E402
from test_e2e_1_6 import _run as _make_run  # noqa: E402
from test_restricted_recipes_tsql import REPO, _run, _table  # noqa: E402

pytestmark = pytest.mark.skipif(not __import__("shutil").which("sqlcmd"), reason="sqlcmd (SQL Server tools) is not installed")


def test_new_tables_load_and_count_on_sql_server(tmp_path):
    db = "GenoSuvE2E_" + uuid.uuid4().hex[:8]
    try:
        _run(None, f"CREATE DATABASE {db}")
    except AssertionError:
        pytest.skip("SQL Server LocalDB is not available")
    try:
        for f in ("01_ingest_tables", "02_payload_tables", "03_restricted_tables", "04_load_procedure", "05_load_restricted_procedure", "00_permissions"):
            _run(db, file=REPO / "sql" / "tsql" / "ingest" / f"{f}.sql")
        res = _make_run(tmp_path)
        sub = {"name": "Ada Obi", "email": "ada.obi@lab.example.org", "organisation": "Example Reference Laboratory", "consent": True}
        pub = export.export(res, tmp_path / "o", submitter=sub, interface="web interface")
        rst = export.export(res, tmp_path / "r", tier="restricted", confirm_restricted=True, submitter=sub)
        for r, proc in ((pub, "genomics.usp_LoadPayload"), (rst, "genomics_restricted.usp_LoadRestrictedPayload")):
            j = (Path(r["folder"]) / "envelope.json").read_text(encoding="utf-8")
            pid = json.loads(j)["PayloadId"]
            f = tmp_path / f"load_{pid}.sql"
            f.write_text("SET NOCOUNT ON;" + chr(10) + "DECLARE @j NVARCHAR(MAX) = N'" + j.replace("'", "''") + "';" + chr(10)
                         + f"EXEC {proc} @Json=@j, @IdempotencyKey=N'{pid}';" + chr(10), encoding="utf-8")
            out = _run(db, file=f)
            assert "accepted" in out and _table(out)[0]["NQuarantined"] == "0", out
        env = json.loads((Path(pub["folder"]) / "envelope.json").read_text(encoding="utf-8"))
        for t in ("GenomicCoverageTrack", "GenomicTreeNodes", "GenomicLabPerformance", "GenomicTreeInfo"):
            n = int(_table(_run(db, f"SELECT COUNT(*) AS n FROM genomics.{t}"))[0]["n"])
            assert n == len(env["Tables"][t]["Rows"]) > 0, t
        who = _table(_run(db, "SELECT SubmitterName, SubmitterOrganisation, RunInfoJson FROM genomics.IngestLog WHERE PayloadKind = N'PublicAggregate'"))[0]
        assert who["SubmitterName"] == "Ada Obi" and who["SubmitterOrganisation"] == "Example Reference Laboratory" and "web interface" in who["RunInfoJson"]
        n = int(_table(_run(db, "SELECT COUNT(*) AS n FROM genomics_restricted.GenomicCaseResults WHERE TreeTipId IS NOT NULL AND SequencingLab IS NOT NULL"))[0]["n"])
        assert n > 0
    finally:
        try:
            _run(None, f"ALTER DATABASE {db} SET SINGLE_USER WITH ROLLBACK IMMEDIATE; DROP DATABASE {db}")
        except AssertionError:
            pass
