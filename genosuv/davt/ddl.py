"""DDL, the T-SQL load procedure, permissions and monitoring queries for DAVT, generated from the data dictionary.

`genosuv davt-ddl --dialect tsql|ansi --out DIR` writes them. Nothing here is copied by hand: the column lists come from
genosuv/data/davt/data_dictionary.json (itself generated from genosuv/davt/contract.py), so a new contract version regenerates the SQL.

Layout on the DAVT side
  schema genomics             public-tier tables (aggregates), the ingest log and the conformed views
  schema genomics_restricted  restricted-tier tables (case-level), readable by a small role only
  every payload table gets: RowId (surrogate key), IngestedAt, IsCurrent, IsDeleted, and a unique index on (PayloadId + the table's key).
  Rows of every payload are KEPT (history); IsCurrent = 1 marks the rows of the newest payload of a run. Dimension tables are loaded the same way:
  "type 1 with PayloadId history" = the current rows overwrite in meaning, the older rows stay for audit.

The T-SQL here is generated and reviewed but NOT executed in this project (no SQL Server was available). The ANSI dialect is executed in tests (SQLite).
"""
from __future__ import annotations

from pathlib import Path

from . import dictionary

LONG_TEXT = {"Caveat", "Definition", "Description", "Needs", "FutureSupportNeeds", "SormasFields", "DavtTables", "Question", "Grain", "RequiredTables", "RequiredColumns",
             "MinimumN", "StatisticalMethod", "Assumptions", "KnownBiases", "DisclosureRules", "RecommendedVisual", "QaChecks", "Pitfalls", "Observed", "Expected",
             "Rule", "MatchRule", "Genes", "Source", "Title", "Reason"}
COUNT_UNITS = {"samples", "genomes", "cases", "genome pairs", "cases or samples", "samples or genomes", "records"}
SCHEMA = {"public": "genomics", "restricted": "genomics_restricted"}


def _tables():
    return dictionary.dictionary()["tables"]


def _key_cols(t) -> set:
    return set(t["key"])


def _tsql_type(col, is_key: bool) -> str:
    ty = col["type"]
    if ty == "string":
        if col["name"] == "PayloadId":
            return "CHAR(36)"
        if is_key:
            return "NVARCHAR(128)"
        return "NVARCHAR(MAX)" if col["name"] in LONG_TEXT else "NVARCHAR(400)"
    return {"integer": "INT", "number": "FLOAT", "boolean": "BIT", "date": "DATE", "month": "CHAR(7)", "datetime": "DATETIME2(0)"}[ty]


def _ansi_type(col) -> str:
    return {"string": "TEXT", "integer": "INTEGER", "number": "REAL", "boolean": "INTEGER", "date": "TEXT", "month": "TEXT", "datetime": "TEXT"}[col["type"]]


def table_ddl(t, dialect: str) -> str:
    keys = _key_cols(t)
    name = t["name"]
    tsql = dialect == "tsql"
    sch = SCHEMA[t["tier"]] + "." if tsql else ""
    lines = []
    for c in t["columns"]:
        null = "NULL" if c["nullable"] else "NOT NULL"
        ty = _tsql_type(c, c["name"] in keys) if tsql else _ansi_type(c)
        if not tsql and c["name"] in keys and not c["nullable"]:
            null = "NOT NULL"
        nm = f"[{c['name']}]" if tsql else c["name"]
        lines.append(f"    {nm:<28}{ty:<15}{null}")
    if tsql:
        head = f"CREATE TABLE {sch}{name} (\n    RowId                       BIGINT IDENTITY(1,1) NOT NULL CONSTRAINT PK_{name} PRIMARY KEY,\n"
        tail = (f",\n    IngestedAt                  DATETIME2(0)   NOT NULL CONSTRAINT DF_{name}_IngestedAt DEFAULT SYSUTCDATETIME(),\n"
                f"    IsCurrent                   BIT            NOT NULL CONSTRAINT DF_{name}_IsCurrent DEFAULT 1,\n"
                f"    IsDeleted                   BIT            NOT NULL CONSTRAINT DF_{name}_IsDeleted DEFAULT 0\n);\n")
    else:
        head = f"CREATE TABLE {name} (\n    RowId                       INTEGER PRIMARY KEY AUTOINCREMENT,\n"
        tail = (",\n    IngestedAt                  TEXT NOT NULL DEFAULT (datetime('now')),\n"
                "    IsCurrent                   INTEGER NOT NULL DEFAULT 1,\n    IsDeleted                   INTEGER NOT NULL DEFAULT 0\n);\n")
    body = head + ",\n".join(lines) + tail
    key = ", ".join((f"[{k}]" for k in ["PayloadId"] + list(t["key"])) if tsql else ["PayloadId"] + list(t["key"]))
    if tsql:
        body += f"CREATE UNIQUE INDEX UX_{name}_Key ON {sch}{name} ({key});\n"
        body += f"CREATE INDEX IX_{name}_Current ON {sch}{name} (IsCurrent, RunId);\n"
    else:
        body += f"CREATE UNIQUE INDEX UX_{name}_Key ON {name} ({key});\nCREATE INDEX IX_{name}_Current ON {name} (IsCurrent, RunId);\n"
    return body


INGEST_TSQL = """CREATE TABLE genomics.IngestLog (
    PayloadId        CHAR(36)       NOT NULL CONSTRAINT PK_IngestLog PRIMARY KEY,
    PayloadKind      NVARCHAR(32)   NOT NULL,
    SchemaVersion    NVARCHAR(16)   NOT NULL,
    BatchId          NVARCHAR(128)  NULL,
    RunId            NVARCHAR(128)  NOT NULL,
    Supersedes       CHAR(36)       NULL,
    GeneratedAt      DATETIME2(0)   NULL,
    DataCutoff       CHAR(7)        NULL,
    GenosuvVersion   NVARCHAR(32)   NULL,
    ParamsHash       CHAR(64)       NULL,
    KAnonymity       INT            NULL,
    ReceivedAt       DATETIME2(0)   NOT NULL CONSTRAINT DF_IngestLog_ReceivedAt DEFAULT SYSUTCDATETIME(),
    Status           NVARCHAR(16)   NOT NULL,      -- loaded | rejected
    IsNewest         BIT            NULL,
    NQuarantined     INT            NOT NULL CONSTRAINT DF_IngestLog_NQ DEFAULT 0,
    Error            NVARCHAR(MAX)  NULL,
    SubmitterName         NVARCHAR(200) NULL,   -- who sent the payload (contact details of the sender, never of a patient): restrict SELECT on these columns
    SubmitterEmail        NVARCHAR(254) NULL,
    SubmitterOrganisation NVARCHAR(200) NULL,
    SubmitterRole         NVARCHAR(100) NULL,
    SubmitterConsentAt    DATETIME2(0)  NULL,   -- when the sender agreed to share these details
    RunInfoJson           NVARCHAR(MAX) NULL    -- Interface, OperatingSystem, PythonVersion and the settings that shape the numbers
);
CREATE TABLE genomics.IngestTableCounts (
    PayloadId        CHAR(36)       NOT NULL,
    TableName        NVARCHAR(128)  NOT NULL,
    NRows            INT            NOT NULL,
    NQuarantined     INT            NOT NULL CONSTRAINT DF_IngestTableCounts_NQ DEFAULT 0,
    CONSTRAINT PK_IngestTableCounts PRIMARY KEY (PayloadId, TableName)
);
CREATE TABLE genomics.IngestQuarantine (
    RowId            BIGINT IDENTITY(1,1) NOT NULL CONSTRAINT PK_IngestQuarantine PRIMARY KEY,
    PayloadId        CHAR(36)       NOT NULL,
    TableName        NVARCHAR(128)  NOT NULL,
    Reason           NVARCHAR(400)  NOT NULL,
    RowJson          NVARCHAR(MAX)  NOT NULL,
    QuarantinedAt    DATETIME2(0)   NOT NULL CONSTRAINT DF_IngestQuarantine_At DEFAULT SYSUTCDATETIME()
);
"""

INGEST_ANSI = """CREATE TABLE IngestLog (
    PayloadId        TEXT PRIMARY KEY,
    PayloadKind      TEXT NOT NULL,
    SchemaVersion    TEXT NOT NULL,
    BatchId          TEXT,
    RunId            TEXT NOT NULL,
    Supersedes       TEXT,
    GeneratedAt      TEXT,
    DataCutoff       TEXT,
    GenosuvVersion   TEXT,
    ParamsHash       TEXT,
    KAnonymity       INTEGER,
    ReceivedAt       TEXT NOT NULL,
    Status           TEXT NOT NULL,
    IsNewest         INTEGER,
    NQuarantined     INTEGER NOT NULL DEFAULT 0,
    Error            TEXT,
    SubmitterName         TEXT,
    SubmitterEmail        TEXT,
    SubmitterOrganisation TEXT,
    SubmitterRole         TEXT,
    SubmitterConsentAt    TEXT,
    RunInfoJson           TEXT
);
CREATE TABLE IngestTableCounts (
    PayloadId        TEXT NOT NULL,
    TableName        TEXT NOT NULL,
    NRows            INTEGER NOT NULL,
    NQuarantined     INTEGER NOT NULL DEFAULT 0,
    PRIMARY KEY (PayloadId, TableName)
);
CREATE TABLE IngestQuarantine (
    RowId            INTEGER PRIMARY KEY AUTOINCREMENT,
    PayloadId        TEXT NOT NULL,
    TableName        TEXT NOT NULL,
    Reason           TEXT NOT NULL,
    RowJson          TEXT NOT NULL,
    QuarantinedAt    TEXT NOT NULL DEFAULT (datetime('now'))
);
"""


def _count_cols(t) -> list:
    if not any(c["name"] == "Suppressed" for c in t["columns"]):
        return []
    return [c["name"] for c in t["columns"] if c["type"] == "integer" and (c.get("unit") or "") in COUNT_UNITS]


def bad_predicate(t, alias: str = "r") -> tuple:
    """(predicate, reason) pairs that make a row unfit to load: the DAVT-side safeguard behind GenoSuv's own disclosure control."""
    out = []
    for c in _count_cols(t):
        a = f"{alias}.{c}"
        out.append((f"{a} < 0", f"{c} is negative"))
        out.append((f"{alias}.Suppressed = 1 AND {a} IS NOT NULL", f"{c} has a value on a Suppressed row (a withheld cell must be NULL)"))
        out.append((f"{alias}.Suppressed = 0 AND {alias}.Pooled = 0 AND {a} BETWEEN 1 AND @K - 1", f"{c} is a small cell (1 to k-1) shown without being pooled or suppressed"))
    return tuple(out)


def _with_clause(t, indent: str = "        ") -> str:
    parts = []
    for c in t["columns"]:
        ty = _tsql_type(c, c["name"] in _key_cols(t))
        if c["type"] == "string" and c["name"] != "PayloadId" and "MAX" not in ty:
            ty = "NVARCHAR(MAX)" if c["name"] in LONG_TEXT else ty
        parts.append(f"{indent}[{c['name']}]".ljust(len(indent) + 30) + f"{ty:<15}'$.{c['name']}'")
    return ",\n".join(parts)


def load_procedure_tsql(tier: str = "public") -> str:
    """The T-SQL load procedure for one tier. Generated, NOT executed here."""
    tables = [t for t in _tables() if t["tier"] == tier]
    sch = SCHEMA[tier]
    kind = "PublicAggregate" if tier == "public" else "RestrictedCaseLevel"
    proc = "usp_LoadPayload" if tier == "public" else "usp_LoadRestrictedPayload"
    ingest = "genomics"
    L = [f"-- Load one {kind} payload (the JSON envelope exactly as sent by GenoSuv) into {sch}.*   TRANSLATED / GENERATED, NOT EXECUTED in this project.",
         "-- Idempotent: the same PayloadId a second time changes nothing and returns 'duplicate'.",
         "-- Atomic: one transaction; a payload is loaded completely or not at all. Bad rows are quarantined (not loaded) and counted, never silently dropped.",
         "-- Supersession: the rows of older payloads of the same RunId are flipped to IsCurrent = 0 in the same transaction, when this payload is the newest by GeneratedAt.",
         "GO",
         f"CREATE OR ALTER PROCEDURE {sch}.{proc}",
         "    @Json NVARCHAR(MAX),",
         "    @IdempotencyKey NVARCHAR(64) = NULL",
         "AS",
         "BEGIN",
         "    SET NOCOUNT ON;",
         "    SET XACT_ABORT ON;",
         "    IF ISJSON(@Json) <> 1 THROW 50001, 'The body is not valid JSON.', 1;",
         "    DECLARE @PayloadId     CHAR(36)     = JSON_VALUE(@Json, '$.PayloadId');",
         "    DECLARE @Kind          NVARCHAR(32) = JSON_VALUE(@Json, '$.PayloadKind');",
         "    DECLARE @SchemaVersion NVARCHAR(16) = JSON_VALUE(@Json, '$.SchemaVersion');",
         "    DECLARE @RunId         NVARCHAR(128)= JSON_VALUE(@Json, '$.RunId');",
         "    DECLARE @GeneratedAt   DATETIME2(0) = TRY_CONVERT(DATETIME2(0), JSON_VALUE(@Json, '$.GeneratedAt'), 127);",
         "    DECLARE @K             INT          = TRY_CAST(JSON_VALUE(@Json, '$.KAnonymity') AS INT);",
         "    IF @PayloadId IS NULL OR @RunId IS NULL OR @Kind IS NULL OR @SchemaVersion IS NULL THROW 50002, 'Envelope fields PayloadId, RunId, PayloadKind and SchemaVersion are required.', 1;",
         f"    IF @Kind <> N'{kind}' THROW 50003, 'This procedure loads {kind} payloads only. Send the other kind to the other procedure.', 1;",
         "    IF TRY_CAST(LEFT(@SchemaVersion, CHARINDEX('.', @SchemaVersion + '.') - 1) AS INT) <> 1 THROW 50004, 'Unsupported SchemaVersion major. This procedure understands 1.x.', 1;",
         "    IF @IdempotencyKey IS NOT NULL AND @IdempotencyKey <> @PayloadId THROW 50005, 'Idempotency-Key must equal the PayloadId.', 1;",
         "    IF @K IS NULL OR @K < 2 THROW 50006, 'KAnonymity must be an integer of at least 2.', 1;",
         f"    IF EXISTS (SELECT 1 FROM {ingest}.IngestLog WHERE PayloadId = @PayloadId AND Status = N'loaded')",
         "    BEGIN",
         "        SELECT @PayloadId AS PayloadId, N'duplicate' AS [Status];",
         "        RETURN;",
         "    END;",
         "    DECLARE @IsNewest BIT = CASE WHEN EXISTS (SELECT 1 FROM " + ingest + ".IngestLog",
         "                                              WHERE RunId = @RunId AND PayloadKind = @Kind AND Status = N'loaded' AND GeneratedAt > @GeneratedAt) THEN 0 ELSE 1 END;",
         "    DECLARE @NQ INT = 0, @n INT;",
         "    BEGIN TRANSACTION;",
         f"        INSERT INTO {ingest}.IngestLog (PayloadId, PayloadKind, SchemaVersion, BatchId, RunId, Supersedes, GeneratedAt, DataCutoff, GenosuvVersion, ParamsHash, KAnonymity, Status, IsNewest,",
         "                SubmitterName, SubmitterEmail, SubmitterOrganisation, SubmitterRole, SubmitterConsentAt, RunInfoJson)",
         "        VALUES (@PayloadId, @Kind, @SchemaVersion, JSON_VALUE(@Json, '$.BatchId'), @RunId, JSON_VALUE(@Json, '$.Supersedes'), @GeneratedAt, JSON_VALUE(@Json, '$.DataCutoff'),",
         "                JSON_VALUE(@Json, '$.GenosuvVersion'), JSON_VALUE(@Json, '$.ParamsHash'), @K, N'loaded', @IsNewest,",
         "                JSON_VALUE(@Json, '$.Submitter.Name'), JSON_VALUE(@Json, '$.Submitter.Email'), JSON_VALUE(@Json, '$.Submitter.Organisation'), JSON_VALUE(@Json, '$.Submitter.Role'),",
         "                TRY_CONVERT(DATETIME2(0), JSON_VALUE(@Json, '$.Submitter.RecordedAt'), 127), JSON_QUERY(@Json, '$.RunInfo'));",
         ""]
    for ti, t in enumerate(tables):
        tmp = f"#r{ti}"          # one temp table name per table: SQL Server rejects the same #name created twice in one procedure
        n = t["name"]
        cols = [c["name"] for c in t["columns"]]
        bad = bad_predicate(t)
        L += [f"        -- {n}",
              f"        IF JSON_QUERY(@Json, '$.Tables.{n}.Rows') IS NOT NULL",
              "        BEGIN",
              "            SELECT j.[value] AS RowJson, w.*",
              f"            INTO {tmp}",
              f"            FROM OPENJSON(@Json, '$.Tables.{n}.Rows') AS j",
              "            CROSS APPLY OPENJSON(j.[value]) WITH (",
              _with_clause(t, "                "),
              "            ) AS w;"]
        if bad:
            cond = "\n                 OR ".join(f"({p.replace('r.', 'r.')})" for p, _ in bad)
            reason = "CASE\n" + "".join(f"                     WHEN {p} THEN N'{why}'\n" for p, why in bad) + "                   END"
            L += [f"            INSERT INTO {ingest}.IngestQuarantine (PayloadId, TableName, Reason, RowJson)",
                  f"            SELECT @PayloadId, N'{n}', {reason}, r.RowJson",
                  f"            FROM {tmp} AS r",
                  f"            WHERE {cond};",
                  "            SET @n = @@ROWCOUNT; SET @NQ = @NQ + @n;",
                  f"            INSERT INTO {sch}.{n} ({', '.join('[' + c + ']' for c in cols)}, IsCurrent)",
                  f"            SELECT {', '.join('r.[' + c + ']' for c in cols)}, @IsNewest",
                  f"            FROM {tmp} AS r",
                  f"            WHERE NOT ({cond});"]
        else:
            L += [f"            SET @n = 0;",
                  f"            INSERT INTO {sch}.{n} ({', '.join('[' + c + ']' for c in cols)}, IsCurrent)",
                  f"            SELECT {', '.join('r.[' + c + ']' for c in cols)}, @IsNewest",
                  f"            FROM {tmp} AS r;"]
        L += [f"            INSERT INTO {ingest}.IngestTableCounts (PayloadId, TableName, NRows, NQuarantined)",
              f"            SELECT @PayloadId, N'{n}', (SELECT COUNT(*) FROM {tmp}), ISNULL(@n, 0);",
              f"            DROP TABLE {tmp};",
              "        END;",
              ""]
    L += ["        -- supersession: older payloads of the same run stop being current (only when this payload is the newest)",
          "        IF @IsNewest = 1",
          "        BEGIN"]
    for t in tables:
        L.append(f"            UPDATE {sch}.{t['name']} SET IsCurrent = 0 WHERE RunId = @RunId AND PayloadId <> @PayloadId AND IsCurrent = 1;")
    L += ["        END;",
          f"        UPDATE {ingest}.IngestLog SET NQuarantined = @NQ WHERE PayloadId = @PayloadId;",
          "    COMMIT TRANSACTION;",
          "    SELECT @PayloadId AS PayloadId, N'accepted' AS [Status], @NQ AS NQuarantined;",
          "END;",
          "GO",
          ""]
    return "\n".join(L)


PERMISSIONS_TSQL = """-- Roles and permissions for the genomics schemas.   GENERATED, NOT EXECUTED in this project.
-- Principle: the public-tier tables can be read by analysts; the restricted tier (case-level) only by a small named role; nobody reads IngestQuarantine
-- except the data engineers (it holds rejected rows as they arrived).
IF SCHEMA_ID(N'genomics') IS NULL EXEC (N'CREATE SCHEMA genomics');
IF SCHEMA_ID(N'genomics_restricted') IS NULL EXEC (N'CREATE SCHEMA genomics_restricted');
GO
CREATE ROLE genomics_loader;             -- the service account that receives payloads (executes the load procedures)
CREATE ROLE genomics_analyst;            -- builds the public analytics and views
CREATE ROLE genomics_public_reader;      -- the public visualisation reads views only
CREATE ROLE genomics_restricted_reader;  -- named people who may see case-level genomic results next to SORMAS
GO
GRANT EXECUTE ON genomics.usp_LoadPayload TO genomics_loader;
GRANT EXECUTE ON genomics_restricted.usp_LoadRestrictedPayload TO genomics_loader;
GRANT SELECT, INSERT, UPDATE ON SCHEMA::genomics TO genomics_loader;
GRANT SELECT, INSERT, UPDATE ON SCHEMA::genomics_restricted TO genomics_loader;
GRANT SELECT ON SCHEMA::genomics TO genomics_analyst;
DENY  SELECT ON genomics.IngestQuarantine TO genomics_analyst;
DENY  SELECT (SubmitterName, SubmitterEmail) ON genomics.IngestLog TO genomics_analyst;       -- contact details of the sender: data engineers only
DENY  SELECT ON SCHEMA::genomics_restricted TO genomics_analyst;
DENY  SELECT ON SCHEMA::genomics TO genomics_public_reader;       -- the public layer sees only the published views below
DENY  SELECT ON SCHEMA::genomics_restricted TO genomics_public_reader;
GRANT SELECT ON SCHEMA::genomics_restricted TO genomics_restricted_reader;
GO
-- The public visualisation gets SELECT on the PUBLISHED views only (create them in a schema such as genomics_public and GRANT SELECT on each).
-- Never grant genomics_public_reader access to genomics_restricted, to SORMAS tables, or to any view that joins them without disclosure control
-- (see docs/davt/04_governance_disclosure.md).
-- Restricted payload endpoint: authenticate separately; the account that executes usp_LoadRestrictedPayload should not be the public endpoint's account.
"""


def monitoring(dialect: str) -> str:
    """Monitoring queries over the ingest log. Both dialects are valid; the ANSI ones run in SQLite in tests."""
    t = dialect == "tsql"
    g = "genomics." if t else ""
    cur = "SYSUTCDATETIME()" if t else "datetime('now')"
    days = (lambda a, b: f"DATEDIFF(day, {a}, {b})") if t else (lambda a, b: f"CAST(ROUND(julianday({b}) - julianday({a})) AS INTEGER)")
    hdr = ("-- Monitoring queries for the DAVT ingest. " + ("TRANSLATED FOR SQL SERVER, NOT EXECUTED.\n" if t else "ANSI / SQLite dialect (executed in tests).\n"))
    return hdr + f"""
-- M1. Runs whose newest public payload is older than 35 days (late or missing payload). Set the threshold to your sequencing cadence.
SELECT RunId, MAX(GeneratedAt) AS LastGeneratedAt, {days('MAX(GeneratedAt)', cur)} AS DaysSince
FROM {g}IngestLog
WHERE Status = 'loaded' AND PayloadKind = 'PublicAggregate'
GROUP BY RunId
HAVING {days('MAX(GeneratedAt)', cur)} > 35;

-- M2. Version drift: payloads whose schema minor version differs from the newest seen (a sender upgraded, or a stale sender is still running).
SELECT SchemaVersion, COUNT(*) AS NPayloads, MAX(GeneratedAt) AS LastSeen
FROM {g}IngestLog
WHERE Status = 'loaded'
GROUP BY SchemaVersion
ORDER BY SchemaVersion DESC;

-- M3. Row-count anomalies: a table whose row count moved more than 50 % against the previous payload of the same run (investigate before publishing).
WITH c AS (
    SELECT l.RunId, l.PayloadId, l.GeneratedAt, k.TableName, k.NRows,
           LAG(k.NRows) OVER (PARTITION BY l.RunId, k.TableName ORDER BY l.GeneratedAt) AS PrevRows
    FROM {g}IngestLog AS l
    JOIN {g}IngestTableCounts AS k ON k.PayloadId = l.PayloadId
    WHERE l.Status = 'loaded' AND l.PayloadKind = 'PublicAggregate'
)
SELECT RunId, PayloadId, TableName, PrevRows, NRows
FROM c
WHERE PrevRows IS NOT NULL AND PrevRows > 0
  AND ABS(NRows - PrevRows) * 2 > PrevRows
ORDER BY RunId, TableName;

-- M4. Reconciliation checks that failed in the newest payload of each run (GenoSuv writes one row per check into GenomicDataQualityChecks).
SELECT q.RunId, q.CheckId, q.Description, q.TableName, q.Result, q.Observed, q.Expected
FROM {g}GenomicDataQualityChecks AS q
WHERE q.IsCurrent = 1 AND q.IsDeleted = 0 AND q.Result <> 'pass'
ORDER BY q.RunId, q.CheckId;

-- M5. Rows quarantined on load (defence in depth behind GenoSuv's own disclosure control). Anything here needs a human look.
SELECT PayloadId, TableName, Reason, COUNT(*) AS NRows
FROM {g}IngestQuarantine
GROUP BY PayloadId, TableName, Reason
ORDER BY PayloadId, TableName;
"""


def write_all(out, dialect: str) -> list:
    """Write the generated SQL files and return their paths."""
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    tables = _tables()
    files = {}
    if dialect == "tsql":
        pub = [t for t in tables if t["tier"] == "public"]
        res = [t for t in tables if t["tier"] == "restricted"]
        hdr = "-- GENERATED by `genosuv davt-ddl --dialect tsql` from data_dictionary.json. TRANSLATED / GENERATED FOR SQL SERVER, NOT EXECUTED in this project.\n"
        files["00_permissions.sql"] = hdr + PERMISSIONS_TSQL
        files["01_ingest_tables.sql"] = hdr + "IF SCHEMA_ID(N'genomics') IS NULL EXEC (N'CREATE SCHEMA genomics');\nGO\n" + INGEST_TSQL
        files["02_payload_tables.sql"] = hdr + "".join(f"-- {t['name']}: {t['grain']}\n{table_ddl(t, 'tsql')}\n" for t in pub)
        files["03_restricted_tables.sql"] = (hdr + "IF SCHEMA_ID(N'genomics_restricted') IS NULL EXEC (N'CREATE SCHEMA genomics_restricted');\nGO\n"
                                             + "".join(f"-- {t['name']}: {t['grain']}\n{table_ddl(t, 'tsql')}\n" for t in res))
        files["04_load_procedure.sql"] = hdr + load_procedure_tsql("public")
        files["05_load_restricted_procedure.sql"] = hdr + load_procedure_tsql("restricted")
        files["06_monitoring.sql"] = monitoring("tsql")
    elif dialect == "ansi":
        hdr = "-- GENERATED by `genosuv davt-ddl --dialect ansi` from data_dictionary.json. SQLite-compatible; executed in tests.\n"
        files["01_tables.sql"] = hdr + "".join(f"-- {t['name']}: {t['grain']}\n{table_ddl(t, 'ansi')}\n" for t in tables) + "\n" + INGEST_ANSI
        files["02_monitoring.sql"] = monitoring("ansi")
    else:
        raise ValueError("dialect must be tsql or ansi")
    paths = []
    for name, text in files.items():
        p = out / name
        p.write_text(text, encoding="utf-8", newline="\n")
        paths.append(p)
    return paths
