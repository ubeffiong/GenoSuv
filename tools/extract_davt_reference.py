"""Read the SORMAS reference lists from DAVT's SecureNigeria database and write them into GenoSuv's data folder.

Read-only. It reads names only: Nigerian states, local government areas (LGAs), wards (SORMAS 'communities') and the SORMAS disease names with their
reporting indicator. It never reads a case, a person or a sample. The connection string comes from the environment (GENOSUV_DAVT_DB), is never written
to a file, and the server name does not go into the repository.

    set GENOSUV_DAVT_DB=Server=...;Initial Catalog=SecureNigeria;Integrated Security=true;TrustServerCertificate=True;
    python tools/extract_davt_reference.py

Writes genosuv/data/geo/ng_admin.tsv (state, lga, ward) and genosuv/data/davt/davt_diseases.tsv (sormas_disease, indicator_code, display_name).
"""
from __future__ import annotations

import csv
import os
import sys
from pathlib import Path

import pyodbc

ROOT = Path(__file__).resolve().parent.parent
GEO = ROOT / "genosuv" / "data" / "geo" / "ng_admin.tsv"
DIS = ROOT / "genosuv" / "data" / "davt" / "davt_diseases.tsv"


def connect():
    raw = os.environ.get("GENOSUV_DAVT_DB", "").strip()
    if not raw:
        sys.exit("set GENOSUV_DAVT_DB to the database connection string first")
    if "driver=" not in raw.lower():
        drivers = [d for d in pyodbc.drivers() if d.startswith("ODBC Driver") and "SQL Server" in d]
        raw = "DRIVER={" + (sorted(drivers)[-1] if drivers else "SQL Server") + "};" + raw.replace("MultipleActiveResultSets=True;", "")
        raw = raw.replace("TrustServerCertificate=True", "TrustServerCertificate=yes").replace("Integrated Security=true", "Trusted_Connection=yes").replace("Initial Catalog=", "Database=")
    return pyodbc.connect(raw, readonly=True, timeout=30)


def write(path: Path, header: list, rows: list):
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(header)
        w.writerows(rows)


def main():
    con = connect()
    cur = con.cursor()
    cur.execute("""SELECT s.Name, l.Name, c.Name FROM dbo.SormasCommunities c
                   JOIN dbo.SormasLGAs l ON l.ExternalUuid = c.LgaExternalUuid JOIN dbo.SormasStates s ON s.ExternalUuid = l.StateExternalUuid""")
    rows = {(a.strip(), b.strip(), c.strip()) for a, b, c in cur.fetchall() if a and b and c}
    cur.execute("""SELECT s.Name, l.Name FROM dbo.SormasLGAs l JOIN dbo.SormasStates s ON s.ExternalUuid = l.StateExternalUuid""")
    have = {(a, b) for a, b, _ in rows}
    rows |= {(a.strip(), b.strip(), "") for a, b in cur.fetchall() if (a.strip(), b.strip()) not in have}            # an LGA with no ward listed is still an LGA
    cur.execute("SELECT Name FROM dbo.SormasStates")
    have_state = {a for a, _, _ in rows}
    rows |= {(n.strip(), "", "") for (n,) in cur.fetchall() if n and n.strip() not in have_state}
    write(GEO, ["state", "lga", "ward"], sorted(rows))
    cur.execute("""SELECT m.SormasDisease, m.IndicatorCode, d.DisplayName FROM dbo.SormasDiseaseIndicatorMap m LEFT JOIN dbo.IdsrDisease d ON d.IndicatorCode = m.IndicatorCode ORDER BY 1""")
    dis = [(a, b, c or "") for a, b, c in cur.fetchall()]
    write(DIS, ["sormas_disease", "indicator_code", "display_name"], dis)
    print(f"{len({r[0] for r in rows})} states, {len({(r[0], r[1]) for r in rows if r[1]})} LGAs, {sum(1 for r in rows if r[2])} wards -> {GEO}")
    print(f"{len(dis)} DAVT disease names -> {DIS}")


if __name__ == "__main__":
    main()
