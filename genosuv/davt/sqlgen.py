"""One SQL source, two dialects.

Every cookbook query is written once with a few macros and rendered twice:

  ansi   runs in SQLite (Python's standard library). The tests EXECUTE these against a synthetic bundle and compare every result with the
         pure-Python reference (genosuv/davt/reference.py). Nothing else in this project proves the logic, so this is the proof.
  tsql   the same query translated for SQL Server. It is NOT executed anywhere in this project (no SQL Server was available): every T-SQL file
         says so in its header. It differs from the ANSI file only through the macros in the translation table below.

Macros look like {NAME} or {NAME:arg1,arg2}. Arguments are split on commas outside parentheses. Unknown macros are an error.

| Macro                | ansi (SQLite)                                  | tsql (SQL Server)                           |
|----------------------|------------------------------------------------|---------------------------------------------|
| {G}                  | (nothing)                                      | genomics.                                   |
| {R}                  | (nothing)                                      | genomics_restricted.                        |
| {S}                  | (nothing)                                      | dbo.                                        |
| {CUR:t}              | t.IsCurrent = 1 AND t.IsDeleted = 0            | same                                        |
| {DAYS:a,b}           | CAST(ROUND(julianday(b) - julianday(a)) AS INTEGER) | DATEDIFF(day, a, b)                    |
| {MONTH:d}            | substr(d, 1, 7)                                | CONVERT(char(7), d, 23)                     |
| {MOY:d}              | CAST(substr(d, 6, 2) AS INTEGER)               | MONTH(d)                                    |
| {MOYSTR:p}           | CAST(substr(p, 6, 2) AS INTEGER) (p is 'YYYY-MM') | CAST(RIGHT(p, 2) AS INT)                 |
| {YEAR:d}             | CAST(substr(d, 1, 4) AS INTEGER)               | YEAR(d)                                     |
| {CONCAT:a,b}         | (a || b)                                       | CONCAT(a, b)                                |
| {CAT:a,b,c,...}      | (a || b || c)                                  | CONCAT(a, b, c)                             |
| {REAL}               | REAL                                           | FLOAT                                       |
| {CREATE_VIEW:name}   | CREATE VIEW name AS                            | CREATE OR ALTER VIEW genomics.name AS       |
| {CREATE_RVIEW:name}  | CREATE VIEW name AS                            | CREATE OR ALTER VIEW genomics_restricted.name AS |
| {LEFTN:x,n}          | substr(x, 1, n)                                | LEFT(x, n)                                  |
| {DATE:x}             | x                                              | CAST(x AS DATE)                             |
| {GO}                 | (nothing)                                      | GO                                          |
| {K}                  | 5                                              | 5  (the small-cell rule k: change it in one place) |
| {WLO:x,n} {WHI:x,n}  | Wilson 95 % interval bounds (z = 1.96) for x of n; NULL when n = 0 | same expression (SQRT is built in)        |

Differences that need no macro: integer division of two integers truncates in both dialects (used for nearest-rank percentiles);
ROW_NUMBER, COUNT, SUM and other window functions need SQLite 3.25 or later and SQL Server 2012 or later; SQRT is built in on SQL Server and is registered
as a function on the SQLite connection by the test loader (`selfcheck.connect`). Dates are TEXT 'YYYY-MM-DD' in SQLite and DATE or DATETIME2 on SQL Server;
DATEDIFF(day, ...) counts midnight boundaries, so keep date-only values (or CAST AS DATE) when comparing the dialects.
"""
from __future__ import annotations

import re

K_SMALL = 5

_TOK = re.compile(r"\{([A-Z_]+)(?::([^{}]*))?\}")


def _args(s: str | None) -> list:
    if s is None:
        return []
    out, depth, cur, quoted = [], 0, "", False
    for ch in s:
        if ch == "'":
            quoted = not quoted
        elif not quoted and ch == "(":
            depth += 1
        elif not quoted and ch == ")":
            depth -= 1
        if ch == "," and depth == 0 and not quoted:
            out.append(cur.strip())
            cur = ""
        else:
            cur += ch
    out.append(cur.strip())
    return out


def _macro(name: str, args: list, dialect: str) -> str:
    t = dialect == "tsql"
    if name == "G":
        return "genomics." if t else ""
    if name == "R":
        return "genomics_restricted." if t else ""
    if name == "S":
        return "dbo." if t else ""
    if name == "CUR":
        a = args[0]
        return f"{a}.IsCurrent = 1 AND {a}.IsDeleted = 0"
    if name == "DAYS":
        a, b = args
        return f"DATEDIFF(day, {a}, {b})" if t else f"CAST(ROUND(julianday({b}) - julianday({a})) AS INTEGER)"
    if name == "MONTH":
        return f"CONVERT(char(7), {args[0]}, 23)" if t else f"substr({args[0]}, 1, 7)"
    if name == "MOY":
        return f"MONTH({args[0]})" if t else f"CAST(substr({args[0]}, 6, 2) AS INTEGER)"
    if name == "MOYSTR":
        return f"CAST(RIGHT({args[0]}, 2) AS INT)" if t else f"CAST(substr({args[0]}, 6, 2) AS INTEGER)"
    if name == "YEAR":
        return f"YEAR({args[0]})" if t else f"CAST(substr({args[0]}, 1, 4) AS INTEGER)"
    if name == "CONCAT":
        return f"CONCAT({args[0]}, {args[1]})" if t else f"({args[0]} || {args[1]})"
    if name == "CAT":
        return f"CONCAT({', '.join(args)})" if t else "(" + " || ".join(args) + ")"
    if name == "REAL":
        return "FLOAT" if t else "REAL"
    if name == "CREATE_VIEW":
        return f"CREATE OR ALTER VIEW genomics.{args[0]} AS" if t else f"CREATE VIEW {args[0]} AS"
    if name == "CREATE_RVIEW":
        return f"CREATE OR ALTER VIEW genomics_restricted.{args[0]} AS" if t else f"CREATE VIEW {args[0]} AS"
    if name == "LEFTN":
        return f"LEFT({args[0]}, {args[1]})" if t else f"substr({args[0]}, 1, {args[1]})"
    if name == "DATE":
        return f"CAST({args[0]} AS DATE)" if t else args[0]
    if name == "GO":
        return "GO" if t else ""
    if name == "K":
        return str(K_SMALL)
    if name in ("WLO", "WHI"):
        x, n = f"({args[0]})", f"({args[1]})"
        p = f"(1.0E0 * {x} / {n})"
        core = f"{p} * (1 - {p}) / {n} + 3.8416E0 / (4.0E0 * {n} * {n})"
        sign = "-" if name == "WLO" else "+"
        return f"(CASE WHEN {n} > 0 THEN (({p} + 3.8416E0 / (2.0E0 * {n})) {sign} 1.96E0 * SQRT({core})) / (1 + 3.8416E0 / {n}) END)"
    raise ValueError(f"unknown SQL macro {{{name}}}")


def render(template: str, dialect: str) -> str:
    """Expand the macros for 'ansi' or 'tsql'. Raises on an unknown macro."""
    if dialect not in ("ansi", "tsql"):
        raise ValueError("dialect must be ansi or tsql")
    out = template
    for _ in range(8):                      # macros may be nested: the innermost matches first, so repeat until none are left
        new = _TOK.sub(lambda m: _macro(m.group(1), _args(m.group(2)), dialect), out)
        if new == out:
            break
        out = new
    return out


TSQL_HEADER = ("-- TRANSLATED FOR SQL SERVER, NOT EXECUTED: this project had no SQL Server. It is generated from the same source as the ANSI file next to it\n"
               "-- (sql/ansi/...), which IS executed in tests against a synthetic bundle. Differences: see the translation table in genosuv/davt/sqlgen.py\n"
               "-- and docs/davt/03_analytics_cookbook.md. Run the DAVT self-check (docs/davt/testdata/) against your database before trusting a number.\n")
ANSI_HEADER = ("-- ANSI / SQLite dialect. Executed in tests (tests/test_davt_reference.py) against a synthetic bundle; the result equals the pure-Python reference.\n"
               "-- The SQL Server version is the file with the same name under sql/tsql/ (translated, not executed).\n")
