"""The DAVT cookbook: one recipe per analytic, written once and rendered to ANSI/SQLite (executed in tests) and T-SQL (translated, not executed).

A recipe holds the SQL template (macros: genosuv/davt/sqlgen.py), the output columns, and the reading guide that goes into docs/davt/03_analytics_cookbook.md.
`serves` lists the catalog ids the recipe answers; catalog.json gets a `CookbookRef` for each of them (`genosuv davt-cookbook --catalog`).

Recipe kinds
  view       a conformed view (SORMAS Lassa cases, lab results, place map, ...): created before the analytics run
  analytic   a query whose result the pure-Python reference reproduces exactly (genosuv/davt/reference.py, tests/test_davt_reference.py)
  internal   an analytic that is shown from a GenoSuv page or file, not from a payload table: documented, no SQL
"""
from __future__ import annotations

import json
from dataclasses import dataclass, field
from pathlib import Path

from .. import sqlgen

REPO = Path(__file__).resolve().parents[3]


@dataclass
class Recipe:
    id: str
    title: str
    kind: str = "analytic"                     # view | analytic | internal
    serves: list = field(default_factory=list)
    tier: str = "public"                       # public | restricted | internal
    tables: list = field(default_factory=list)
    sql: str = ""
    columns: list = field(default_factory=list)
    reads: str = ""                            # how to read the result, in plain language
    pitfalls: list = field(default_factory=list)
    visual: str = ""
    qa: list = field(default_factory=list)
    min_n: str = ""
    refresh: str = "per payload"
    needs_python: str = ""                     # when part of the method belongs in R/Python, and where the reference implementation is
    sormas: list = field(default_factory=list)  # SORMAS columns used
    note: str = ""                             # extra text (appendix recipes)
    view_name: str = ""                        # for kind == view

    def render(self, dialect: str) -> str:
        return sqlgen.render(self.sql, dialect)

    def file_name(self) -> str:
        return f"{self.id}.sql"

    def sql_file(self, dialect: str) -> str:
        head = sqlgen.TSQL_HEADER if dialect == "tsql" else sqlgen.ANSI_HEADER
        meta = f"-- Recipe: {self.id}  ({self.title})\n-- Serves catalog analytics: {', '.join(self.serves) or '(a view used by other recipes)'}\n"
        meta += f"-- Output columns: {', '.join(self.columns)}\n" if self.columns else ""
        return head + meta + "\n" + self.render(dialect).strip() + "\n"


REGISTRY: dict = {}
VIEW_ORDER: list = []


def add(r: Recipe) -> Recipe:
    if r.id in REGISTRY:
        raise ValueError(f"duplicate recipe {r.id}")
    REGISTRY[r.id] = r
    if r.kind == "view":
        VIEW_ORDER.append(r.id)
    return r


def load_all():
    """Import the recipe modules (they register themselves)."""
    from . import views, payload, sormas, internal   # noqa: F401
    return REGISTRY


def view_recipes():
    load_all()
    return [REGISTRY[i] for i in VIEW_ORDER]


def analytic_recipes():
    load_all()
    return [r for r in REGISTRY.values() if r.kind == "analytic"]


def write_sql(out) -> list:
    """Write sql/ansi/{views,analytics}/*.sql and sql/tsql/{views,analytics}/*.sql under `out`; returns the paths."""
    load_all()
    out = Path(out)
    paths = []
    for dialect in ("ansi", "tsql"):
        for r in REGISTRY.values():
            if r.kind == "internal":
                continue
            sub = "views" if r.kind == "view" else "analytics"
            if dialect == "tsql" and r.kind == "view" and r.tier == "restricted":
                sub = "views"
            d = out / dialect / sub
            d.mkdir(parents=True, exist_ok=True)
            p = d / r.file_name()
            p.write_text(r.sql_file(dialect), encoding="utf-8", newline="\n")
            paths.append(p)
    return paths


def cookbook_refs() -> dict:
    """catalog id -> recipe id (the CookbookRef written into catalog.json)."""
    load_all()
    refs = {}
    for r in REGISTRY.values():
        for cid in r.serves:
            refs.setdefault(cid, []).append(r.id)
    return refs


def annotate_catalog(path=None) -> dict:
    """Write cookbook_ref / cookbook_doc into catalog.json (and bump its minor version once). Raises if the catalog is then invalid."""
    from .. import catalog as cm
    cat = cm.load(path)
    cm.set_cookbook_refs(cat, cookbook_refs())
    errs = cm.validate(cat)
    if errs:
        raise ValueError("catalog problems after adding cookbook refs:\n  " + "\n  ".join(errs[:10]))
    cm.save(cat, path)
    return cat
