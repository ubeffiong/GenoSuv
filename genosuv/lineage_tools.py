"""Optional external lineage-assignment tools: Pangolin (SARS-CoV-2) and CLASV (Lassa virus). Default off.

The sample table reads one external lineage label per sequence from the calls table the Nextclade step writes (columns seqName,
clade, qc.overallStatus); `genosuv summarize --nextclade` copies `clade` into `nextclade_clade` and the dashboard's concordance
panels and genosuv/validation.py compare that label with the k-mer screen. This module turns a Pangolin report into that same
table so the label flows through unchanged. Nextclade rows always win when both are given (Pangolin only fills sequences
Nextclade did not call).

VERIFIED against the tools' own documentation (fetched 2026-12-10), nothing else is assumed:

Pangolin  (https://cov-lineages.org/resources/pangolin/usage.html and .../output.html)
  command   `pangolin [options] query`   (query = FASTA)
  options   -o/--outdir OUTDIR (default: cwd); --outfile OUTFILE (default "lineage_report.csv"); -t/--threads THREADS;
            --analysis-mode {accurate,fast,pangolearn,usher} (default UShER); --max-ambig (default 0.3); --min-length (default 25000);
            --alignment; --tempdir; --datadir; --usher-tree; --update; --update-data; --all-versions; --verbose; -v/--version
  output    a CSV (comma-separated) with columns: taxon, lineage, conflict, ambiguity_score, scorpio_call, scorpio_support,
            scorpio_conflict, scorpio_notes, version, pangolin_version, scorpio_version, constellation_version, is_designated,
            qc_status, qc_notes, note
CLASV     (https://github.com/JoiRichi/CLASV, README; also on PyPI as `clasv`)
  command   `clasv find-lassa --input DIR --output DIR [--cores N] [--minlength N] [--recursive] [--force]`; input is a FOLDER of
            *.fasta files; `clasv --version`. Writes <output>/predictions/ (CSV "lineage predictions") and visuals/ (HTML).

NOT VERIFIED (so not relied on):
  * Pangolin: the exact values of qc_status (the docs say it "indicates whether the sequence passed", not the strings), the string
    used for "no lineage" (we treat blank, None, Unassigned and "unassigned" as no call); the column set of very old pangolin
    versions (the parser reads columns by name, so extra or missing ones do not break it; only taxon and lineage are required).
  * CLASV: the column names, order and delimiter of the predictions CSV are NOT documented anywhere I could find. No parser is
    written: `read_clasv` refuses. Run CLASV, then read its predictions/ folder yourself, until the format is documented.
  * Neither tool has been installed or run for this module; the tests use hand-written fixtures.
"""
from __future__ import annotations

import csv
from pathlib import Path

PANGOLIN_COLUMNS = ["taxon", "lineage", "conflict", "ambiguity_score", "scorpio_call", "scorpio_support", "scorpio_conflict",
                    "scorpio_notes", "version", "pangolin_version", "scorpio_version", "constellation_version", "is_designated",
                    "qc_status", "qc_notes", "note"]
PANGOLIN_REQUIRED = ("taxon", "lineage")
PANGOLIN_DEFAULT_REPORT = "lineage_report.csv"       # --outfile default, from the usage page
_NO_CALL = {"", "none", "unassigned", "na", "n/a"}

CLASV_DOCS = ("CLASV's predictions CSV has no documented column layout (its README lists a predictions/ folder of CSV files and "
              "nothing more), so GenoSuv does not parse it rather than guess. Run `clasv find-lassa` and read predictions/ yourself, "
              "or add a parser here once the format is documented. Usage: https://github.com/JoiRichi/CLASV")


class ClasvFormatUndocumented(NotImplementedError):
    pass


def read_clasv(path):
    raise ClasvFormatUndocumented(CLASV_DOCS)


def read_pangolin(path) -> dict:
    """taxon -> the report row (a dict of the columns present). Raises ValueError when taxon or lineage is missing."""
    with open(path, newline="", encoding="utf-8-sig", errors="replace") as fh:
        rd = csv.DictReader(fh)                          # comma-separated: the docs call it a csv
        missing = [c for c in PANGOLIN_REQUIRED if c not in (rd.fieldnames or [])]
        if missing:
            raise ValueError(f"{path} is not a Pangolin lineage report: missing column(s) {', '.join(missing)} "
                             f"(expected {', '.join(PANGOLIN_COLUMNS)})")
        out = {}
        for r in rd:
            t = (r.get("taxon") or "").strip()
            if t and t not in out:
                out[t] = {k: (v or "").strip() for k, v in r.items() if k}
    return out


def pangolin_calls(rows: dict, source: str = "pangolin") -> list[dict]:
    """Rows in the Nextclade calls-table shape. clade = the Pangolin lineage ('' when no call). qc.overallStatus is left
    empty on purpose: Pangolin's qc_status values are not documented and are not the same scale as Nextclade's good/mediocre/bad;
    the raw value travels in pangolin_qc_status."""
    out = []
    for t, r in rows.items():
        lin = r.get("lineage", "")
        row = {"seqName": t, "clade": "" if lin.strip().lower() in _NO_CALL else lin, "qc.overallStatus": "", "source": source}
        for c in PANGOLIN_COLUMNS[2:]:
            if c in r:
                row["pangolin_" + c if c in ("conflict", "qc_status", "qc_notes", "note", "version") else c] = r[c]
        out.append(row)
    return out


def merge_calls(pangolin_rows: list[dict], base_rows: list[dict] | None = None) -> list[dict]:
    """Base (Nextclade) rows win; a Pangolin row is added only for a seqName the base does not have, or has with no clade."""
    base = {r["seqName"]: r for r in (base_rows or []) if r.get("seqName")}
    merged = dict(base)
    for r in pangolin_rows:
        cur = merged.get(r["seqName"])
        if cur is None or not str(cur.get("clade", "")).strip():
            merged[r["seqName"]] = r
    return list(merged.values())
