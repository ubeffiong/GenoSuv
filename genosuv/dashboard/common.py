"""Shared helpers for every dashboard pack (lineage, assays, ...): read a results folder, say what is and is not assessed, and keep small cells private.

A pack is a function `build(R: Results, **opts) -> dict` that returns {"id", "title", "tabs": [...], "panels": {...}, "rules": [...]}. The helpers here are what a
pack should use instead of re-deriving them:

* `Results`      one results folder: sample table, params, pathogen profile, safe readers, privacy settings, anonymous labels.
* `ok / not_assessed / insufficient`   build a panel; a panel without its inputs is never drawn, it says what it needs.
* `pool_small / compose / mask`        k-suppression that cannot be undone by subtraction (see `pool_small`).
* `Labels`       deterministic anonymous row labels (S001, S002...) and the restricted id map.
* `table_of`     the table every panel carries so it can be read as a table and downloaded as CSV.
* `logistic`     logistic regression (IRLS, numpy) with Wald intervals.

Nothing here invents data. A value that cannot be computed is absent, and the panel says why.
"""
from __future__ import annotations

import datetime as _dt
import hashlib
import json
import re
from pathlib import Path

import numpy as np

from .. import metadata, pathogens

OK, NOT_ASSESSED, INSUFFICIENT = "ok", "not_assessed", "insufficient"
EMPTY = {"", "na", "n/a", "nan", "none", "null", "unknown", "."}
MIN_K = 2


# ---------------------------------------------------------------- panels
def _stamp(panel: dict) -> dict:
    """While a dashboard is being built, remember which files, columns and settings this panel used (genosuv.dashboard.interp.provenance)."""
    from .interp import provenance
    if provenance.ACTIVE:
        panel["_prov"] = provenance.take()
    return panel


def ok(pid: str, title: str, caption: str = "", **data) -> dict:
    return _stamp({"id": pid, "title": title, "caption": caption, "status": OK, **data})


def not_assessed(pid: str, title: str, need: str, setting: str = "", caption: str = "", **extra) -> dict:
    """`need` is a plain sentence naming the missing prerequisite; `setting` names the setting or step that produces it."""
    return _stamp({"id": pid, "title": title, "caption": caption, "status": NOT_ASSESSED, "need": need, "setting": setting, **extra})


def insufficient(pid: str, title: str, n, minimum, need: str = "", caption: str = "", **extra) -> dict:
    return _stamp({"id": pid, "title": title, "caption": caption, "status": INSUFFICIENT, "n": n, "minimum": minimum,
                   "need": need or f"{n} available, at least {minimum} needed", **extra})


def table_of(columns: list, rows: list) -> dict:
    """The numbers a panel plots, as a table (view-as-table toggle and CSV download)."""
    return {"columns": [str(c) for c in columns], "rows": [[("" if v is None else v) for v in r] for r in rows]}


def kpi(label: str, value, note: str = "", flag: str = "") -> dict:
    return {"l": label, "v": value, "n": note, "flag": flag}


def wilson(pos, total, z: float = 1.96):
    """A 95% interval for a share, by Wilson's method. (None, None) when there is no denominator.

    Four packs had their own copy of this. One copy means one set of edge cases: a zero numerator still has an
    upper bound, a full numerator still has a lower one, and neither runs off the end of [0, 1].
    """
    if not total:
        return None, None
    p = pos / total
    den = 1 + z * z / total
    mid = (p + z * z / (2 * total)) / den
    half = z * ((p * (1 - p) / total + z * z / (4 * total * total)) ** .5) / den
    return max(0.0, mid - half), min(1.0, mid + half)


# ---------------------------------------------------------------- reported cases, as a denominator
CASE_COLUMNS = {"date": ("date", "week", "month", "period", "onset_date", "report_date"),
                "cases": ("cases", "n", "count", "confirmed", "reported"),
                "place": ("place", "state", "lga", "province", "region", "area")}


def case_counts(R) -> dict:
    """Reported cases by period, and by place where the file says so: the denominator sequencing lacks.

    The sample table counts genomes, never cases, so a share sequenced can only be computed against a count
    that came from somewhere else. The `case_counts` setting names a CSV or TSV; this reads it once and says
    plainly what it found, including the rows it could not use, so a panel can show its own denominator rather
    than quietly dropping half the file.

    Returns {found, path, rows, by_period {YYYY-MM: n}, by_place {place: {YYYY-MM: n}}, has_place, total,
    unusable, problem}. `found` is False when no file was named or it is not there; `problem` says which.
    """
    import csv
    import io

    out = {"found": False, "path": "", "rows": [], "by_period": {}, "by_place": {}, "has_place": False,
           "total": 0, "unusable": 0, "problem": ""}
    name = str(R.params.get("case_counts") or "").strip()
    if not name:
        out["problem"] = "no case-count file was named (setting case_counts)"
        return out
    path = Path(name)
    if not path.is_file():
        for base in (R.run, R.res):
            if base and (Path(base) / name).is_file():
                path = Path(base) / name
                break
    if not path.is_file():
        out["problem"] = f"the case-count file named in case_counts was not found ({name})"
        return out
    txt = path.read_text(encoding="utf-8-sig", errors="replace")
    delim = "\t" if txt.count("\t") > txt.count(",") else ","
    rows = list(csv.DictReader(io.StringIO(txt), delimiter=delim))
    out.update(found=True, path=str(path), rows=rows)
    if not rows:
        out["problem"] = "the case-count file holds no rows"
        return out
    cols = {str(c or "").strip().lower(): c for c in (rows[0].keys() or [])}
    pick = {}
    for want, names in CASE_COLUMNS.items():
        pick[want] = next((cols[n] for n in names if n in cols), None)
    if not pick["date"] or not pick["cases"]:
        out["problem"] = ("the case-count file needs a date column and a cases column; it has: "
                          + (", ".join(sorted(cols)) or "no columns"))
        return out
    out["has_place"] = pick["place"] is not None
    by_period: dict = {}
    by_place: dict = {}
    for r in rows:
        month = month_of(str(r.get(pick["date"], "") or ""))
        try:
            n = float(str(r.get(pick["cases"], "") or "").replace(",", ""))
        except ValueError:
            n = None
        if not month or n is None or n < 0:
            out["unusable"] += 1
            continue
        n = int(round(n))
        by_period[month] = by_period.get(month, 0) + n
        if pick["place"]:
            place = str(r.get(pick["place"], "") or "").strip() or "Unknown"
            by_place.setdefault(place, {})
            by_place[place][month] = by_place[place].get(month, 0) + n
    out["by_period"] = dict(sorted(by_period.items()))
    out["by_place"] = {k: dict(sorted(v.items())) for k, v in sorted(by_place.items())}
    out["total"] = sum(by_period.values())
    if not by_period:
        out["problem"] = "no row of the case-count file had both a readable date and a case count"
    elif out["unusable"]:
        out["problem"] = f"{out['unusable']} row(s) had no readable date or case count and were left out"
    return out



def mask(n, k: int):
    """A single count for display: '<k' when it is between 1 and k-1."""
    return f"<{k}" if n is not None and 0 < n < k else n


def pool_small(counts: dict, k: int):
    """Return (kept, pooled, hidden_labels): categories with at least k members stay; the rest are pooled.

    Hiding one small cell is not enough while a total is shown: total minus the visible cells gives the hidden count back. So the pool is
    topped up with the next-smallest visible category until it holds at least k (or nothing visible is left). The pooled number is therefore
    either 0 or at least k, and no single category below k can be recovered by subtraction.
    `hidden_labels` are the categories folded into the pool (their own counts are not shown)."""
    items = sorted(((n, lab) for lab, n in counts.items() if n), key=lambda t: (t[0], str(t[1])))
    kept = [t for t in items if t[0] >= k]
    pool = [t for t in items if t[0] < k]
    pooled = sum(n for n, _ in pool)
    while 0 < pooled < k and kept:
        t = kept.pop(0)
        pool.append(t)
        pooled += t[0]
    return {lab: n for n, lab in kept}, pooled, [lab for _, lab in pool]


def compose(by_group: dict, k: int, other_group: str = "Other places", other_cat: str = "Other"):
    """by_group {group: {category: n}} -> rows [{group, total, parts: {category: n}}] that are safe to show.

    Groups below k are pooled into `other_group` (topped up as in pool_small); inside each shown group, categories below k are pooled into
    `other_cat` the same way. A group whose pooled remainder cannot reach k is shown with all its categories pooled."""
    totals = {g: sum(c.values()) for g, c in by_group.items()}
    kept_g, pooled_g, hidden_g = pool_small(totals, k)
    rows = []
    for g in sorted(kept_g, key=lambda x: -kept_g[x]):
        rows.append(_row(g, by_group[g], k, other_cat))
    if pooled_g >= k:
        merged: dict = {}
        for g in hidden_g:
            for c, n in by_group[g].items():
                merged[c] = merged.get(c, 0) + n
        rows.append(_row(other_group, merged, k, other_cat, pooled=True))
    return rows, bool(hidden_g)


def _row(group, cats: dict, k: int, other_cat: str, pooled: bool = False) -> dict:
    kept, p, _ = pool_small(cats, k)
    parts = dict(kept)
    if p:
        parts[other_cat] = parts.get(other_cat, 0) + p
    return {"group": group, "total": sum(cats.values()), "parts": parts, "pooled": pooled}


def _note(rel, found: bool, kind: str = "file"):
    from .interp import provenance
    provenance.note_file(rel, found, kind)


class _Row(dict):
    """A sample-table row that remembers which columns a builder read (for the interpretation card's 'columns used')."""
    __slots__ = ()

    def get(self, key, default=None):
        from .interp import provenance
        if provenance.ACTIVE:
            provenance.note_col(key)
        return dict.get(self, key, default)

    def __getitem__(self, key):
        from .interp import provenance
        if provenance.ACTIVE:
            provenance.note_col(key)
        return dict.__getitem__(self, key)


class _Params(dict):
    """params_used.json that remembers which settings a builder read."""

    def get(self, key, default=None):
        from .interp import provenance
        provenance.note_param(key)
        return dict.get(self, key, default)

    def __getitem__(self, key):
        from .interp import provenance
        provenance.note_param(key)
        return dict.__getitem__(self, key)


# ---------------------------------------------------------------- anonymous labels
class Labels:
    """Deterministic anonymous row labels for sample-level panels. `show_ids` (an explicit opt-in) shows sample IDs instead."""

    def __init__(self, ids, show_ids: bool = False, lab_ids: dict | None = None):
        self.show = bool(show_ids)
        self.order = sorted({str(i) for i in ids if str(i)}, key=_natural)
        self.map = {s: f"S{n:03d}" for n, s in enumerate(self.order, 1)}
        self.lab = lab_ids or {}

    def __call__(self, sample_id) -> str:
        s = str(sample_id)
        return s if self.show else self.map.get(s, "S???")

    def id_map_rows(self) -> list:
        return [[self.map[s], s, self.lab.get(s, "")] for s in self.order]

    def write_id_map(self, path) -> None:
        """The RESTRICTED key from anonymous label to sample id and lab id. Keep it in the lab; do not share it with the dashboard."""
        rows = [["anon_label", "sample_id", "lab_id"]] + self.id_map_rows()
        Path(path).write_text("\n".join("\t".join(str(c) for c in r) for r in rows) + "\n", encoding="utf-8")


def _natural(s: str):
    return [int(t) if t.isdigit() else t.lower() for t in re.split(r"(\d+)", s)]


# ---------------------------------------------------------------- one results folder
class Results:
    """A results folder (`<run>/results`) plus its run folder (params_used.json). Every reader tolerates a missing or empty file."""

    def __init__(self, results_dir, run_dir=None, show_ids: bool | None = None, k: int | None = None, geo_level: str | None = None):
        self.res = Path(results_dir)
        self.run = Path(run_dir) if run_dir else self.res.parent
        self.params = _Params(self.read_json(self.run / "params_used.json", abs_path=True) or {})
        self.k = max(MIN_K, int(k if k is not None else self.params.get("k_anonymity", 5) or 5))
        self.geo_level = (geo_level or self.params.get("geo_level") or "state").lower()
        self.show_ids = bool(show_ids if show_ids is not None else str(self.params.get("dashboard_show_ids", "")).lower() in ("1", "true"))
        pid = str(self.params.get("pathogen") or "lassa")
        try:
            self.profile = pathogens.load(pid)
        except Exception:
            self.profile = pathogens.load("lassa")
        self.segments = [s["id"] for s in self.profile.segments]
        self._table = None
        self._raw_table = None
        self._labels = None

    # --- readers
    def path(self, rel) -> Path:
        p = self.res / rel
        _note(rel, p.exists(), "file" if Path(str(rel)).suffix else "folder")
        return p

    def exists(self, rel) -> bool:
        p = self.res / rel
        found = p.is_file() and p.stat().st_size > 0
        _note(rel, found, "checked")
        return found

    def tsv(self, rel) -> list:
        p = self.res / rel
        if not p.is_file() or p.stat().st_size == 0:
            _note(rel, False)
            return []
        _note(rel, True)
        try:
            return metadata.read_tsv(p)
        except Exception:
            return []

    def read_json(self, rel, abs_path: bool = False):
        p = Path(rel) if abs_path else self.res / rel
        if not abs_path:
            _note(rel, p.is_file())
        try:
            return json.loads(p.read_text(encoding="utf-8")) if p.is_file() else None
        except (OSError, ValueError):
            return None

    def run_path(self, rel) -> Path:
        """Path beneath the run root (not the results root), with provenance tracking."""
        p = self.run / rel
        _note(f"../{Path(rel).as_posix()}", p.is_file())
        return p

    def run_file(self, rel):
        """Read a JSON file stored at run level, such as run_state.json or prepare metadata."""
        return self.read_json(self.run_path(rel), abs_path=True)

    def text(self, rel, limit: int = 4000) -> str:
        p = self.res / rel
        _note(rel, p.is_file())
        try:
            return p.read_text(encoding="utf-8", errors="replace")[:limit] if p.is_file() else ""
        except OSError:
            return ""

    def glob(self, pattern) -> list:
        found = sorted(self.res.glob(pattern))
        _note(pattern, bool(found), "pattern")
        return found

    # --- sample table
    @property
    def raw_table(self) -> list:
        if self._raw_table is None:
            self._raw_table = [_Row(r) for r in self.tsv("11_summary/sample_table.tsv") if r.get("sample_id")]
        else:
            _note("11_summary/sample_table.tsv", True)
        return self._raw_table

    def primary(self) -> list:
        """One row per patient/sample, preferring the library explicitly marked primary.

        Older sample tables have no library flag and are treated as already deduplicated.
        If multiple rows are marked primary, retain the first stable row rather than count a
        patient twice.
        """
        groups = {}
        for row in self.raw_table:
            sid = str(row.get("sample_id", "")).strip()
            if not sid:
                continue
            groups.setdefault(sid, []).append(row)
        out = []
        for rows in groups.values():
            marked = [r for r in rows if str(r.get("is_primary_library", "1")).strip().lower() in ("1", "true", "yes", "")]
            out.append(marked[0] if marked else rows[0])
        return out

    @property
    def table(self) -> list:
        if self._table is None:
            self._table = self.primary()
        return self._table

    def genome_ready(self, rows=None, completeness: float = 0.9, min_depth: int | None = None) -> dict:
        """Count primary samples meeting this run's genome gates on at least one segment.

        The depth gate is applied only where the sample table records a per-segment depth: most tables carry
        completeness and a QC verdict but no depth column, and requiring a column that does not exist would
        report every run as having no usable genome. `rule` says which gate was actually applied, so a panel
        can state it rather than imply a depth check that never happened.
        """
        rows = self.table if rows is None else rows
        min_depth = int(min_depth if min_depth is not None else num(self.params.get("min_depth")) or 10)
        has_depth = any(num(r.get(f"mean_depth_{seg}")) is not None for r in rows for seg in self.segments)
        has_status = any(not blank(r.get("genome_status")) for r in rows)
        ready = 0
        assessed = 0
        for row in rows:
            checks = []
            failed = str(row.get("genome_status", "")).strip().upper() == "FAIL"
            for seg in self.segments:
                comp = num(row.get(f"completeness_{seg}"))
                depth = num(row.get(f"mean_depth_{seg}"))
                if comp is None and depth is None:
                    continue
                good = comp is not None and comp >= completeness
                if has_depth:
                    good = good and depth is not None and depth >= min_depth
                if has_status:
                    good = good and not failed
                checks.append(good)
            if checks:
                assessed += 1
                ready += int(any(checks))
        rule = f"completeness at or above {completeness:.0%}"
        if has_depth:
            rule += f" and depth at or above {min_depth}x"
        if has_status:
            rule += ", and the genome not marked FAIL"
        self._ready_flags = (has_depth, has_status)
        return {"ready": ready, "assessed": assessed, "total": len(rows), "completeness": completeness,
                "min_depth": min_depth, "depth_applied": has_depth, "rule": rule}

    def genome_ok(self, row, completeness: float = 0.9, min_depth: int | None = None) -> bool:
        """Does this one sample meet the same gates `genome_ready` counted? One rule, used by every panel."""
        if getattr(self, "_ready_flags", None) is None:
            self.genome_ready(completeness=completeness, min_depth=min_depth)
        has_depth, has_status = self._ready_flags
        min_depth = int(min_depth if min_depth is not None else num(self.params.get("min_depth")) or 10)
        if has_status and str(row.get("genome_status", "")).strip().upper() == "FAIL":
            return False
        for seg in self.segments:
            comp = num(row.get(f"completeness_{seg}"))
            depth = num(row.get(f"mean_depth_{seg}"))
            if comp is None and depth is None:
                continue
            if comp is not None and comp >= completeness and (not has_depth or (depth is not None and depth >= min_depth)):
                return True
        return False

    @property
    def labels(self) -> Labels:
        if self._labels is None:
            self._labels = Labels([r["sample_id"] for r in self.table], self.show_ids, {r["sample_id"]: r.get("lab_id", "") for r in self.table})
        return self._labels

    def place_of(self, row) -> str:
        v = str(row.get("lga" if self.geo_level == "lga" else "state", "") or "").strip()
        return "Unknown" if v.lower() in EMPTY else v

    def params_hash(self) -> str:
        safe = {k: v for k, v in sorted(self.params.items()) if "salt" not in k.lower()}
        return hashlib.sha256(json.dumps(safe, sort_keys=True, default=str).encode()).hexdigest()[:12]

    def versions(self) -> list:
        t = self.text("pipeline_info/VERSIONS.txt", 3000)
        return [l.strip() for l in t.splitlines() if l.strip() and not l.startswith("#")][:30]

    def lineage_field(self) -> tuple:
        """('lineage' | 'ref_group', is_curated). 'lineage' only when the table carries real designations; otherwise the nearest-reference group,
        which is a clustering label and must never be presented as a lineage."""
        t = self.table
        if any(str(r.get("lineage", "")).strip().lower() not in EMPTY for r in t):
            return "lineage", True
        return "ref_group", False


# ---------------------------------------------------------------- values
def num(x):
    try:
        v = float(str(x).replace(",", ""))
        return v if np.isfinite(v) else None
    except (TypeError, ValueError):
        return None


def blank(x) -> bool:
    return str(x if x is not None else "").strip().lower() in EMPTY


def month_of(s: str):
    """'YYYY-MM' from a date string (never finer), or None."""
    m = re.match(r"^(\d{4})-(\d{2})", str(s or "").strip())
    if not m or not 1 <= int(m.group(2)) <= 12:
        return None
    return f"{m.group(1)}-{m.group(2)}"


def period_of(month: str, gran: str) -> str:
    y, m = month.split("-")
    return month if gran == "month" else f"{y}-Q{(int(m) - 1) // 3 + 1}"


def span_months(months: list) -> int:
    if not months:
        return 0
    a, b = min(months), max(months)
    return (int(b[:4]) - int(a[:4])) * 12 + int(b[5:7]) - int(a[5:7]) + 1


def decimal_year(month: str) -> float:
    return int(month[:4]) + (int(month[5:7]) - 0.5) / 12


# ---------------------------------------------------------------- statistics
def logistic(x, k, n, iters: int = 50) -> dict | None:
    """Binomial logistic regression of successes k out of n on x (IRLS). Returns slope, se, 95% Wald interval, or None if it cannot be fitted."""
    x, k, n = (np.asarray(v, float) for v in (x, k, n))
    if len(x) < 3 or k.sum() == 0 or k.sum() == n.sum():
        return None
    X = np.column_stack([np.ones_like(x), x - x.mean()])
    b = np.zeros(2)
    for _ in range(iters):
        eta = X @ b
        p = 1 / (1 + np.exp(-np.clip(eta, -30, 30)))
        W = np.maximum(n * p * (1 - p), 1e-9)
        z = eta + (k - n * p) / W
        H = X.T @ (X * W[:, None])
        try:
            nb = np.linalg.solve(H, X.T @ (W * z))
        except np.linalg.LinAlgError:
            return None
        if np.max(np.abs(nb - b)) < 1e-8:
            b = nb
            break
        b = nb
    try:
        cov = np.linalg.inv(X.T @ (X * W[:, None]))
    except np.linalg.LinAlgError:
        return None
    se = float(np.sqrt(cov[1, 1]))
    if not np.isfinite(se) or se > 50:
        return None
    return {"slope": float(b[1]), "se": se, "lo": float(b[1] - 1.96 * se), "hi": float(b[1] + 1.96 * se)}


def sd_se(vals: list):
    a = np.asarray(vals, float)
    if len(a) < 2:
        return float(a.mean()) if len(a) else None, None
    return float(a.mean()), float(a.std(ddof=1) / np.sqrt(len(a)))


# ---------------------------------------------------------------- Nigeria geography (tile map)
ZONES = {
    "North-West": ["Jigawa", "Kaduna", "Kano", "Katsina", "Kebbi", "Sokoto", "Zamfara"],
    "North-East": ["Adamawa", "Bauchi", "Borno", "Gombe", "Taraba", "Yobe"],
    "North-Central": ["Benue", "FCT", "Kogi", "Kwara", "Nasarawa", "Niger", "Plateau"],
    "South-West": ["Ekiti", "Lagos", "Ogun", "Ondo", "Osun", "Oyo"],
    "South-East": ["Abia", "Anambra", "Ebonyi", "Enugu", "Imo"],
    "South-South": ["Akwa Ibom", "Bayelsa", "Cross River", "Delta", "Edo", "Rivers"],
}
# State capitals (latitude, longitude), rounded to 0.01 degree: where each state's symbol is drawn on the map. Not a centroid and not a sample location.
CAPITALS = {
    "Abia": (5.53, 7.49), "Adamawa": (9.21, 12.48), "Akwa Ibom": (5.04, 7.91), "Anambra": (6.21, 7.07), "Bauchi": (10.31, 9.84), "Bayelsa": (4.92, 6.27),
    "Benue": (7.73, 8.54), "Borno": (11.83, 13.15), "Cross River": (4.95, 8.32), "Delta": (6.20, 6.73), "Ebonyi": (6.32, 8.11), "Edo": (6.34, 5.62),
    "Ekiti": (7.62, 5.22), "Enugu": (6.46, 7.55), "FCT": (9.06, 7.49), "Gombe": (10.29, 11.17), "Imo": (5.48, 7.03), "Jigawa": (11.76, 9.34),
    "Kaduna": (10.52, 7.44), "Kano": (12.00, 8.52), "Katsina": (12.99, 7.60), "Kebbi": (12.45, 4.20), "Kogi": (7.80, 6.74), "Kwara": (8.50, 4.55),
    "Lagos": (6.60, 3.35), "Nasarawa": (8.49, 8.52), "Niger": (9.61, 6.56), "Ogun": (7.15, 3.35), "Ondo": (7.25, 5.20), "Osun": (7.77, 4.56),
    "Oyo": (7.38, 3.90), "Plateau": (9.90, 8.86), "Rivers": (4.82, 7.03), "Sokoto": (13.06, 5.24), "Taraba": (8.89, 11.36), "Yobe": (11.75, 11.96),
    "Zamfara": (12.16, 6.66),
}
# Simplified national outline (longitude, latitude), about 0.3 degree accuracy: context for the map only, not a boundary.
NG_OUTLINE = [(2.69, 6.37), (2.72, 7.0), (2.73, 8.0), (3.1, 8.9), (3.6, 9.95), (3.6, 10.3), (3.8, 10.7), (3.6, 11.7), (4.1, 13.0), (4.25, 13.5), (5.5, 13.85),
              (6.3, 13.65), (7.4, 13.1), (8.1, 13.3), (9.0, 12.85), (10.0, 13.25), (11.0, 13.38), (12.3, 13.1), (13.1, 13.55), (13.63, 13.7), (14.17, 12.4),
              (14.2, 12.0), (13.95, 11.25), (13.3, 10.4), (13.25, 9.95), (12.9, 9.4), (12.7, 8.7), (12.2, 8.4), (11.8, 7.3), (11.1, 6.45), (10.6, 7.05),
              (9.8, 6.65), (9.4, 6.3), (8.8, 5.55), (8.55, 4.6), (8.0, 4.5), (7.1, 4.4), (6.2, 4.28), (5.4, 5.1), (5.0, 5.8), (4.4, 6.3), (3.4, 6.4), (2.69, 6.37)]
_ALIASES = {"abuja": "FCT", "federal capital territory": "FCT", "fct abuja": "FCT", "fct-abuja": "FCT", "akwaibom": "Akwa Ibom", "cross-river": "Cross River"}
_STATE_INDEX = {s.lower(): s for zs in ZONES.values() for s in zs}
_NG_BOUNDARIES_FILE = Path(__file__).resolve().parent.parent / "data" / "dashboard" / "ng_admin1.geojson"
_NG_LGA_BOUNDARIES_FILE = Path(__file__).resolve().parent.parent / "data" / "dashboard" / "ng_admin2.geojson"
_NG_BOUNDARIES_CACHE = None
_NG_LGA_BOUNDARIES_CACHE = None


def canon_state(name: str):
    """The canonical Nigerian state name for a value, or None."""
    s = re.sub(r"\s+state$", "", str(name or "").strip().lower())
    return _ALIASES.get(s) or _STATE_INDEX.get(s)


def nigeria_boundaries() -> list:
    """State polygons from the bundled GRID3 Nigeria ADM1 layer (WGS84 lon/lat)."""
    global _NG_BOUNDARIES_CACHE
    if _NG_BOUNDARIES_CACHE is None:
        if not _NG_BOUNDARIES_FILE.is_file():
            _NG_BOUNDARIES_CACHE = []
        else:
            doc = json.loads(_NG_BOUNDARIES_FILE.read_text(encoding="utf-8"))
            out = []
            for feature in doc.get("features", []):
                name = canon_state((feature.get("properties") or {}).get("statename", ""))
                geom = feature.get("geometry") or {}
                if name and geom.get("type") in ("Polygon", "MultiPolygon"):
                    out.append({"name": name, "type": geom["type"], "coordinates": geom.get("coordinates", [])})
            _NG_BOUNDARIES_CACHE = sorted(out, key=lambda x: x["name"])
    return _NG_BOUNDARIES_CACHE


def nigeria_lga_boundaries() -> list:
    """Operational GRID3 LGA polygons from the bundled Nigeria ADM2 layer (WGS84 lon/lat)."""
    global _NG_LGA_BOUNDARIES_CACHE
    if _NG_LGA_BOUNDARIES_CACHE is None:
        if not _NG_LGA_BOUNDARIES_FILE.is_file():
            _NG_LGA_BOUNDARIES_CACHE = []
        else:
            doc = json.loads(_NG_LGA_BOUNDARIES_FILE.read_text(encoding="utf-8"))
            out = []
            for feature in doc.get("features", []):
                props, geom = feature.get("properties") or {}, feature.get("geometry") or {}
                state = canon_state(props.get("statename", ""))
                name = str(props.get("lganame", "")).strip()
                if state and name and geom.get("type") in ("Polygon", "MultiPolygon"):
                    out.append({"name": name, "state": state, "type": geom["type"], "coordinates": geom.get("coordinates", [])})
            _NG_LGA_BOUNDARIES_CACHE = sorted(out, key=lambda x: (x["state"], x["name"].casefold()))
    return _NG_LGA_BOUNDARIES_CACHE


def zone_of(state: str):
    for z, ss in ZONES.items():
        if state in ss:
            return z
    return None


def abbr(name: str) -> str:
    w = re.findall(r"[A-Za-z]+", name)
    return (w[0][:3] if len(w) == 1 else "".join(x[0] for x in w[:3])).title() if name != "FCT" else "FCT"


# ---------------------------------------------------------------- contract
SCHEMA = 1
PHASES = {"status": [OK, NOT_ASSESSED, INSUFFICIENT]}


def pack_payload(pid: str, title: str, tabs: list, panels: dict, rules: list | None = None) -> dict:
    """tabs: [{id, title, kpis: [kpi...], panels: [panel id...]}] ; panels: {id: panel dict}. Every panel listed in a tab must exist."""
    for t in tabs:
        for p in t["panels"]:
            if p not in panels:
                raise KeyError(f"tab {t['id']} lists panel {p} which was not built")
    return {"id": pid, "title": title, "tabs": tabs, "panels": panels, "rules": rules or []}


def now_text() -> str:
    return _dt.datetime.now().strftime("%Y-%m-%d %H:%M")
