"""Check the place names of a sample sheet against the SORMAS lists of Nigerian states, local government areas (LGAs) and wards.

The lists are read from DAVT's SecureNigeria database by tools/extract_davt_reference.py and shipped in data/geo/ng_admin.tsv, so the names GenoSuv
sends are the names DAVT joins on.

Rules (nothing here ever stops an analysis; it only tells the user what to correct or supply):
  * Only Nigerian samples are checked. A row whose country is another country is ignored. A row with no country is checked when the sheet has no country
    column at all, or when its state name resolves to a Nigerian state.
  * A name is matched with a fuzzy score of at least 80 percent (difflib ratio of the normalised names, best of in-order and word-order-free). An exact match
    scores 100. A match below 100 is accepted, written in the SORMAS spelling, and reported so the user can confirm it.
  * A LGA is looked for inside the matched state, a ward inside the matched LGA. A LGA that exists but belongs to another state is reported as a mismatch.
  * Below 80 percent the value is 'unknown': the user should correct it or leave it blank. A blank value is allowed and is reported once per column.
"""
from __future__ import annotations

import csv
import re
import unicodedata
from collections import Counter, defaultdict
from difflib import SequenceMatcher
from functools import lru_cache
from pathlib import Path

THRESHOLD = 0.80
DATA = Path(__file__).parent / "data" / "geo" / "ng_admin.tsv"
NIGERIA = {"nigeria", "ng", "nga", "federal republic of nigeria", "nigerian"}
FIELDS = ("state", "lga", "ward")
ALIASES = {"abuja": "fct", "abuja fct": "fct", "fct abuja": "fct", "federal capital territory": "fct", "federal capital territory abuja": "fct",
           "akwa ibom": "akwa ibom", "cross river": "cross river"}
_STOP = re.compile(r"\b(state|lga|ward|wards|local government area|local government|l g a|lg)\b")


def norm(s) -> str:
    t = unicodedata.normalize("NFKD", str(s or "")).encode("ascii", "ignore").decode()
    t = t.casefold().replace("&", " and ")
    t = re.sub(r"[^a-z0-9]+", " ", t)
    t = _STOP.sub(" ", t)
    return re.sub(r"\s+", " ", t).strip()


def score(a: str, b: str) -> float:
    """Fuzzy score in [0, 1] between two already normalised names."""
    if not a or not b:
        return 0.0
    if a == b:
        return 1.0
    s1 = SequenceMatcher(None, a, b).ratio()
    s2 = SequenceMatcher(None, " ".join(sorted(a.split())), " ".join(sorted(b.split()))).ratio()
    return max(s1, s2)


@lru_cache(maxsize=1)
def reference() -> dict:
    """{state: {lga: set(wards)}} with the SORMAS spelling, or {} when the file is missing."""
    tree: dict = defaultdict(lambda: defaultdict(set))
    try:
        with open(DATA, encoding="utf-8", newline="") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                st, lg, wd = (r.get("state") or "").strip(), (r.get("lga") or "").strip(), (r.get("ward") or "").strip()
                if st:
                    tree[st]
                    if lg:
                        tree[st][lg]
                        if wd:
                            tree[st][lg].add(wd)
    except OSError:
        return {}
    return {s: {l: set(w) for l, w in ls.items()} for s, ls in tree.items()}


def _best(value: str, candidates) -> tuple:
    """(canonical name or None, score, ambiguous) for the best candidate; ambiguous when two different names tie at the top."""
    v = norm(value)
    v = ALIASES.get(v, v)
    top, second, best = 0.0, 0.0, None
    seen = {}
    for c in candidates:
        n = norm(c)
        if n in seen:
            continue
        seen[n] = c
        s = score(v, ALIASES.get(n, n))
        if s > top:
            second, top, best = top, s, c
        elif s > second:
            second = s
    return best, top, (top >= THRESHOLD and second >= top - 1e-9 and top < 1.0)


def match_name(value, candidates) -> dict:
    """{status: exact|fuzzy|unknown|ambiguous|missing, value, score, canonical}"""
    v = str(value or "").strip()
    if not v:
        return {"status": "missing", "value": "", "score": None, "canonical": None}
    best, s, amb = _best(v, candidates)
    if best is None or s < THRESHOLD:
        return {"status": "unknown", "value": v, "score": round(s * 100) if best else 0, "canonical": best}
    if amb:
        return {"status": "ambiguous", "value": v, "score": round(s * 100), "canonical": best}
    return {"status": "exact" if s >= 1.0 else "fuzzy", "value": v, "score": round(s * 100), "canonical": best}


def is_nigeria_country(v) -> bool:
    return norm(v) in NIGERIA


def apply(recs: list, force: bool = False) -> tuple:
    """Validate and normalise state, lga and ward of Nigerian rows in place. Returns (recs, findings, notes).

    findings: one dict per (field, given value, status) with the rows it affects; notes: plain sentences for the user (the same content, grouped)."""
    ref = reference()
    if not ref or not recs:
        return recs, [], []
    any_country = any(str(r.get("country") or "").strip() for r in recs)
    states = list(ref)
    groups: dict = {}
    n_checked = 0
    blank = Counter()

    def note(r, field, m, extra=""):
        key = (field, m["value"], m["status"], m["canonical"], extra)
        g = groups.setdefault(key, {"field": field, "given": m["value"], "status": m["status"], "suggestion": m["canonical"], "score": m["score"], "rows": [], "extra": extra})
        g["rows"].append(r.get("lab_id") or r.get("sample_id") or "?")

    for r in recs:
        ctry = str(r.get("country") or "").strip()
        if ctry and not is_nigeria_country(ctry):
            continue
        st_m = match_name(r.get("state"), states)
        if not ctry and any_country and st_m["status"] not in ("exact", "fuzzy", "ambiguous"):
            continue                                        # no country and the state is not a Nigerian one: not ours to check
        n_checked += 1
        r["geo_checked"] = "yes"
        # state
        st = None
        if st_m["status"] == "missing":
            blank["state"] += 1
        else:
            note(r, "state", st_m) if st_m["status"] != "exact" else None
            if st_m["status"] in ("exact", "fuzzy"):
                st = st_m["canonical"]
                r["state_given"] = r.get("state", "")
                r["state"] = st
        # lga
        lg = None
        lga_raw = r.get("lga")
        if not str(lga_raw or "").strip():
            blank["lga"] += 1
        else:
            pool = list(ref[st]) if st else [l for s in ref.values() for l in s]
            m = match_name(lga_raw, pool)
            if m["status"] in ("unknown",) and st:
                other = match_name(lga_raw, [l for s in ref.values() for l in s])
                if other["status"] in ("exact", "fuzzy"):
                    owner = [s for s, ls in ref.items() if other["canonical"] in ls]
                    note(r, "lga", {**other, "status": "mismatch"}, extra=f"in {', '.join(owner[:3])}, not {st}")
                    m = None
            if m is not None:
                if m["status"] != "exact":
                    note(r, "lga", m)
                if m["status"] in ("exact", "fuzzy"):
                    lg = m["canonical"]
                    r["lga_given"] = r.get("lga", "")
                    r["lga"] = lg
        # ward
        ward_raw = r.get("ward")
        if not str(ward_raw or "").strip():
            blank["ward"] += 1
        else:
            if st and lg:
                pool = list(ref[st][lg])
            elif st:
                pool = [w for ws in ref[st].values() for w in ws]
            else:
                pool = [w for ls in ref.values() for ws in ls.values() for w in ws]
            m = match_name(ward_raw, pool)
            if m["status"] != "exact":
                note(r, "ward", m)
            if m["status"] in ("exact", "fuzzy"):
                r["ward_given"] = r.get("ward", "")
                r["ward"] = m["canonical"]
    notes = []
    findings = []
    for g in groups.values():
        n = len(g["rows"])
        ids = ", ".join(g["rows"][:3]) + (" ..." if n > 3 else "")
        g["n_rows"] = n
        findings.append(g)
        what = f"{g['field']} '{g['given']}'"
        rows = f"{n} row{'s' if n != 1 else ''} ({ids})"
        if g["status"] == "fuzzy":
            notes.append(f"{what} was matched to the SORMAS name '{g['suggestion']}' ({g['score']}% similar) in {rows}: confirm it, or correct the sheet.")
        elif g["status"] == "ambiguous":
            notes.append(f"{what} fits more than one SORMAS name equally well (for example '{g['suggestion']}') in {rows}: give the full name, or leave it blank.")
        elif g["status"] == "mismatch":
            notes.append(f"{what} exists {g['extra']} in {rows}: correct the state or the LGA, or leave the LGA blank.")
        else:
            hint = f" (closest: '{g['suggestion']}', {g['score']}%)" if g["suggestion"] and (g["score"] or 0) >= 60 else ""
            notes.append(f"{what} is not a SORMAS {g['field']}{hint} in {rows}: correct it, or leave it blank. Nothing is stopped.")
    for f in FIELDS:
        if blank[f]:
            notes.append(f"{f} is blank in {blank[f]} of {n_checked} Nigerian rows: allowed. Supply it where it is known, so DAVT can place the sample.")
    if not any_country and n_checked:
        notes.append("The sheet has no country column: every row was treated as Nigerian. Add a country column to include other countries (they are not checked).")
    return recs, findings, notes


def counts(rows: list) -> tuple:
    """(rows checked, {field: Counter(exact, fuzzy, unknown, missing)}) from sample-table rows, only counts. A row counts when it is Nigerian: its country says so, or the
    table has no country column, or its state is a Nigerian state. A fuzzy value is one the sheet spelt differently from SORMAS (kept as <field>_given when the sheet was
    read); when that spelling is not kept, a value that is already a SORMAS name counts as exact."""
    ref = reference()
    out = {f: Counter() for f in FIELDS}
    any_country = any(str(r.get("country") or "").strip() for r in rows)
    states = set(ref)
    lgas = {l for ls in ref.values() for l in ls}
    wards = {w for ls in ref.values() for ws in ls.values() for w in ws}
    pool = {"state": states, "lga": lgas, "ward": wards}
    n = 0
    for r in rows:
        ctry = str(r.get("country") or "").strip()
        if ctry and not is_nigeria_country(ctry):
            continue
        if not ctry and any_country and str(r.get("state") or "").strip() not in states:
            continue
        n += 1
        for f in FIELDS:
            cur = str(r.get(f) or "").strip()
            given = str(r.get(f + "_given") or "").strip()
            if not cur and not given:
                out[f]["missing"] += 1
            elif given and norm(given) != norm(cur) and cur in pool[f]:
                out[f]["fuzzy"] += 1
            elif cur in pool[f]:
                out[f]["exact"] += 1
            else:
                out[f]["unknown"] += 1
    return n, out
