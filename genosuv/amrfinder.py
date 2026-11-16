"""AMRFinderPlus output, read into pooled tables a surveillance page may show.

AMRFinderPlus (NCBI) calls acquired resistance genes and point mutations in **bacterial** sequence. GenoSuv's
libraries are made with probe capture for a virus, so any bacterium in them is incidental: what this module
exists to do is read the tool's own output honestly, not to turn an incidental hit into a clinical statement.

Three things it refuses to do:

* **It does not invent a denominator.** A gene found in 4 of 7 assembled samples is 4 of 7 assembled samples,
  never 4 of the run. The denominator is the set of samples that were actually searched, which the caller
  states; a sample with no assembly was not searched and is not a negative.
* **It does not promote a hit to a phenotype.** AMRFinderPlus reports an element, its class and the method
  that found it. "Found in the assembly" is not "the organism is resistant", and not "the patient's infection
  is resistant", and nothing here is written as though it were.
* **It does not carry a sample identifier into the pooled tables.** Per-sample rows stay in the run folder,
  exactly as the drug-target screen's do.

The column names follow AMRFinderPlus itself and have changed between versions ("Gene symbol" became "Element
symbol", "Element type" became "Type"), so both spellings are accepted and an unrecognised file is an error
rather than an empty result.
"""
from __future__ import annotations

from collections import Counter, defaultdict

# Each field, with the spellings AMRFinderPlus has used for it. Order matters only for the error message.
FIELDS = {
    "symbol": ("element symbol", "gene symbol"),
    "name": ("element name", "sequence name"),
    "type": ("type", "element type"),
    "subtype": ("subtype", "element subtype"),
    "klass": ("class",),
    "subclass": ("subclass",),
    "method": ("method",),
    "identity": ("% identity to reference", "% identity to reference sequence"),
    "coverage": ("% coverage of reference", "% coverage of reference sequence"),
    "contig": ("contig id",),
    "scope": ("scope",),
}
REQUIRED = ("symbol", "type", "method")
# Methods whose name ends in X are partial or truncated hits: real signal, but not a complete element.
PARTIAL = ("PARTIALX", "PARTIAL_CONTIG_ENDX", "PARTIALP", "PARTIAL_CONTIG_ENDP", "PARTIAL", "PARTIAL_CONTIG_END")


def _norm(name: str) -> str:
    return " ".join(str(name or "").strip().lower().split())


def columns(header: list) -> dict:
    """Map our field names onto this file's columns. Raises when a required field is not there."""
    have = {_norm(h): h for h in header}
    out = {}
    for field, names in FIELDS.items():
        for n in names:
            if n in have:
                out[field] = have[n]
                break
    missing = [f for f in REQUIRED if f not in out]
    if missing:
        raise ValueError("this does not look like AMRFinderPlus output: no column for "
                         + ", ".join(FIELDS[f][0] for f in missing)
                         + f". Columns found: {', '.join(header) or 'none'}")
    return out


def read(rows: list) -> list:
    """Normalise AMRFinderPlus rows. `rows` are dicts straight from the TSV, each with a 'sample' key added."""
    if not rows:
        return []
    cols = columns(list(rows[0].keys()))

    def g(r, field, default=""):
        c = cols.get(field)
        v = r.get(c) if c else None
        v = "" if v is None else str(v).strip()
        return default if v in ("", "NA", "na") else v

    out = []
    for r in rows:
        method = g(r, "method")
        out.append({
            "sample": str(r.get("sample", "") or "").strip(),
            "symbol": g(r, "symbol"),
            "name": g(r, "name"),
            "type": g(r, "type").upper(),
            "subtype": g(r, "subtype").upper(),
            "class": g(r, "klass", "Unclassified"),
            "subclass": g(r, "subclass", ""),
            "method": method,
            "identity": _num(g(r, "identity")),
            "coverage": _num(g(r, "coverage")),
            "contig": g(r, "contig"),
            "scope": g(r, "scope"),
            "complete": method.upper() not in PARTIAL,
        })
    return out


def _num(v):
    try:
        return float(v)
    except (TypeError, ValueError):
        return None


def summarise(rows: list, searched: list, k: int = 5, only_amr: bool = True) -> dict:
    """Pooled tables: by element, by class, and the search itself.

    `searched` is every sample the tool was actually run on - the denominator. A sample with no assembly is
    not in it and is not counted as a sample without resistance genes.

    Counts of samples below k are withheld, and the element table lists only elements reaching k. The element
    rows carry no sample identifier at all; `by_sample` is returned separately for the run folder.
    """
    searched = [str(s) for s in dict.fromkeys(searched)]
    n = len(searched)
    kept = [r for r in rows if (not only_amr or r["type"] == "AMR") and r["sample"] in set(searched)]
    by_element: dict = defaultdict(set)
    detail: dict = {}
    by_class: dict = defaultdict(set)
    for r in kept:
        key = (r["symbol"], r["class"])
        by_element[key].add(r["sample"])
        by_class[r["class"]].add(r["sample"])
        d = detail.setdefault(key, {"name": r["name"], "subtype": r["subtype"], "methods": Counter(),
                                    "complete": 0, "partial": 0, "identity": []})
        d["methods"][r["method"]] += 1
        d["complete" if r["complete"] else "partial"] += 1
        if r["identity"] is not None:
            d["identity"].append(r["identity"])

    elements = []
    withheld = 0
    for (symbol, klass), samples in sorted(by_element.items(), key=lambda kv: (-len(kv[1]), kv[0])):
        if len(samples) < k:
            withheld += 1
            continue
        d = detail[(symbol, klass)]
        ident = sorted(d["identity"])
        elements.append({
            "symbol": symbol, "class": klass, "subtype": d["subtype"], "name": d["name"],
            "samples": len(samples), "searched": n,
            "share": round(len(samples) / n, 4) if n else None,
            "complete": d["complete"], "partial": d["partial"],
            "median_identity": (round(ident[len(ident) // 2], 1) if ident else None),
            "methods": ", ".join(f"{m} ({c})" for m, c in d["methods"].most_common()),
        })
    classes = []
    for klass, samples in sorted(by_class.items(), key=lambda kv: (-len(kv[1]), kv[0])):
        classes.append({"class": klass, "samples": len(samples) if len(samples) >= k else None,
                        "searched": n, "share": (round(len(samples) / n, 4) if n and len(samples) >= k else None)})
    per_sample = Counter(r["sample"] for r in kept)
    found_in = len(per_sample)
    search = {
        "searched": n,
        "with_a_hit": found_in if (found_in == 0 or found_in >= k) else None,
        "elements_seen": len(by_element),
        "elements_shown": len(elements),
        "elements_withheld": withheld,
        "types_seen": sorted({r["type"] for r in rows if r["sample"] in set(searched)}),
    }
    by_sample = [{"sample": s, "elements": per_sample.get(s, 0)} for s in searched]
    return {"elements": elements, "classes": classes, "search": search, "by_sample": by_sample, "k": k}
