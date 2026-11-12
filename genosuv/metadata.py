"""Clinical/epidemiological metadata normalisation and QC."""
from __future__ import annotations

import csv
import datetime as dt
import re

from .xlsx import read_xlsx_records

EXCEL_EPOCH = dt.date(1899, 12, 30)

COLUMN_MAP = {
    "sn": [r"^s/?n$"],
    "lab_id": [r"specimen id", r"^sample[_ ]?id$", r"^lab[_ ]?id$", r"^sample$", r"^sample[ _-]?(name|no|number)$", r"^specimen$", r"^isolate", r"^id$", r"^accession"],
    "age": [r"^age", r"\bage\b"],
    "sex": [r"^gender$", r"^sex$"],
    "state": [r"^state$"],
    "lga": [r"^lga$"],
    "onset_date": [r"onset"],
    "hosp_date": [r"hospitali[sz]ation"],
    "collection_date": [r"specimen collection", r"collection date", r"date collected", r"sampling date"],
    "ct_gpc": [r"ct.*gpc"],
    "ct_l": [r"ct.*\bl\b.*target", r"ct.*l target"],
    "conc": [r"^conc"],
    "result": [r"result"],
    "outcome": [r"fatal|outcome"],
    # optional clinical fields (schema extension; absent from the current ATBU sheet)
    "symptom_duration": [r"symptom duration|duration of (illness|symptoms?)"],
    "symptoms": [r"^symptoms?$", r"clinical features", r"presenting"],
    "malaria_rdt": [r"malaria"],
    "other_tests": [r"other tests?|differential|typhoid|widal"],
    "ribavirin": [r"ribavirin"],
    "treatment": [r"treatment|therapy"],
    "severity": [r"severity|grade"],
    "hcw": [r"health ?care worker|^hcw"],
    "ward": [r"^ward|community|village"],
    "pre_treatment_sample": [r"before treatment|pre-?treatment"],
}
DATE_COLS = ("onset_date", "hosp_date", "collection_date")
NUM_COLS = ("age", "ct_gpc", "ct_l", "conc")


def _map_columns(headers):
    mapping = {}
    for h in headers:
        for canon, pats in COLUMN_MAP.items():
            if canon in mapping.values():
                continue
            if any(re.search(p, h.strip(), re.I) for p in pats):
                mapping[h] = canon
                break
    return mapping


def parse_date(v: str):
    v = (v or "").strip().replace("\xa0", "")
    if not v:
        return None
    if re.fullmatch(r"\d{4,6}(\.\d+)?", v):
        n = int(float(v))
        return EXCEL_EPOCH + dt.timedelta(days=n) if 30000 < n < 70000 else None
    for fmt in ("%Y-%m-%d", "%d/%m/%Y", "%d-%m-%Y", "%d.%m.%Y", "%m/%d/%Y"):
        try:
            return dt.datetime.strptime(v, fmt).date()
        except ValueError:
            pass
    return None


def parse_num(v):
    v = str(v if v is not None else "").replace("\xa0", "").strip()
    try:
        return float(v)
    except ValueError:
        return None


def lab_id_key(lab_id: str) -> str:
    """ATBU/MOGID/LF/22/866 -> '866' (the tail used as Sample_ID on the sequencing sheet)."""
    return (lab_id or "").strip().split("/")[-1].strip()


def norm_result(v: str) -> str:
    v = (v or "").strip().upper()
    for p, name in (("POS", "POSITIVE"), ("NEG", "NEGATIVE"), ("REJ", "REJECTED")):
        if v.startswith(p):
            return name
    return v or "UNKNOWN"


def read_table(path) -> list[dict]:
    """Rows of an .xlsx, .csv, .tsv or .txt table as dicts (header row = keys). The delimiter of text files is detected."""
    import io
    from pathlib import Path
    ext = Path(str(path)).suffix.lower()
    if ext in (".xlsx", ".xlsm"):
        return read_xlsx_records(path)
    if ext == ".xls":
        raise ValueError("old .xls files are not supported: save the sheet as .xlsx or .csv")
    text = open(path, encoding="utf-8-sig", errors="replace", newline="").read()
    first = text.split("\n", 1)[0]
    delim = max((",", ";", "\t", "|"), key=first.count) if first else ","
    rows = []
    for r in csv.DictReader(io.StringIO(text), delimiter=delim):
        r = {(k or "").strip(): (v or "").strip() for k, v in r.items() if k and k.strip()}
        if any(r.values()):
            rows.append(r)
    return rows


def guess_mapping(headers, user: dict | None = None) -> dict:
    """{'mapping': {header: canonical}, 'unmapped': [headers], 'missing': [required canonical names not found]}.
    `user` overrides the guess: {header: canonical} or {header: ''} to ignore a column."""
    mapping = _map_columns(list(headers))
    for h, canon in (user or {}).items():
        if h in headers:
            if canon:
                mapping = {k: v for k, v in mapping.items() if v != canon}       # one header per canonical field
                mapping[h] = canon
            else:
                mapping.pop(h, None)
    return {"mapping": mapping, "unmapped": [h for h in headers if h not in mapping],
            "missing": [c for c in ("lab_id",) if c not in mapping.values()]}


def minimal_record(sample_id: str) -> dict:
    """A record for a sample that has no metadata: only the id is known."""
    rec = {c: "" for c in COLUMN_MAP}
    rec.update(lab_id=sample_id, key=sample_id, result="UNKNOWN", outcome="Unknown", year_id="")
    for c in DATE_COLS + NUM_COLS:
        rec[c] = ""
    rec["sn"] = ""
    return rec


def _normalise(raw: list, cmap: dict) -> tuple[list, list]:
    recs, warnings = [], []
    for r in raw:
        rec = {canon: r.get(h, "") for h, canon in cmap.items()}
        rec["lab_id"] = str(rec.get("lab_id", "")).strip()
        rec["key"] = lab_id_key(rec["lab_id"])
        for c in DATE_COLS:
            d = parse_date(rec.get(c, ""))
            rec[c] = d.isoformat() if d else ""
        for c in NUM_COLS:
            n = parse_num(rec.get(c, ""))
            rec[c] = "" if n is None else n
        rec["result"] = norm_result(rec.get("result", ""))
        rec["outcome"] = (rec.get("outcome") or "").strip().title() or "Unknown"
        for c in ("state", "lga", "sex"):
            rec[c] = (rec.get(c) or "").strip().title()
        parts = rec["lab_id"].split("/")
        rec["year_id"] = "20" + parts[-2] if len(parts) >= 2 and re.fullmatch(r"\d{2}", parts[-2]) else ""
        recs.append(rec)
    seen: dict = {}
    for r in recs:
        seen.setdefault(r["lab_id"], []).append(r)
    for k, v in seen.items():
        if len(v) > 1:
            warnings.append(f"duplicate lab_id {k} ({len(v)} rows)")
    return recs, warnings


def load(path):
    """Load a metadata workbook (strict: the sample id and result columns must be recognised); return (records, warnings)."""
    raw = read_xlsx_records(path)
    if not raw:
        return [], ["empty workbook"]
    cmap = _map_columns(raw[0].keys())
    missing = [c for c in ("lab_id", "result") if c not in cmap.values()]
    if missing:
        raise ValueError(f"required columns not recognised: {missing}; headers={list(raw[0])}")
    return _normalise(raw, cmap)


def load_flexible(path, mapping: dict | None = None):
    """xlsx / csv / tsv with any column names. Returns (records, warnings, info) where info = {mapping, unmapped, source}.
    Only the sample-id column is required (a missing result column becomes UNKNOWN). Pass `mapping` to correct the guess."""
    raw = read_table(path)
    if not raw:
        return [], ["the metadata file has no rows"], {"mapping": {}, "unmapped": [], "source": str(path)}
    g = guess_mapping(list(raw[0].keys()), mapping)
    if g["missing"]:
        raise ValueError("which column holds the sample id? Columns found: " + ", ".join(raw[0].keys()))
    recs, warns = _normalise(raw, g["mapping"])
    if "result" not in g["mapping"].values():
        warns.append("no result (positive/negative) column was recognised: results are 'UNKNOWN'")
    return recs, warns, {"mapping": g["mapping"], "unmapped": g["unmapped"], "source": str(path)}


def qc(recs: list) -> list:
    """Per-record logical checks."""
    out = []
    for r in recs:
        probs = []
        o, h, c = r.get("onset_date"), r.get("hosp_date"), r.get("collection_date")
        if o and h and o > h:
            probs.append("onset_after_hospitalisation")
        if o and c and o > c:
            probs.append("onset_after_collection")
        if h and c and h > c:
            probs.append("hospitalisation_after_collection")
        for k in ("ct_gpc", "ct_l"):
            v = r.get(k)
            if v != "" and not (5 <= v <= 45):
                probs.append(f"{k}_out_of_range")
        if r["result"] == "NEGATIVE" and (r.get("ct_gpc") != "" or r.get("ct_l") != ""):
            probs.append("negative_with_ct")
        if r["result"] == "POSITIVE" and r.get("ct_gpc") == "" and r.get("ct_l") == "":
            probs.append("positive_without_ct")
        if r.get("age") != "" and not (0 <= r["age"] <= 110):
            probs.append("age_out_of_range")
        if r.get("year_id") and c and abs(int(c[:4]) - int(r["year_id"])) > 1:
            probs.append("collection_year_vs_id_year")
        if not r.get("state") or not r.get("lga"):
            probs.append("missing_location")
        if probs:
            out.append({"lab_id": r["lab_id"], "problems": ";".join(probs)})
    return out


def completeness(recs: list) -> list:
    cols = ["age", "sex", "state", "lga", "onset_date", "hosp_date", "collection_date", "ct_gpc", "ct_l", "outcome"]
    extra = ["symptom_duration", "symptoms", "malaria_rdt", "other_tests", "ribavirin", "treatment", "severity",
             "hcw", "ward", "pre_treatment_sample"]
    cols += [c for c in extra if recs and c in recs[0]]
    n = len(recs)
    return [(c, sum(1 for r in recs if r.get(c) not in ("", None, "Unknown")), n) for c in cols]


def write_tsv(rows: list, path):
    if not rows:
        return
    import os
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    cols = list(dict.fromkeys(k for r in rows for k in r))
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def read_tsv(path) -> list:
    with open(path, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))
