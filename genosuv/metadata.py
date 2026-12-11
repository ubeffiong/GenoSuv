"""Clinical/epidemiological metadata normalisation and QC."""
from __future__ import annotations

import csv
import datetime as dt
import re

from .xlsx import read_xlsx_records

EXCEL_EPOCH = dt.date(1899, 12, 30)

COLUMN_MAP = {
    "sn": [r"^s/?n$"],
    "rin": [r"^rin$", r"rna integrity"],
    "residual_volume_ul": [r"residual.*vol", r"volume left", r"remaining.*vol"],
    "library_complexity": [r"library complexity", r"^complexity$"],
    "batch": [r"^batch", r"extraction batch", r"^plate"],
    "lab_id": [r"specimen id", r"^sample[_ ]?id$", r"^lab[_ ]?id$", r"^sample$", r"^sample[ _-]?(name|no|number)$", r"^specimen$", r"^isolate", r"^id$", r"^accession"],
    # Link identifiers, supplied by the laboratory when it prepares the sheet. Direct identifiers: they never reach a public table.
    "epid_number": [r"^epid", r"\bepid\b", r"sormas.*(epid|case).*(id|no|number|key)"],
    "lab_number": [r"^lab(oratory)?[ _-]?(number|no\.?|num|#)$", r"^lab(oratory)?[ _-]?serial"],
    # Which laboratory ran the sample (per-laboratory quality) and which run it was on (batch effects). Run and batch ids are made opaque before they leave.
    "sequencing_lab": [r"sequenc\w*[ _-]?(lab|site|cent(re|er)|facility)", r"^lab(oratory)?[ _-]?(name|code)$", r"^performing lab"],
    "referral_lab": [r"referr\w*[ _-]?(lab|site|facility)", r"^sent (from|by)", r"^first lab"],
    "sequencing_run": [r"sequenc\w*[ _-]?run", r"^run[ _-]?(id|no\.?|number|name)?$", r"flow ?cell"],
    "age": [r"^age", r"\bage\b"],
    "sex": [r"^gender$", r"^sex$"],
    "country": [r"^country$", r"country of (origin|sample|collection|residence)", r"^nation"],
    "state": [r"^state$", r"^province$", r"^region$", r"^admin ?1$"],
    "lga": [r"^lga$"],
    "onset_date": [r"onset"],
    "hosp_date": [r"hospitali[sz]ation"],
    "collection_date": [r"specimen collection", r"collection[ _-]?date", r"date[ _-]?collected", r"sampl(e|ing)[ _-]?date", r"^date$"],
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
    # "Treatment Centre" is a PLACE, not a therapy: a bare /treatment/ match claimed that
    # header before collection_site could, and silently filed a facility name as a treatment.
    "treatment": [r"^treatment$", r"treatment (given|received|started)", r"therapy", r"^drugs?$"],
    "severity": [r"severity|grade"],
    "hcw": [r"health ?care worker|^hcw"],
    "ward": [r"^ward|community|village"],
    "pre_treatment_sample": [r"before treatment|pre-?treatment"],
    # --- fields that gate whole classes of analysis. Each one is absent from the current
    # sheet, and each absence blocks something specific, so they are recognised now: the
    # analyses below cannot be run retrospectively on data that was never collected.
    "sequencing_date": [r"sequenc\w* date", r"date sequenced", r"run date"],          # turnaround
    "specimen_type": [r"specimen type", r"sample type", r"^compartment$", r"^matrix$"],  # compartments
    "timepoint": [r"^timepoint$", r"^visit$", r"day post|days? since onset|follow.?up day"],
    "host_species": [r"host species", r"^host$", r"^species$"],                        # One Health
    "collection_site": [r"facility|hospital|clinic|treatment cent(re|er)|^centre$|^center$"],  # nosocomial chains
    "latitude": [r"^lat(itude)?$"],
    "longitude": [r"^lon(gitude)?$", r"^long$"],                                       # isolation by distance
    "differential_diagnosis": [r"differential diagnos|final diagnos|alternative diagnos"],
    "vaccination_status": [r"vaccinat"],                                               # vaccine-era surveillance
    "pregnancy": [r"pregnan"],
    "hearing_loss": [r"hearing|audiolog|sensorineural"],                               # sequelae
}
DATE_COLS = ("onset_date", "hosp_date", "collection_date", "sequencing_date")
NUM_COLS = ("age", "ct_gpc", "ct_l", "conc", "latitude", "longitude", "timepoint", "rin", "residual_volume_ul", "library_complexity")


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


AMBIGUOUS_DATE = re.compile(r"(\d{1,2})[/.\-](\d{1,2})[/.\-](\d{2,4})")


def parse_date(v: str, notes: list | None = None, field: str = ""):
    """Parse a date cell, day-first (the convention of the source workbooks).

    When `notes` is given, a value that could equally be read month-first (03/04/2024) is
    recorded as ambiguous, and a value that cannot be parsed at all is recorded too, instead
    of silently becoming an empty cell."""
    raw = v
    v = (str(v) if v is not None else "").strip().replace("\xa0", "")
    if not v:
        return None
    if re.fullmatch(r"\d{4,6}(\.\d+)?", v):
        n = int(float(v))
        if 30000 < n < 70000:
            return EXCEL_EPOCH + dt.timedelta(days=n)
        if notes is not None:
            notes.append(f"{field or 'date'}: '{raw}' is a bare number outside the Excel date range")
        return None
    m = AMBIGUOUS_DATE.fullmatch(v)
    if m and notes is not None:
        a, b = int(m.group(1)), int(m.group(2))
        if a <= 12 and b <= 12 and a != b:
            notes.append(f"{field or 'date'}: '{raw}' is ambiguous; read day-first as day {a}, month {b}")
    for fmt in ("%Y-%m-%d", "%d/%m/%Y", "%d-%m-%Y", "%d.%m.%Y", "%d/%m/%y", "%Y/%m/%d"):
        try:
            return dt.datetime.strptime(v, fmt).date()
        except ValueError:
            pass
    mm = re.fullmatch(r"(\d{4})-(0[1-9]|1[0-2])", v)
    if mm:                                              # public sequence records often give only the month: use the middle of it, and say so
        if notes is not None:
            notes.append(f"{field or 'date'}: '{raw}' has month precision only; the 15th is used")
        return dt.date(int(mm.group(1)), int(mm.group(2)), 15)
    if notes is not None:
        notes.append(f"{field or 'date'}: '{raw}' could not be read as a date and is blank in the output")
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


# 'POSSIBLE', 'PRESUMPTIVE' and friends start with 'POS' but are NOT positive results.
# Matching is by whole word (token prefix), never by substring: the old substring test matched
# 'ND' inside 'UNDETECTED' and 'sECoND', so a clear negative became INDETERMINATE.
INDETERMINATE = ("POSSIBLE", "PRESUMPT", "PROBABLE", "SUSPECT", "EQUIVOCAL", "INDETERMIN",
                 "INCONCLUSIVE", "BORDERLINE", "PENDING", "AWAIT")
_NEG_WORDS = ("NEG", "UNDETECT", "NONREACT", "ABSENT")
_POS_WORDS = ("POS", "REACTIVE", "DETECTED", "CONFIRMED")


def _tokens(v: str) -> list:
    return re.findall(r"[A-Z]+", (v or "").upper())


def norm_result(v: str) -> str:
    """Normalise a PCR result. Anything that is not clearly positive, negative or rejected is
    INDETERMINATE or UNKNOWN - never silently promoted to POSITIVE. A string that carries both
    a positive and a negative word ('positive ... negative') is INDETERMINATE."""
    raw = (v or "").strip()
    if not raw:
        return "UNKNOWN"
    toks = _tokens(raw)
    if not toks:
        return "UNKNOWN"
    joined = " ".join(toks)
    if (any(t.startswith(p) for t in toks for p in INDETERMINATE) or "ND" in toks
            or "NOT DONE" in joined or "NOT TESTED" in joined):
        return "INDETERMINATE"
    neg = False
    pos = False
    for i, t in enumerate(toks):
        negated = i > 0 and toks[i - 1] in ("NOT", "NON", "NO")
        is_pos = any(t.startswith(w) for w in _POS_WORDS) and t != "NOT"
        is_neg = any(t.startswith(w) for w in _NEG_WORDS)
        if is_pos and negated:        # 'not detected', 'not positive'
            neg = True
        elif is_neg and negated:      # 'not negative'
            pos = True
        elif is_pos:
            pos = True
        elif is_neg:
            neg = True
    if pos and neg:
        return "INDETERMINATE"
    if pos:
        return "POSITIVE"
    if neg:
        return "NEGATIVE"
    if any(t.startswith("REJ") for t in toks):
        return "REJECTED"
    return raw.upper()


# Outcome vocabulary: the workbooks use several words for the same two states.
OUTCOME_MAP = {"DIED": "Dead", "DEAD": "Dead", "DECEASED": "Dead", "DEATH": "Dead", "MORTALITY": "Dead",
               "DISCHARGED": "Alive", "ALIVE": "Alive", "RECOVERED": "Alive", "SURVIVED": "Alive",
               "CURED": "Alive", "IMPROVED": "Alive",
               "": "Unknown", "UNKNOWN": "Unknown", "LTFU": "Unknown", "LOST TO FOLLOW UP": "Unknown",
               "TRANSFERRED": "Unknown", "REFERRED": "Unknown", "ON ADMISSION": "Unknown",
               "ADMITTED": "Unknown", "ONGOING": "Unknown"}


def norm_outcome(v: str) -> str:
    """'Died'/'Discharged' and similar wording map onto Dead/Alive.

    These used to fall through to a title-cased string, so they were dropped from every
    outcome analysis: a cohort of deaths could silently become a cohort of 'Unknown'.
    The fallback matches whole words and refuses negated phrases: the old substring test turned
    'not recovered' into Alive and 'not died' into Dead."""
    s = (v or "").strip().upper()
    if s in OUTCOME_MAP:
        return OUTCOME_MAP[s]
    toks = _tokens(s)
    if any(t in ("NOT", "NON", "NO", "NEVER", "WITHOUT") for t in toks):
        return "Unknown"
    padded = " " + " ".join(toks) + " "
    found = {out for k, out in OUTCOME_MAP.items() if k and f" {k} " in padded}
    found.discard("Unknown")
    if len(found) == 1:
        return found.pop()
    return "Unknown"          # nothing recognised, or both Dead and Alive words present


CT_CENSOR = re.compile(r"^\s*(>=?|<=?)\s*([0-9]+(?:\.[0-9]+)?)\s*$")
CT_UNDETECTED = ("UNDETERMINED", "UNDET", "NEGATIVE", "NEG", "NO CT", "NOT DETECTED", "ND", "N/A")


def parse_ct(v):
    """(value, censoring) for a Ct cell.

    '>40' and 'Undetermined' are not missing data: they mean the target was not detected by
    the end of the run. Treating them as missing biases every Ct comparison towards the
    detectable samples, so the censoring is carried alongside the value."""
    raw = str(v if v is not None else "").replace(" ", "").strip()
    if not raw:
        return None, ""
    if raw.upper() in CT_UNDETECTED:
        return None, "undetected"
    m = CT_CENSOR.match(raw)
    if m:
        return float(m.group(2)), ("right_censored" if m.group(1).startswith(">") else "left_censored")
    n = parse_num(raw)
    return (n, "") if n is not None else (None, "unparsed")


def read_table(path) -> list[dict]:
    """Rows of an .xlsx, .csv, .tsv or .txt table as dicts (header row = keys). The delimiter of text files is detected."""
    import io
    from pathlib import Path
    ext = Path(str(path)).suffix.lower()
    if ext in (".xlsx", ".xlsm"):
        return read_xlsx_records(path)
    if ext == ".xls":
        raise ValueError("old .xls files are not supported: save the sheet as .xlsx or .csv")
    raw = open(path, "rb").read()
    try:
        text = raw.decode("utf-8-sig")
    except UnicodeDecodeError:
        text = raw.decode("cp1252", errors="replace")     # the usual spreadsheet export; keeps accented names instead of U+FFFD
    text = text.replace("\r\n", "\n").replace("\r", "\n")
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


EPID_OK = re.compile(r"[A-Z0-9][A-Z0-9/_.\-]{3,39}")


def norm_epid(v) -> str:
    """An EPID number as one token: trimmed, upper case, dashes of every kind as '-', no spaces around separators. Never invents or pads a value."""
    t = str(v if v is not None else "").replace(" ", " ").strip().upper()
    t = re.sub(r"[‐-―−]", "-", t)
    t = re.sub(r"\s*([/_.\-])\s*", r"\1", t)
    return t


def norm_lab_number(v) -> str:
    t = str(v if v is not None else "").replace(" ", " ").strip()
    if re.fullmatch(r"\d+\.0", t):                      # a spreadsheet read 1332 as 1332.0
        t = t[:-2]
    return t


def epid_problem(epid: str) -> str:
    """'' when the value can be used as a link key, else the reason. The format is deliberately lenient (SORMAS installations differ);
    what is refused is what can never be a key: spaces left inside, odd characters, too short or too long, or a value that looks like a date."""
    if not epid:
        return "missing"
    if " " in epid:
        return "contains spaces"
    if not EPID_OK.fullmatch(epid):
        return "unexpected characters or length (letters, digits and / _ . - only, 4 to 40 characters)"
    if re.fullmatch(r"\d{1,4}[/.\-]\d{1,2}[/.\-]\d{1,4}", epid):
        return "looks like a date, not an EPID number (a spreadsheet may have converted it)"
    return ""


def _normalise(raw: list, cmap: dict) -> tuple[list, list]:
    recs, warnings = [], []
    for r in raw:
        rec = {canon: r.get(h, "") for h, canon in cmap.items()}
        rec["lab_id"] = str(rec.get("lab_id", "")).strip()
        rec["key"] = lab_id_key(rec["lab_id"])
        notes = []
        for c in DATE_COLS:
            d = parse_date(rec.get(c, ""), notes, c)
            rec[c] = d.isoformat() if d else ""
        for c in NUM_COLS:
            if c in ("ct_gpc", "ct_l"):
                n, cens = parse_ct(rec.get(c, ""))
                rec[c] = "" if n is None else n
                rec[c + "_censoring"] = cens
                if cens == "unparsed":
                    notes.append(f"{c}: '{rec.get(c)}' could not be read as a Ct value")
            else:
                n = parse_num(rec.get(c, ""))
                rec[c] = "" if n is None else n
        rec["result"] = norm_result(rec.get("result", ""))
        rec["outcome_raw"] = (rec.get("outcome") or "").strip()
        rec["outcome"] = norm_outcome(rec.get("outcome", ""))
        rec["parse_notes"] = "; ".join(notes)
        if notes:
            warnings.extend(f"{rec['lab_id'] or '?'}: {n}" for n in notes)
        for c in ("state", "lga", "sex"):
            rec[c] = (rec.get(c) or "").strip().title()
        if "epid_number" in rec:
            rec["epid_number"] = norm_epid(rec.get("epid_number"))
        if "lab_number" in rec:
            rec["lab_number"] = norm_lab_number(rec.get("lab_number"))
        parts = rec["lab_id"].split("/")
        rec["year_id"] = "20" + parts[-2] if len(parts) >= 2 and re.fullmatch(r"\d{2}", parts[-2]) else ""
        recs.append(rec)
    seen: dict = {}
    for r in recs:
        seen.setdefault(r["lab_id"], []).append(r)
    for k, v in seen.items():
        if len(v) > 1:
            warnings.append(f"duplicate lab_id {k} ({len(v)} rows)")
    warnings.extend(link_id_warnings(recs))
    from . import geoval
    recs, _geo, geo_notes = geoval.apply(recs)             # Nigerian rows only: names are matched to the SORMAS lists (80 percent fuzzy); never stops anything
    warnings.extend("place names: " + n for n in geo_notes)
    return recs, warnings


def link_id_warnings(recs: list) -> list:
    """Whole-sheet checks of the link identifiers (only when the sheet has them)."""
    out = []
    if not any(r.get("epid_number") or r.get("lab_number") for r in recs):
        return out
    by_num: dict = {}
    for r in recs:
        if r.get("lab_number"):
            by_num.setdefault(r["lab_number"], set()).add(r["lab_id"])
    for num, ids in sorted(by_num.items()):
        if len(ids) > 1:
            out.append(f"lab_number {num} belongs to {len(ids)} different sample ids ({', '.join(sorted(ids)[:4])}): a lab number must identify one specimen")
    by_epid: dict = {}
    for r in recs:
        if r.get("epid_number"):
            by_epid.setdefault(r["epid_number"], []).append(r)
    for e, rows in sorted(by_epid.items()):
        sexes = {r.get("sex") for r in rows if r.get("sex")}
        states = {r.get("state") for r in rows if r.get("state")}
        if len(sexes) > 1 or len(states) > 1:
            out.append(f"epid_number {e} is on {len(rows)} rows with different sex or state: one EPID number is one case, check for a mistyped number")
    lab_like = {r["lab_id"] for r in recs}
    for r in recs:
        if r.get("epid_number") and r["epid_number"] in lab_like and r["epid_number"] != r["lab_id"]:
            out.append(f"{r['lab_id']}: the epid_number equals another row's sample id: the two columns may be swapped")
    return out


LINK_IDS_WHY = ("The EPID number and the lab number are not needed to run the analysis, and nothing here is stopped or removed without them. "
                "They are needed for genomic surveillance: they link each genome to its SORMAS case and specimen, so that genomic results can be read "
                "next to the case record. Without them the genomes still count in every aggregate result, but cannot be linked case by case.")


def link_id_report(recs: list, cw_rows: list) -> dict:
    """What the restricted tier needs: for every sequenced library that matched a metadata row, does the sheet give a usable EPID number and a lab number?
    {rows, n, n_epid_ok, n_lab_ok, sheet_has_columns}. Only the primary library of a case counts as a case; the others are listed, not counted."""
    by_lab = {r["lab_id"]: r for r in recs}
    has = bool(recs) and any(("epid_number" in r) or ("lab_number" in r) for r in recs)
    rows = []
    for c in cw_rows:
        r = by_lab.get(c.get("lab_id"))
        if not r:
            continue
        why = epid_problem(r.get("epid_number", "")) if has else "column not in the sheet"
        rows.append({"sample_id": c["sample_id"], "lab_id": c["lab_id"], "is_primary_library": c.get("is_primary_library", 1),
                     "epid_number": r.get("epid_number", ""), "lab_number": r.get("lab_number", ""),
                     "epid_status": "ok" if not why else ("missing" if why == "missing" else "invalid: " + why),
                     "lab_number_status": "ok" if r.get("lab_number") else "missing"})
    prim = [x for x in rows if str(x["is_primary_library"]) != "0"]
    return {"rows": rows, "n": len(prim), "n_epid_ok": sum(1 for x in prim if x["epid_status"] == "ok"),
            "n_lab_ok": sum(1 for x in prim if x["lab_number_status"] == "ok"), "sheet_has_columns": has}


def load(path):
    """Load a metadata table: .xlsx, .csv, .tsv or .txt (strict: the sample id and result columns must be recognised); return (records, warnings)."""
    raw = read_table(path)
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
        if "epid_number" in r:
            if r.get("result") == "POSITIVE" or r.get("epid_number"):
                why = epid_problem(r.get("epid_number", ""))
                if why == "missing":
                    probs.append("epid_number_missing")
                elif why:
                    probs.append("epid_number_invalid: " + why)
            if r.get("result") == "POSITIVE" and not r.get("lab_number"):
                probs.append("lab_number_missing")
        if probs:
            out.append({"lab_id": r["lab_id"], "problems": ";".join(probs)})
    return out


def completeness(recs: list) -> list:
    cols = ["age", "sex", "state", "lga", "onset_date", "hosp_date", "collection_date", "ct_gpc", "ct_l", "outcome", "epid_number", "lab_number"]
    extra = ["symptom_duration", "symptoms", "malaria_rdt", "other_tests", "ribavirin", "treatment", "severity",
             "hcw", "ward", "pre_treatment_sample"]
    cols += [c for c in extra if recs and c in recs[0]]
    n = len(recs)
    return [(c, sum(1 for r in recs if r.get(c) not in ("", None, "Unknown")), n) for c in cols]


def read_rows(path) -> list:
    """Rows of a TSV, or [] when the path is empty or missing (optional inputs)."""
    from pathlib import Path
    return read_tsv(path) if path and Path(path).exists() else []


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
    from .core.tsv import read_rows
    return read_rows(path, missing_ok=False)
