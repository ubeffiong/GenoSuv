"""Data-release and surveillance-system exports (privacy-minimising by default)."""
from __future__ import annotations

import csv
import hashlib

from . import epi


def _segment_ids() -> list:
    """The active pathogen's segment ids (S and L for Lassa), for the per-segment columns."""
    from . import pathogens
    return pathogens.active().segment_ids


def _pseudo(lab_id: str, salt: str) -> str:
    """Salted pseudonym. 16 hex chars (64 bits): a 40-bit tag is brute-forceable against a
    guessed ID list once the salt leaks, and the alias is only a label, so length is free."""
    return "GS-" + hashlib.sha256((salt + lab_id).encode()).hexdigest()[:16].upper()


QUASI_IDENTIFIERS = ("region", "lga", "collection_month", "age_band", "sex")

# A pseudonym is sha256(salt + lab_id). Lab IDs come from a small, guessable space (a site prefix,
# a year and a running number), so a short or guessable salt lets anyone who sees the aliases
# re-derive the IDs. And a k of 1 or 2 releases small cells as they are: k-anonymity then means
# nothing. Both are refused where a release is produced, rather than documented.
MIN_SALT_LENGTH = 12
from .disclosure import MIN_K   # noqa: E402  (the one floor: genosuv/disclosure.py)
RELEASE_GROUP_COLUMNS = ("state", "lga", "region", "lineage", "ref_group", "genome_status", "sex", "age_band")


def resolve_salt(arg: str | None = None, salt_file: str | None = None) -> str:
    """The salt from the command line, else a file (--salt-file or GENOSUV_SALT_FILE), else GENOSUV_SALT.

    A salt on the command line sits in shell history, the process list and, for a Nextflow task, the
    task's .command.sh. A file keeps it out of all three: only the path is visible. The first line of
    the file is the salt."""
    import os
    if arg:
        return arg.strip()
    path = salt_file or os.environ.get("GENOSUV_SALT_FILE")
    if path:
        try:
            with open(path, encoding="utf-8") as fh:
                got = fh.readline().strip()
        except OSError as e:
            raise ValueError(f"cannot read the salt file {path}: {e}") from e
        if not got:
            raise ValueError(f"the salt file {path} is empty (its first line is the salt)")
        return got
    return (os.environ.get("GENOSUV_SALT") or "").strip()


def check_release_params(salt: str, k: int) -> None:
    """Raise ValueError for a salt too weak to protect the aliases or a k too small to protect cells."""
    if len((salt or "").strip()) < MIN_SALT_LENGTH:
        raise ValueError(f"the salt must be at least {MIN_SALT_LENGTH} characters (a short salt lets the lab IDs be "
                         "re-derived from the aliases); generate one with `python -c \"import secrets;"
                         "print(secrets.token_urlsafe(24))\"` and keep it private, in GENOSUV_SALT")
    if int(k) < MIN_K:
        raise ValueError(f"k must be at least {MIN_K}: with a smaller k single people are released as they are")


def k_anonymise(rows: list, k: int = 5, quasi=QUASI_IDENTIFIERS) -> list:
    """Suppress quasi-identifier values in groups smaller than k (small-cell suppression).

    A pseudonymised line list is still re-identifiable when one row is the only 25-34 year old
    man from a given LGA in a given month. Fields are generalised away, coarsest-last, until
    every released combination is shared by at least k rows."""
    rows = [dict(r) for r in rows]
    present = [q for q in quasi if any(r.get(q) for r in rows)]
    if not present or len(rows) < k:
        # Too few rows to release any combination safely: generalise every quasi-identifier.
        for r in rows:
            for q in present:
                r[q] = "withheld"
        return rows

    def groups():
        counts: dict = {}
        for r in rows:
            key = tuple(r.get(q, "") for q in present)
            counts[key] = counts.get(key, 0) + 1
        return counts

    # Generalise the most specific field first, then the next, until every released
    # combination is shared by at least k rows.
    for field in reversed(present):
        counts = groups()
        if all(c >= k for c in counts.values()):
            return rows
        for r in rows:
            if counts[tuple(r.get(q, "") for q in present)] < k:
                r[field] = "withheld"
    counts = groups()
    if any(c < k for c in counts.values()):       # still identifying: withhold everything left
        for r in rows:
            if counts[tuple(r.get(q, "") for q in present)] < k:
                for q in present:
                    r[q] = "withheld"
    return rows


def public_release(rows: list, salt: str, geo: str = "state", k: int = 5,
                   suppress_small_cells: bool = True) -> list:
    """Repository-ready metadata. Direct identifiers never leave: lab IDs are salted-hashed,
    dates generalised to month, ages to bands, location to state (or LGA if geo='lga').
    The salt must be kept private by the data custodian."""
    out = []
    for r in rows:
        if r.get("result") != "POSITIVE" or r.get("genome_status") not in ("PASS", "PARTIAL"):
            continue
        rec = {"sample_alias": _pseudo(r["lab_id"], salt), "host": "Homo sapiens",
               "collection_month": (r.get("collection_date") or "")[:7] or "unknown",
               "country": "Nigeria", "region": r.get("state", ""),
               "age_band": epi.age_band(r.get("age")), "sex": r.get("sex", ""),
               "lineage": r.get("lineage", ""), "lineage_source": r.get("lineage_source", ""),
               "nearest_reference_group": r.get("ref_group", ""),
               **{f"segment_{s_}_completeness": r.get(f"completeness_{s_}", "") for s_ in _segment_ids()}}
        if geo == "lga":
            rec["lga"] = r.get("lga", "")
        out.append(rec)
    return k_anonymise(out, k) if suppress_small_cells else out


# ---------------------------------------------------------------- repository submission (sample metadata)
# Column names follow the ENA virus pathogen sample checklist (ERC000033) as recalled when this
# was written. Checklists change: validate the file against the CURRENT checklist in the
# repository's own validator before submitting. Pathoplexus and GenBank use different schemas
# and are not produced here.
ENA_COLUMNS = ("sample_alias", "tax_id", "scientific_name", "collecting institution", "collection date",
               "geographic location (country and/or sea)", "geographic location (region and locality)",
               "host common name", "host scientific name", "host health state", "host sex",
               "isolate", "isolation source host-associated", "note")
ENA_MANDATORY = ("collecting institution", "collection date", "geographic location (country and/or sea)",
                 "host common name", "host health state", "host scientific name", "host sex", "isolate",
                 "isolation source host-associated")
_MISSING_WITHHELD = "restricted access"        # INSDC missing-value term for data held back on purpose
_MISSING_UNKNOWN = "not collected"


def submission_table(rows: list, salt: str, institution: str, consent_confirmed: bool = False,
                     k: int = 5, scientific_name: str | None = None, tax_id: str | None = None) -> tuple:
    """(rows, issues): sample metadata for an ENA submission, built from the anonymised public release.

    Refuses to run unless the caller states that ethics approval / consent covers public release
    and the data-sharing agreement (NCDC, ATBU, funders) has been checked. Dates are month
    precision and locations state level, small cells are suppressed (k-anonymity), IDs are salted
    pseudonyms: this is the same disclosure level as `public_release`, never finer.
    `issues` lists mandatory fields that are empty or withheld, so a submission is not attempted
    blind."""
    from . import pathogens
    prof = pathogens.active()
    if prof.id == "lassa":
        scientific_name, tax_id = scientific_name or "Lassa mammarenavirus", tax_id or "11620"
    else:
        scientific_name = scientific_name or str(prof.taxonomy.get("organism") or prof.name)
        tax_id = tax_id or str(prof.taxonomy.get("taxid") or "")
    if not consent_confirmed:
        raise ValueError("submission tables are only produced after you confirm that consent/ethics approval and the "
                         "data-sharing agreement cover public release (--confirm-release)")
    if not (institution or "").strip():
        raise ValueError("the collecting institution is required by the checklist")
    check_release_params(salt, k)
    rel = public_release(rows, salt, geo="state", k=k)
    out, issues = [], []
    for r in rel:
        month = r.get("collection_month", "")
        withheld = "withheld" in (month, r.get("region"))
        sex = (r.get("sex") or "").strip().lower()
        rec = {
            "sample_alias": r["sample_alias"], "tax_id": tax_id, "scientific_name": scientific_name,
            "collecting institution": institution.strip(),
            "collection date": (_MISSING_WITHHELD if month in ("withheld", "unknown", "") else month),
            "geographic location (country and/or sea)": r.get("country") or _MISSING_UNKNOWN,
            "geographic location (region and locality)": (_MISSING_WITHHELD if r.get("region") == "withheld"
                                                          else (r.get("region") or _MISSING_UNKNOWN)),
            "host common name": "human", "host scientific name": "Homo sapiens",
            "host health state": "diseased",
            "host sex": sex if sex in ("male", "female") else (_MISSING_WITHHELD if r.get("sex") == "withheld" else _MISSING_UNKNOWN),
            "isolate": r["sample_alias"], "isolation source host-associated": "blood or serum (confirm per sample)",
            "note": "locations/dates generalised for privacy" if withheld or month else "",
        }
        out.append(rec)
        for col in ENA_MANDATORY:
            if not rec.get(col) or rec[col] in (_MISSING_UNKNOWN,):
                issues.append({"sample_alias": rec["sample_alias"], "field": col, "problem": "empty or 'not collected'"})
    if out:
        issues.append({"sample_alias": "", "field": "isolation source host-associated",
                       "problem": "set from a default: replace with the real specimen type per sample before submitting"})
    return out, issues


def surveillance_linelist(rows: list) -> list:
    """Genomic results keyed by lab ID for joining into SORMAS/DHIS2/NCDC line list."""
    cols = ("lab_id", "result", "lineage", "lineage_source", "ref_group", "lineage_screen_flag",
            "genome_status", *[f"completeness_{s_}" for s_ in _segment_ids()], "segments_missing",
            "cluster", "assay_risk", "nextclade_clade", "nextclade_qc", "sequencing_run")
    return [{c: r.get(c, "") for c in cols} for r in rows]


def write_csv(rows: list, path, delimiter=","):
    if not rows:
        open(path, "w", encoding="utf-8").write("")
        return
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(dict.fromkeys(k for r in rows for k in r)), delimiter=delimiter,
                           extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)

FEDERATED_FIELDS = ("state", "season", "lineage", "ref_group", "genome_status")


def federated_summary(rows: list, by: str = "state", k: int = 5, season_month: int = 10) -> tuple:
    """(aggregate rows, issues): counts only, for a federated analysis node.

    The governance problem this addresses: cross-site analysis usually means shipping
    patient-level sequence data out of the country. For many questions - lineage frequency by
    state and season, genome recovery rates, assay-risk shares - counts are enough, and counts
    can leave when records cannot.

    Nothing individual-level is emitted: no identifiers, no dates finer than a season, no
    sequences, and any cell below k is suppressed rather than rounded, because a count of one
    is a person."""
    import datetime as _dt
    if int(k) < MIN_K:
        raise ValueError(f"k must be at least {MIN_K}")
    if by not in RELEASE_GROUP_COLUMNS:
        raise ValueError(f"cannot aggregate by {by!r}: choose one of {', '.join(RELEASE_GROUP_COLUMNS)} "
                         "(an identifying column such as lab_id or age would turn counts into records)")

    def season(d):
        try:
            dd = _dt.date.fromisoformat((d or "")[:10])
        except ValueError:
            return "unknown"
        y = dd.year if dd.month >= season_month else dd.year - 1
        return f"{y}/{str(y + 1)[-2:]}"

    groups: dict = {}
    for r in rows:
        if not r.get("sample_id"):
            continue
        key = (r.get(by) or "Unknown", season(r.get("collection_date", "")),
               r.get("lineage") or "", r.get("ref_group") or "", r.get("genome_status") or "")
        groups[key] = groups.get(key, 0) + 1
    out, suppressed = [], 0
    for (place, seas, lin, grp, status), n in sorted(groups.items()):
        if n < k:
            suppressed += 1
            continue
        out.append({by: place, "season": seas, "lineage": lin, "ref_group": grp,
                    "genome_status": status, "genomes": n})
    issues = [{"level": "info", "issue": f"cells below k={k} are suppressed",
               "detail": f"{suppressed} cell(s) were suppressed. The number of genomes in them is deliberately "
                         "not stated: against a known total it would reveal the suppressed counts"}]
    if not out:
        issues.append({"level": "warn", "issue": "every cell was below k: nothing can be released",
                       "detail": "aggregate over a coarser stratum (state rather than LGA, or season "
                                 "rather than month) before trying again"})
    issues.append({"level": "info", "issue": "counts only: no identifiers, no dates finer than a "
                                             "season, no sequences",
                   "detail": "for a question counts cannot answer, the analysis has to run inside the "
                             "jurisdiction and only its parameters leave"})
    return out, issues
