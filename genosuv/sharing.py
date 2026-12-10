"""Sharing policy as code: who may receive which field of which record, and a tamper-evident record of what was released.

Why this exists. Rules for sharing pathogen sequence data are not settled (national authorities decide first; repositories and the
access-and-benefit-sharing system are still being negotiated). A tool that hard-codes one destination is a bet on one outcome. Here the
rule is a file the owner of the data writes and signs off, and every release is checked against it and written to a ledger.

The model is deliberately small.

  tier       how far a field may travel:  national_only < aggregate < open
  field      each field has the most open tier it may reach; a field not named in the policy is `national_only` (unknown is restricted)
  record     is released only if it carries consent (when the policy requires it) and its embargo has passed
  destination a named place with the least-restricted tier it receives; a destination only gets fields whose tier is at least that open

`plan()` says what WOULD be shared and what withheld, with reasons and counts only (never a value). `apply()` writes the released
records to a file and appends a ledger entry. Nothing here uses the network: a person uploads the file.

What this cannot do: it cannot know whether a repository will accept the file, and it cannot decide your legal terms. The vocabulary
(tiers, consent, terms) should be agreed with your national authority before you rely on it.
"""
from __future__ import annotations

import csv
import hashlib
import json
from datetime import date, datetime, timezone
from pathlib import Path

from .core.dates import iso_date

TIERS = ("national_only", "aggregate", "open")
RANK = {t: i for i, t in enumerate(TIERS)}
DEFAULT_FIELD_TIER = "national_only"
CONSENT_YES = {"yes", "y", "true", "1", "consented", "consent"}
POLICY_VERSION = 1
# File formats a destination may name (`"format"` in its policy entry; default "tsv"). Only formats whose rules GenoSuv has actually been
# given are offered. A destination whose format is not available is refused with the reason, not written in a guessed layout.
FORMATS = {
    "tsv": ("available", "a policy-checked tab-separated file"),
    "ena": ("package", "the policy decides what may leave; build the ENA package with `genosuv submit-package --target ena`, which applies its own checks"),
    "pathoplexus": ("package", "the policy decides what may leave; build the package with `genosuv submit-package --target pathoplexus`, which applies its own checks"),
    "gisaid": ("not_available", "GenoSuv has not been given GISAID's submission format or access terms and does not guess them"),
    "agari": ("not_available", "no public submission interface for AGARI is known to GenoSuv yet"),
}

TEMPLATE = {
    "version": POLICY_VERSION,
    "owner": "name of the authority that owns these data",
    "origin_country": "",
    "terms": "State the terms under which recipients may use shared records.",
    "consent_required": True,
    "consent_field": "consent",
    "embargo_field": "embargo_until",
    "default_embargo": "",
    "field_tiers": {"sample_id": "national_only", "state": "aggregate", "collection_date": "open", "sequence": "open", "host": "open"},
    "destinations": {
        "national": {"level": "national_only", "note": "kept inside the country"},
        "aggregate_report": {"level": "aggregate", "note": "pooled counts only"},
        "public_repository": {"level": "open", "note": "any open repository; add one entry per repository you use"},
    },
}


def sha256_text(text: str) -> str:
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def canonical(policy: dict) -> str:
    return json.dumps(policy, sort_keys=True, separators=(",", ":"))


def validate(policy: dict) -> list:
    """Problems, each {field, level, message}. Any `error` means the policy cannot be used."""
    out = []

    def bad(field, msg, level="error"):
        out.append({"field": field, "level": level, "message": msg})

    if not isinstance(policy, dict):
        return [{"field": "", "level": "error", "message": "the policy must be a JSON object"}]
    if policy.get("version") != POLICY_VERSION:
        bad("version", f"version must be {POLICY_VERSION}")
    if not str(policy.get("owner") or "").strip() or str(policy.get("owner")).startswith("name of the authority"):
        bad("owner", "name the authority that owns these data")
    if not str(policy.get("terms") or "").strip() or str(policy.get("terms")).startswith("State the terms"):
        bad("terms", "write the terms recipients must accept: a release without terms is refused")
    if not str(policy.get("origin_country") or "").strip():
        bad("origin_country", "name the country of origin: it travels with every released record", "warn")
    ft = policy.get("field_tiers")
    if not isinstance(ft, dict) or not ft:
        bad("field_tiers", "list the fields and how far each may travel (unlisted fields stay national_only)", "warn")
    else:
        for f, t in ft.items():
            if t not in RANK:
                bad(f"field_tiers.{f}", f"'{t}' is not one of {', '.join(TIERS)}")
    dest = policy.get("destinations")
    if not isinstance(dest, dict) or not dest:
        bad("destinations", "name at least one destination")
    else:
        for d, spec in dest.items():
            if not isinstance(spec, dict) or spec.get("level") not in RANK:
                bad(f"destinations.{d}", f"level must be one of {', '.join(TIERS)}")
            elif spec.get("format", "tsv") not in FORMATS:
                bad(f"destinations.{d}.format", f"format must be one of {', '.join(FORMATS)}")
            elif FORMATS[spec.get("format", "tsv")][0] == "not_available":
                bad(f"destinations.{d}.format", f"'{d}' cannot be released to yet: {FORMATS[spec['format']][1]}", "warn")
    for k in ("default_embargo",):
        v = policy.get(k)
        if v and _date(v) is None:
            bad(k, f"'{v}' is not a date (YYYY-MM-DD)")
    if policy.get("consent_required") not in (True, False):
        bad("consent_required", "true or false")
    return out


def _date(v):
    return iso_date(v)


def field_tier(field: str, policy: dict) -> str:
    t = (policy.get("field_tiers") or {}).get(field)
    return t if t in RANK else DEFAULT_FIELD_TIER


def shareable_fields(fields, policy: dict, destination: str) -> tuple:
    """(shared, withheld): a field goes to a destination only if its own tier is at least as open as the destination's level."""
    level = RANK[(policy.get("destinations") or {})[destination]["level"]]
    shared = [f for f in fields if RANK[field_tier(f, policy)] >= level]
    return shared, [f for f in fields if f not in shared]


def _record_state(rec: dict, policy: dict, today: date) -> str:
    """'' when the record may be released, else the reason it may not."""
    if policy.get("consent_required"):
        c = str(rec.get(policy.get("consent_field") or "consent", "")).strip().lower()
        if c not in CONSENT_YES:
            return "no_consent" if c else "consent_unknown"
    emb = _date(rec.get(policy.get("embargo_field") or "embargo_until")) or _date(policy.get("default_embargo"))
    if emb and emb > today:
        return "embargoed"
    return ""


def plan(records: list, policy: dict, destination: str, today: date | None = None) -> dict:
    """What would be released to `destination`. Counts and field names only: no value appears in the result."""
    probs = [p for p in validate(policy) if p["level"] == "error"]
    if probs:
        return {"ok": False, "reason": "policy_invalid", "problems": probs}
    if destination not in policy["destinations"]:
        return {"ok": False, "reason": "unknown_destination", "problems": [{"field": "destination", "level": "error", "message": f"'{destination}' is not in the policy ({', '.join(policy['destinations'])})"}]}
    fmt = policy["destinations"][destination].get("format", "tsv")
    if FORMATS[fmt][0] == "not_available":
        return {"ok": False, "reason": "format_not_available", "problems": [{"field": f"destinations.{destination}.format", "level": "error",
                "message": f"destination '{destination}' uses format '{fmt}', which is not available: {FORMATS[fmt][1]}"}]}
    today = today or date.today()
    fields = list(dict.fromkeys(f for r in records for f in r))
    shared, withheld_fields = shareable_fields(fields, policy, destination)
    reasons, released = {}, 0
    for r in records:
        why = _record_state(r, policy, today)
        if why:
            reasons[why] = reasons.get(why, 0) + 1
        else:
            released += 1
    return {"ok": True, "destination": destination, "level": policy["destinations"][destination]["level"], "format": fmt, "format_note": FORMATS[fmt][1], "records_in": len(records),
            "records_released": released, "records_withheld": len(records) - released, "withheld_reasons": dict(sorted(reasons.items())),
            "fields_shared": shared, "fields_withheld": withheld_fields, "terms_sha256": sha256_text(policy["terms"]), "policy_sha256": sha256_text(canonical(policy))}


def redact(records: list, policy: dict, destination: str, today: date | None = None) -> list:
    """The records that may be released, each cut down to the shareable fields, with the origin country and terms attached."""
    today = today or date.today()
    shared, _ = shareable_fields(list(dict.fromkeys(f for r in records for f in r)), policy, destination)
    out = []
    for r in records:
        if _record_state(r, policy, today):
            continue
        row = {f: r.get(f, "") for f in shared}
        row["origin_country"] = policy.get("origin_country", "")
        row["terms_sha256"] = sha256_text(policy["terms"])[:16]
        out.append(row)
    return out


# ---------------------------------------------------------------- the ledger: append-only, each entry hashes the one before
def _entry_hash(entry: dict) -> str:
    return sha256_text(json.dumps({k: v for k, v in entry.items() if k != "hash"}, sort_keys=True, separators=(",", ":")))


def read_ledger(path) -> list:
    p = Path(path)
    if not p.is_file():
        return []
    return [json.loads(line) for line in p.read_text(encoding="utf-8").splitlines() if line.strip()]


def append_ledger(path, entry: dict) -> dict:
    p = Path(path)
    prev = read_ledger(p)
    e = {"seq": len(prev) + 1, "time": datetime.now(timezone.utc).isoformat(timespec="seconds"), **entry, "prev": prev[-1]["hash"] if prev else ""}
    e["hash"] = _entry_hash(e)
    p.parent.mkdir(parents=True, exist_ok=True)
    with open(p, "a", encoding="utf-8", newline="\n") as f:
        f.write(json.dumps(e, sort_keys=True) + "\n")
    return e


def verify_ledger(path) -> dict:
    """{ok, entries, broken_at}: an edited, removed or reordered entry breaks every hash after it."""
    ents = read_ledger(path)
    prev = ""
    for i, e in enumerate(ents, 1):
        if e.get("seq") != i or e.get("prev") != prev or e.get("hash") != _entry_hash(e):
            return {"ok": False, "entries": len(ents), "broken_at": i}
        prev = e["hash"]
    return {"ok": True, "entries": len(ents), "broken_at": None}


def apply(records: list, policy: dict, destination: str, out_path, ledger_path, purpose: str = "", today: date | None = None) -> dict:
    """Write the releasable records to `out_path` and record the release. Refuses (writes nothing) on an invalid policy or an empty release."""
    pl = plan(records, policy, destination, today)
    if not pl["ok"]:
        raise ValueError("; ".join(p["message"] for p in pl["problems"]))
    if pl["level"] == "aggregate":
        raise ValueError("an aggregate destination receives pooled counts, not records: use `genosuv export` or the dashboard, which apply the one "
                         "small-count rule in genosuv/disclosure.py (this command only writes record-level files for 'open' and 'national_only')")
    rows = redact(records, policy, destination, today)
    if not rows:
        raise ValueError("nothing may be released to this destination: " + (", ".join(f"{n} {k}" for k, n in pl["withheld_reasons"].items()) or "no records"))
    cols = list(rows[0].keys())
    p = Path(out_path)
    p.parent.mkdir(parents=True, exist_ok=True)
    with open(p, "w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    ent = append_ledger(ledger_path, {"action": "release", "destination": destination, "level": pl["level"], "format": pl["format"], "purpose": purpose[:200],
                                      "records_released": len(rows), "records_withheld": pl["records_withheld"], "withheld_reasons": pl["withheld_reasons"],
                                      "fields_shared": pl["fields_shared"], "terms_sha256": pl["terms_sha256"], "policy_sha256": pl["policy_sha256"],
                                      "file_sha256": hashlib.sha256(p.read_bytes()).hexdigest()})
    return {"plan": pl, "file": str(p), "ledger_entry": ent["seq"]}
