"""Who is sending a payload to DAVT, and how the run was made.

Two optional blocks travel in the envelope (schema 1.7.0), never in a table:

  Submitter  the person who sent it: Name, Email, Organisation, Role, ConsentToShare, RecordedAt.
  RunInfo    how it was made: interface (command line or web interface), operating system, Python version, the settings that shape the
             numbers (never a path, a token, a salt, a name or an address), and the GenoSuv version.

The person types these about themselves. Sharing is on by default and the sender can switch it off (then no block is built), and DAVT is told what the contact details are for
(to ask about a payload, not to identify any patient). Nothing here ever carries patient data, a path or a secret.

Sources, strongest first: command-line flags, environment variables, the profile saved on this computer (`genosuv davt-submitter set`, or the
web interface, which writes the same file), then the pipeline settings `submitter_*`.
"""
from __future__ import annotations

import datetime as dt
import json
import os
import platform
import re
import sys
from pathlib import Path

FIELDS = ("name", "email", "organisation", "role")
ENV = {"name": "GENOSUV_SUBMITTER_NAME", "email": "GENOSUV_SUBMITTER_EMAIL", "organisation": "GENOSUV_SUBMITTER_ORGANISATION", "role": "GENOSUV_SUBMITTER_ROLE"}
CONSENT_ENV = "GENOSUV_SUBMITTER_CONSENT"
LIMITS = {"name": 200, "email": 254, "organisation": 200, "role": 100}
EMAIL = re.compile(r"^[^@\s,;<>()\[\]\\\"]+@[^@\s,;<>()\[\]\\\"]+\.[A-Za-z]{2,}$")
CONTROL = re.compile(r"[\x00-\x1f\x7f]")
INTERFACES = ("command line", "web interface", "pipeline")
# the settings that shape the numbers; nothing else of the run's settings is copied
RUN_SETTINGS = ("pathogen", "k_anonymity", "geo_level", "min_depth", "read_platform", "run_treetime", "run_phylogeo", "run_beast", "mafft_mode", "iqtree_model")
TRUE = {"1", "true", "yes", "y", "on"}


def profile_path() -> Path:
    from .. import workspace
    return workspace.home_dir() / "davt_submitter.json"


def load_profile() -> dict:
    try:
        d = json.loads(profile_path().read_text(encoding="utf-8"))
        return d if isinstance(d, dict) else {}
    except (OSError, ValueError):
        return {}


def save_profile(d: dict) -> Path:
    p = profile_path()
    keep = {k: str(d.get(k) or "").strip() for k in FIELDS}
    keep["consent"] = bool(d.get("consent", True))
    p.write_text(json.dumps(keep, indent=1), encoding="utf-8")
    return p


def clear_profile() -> bool:
    try:
        profile_path().unlink()
        return True
    except OSError:
        return False


def problems(d: dict) -> list:
    """Why these details cannot be sent (an empty list means they can)."""
    bad = []
    for f in ("name", "email", "organisation"):
        v = str(d.get(f) or "").strip()
        if not v:
            bad.append(f"{f} is required")
    for f in FIELDS:
        v = str(d.get(f) or "")
        if len(v) > LIMITS[f]:
            bad.append(f"{f} is longer than {LIMITS[f]} characters")
        if CONTROL.search(v):
            bad.append(f"{f} holds a control character")
    em = str(d.get("email") or "").strip()
    if em and not EMAIL.match(em):
        bad.append("email is not a valid address")
    if len(str(d.get("name") or "").strip()) == 1:
        bad.append("name is too short")
    return bad


def resolve(args: dict | None = None, environ=None, pipeline: dict | None = None) -> dict:
    """The details to use: flags, then environment, then the saved profile, then the pipeline settings. Returns {name, email, organisation, role, consent}."""
    env = os.environ if environ is None else environ
    a, prof, pipe = args or {}, load_profile(), pipeline or {}
    out = {}
    for f in FIELDS:
        out[f] = str(a.get(f) or env.get(ENV[f]) or prof.get(f) or pipe.get("submitter_" + f) or "").strip()
    c = a.get("consent")
    if c is None:
        e = env.get(CONSENT_ENV)
        c = (str(e).strip().lower() in TRUE) if e not in (None, "") else None
    if c is None:
        c = prof.get("consent") if "consent" in prof else None
    if c is None and "submitter_consent" in pipe:
        c = str(pipe.get("submitter_consent")).strip().lower() in TRUE
    out["consent"] = True if c is None else bool(c)                   # sharing is the default; the sender can withdraw it (--no-submitter-consent, the box, the setting)
    return out


def block(details: dict, now: str | None = None) -> dict | None:
    """The envelope's Submitter block, or None when nothing was given or the sender withdrew consent. Raises ValueError for details that are given but unusable."""
    if not any(str(details.get(f) or "").strip() for f in FIELDS) or not details.get("consent"):
        return None
    bad = problems(details)
    if bad:
        raise ValueError("submitter details: " + "; ".join(bad))
    return {"Name": details["name"].strip(), "Email": details["email"].strip(), "Organisation": details["organisation"].strip(),
            "Role": details["role"].strip() or None, "ConsentToShare": True,
            "RecordedAt": now or dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")}


def run_info(params: dict | None, interface: str = "command line") -> dict:
    p = params or {}
    settings = {}
    for k in RUN_SETTINGS:
        v = p.get(k)
        if v is None or isinstance(v, (dict, list)):
            continue
        s = str(v)
        if len(s) <= 64 and "/" not in s and "\\" not in s:
            settings[k] = v if isinstance(v, (bool, int, float)) else s
    return {"Interface": interface if interface in INTERFACES else "command line", "OperatingSystem": platform.system() or "unknown",
            "PythonVersion": ".".join(map(str, sys.version_info[:3])), "Settings": settings}


def validate_block(s) -> list:
    """Checks for the envelope validator and the receiver: an absent block is fine; a present one must be complete and well formed."""
    if s is None:
        return []
    if not isinstance(s, dict):
        return ["$.Submitter: expected an object"]
    errs = [f"$.Submitter.{k}: {m}" for k, m in (("Name", "required"), ("Email", "required"), ("Organisation", "required")) if not str(s.get(k) or "").strip()]
    if s.get("ConsentToShare") is not True:
        errs.append("$.Submitter.ConsentToShare: must be true")
    em = str(s.get("Email") or "").strip()
    if em and not EMAIL.match(em):
        errs.append("$.Submitter.Email: not a valid address")
    for k, n in (("Name", 200), ("Email", 254), ("Organisation", 200), ("Role", 100)):
        v = s.get(k)
        if v is not None and (not isinstance(v, str) or len(v) > n or CONTROL.search(v)):
            errs.append(f"$.Submitter.{k}: too long or holds a control character")
    return errs
