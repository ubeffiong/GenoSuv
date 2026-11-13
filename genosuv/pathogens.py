"""Pathogen profiles: what the pipeline needs to know about the organism it is analysing.

The workflow and the Python modules were written for Lassa virus: two segments called S and L, curated lineages I-VII,
expected segment lengths, a GPC antigen. Those assumptions now live in one JSON file per organism under
`genosuv/data/pathogens/`, and everything that used to hard-code them asks the active profile instead. Lassa stays the
default and behaves exactly as before.

A profile says:

* **segments** - an id, an expected length and plausible bounds for each (single-segment viruses have one segment, `G`);
* **lineage scheme** - a pattern that recognises a *curated* designation, so a clustering label is never presented as a
  lineage (the rule the Lassa code already used, made organism-specific);
* **genome QC** - the completeness cut-offs for PASS and PARTIAL, and the minimum for a nearest-reference label;
* **reference** - the NCBI query and the reference accessions to start from;
* **Nextclade** - a dataset name where a maintained one exists (names change: check `nextclade dataset list`);
* **amplicon** - whether this organism is usually sequenced with a tiled-amplicon scheme (primer trimming matters);
* **modules** - which organism-specific analyses apply (the Lassa assay, GPC and selection modules do not generalise);
* **status and caveats** - whether the profile has been run on real data here, and what a user must know before trusting it.

Only Lassa has been run on real data in this project. The other profiles are starting points: their numbers are
published values or approximations marked as such, and each needs a validation run before results are relied on.
"""
from __future__ import annotations

import json
import math
import os
import re
from pathlib import Path

DATA = Path(__file__).resolve().parent / "data" / "pathogens"
DEFAULT = "lassa"
_CACHE: dict = {}
_ACTIVE = {"id": None}

REQUIRED = ("id", "name", "segments", "genome_qc", "reference", "status")


class ProfileError(ValueError):
    pass


def ids() -> list:
    """Profile ids that ship with the toolkit, default first."""
    found = sorted(p.stem for p in DATA.glob("*.json"))
    return [DEFAULT] + [i for i in found if i != DEFAULT] if DEFAULT in found else found


def validate(p: dict) -> dict:
    """Refuse a malformed profile with a readable reason (a typo here would otherwise surface as a wrong result)."""
    missing = [k for k in REQUIRED if k not in p]
    if missing:
        raise ProfileError(f"profile is missing {', '.join(missing)}")
    if not re.fullmatch(r"[a-z0-9][a-z0-9-]*", str(p["id"])):
        raise ProfileError(f"profile id {p['id']!r} must be lowercase letters, digits and hyphens")
    segs = p["segments"]
    if not segs or not all(isinstance(s, dict) and s.get("id") for s in segs):
        raise ProfileError("a profile needs at least one segment with an id")
    sid = [s["id"] for s in segs]
    if len(set(sid)) != len(sid) or not all(re.fullmatch(r"[A-Za-z0-9]{1,4}", i) for i in sid):
        raise ProfileError("segment ids must be unique and 1-4 letters or digits")
    for s in segs:
        lo, hi, ex = s.get("min_length"), s.get("max_length"), s.get("expected_length")
        if ex is not None and not (lo is None or hi is None or lo <= ex <= hi):
            raise ProfileError(f"segment {s['id']}: expected length {ex} is outside its bounds {lo}-{hi}")
    q = p["genome_qc"]
    if not (0 < q["partial"] <= q["pass"] <= 1):
        raise ProfileError("genome_qc needs 0 < partial <= pass <= 1")
    pat = (p.get("lineage") or {}).get("pattern")
    if pat:
        try:
            re.compile(pat)
        except re.error as e:
            raise ProfileError(f"lineage pattern is not a valid expression: {e}") from e
    if p.get("primary_segment") and p["primary_segment"] not in sid:
        raise ProfileError("primary_segment is not one of the segments")
    return p


def load(pid: str) -> "Profile":
    pid = (pid or DEFAULT).strip().lower()
    if pid in _CACHE:
        return _CACHE[pid]
    path = DATA / f"{pid}.json"
    if not re.fullmatch(r"[a-z0-9][a-z0-9-]*", pid) or not path.is_file():
        raise ProfileError(f"unknown pathogen '{pid}' (available: {', '.join(ids())})")
    p = Profile(validate(json.loads(path.read_text(encoding="utf-8"))))
    _CACHE[pid] = p
    return p


def set_active(pid: str | None) -> "Profile":
    """Select the profile for this process. Order: the argument, GENOSUV_PATHOGEN, then Lassa."""
    chosen = (pid or os.environ.get("GENOSUV_PATHOGEN") or DEFAULT)
    prof = load(chosen)
    _ACTIVE["id"] = prof.id
    return prof


def active() -> "Profile":
    return load(_ACTIVE["id"] or os.environ.get("GENOSUV_PATHOGEN") or DEFAULT)


class Profile:
    """Read-only view over one profile."""

    def __init__(self, data: dict):
        self.data = data
        self.id = data["id"]
        self.name = data["name"]
        self.segments = data["segments"]
        self.segment_ids = [s["id"] for s in self.segments]
        self.primary = data.get("primary_segment") or self.segment_ids[0]
        self.pass_frac = float(data["genome_qc"]["pass"])
        self.partial_frac = float(data["genome_qc"]["partial"])
        self.lineage_min_completeness = float(data["genome_qc"].get("lineage_min_completeness", 0.70))
        self.modules = list(data.get("modules", []))
        self.status = data["status"]
        pat = (data.get("lineage") or {}).get("pattern")
        self._lineage = re.compile(pat, re.IGNORECASE) if pat else None
        self._suffix = re.compile(r"[_\-.](" + "|".join(re.escape(i) for i in self.segment_ids) + r")$", re.IGNORECASE)

    def __getitem__(self, k):
        return self.data[k]

    def get(self, k, default=None):
        return self.data.get(k, default)

    @property
    def multi_segment(self) -> bool:
        return len(self.segment_ids) > 1

    def segment(self, sid: str) -> dict:
        for s in self.segments:
            if s["id"] == sid:
                return s
        raise KeyError(sid)

    def expected_lengths(self) -> dict:
        """{segment id: expected length}, only where one is known."""
        return {s["id"]: s["expected_length"] for s in self.segments if s.get("expected_length")}

    def length_bounds(self) -> dict:
        return {s["id"]: (s.get("min_length", 0), s.get("max_length", 10 ** 9)) for s in self.segments}

    def is_curated_lineage(self, label: str) -> bool:
        """True when the label looks like a designation from this organism's lineage scheme.

        An organism with no scheme (pattern null) has no curated labels: reference-group names are then never
        reported as lineages."""
        return bool(self._lineage and self._lineage.match((label or "").strip()))

    def has_module(self, name: str) -> bool:
        return name in self.modules

    # ------------------------------------------------------------ naming a segment from an id or a length
    def detect_segment(self, gid: str, seq: str) -> str:
        """The segment a genome belongs to: the id's tag, else the length.

        Order: `<id>|<segment>` tag, then a `_S`/`-L`/`.G` suffix, then (single-segment organisms) the only segment, then for
        two segments the profile's `length_split`, else the segment whose expected length is nearest (on a log scale)."""
        ids_ = {i.upper(): i for i in self.segment_ids}
        if "|" in gid:
            tag = gid.split("|")[-1].upper()
            if tag in ids_:
                return ids_[tag]
        m = self._suffix.search(gid)
        if m:
            return ids_[m.group(1).upper()]
        if not self.multi_segment:
            return self.segment_ids[0]
        split = self.data.get("length_split")
        if split and len(self.segment_ids) == 2:
            small, big = sorted(self.segments, key=lambda s: s.get("expected_length") or 0)
            return big["id"] if len(seq) > split else small["id"]
        known = [(s["id"], s["expected_length"]) for s in self.segments if s.get("expected_length")]
        if not known or not seq:
            return self.segment_ids[0]
        return min(known, key=lambda kv: abs(math.log(max(len(seq), 1) / kv[1])))[0]

    def classify_segment(self, header: str, seq: str) -> str:
        """Like detect_segment for FASTA given by a user: '?' when the header and length do not decide."""
        ids_ = {i.upper(): i for i in self.segment_ids}
        tok = re.search(r"(?:^|[|_\-.\s/])(" + "|".join(re.escape(i) for i in self.segment_ids) + r")(?:$|[|_\-.\s/])", header, re.IGNORECASE)
        if tok:
            return ids_[tok.group(1).upper()]
        n = len(seq)
        fits = [s["id"] for s in self.segments if s.get("min_length", 0) <= n <= s.get("max_length", 10 ** 9)]
        if len(fits) == 1:
            return fits[0]
        return "?"

    def public(self) -> dict:
        """What the page shows: the profile without nothing private (profiles hold no patient data)."""
        d = dict(self.data)
        d["segment_ids"] = self.segment_ids
        return d


def describe() -> dict:
    """All shipped profiles for the page."""
    return {"default": DEFAULT, "pathogens": [load(i).public() for i in ids()]}
