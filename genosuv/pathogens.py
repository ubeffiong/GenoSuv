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
* **status and caveats** - whether the profile has been run on real data here, and what a user must know before trusting it;
* **category, regions, genome type and topology** - how the organism is grouped and described, and whether it is circular;
* **variants** - serotypes, subtypes or clades that need a different reference (dengue 1 to 4, poliovirus 1 to 3, RSV A and B, the
  influenza subtypes, mpox clade I and IIb), each with its own accessions and Nextclade datasets;
* **target regions** - the short region some surveillance sequences instead of the genome (measles N450, poliovirus VP1, the HIV-1
  pol region): a sample that covers only such a region is reported as REGION_ONLY, not as a failed genome;
* **reference strategy** - one reference is enough, a panel of lineages is needed, or the reference must match the variant;
* **flags** - high diversity, recombination, reassortment, repeats: what makes reference-based calling less reliable;
* **antigen** - the gene of interest (its protein sequence, from the RefSeq record) for the mutation, selection and structure analyses;
* **annotation** - every CDS and mature peptide of the reference record, with coordinates in that record;
* **taxonomy and reporting** - NCBI taxon, ICD-10 and SORMAS disease, used by the exports;
* **verified** - the accessions, lengths and titles NCBI returned when the profile was built (`tools/build_pathogen_profiles.py`).

How far a profile has been checked on real reads is computed, not typed: see `genosuv/validation.py` and
`genosuv/data/validation_records.json` (`Profile.validation`). Profiles without a recorded real-read result are starting points: their
numbers are published values or approximations marked as such, and each needs a validation run before results are relied on.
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
STRATEGIES = ("single", "lineage-panel", "variant-matched")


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
    ref = p["reference"]
    if ref.get("strategy") and ref["strategy"] not in STRATEGIES:
        raise ProfileError(f"reference strategy must be one of {', '.join(STRATEGIES)}")
    seen = set()
    for v in ref.get("variants") or []:
        if not v.get("id") or v["id"] in seen:
            raise ProfileError("variants need unique ids")
        seen.add(v["id"])
        bad = [k for k in (v.get("accessions") or {}) if k not in sid]
        if bad:
            raise ProfileError(f"variant {v['id']}: accessions for unknown segment(s) {', '.join(bad)}")
        bad = [k for k in (v.get("nextclade") or {}) if k not in sid]
        if bad:
            raise ProfileError(f"variant {v['id']}: Nextclade datasets for unknown segment(s) {', '.join(bad)}")
    for k in (ref.get("accessions") or {}):
        if k not in sid:
            raise ProfileError(f"reference accession for unknown segment {k}")
    for r in p.get("target_regions") or []:
        if not r.get("name") or not (isinstance(r.get("approx_length"), int) and r["approx_length"] > 0):
            raise ProfileError("each target region needs a name and a positive approx_length")
    nc = p.get("nextclade") or {}
    for k in (nc.get("datasets") or {}):
        if k not in sid:
            raise ProfileError(f"Nextclade dataset for unknown segment {k}")
    names = {r["name"] for r in (p.get("target_regions") or [])}
    for k in (nc.get("region_datasets") or {}):
        if k not in names:
            raise ProfileError(f"Nextclade region dataset for unknown target region {k}")
    a = p.get("antigen")
    if a:
        if a.get("segment") not in sid:
            raise ProfileError("antigen segment is not one of the segments")
        if not re.fullmatch(r"[A-Za-z*]{20,}", a.get("protein") or ""):
            raise ProfileError("antigen needs a protein sequence")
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

    # ---- the richer description (every one has a safe default, so a minimal profile still works)
    @property
    def validation(self) -> dict:
        """Real-read validation tier, computed by fixed criteria (genosuv/validation.py), not read from the free-text `status`."""
        from . import validation
        return validation.status_for(self.id, bool(self._lineage))

    @property
    def category(self) -> str:
        return self.data.get("category") or "Other"

    @property
    def africa_priority(self) -> bool:
        return bool(self.data.get("africa_priority"))

    @property
    def target_regions(self) -> list:
        return list(self.data.get("target_regions") or [])

    @property
    def variants(self) -> list:
        return list((self.data.get("reference") or {}).get("variants") or [])

    @property
    def strategy(self) -> str:
        return (self.data.get("reference") or {}).get("strategy") or "single"

    @property
    def min_references(self) -> int:
        return int((self.data.get("reference") or {}).get("min_references") or 1)

    @property
    def flags(self) -> dict:
        return dict(self.data.get("flags") or {})

    @property
    def antigen(self):
        return self.data.get("antigen") or None

    @property
    def reporting(self) -> dict:
        return dict(self.data.get("reporting") or {})

    @property
    def taxonomy(self) -> dict:
        return dict(self.data.get("taxonomy") or {})

    def variant(self, vid: str | None = None):
        """The named variant (serotype, subtype, clade), or the first one when none is named; None for an organism without variants."""
        vs = self.variants
        if not vs:
            return None
        if not vid:
            return vs[0]
        for v in vs:
            if v["id"] == vid:
                return v
        raise ProfileError(f"{self.name} has no variant '{vid}' (available: {', '.join(v['id'] for v in vs)})")

    def reference_accessions(self, vid: str | None = None) -> dict:
        """{segment: accession} of the reference to start from: the variant's, else the profile's."""
        v = self.variant(vid)
        if v and v.get("accessions"):
            return dict(v["accessions"])
        if vid and v is not None and not v.get("accessions"):
            return {}
        return dict((self.data.get("reference") or {}).get("accessions") or {})

    def nextclade_datasets(self, vid: str | None = None) -> dict:
        """{segment: dataset name}: the variant's own, else the profile's."""
        v = self.variant(vid) if vid else None
        if v and v.get("nextclade"):
            return dict(v["nextclade"])
        return dict((self.data.get("nextclade") or {}).get("datasets") or {})

    def reference_synonyms(self) -> dict:
        """{alias accession: reference accession}: other names of the same sequence (a primer scheme's contig name)."""
        return dict((self.data.get("reference") or {}).get("synonyms") or {})

    def region_datasets(self) -> dict:
        return dict((self.data.get("nextclade") or {}).get("region_datasets") or {})

    def region_for_span(self, span: int):
        """The target region whose size is nearest (on a log scale) to a called span, or None."""
        regs = self.target_regions
        if not regs or span <= 0:
            return None
        return min(regs, key=lambda r: abs(math.log(span / r["approx_length"])))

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
        d["validation"] = self.validation
        d.pop("annotation", None)                    # coordinates of every feature: not needed to choose an organism
        if d.get("antigen"):
            d["antigen"] = {k: v for k, v in d["antigen"].items() if k != "protein"}
        return d


def all_variant_ids() -> list:
    """Every variant id of every shipped profile, in profile order (the choices of the `variant` setting)."""
    out = []
    for i in ids():
        for v in load(i).variants:
            if v["id"] not in out:
                out.append(v["id"])
    return out


def describe() -> dict:
    """All shipped profiles for the page."""
    return {"default": DEFAULT, "pathogens": [load(i).public() for i in ids()]}
