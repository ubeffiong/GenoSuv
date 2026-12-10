"""How far each pathogen profile has been checked on real sequencing reads, by fixed criteria.

Before this module a profile was "validated" when someone typed "Run on real data" into its free-text `status`. Now the label is computed
from a structured record (`genosuv/data/validation_records.json`) by `evaluate()`, so the rule is written once and tested:

  validated      real reads gave a whole genome at the profile's PASS fraction on every segment, AND lineage calls agreed with an external
                 tool on at least MIN_LABELLED samples at MIN_AGREEMENT or better (skipped only when the profile has no lineage scheme),
                 AND a negative control produced no pathogen genome.
  reads_pass     the whole-genome criterion is met; lineage agreement or the negative control is not recorded yet.
  partial        real reads were run but gave an incomplete genome, or targeted/amplicon data that cannot show whole-genome recovery.
  not_assessable real reads were looked for and none usable was found (too little of the organism, no suitable run, run failed).
  profile_only   no real-read attempt is recorded; only simulated reads or none.

What "lineage calls agree" means.  The label of ours comes from the first source that has one: row['curated'] (label_source "curated"),
else the pathogen's lineage tool output (row['tool_label'], label_source = row['tool'], e.g. "pangolin" for SARS-CoV-2, "clasv" for Lassa),
else a single group label from the built-in screen (label_source "screen_group_label"; for SARS-CoV-2 that is the species group, not a lineage,
so it cannot agree with a lineage call).  It is compared with the external label (Nextclade's clade; Nextclade's Pango column when the label is Pangolin's) by EXACT match after strip and lower-casing: that is
the gated measure ("agree").  A second, separately named measure, "agree_parent_child", also counts a label that is a dotted-prefix ancestor or
descendant of the other (PJ.2 vs PJ.2.1); it does no alias resolution (BA.5 vs B.1.1.529.5 stays a mismatch).  Both are reported, but
`evaluate` gates on the exact count only; the definition was fixed before the data were scored and is not chosen by which passes.

Records are written by `tools/validate_real.py --record` or by hand from a published result; a record names its source. Nothing here runs a
pipeline.  A pathogen can only reach `validated` with all the evidence in its record; `reads_pass` is the honest ceiling for a record that
holds a completeness result alone.
"""
from __future__ import annotations

import json
from functools import lru_cache
from pathlib import Path

DATA = Path(__file__).resolve().parent / "data" / "validation_records.json"
MIN_LABELLED = 5          # lineage-labelled samples needed before agreement counts
MIN_AGREEMENT = 0.90
TIERS = ("validated", "reads_pass", "partial", "not_assessable", "profile_only")
COMPLETENESS = ("pass", "partial", "targeted", "insufficient_organism", "no_run", "failed")
LABELS = {
    "validated": "validated on real reads",
    "reads_pass": "whole genomes recovered from real reads; lineage and negative control not yet checked",
    "partial": "run on real reads, incomplete result",
    "not_assessable": "no usable public real-read run yet",
    "profile_only": "profile only: validate first",
}


def _lineage_ok(rec: dict, has_scheme: bool) -> tuple[bool | None, str]:
    """(met?, reason). None = not recorded."""
    if not has_scheme:
        return True, "the profile has no lineage scheme, so there is nothing to compare"
    lin = rec.get("lineage")
    if not lin or lin.get("n") is None:
        return None, "lineage agreement with an external tool is not recorded"
    n, agree = int(lin["n"]), int(lin.get("agree", 0))
    if n < MIN_LABELLED:
        return None, f"only {n} labelled sample(s); {MIN_LABELLED} needed"
    frac = agree / n
    return (frac >= MIN_AGREEMENT), f"{agree}/{n} lineage calls agree ({frac:.0%}); {MIN_AGREEMENT:.0%} needed"


def evaluate(rec: dict | None, has_lineage_scheme: bool = True) -> dict:
    """{'tier', 'label', 'met': [..], 'missing': [..], 'source'} from one record (None = nothing recorded)."""
    if not rec:
        return {"tier": "profile_only", "label": LABELS["profile_only"], "met": [], "missing": ["a real-read run"], "source": ""}
    comp = rec.get("completeness")
    if comp not in COMPLETENESS:
        raise ValueError(f"completeness must be one of {COMPLETENESS}, not {comp!r}")
    met, missing = [], []
    if comp == "pass":
        tier = "reads_pass"
        met.append("whole genome at the PASS fraction on real reads")
        ok, why = _lineage_ok(rec, has_lineage_scheme)
        (met if ok else missing).append("lineage: " + why)
        nc = rec.get("negative_control")
        if nc is None:
            missing.append("negative control not recorded")
        elif nc.get("clean") and nc.get("external"):
            # A no-template library from another lab or run shows that such a library gives no genome, not that THIS run was free of contamination.
            missing.append("a negative control from the same run (the recorded control is external: " + str(nc.get("origin") or "another run") + ")")
        elif nc.get("clean"):
            met.append("negative control produced no pathogen genome")
        else:
            missing.append("negative control produced a pathogen genome (contamination or a mis-call)")
        if ok and nc and nc.get("clean") and not nc.get("external"):
            tier = "validated"
    elif comp in ("partial", "targeted"):
        tier = "partial"
        missing.append("whole genome at the PASS fraction" + (" (targeted/amplicon data cannot show it)" if comp == "targeted" else ""))
    else:
        tier = "not_assessable"
        missing.append({"insufficient_organism": "a public run with enough of the organism", "no_run": "a suitable public run",
                        "failed": "a run that completes"}[comp])
    return {"tier": tier, "label": LABELS[tier], "met": met, "missing": missing, "source": rec.get("source", ""), "note": rec.get("note", "")}


@lru_cache(maxsize=1)
def records() -> dict:
    d = json.loads(DATA.read_text(encoding="utf-8"))
    return {k: v for k, v in d.items() if not k.startswith("_")}


def status_for(pid: str, has_lineage_scheme: bool | None = None) -> dict:
    if has_lineage_scheme is None:
        from . import pathogens
        has_lineage_scheme = bool(pathogens.load(pid).get("lineage", {}).get("pattern"))
    out = evaluate(records().get(pid), has_lineage_scheme)
    out["id"] = pid
    return out


def parent_child(a: str, b: str) -> bool:
    """True when the two lower-cased lineage labels are equal or one is a dotted-prefix ancestor of the other (pj.2 / pj.2.1)."""
    return a == b or a.startswith(b + ".") or b.startswith(a + ".")


def record_from_run(pathogen: str, samples: list, source: str, negative_control: dict | None = None,
                    pass_frac: float = 0.9, lineage_pairs: list | None = None, note: str = "",
                    lineage_info: dict | None = None) -> dict:
    """A record from a validate_real result: `samples` are rows with 'qc' = ['SEG:STATUS:completeness', ...].

    Completeness is 'pass' when at least one run has every segment at or above `pass_frac`; otherwise 'partial'.  `lineage_pairs` is
    [(ours, external), ...] for the samples that have both labels."""
    best = False
    for s in samples:
        segs = [float(x.rsplit(":", 1)[1]) for x in (s.get("qc") or []) if x.count(":") >= 2]
        if segs and min(segs) >= pass_frac:
            best = True
    rec = {"completeness": "pass" if best else "partial", "source": source}
    if note:
        rec["note"] = note
    if lineage_pairs:
        rec["lineage"] = {"n": len(lineage_pairs), "agree": sum(1 for a, b in lineage_pairs if a == b),
                          "agree_parent_child": sum(1 for a, b in lineage_pairs if parent_child(a, b)),
                          "definition": "agree = exact lower-cased match (gated); agree_parent_child = exact or dotted-prefix ancestor/descendant (reported only)"}
        if lineage_info and lineage_info.get("label_sources"):
            rec["lineage"]["label_source"] = lineage_info["label_sources"]
    if negative_control is not None:
        rec["negative_control"] = {k: v for k, v in negative_control.items() if k in ("clean", "run", "reason", "external", "origin")}
        rec["negative_control"]["clean"] = bool(negative_control.get("clean"))
    return rec


def _seg_fracs(row: dict) -> list:
    return [float(x.rsplit(":", 1)[1]) for x in (row.get("qc") or []) if x.count(":") >= 2]


def lineage_pairs(rows: list, has_scheme: bool) -> dict:
    """(ours, external) label pairs from validate_real rows, and an honest count of what could not be paired.

    A row pairs only when the profile has a lineage scheme AND the row has exactly one label of ours (row['curated'], else a single
    screen label; several screen labels, as in a segmented virus, are ambiguous) AND an external label (row['nextclade'] = (clade, qc)).
    Labels are compared after strip and lower-casing and nothing else: a different naming scheme on the two sides shows up as
    disagreement in the off-diagonal list, never as a silent drop, so `note` tells the reader to look at `pairs`."""
    if not has_scheme:
        return {"pairs": [], "unpaired": 0, "note": "the profile has no lineage scheme; lineage agreement was not computed"}
    pairs, unpaired, sources = [], 0, {}
    for r in rows:
        if "run" not in r:
            continue
        ours, src = r.get("curated"), "curated"
        if not ours and r.get("tool_label"):
            ours, src = r["tool_label"], str(r.get("tool") or "lineage_tool")
        if not ours:
            scr = [x for x in (r.get("screen") or []) if x]
            ours, src = (scr[0] if len(scr) == 1 else None), "screen_group_label"
        nc = r.get("nextclade")
        ext = (nc[0] if isinstance(nc, (list, tuple)) and nc else nc) or None
        if src == "pangolin":                 # a Pango lineage is compared with Nextclade's Pango column, never with its clade (26F vs PJ.2.1)
            ext = r.get("nextclade_pango") or None
        if not ours or not ext or not isinstance(ext, str):
            unpaired += 1
            continue
        pairs.append((str(ours).strip().lower(), str(ext).strip().lower()))
        sources[src] = sources.get(src, 0) + 1
    exact = sum(1 for a, b in pairs if a == b)
    pc = sum(1 for a, b in pairs if parent_child(a, b))
    return {"pairs": pairs, "unpaired": unpaired, "label_sources": sources, "agree_exact": exact, "agree_parent_child": pc,
            "note": f"lineage: {len(pairs)} sample(s) paired, {unpaired} without both labels (not counted); label source {sources or 'none'}; "
                    f"exact match {exact}/{len(pairs)} (gated), parent/child-compatible {pc}/{len(pairs)} (reported only); "
                    "a different naming scheme counts as disagreement"}


def negative_control_result(rows: list, partial_frac: float, run: str = "", external: bool = False, origin: str = "") -> dict:
    """{'clean': bool, 'run': ..} for a negative control processed like a sample.

    Clean when no sample of the control has any segment at or above the profile's partial fraction (a genome the pipeline would have
    reported at least as partial).  A control with no rows at all is NOT clean: an absent result is not evidence."""
    rows = [r for r in rows if "error" not in r]
    if not rows:
        return {"clean": False, "run": run, "reason": "no result rows for the control"}
    hit = [r.get("run", "") for r in rows if any(f >= partial_frac for f in _seg_fracs(r))]
    out = {"clean": not hit, "run": run}
    if external:
        out["external"] = True            # a control from another lab/project, not a no-template control of the same sequencing run
        if origin:
            out["origin"] = origin
    if hit:
        out["reason"] = f"genome at or above {partial_frac:.2f} in: {', '.join(hit)}"
    return out


def merge_record(pid: str, rec: dict, path: Path | None = None) -> Path:
    """Write one pathogen's record into the data file (kept sorted); clears the cache."""
    path = path or DATA
    d = json.loads(path.read_text(encoding="utf-8"))
    d[pid] = rec
    head = {k: v for k, v in d.items() if k.startswith("_")}
    body = {k: d[k] for k in sorted(k for k in d if not k.startswith("_"))}
    path.write_text(json.dumps({**head, **body}, indent=1) + "\n", encoding="utf-8")
    records.cache_clear()
    return path


# ---------------------------------------------------------------- the analysis ledger: how far each ANALYSIS has been checked
LEDGER_PATH = Path(__file__).resolve().parent / "data" / "validation_ledger.json"
LEDGER_STATUSES = ("simulated", "real_read_validated", "not_validated")
LEDGER_WORDS = {"simulated": "tested on simulated or synthetic data only", "real_read_validated": "checked against real sequencing data",
                "not_validated": "no check recorded"}
_REPO = Path(__file__).resolve().parent.parent


@lru_cache(maxsize=1)
def ledger() -> tuple:
    """The analysis ledger rows, in file order. Empty when the file is missing."""
    if not LEDGER_PATH.is_file():
        return ()
    return tuple(json.loads(LEDGER_PATH.read_text(encoding="utf-8")).get("analyses", []))


def ledger_status(analysis_id: str) -> str:
    """The recorded status of one analysis; an analysis not in the ledger is `not_validated` (unknown is not validated)."""
    for r in ledger():
        if r.get("id") == analysis_id:
            return r.get("status", "not_validated")
    return "not_validated"


def ledger_problems(rows=None, repo: Path | None = None) -> list:
    """What is wrong with the ledger, as plain sentences. Empty = consistent."""
    rows = ledger() if rows is None else rows
    repo = repo or _REPO
    out, seen = [], set()
    for r in rows:
        i = r.get("id", "")
        if not i or i in seen:
            out.append(f"ledger row {i or '(no id)'!r}: missing or repeated id")
        seen.add(i)
        if r.get("status") not in LEDGER_STATUSES:
            out.append(f"{i}: status must be one of {', '.join(LEDGER_STATUSES)}, not {r.get('status')!r}")
        if not r.get("title") or not r.get("date"):
            out.append(f"{i}: needs a title and a date")
        ev = r.get("evidence", "")
        if not ev or not (repo / ev).is_file():
            out.append(f"{i}: evidence {ev!r} is not a file in the repository")
        if r.get("status") == "real_read_validated" and not r.get("source"):
            out.append(f"{i}: real_read_validated needs a `source` (the data and the result)")
    return out


def ledger_block() -> str:
    """The text of the README table: one line per status, then the analyses under it. Generated, never typed."""
    lines = ["How far each analysis has been checked (from `genosuv/data/validation_ledger.json`; `genosuv validation` prints it, "
             "`genosuv validation --check` verifies it):", ""]
    for st in LEDGER_STATUSES:
        names = [r["title"] for r in ledger() if r.get("status") == st]
        if names:
            lines.append(f"* **{LEDGER_WORDS[st]}** ({len(names)}): " + "; ".join(names))
    return "\n".join(lines)
