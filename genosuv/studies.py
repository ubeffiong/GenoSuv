"""Which stages of the pipeline run for a study.

A *study* is a question ("phylogenetics only", "lineage typing only", everything). It selects stages; stages need other stages
(the tree needs the genome quality gate; later steps need the sample table). Prerequisites are added automatically and the
plan says so, so a user who asks for the tree alone sees exactly what else will run and why. The same rules are in
workflows/lib/Stages.groovy and read the same file (genosuv/data/studies.json); tests/test_studies.py keeps them in step.

`entry` is what the user starts from: reads, finished genomes, a ready alignment, or a ready tree. A stage that cannot run for
that entry is reported as unavailable (with the reason), never silently dropped.
"""
from __future__ import annotations

import json
from functools import lru_cache
from pathlib import Path

DATA = Path(__file__).with_name("data") / "studies.json"
STATES = ("run", "auto", "off", "skipped", "unavailable")


@lru_cache(maxsize=1)
def spec() -> dict:
    return json.loads(DATA.read_text(encoding="utf-8"))


def study_ids() -> list[str]:
    return list(spec()["studies"])


def stage_ids() -> list[str]:
    return list(spec()["stages"])


def entry_for(run_dir=None, fastq_dir=None, fasta_dir=None, alignment_dir=None, tree_dir=None) -> str:
    """The entry point the given inputs imply: a tree wins over an alignment over genomes over reads."""
    if tree_dir:
        return "tree"
    if alignment_dir:
        return "alignment"
    if fasta_dir:
        return "genomes"
    return "reads"


def csv_list(v) -> list[str]:
    if isinstance(v, (list, tuple)):
        return [str(x).strip() for x in v if str(x).strip()]
    return [x.strip() for x in str(v or "").replace(";", ",").split(",") if x.strip()]


class PlanError(ValueError):
    pass


def _why_unavailable(entry: str, ents: list) -> str:
    if ents == ["reads"]:
        return "needs sequencing reads"
    if entry == "tree":
        return "needs an alignment: add --alignment_dir" if "tree*" in ents else "needs the sequences, and only a tree was given"
    return "needs the genomes"


def resolve(study: str = "full", stages="", skip="", entry: str = "reads", flags: dict | None = None,
            has_alignment: bool = False, nextclade_ok: bool = True, assays_ok: bool = True, antigen_ok: bool = True) -> list[dict]:
    """The plan: one row per stage, in pipeline order, {id, title, group, state, reason}.

    flags: the optional-module switches (run_treetime ...) as booleans. has_alignment: a tree entry that also comes with alignments.
    nextclade_ok / assays_ok / antigen_ok: whether the profile and settings can supply what those stages need."""
    sp = spec()
    flags = flags or {}
    study = (study or "full").strip() or "full"
    if study not in sp["studies"]:
        raise PlanError(f"unknown study '{study}' (choose one of: {', '.join(sp['studies'])})")
    if entry not in sp["entries"]:
        raise PlanError(f"unknown entry '{entry}' (choose one of: {', '.join(sp['entries'])})")
    S = sp["stages"]
    explicit, skips = csv_list(stages), csv_list(skip)
    for n in explicit + skips:
        if n not in S:
            raise PlanError(f"unknown stage '{n}' (stages: {', '.join(S)})")

    def flag_on(sid):
        f = S[sid].get("flag")
        return bool(flags.get(f, S[sid].get("flag_default", False))) if f else True

    st = sp["studies"][study]
    opt = list(S) if st.get("optional") == "all" else list(st.get("optional", []))
    if explicit:
        base = set(explicit)                                # naming a flagged module here switches it on
    elif st["select"] == "all":
        base = {s for s in S if flag_on(s)}
    else:
        base = set(st["select"]) | {s for s in opt if S[s].get("flag") and flag_on(s)}
    base -= set(skips)

    def available(sid):
        ents = S[sid]["entries"]
        if not (entry in ents or (entry == "tree" and "tree*" in ents and has_alignment)):
            return False, _why_unavailable(entry, ents)
        req = S[sid].get("requires")
        if req == "nextclade" and not nextclade_ok:
            return False, "this pathogen has no Nextclade dataset in its profile and none was given"
        if req == "assays" and not assays_ok:
            return False, "needs an assay table (--assays) and a pathogen profile that supports the assay analysis"
        if req == "antigen" and not antigen_ok:
            return False, "this pathogen's profile has no gene of interest and no reference protein was given"
        return True, ""

    # prerequisites: a selected stage pulls in what it needs; a need that cannot exist for this entry is waived (the consumer has a stand-in)
    why_added: dict = {}
    run = set(base)
    changed = True
    while changed:
        changed = False
        for sid in sorted(run):
            if not available(sid)[0]:
                continue                                       # a stage that cannot run pulls in nothing
            for need in S[sid]["needs"]:
                if need in run:
                    continue
                if need in skips:
                    raise PlanError(f"'{sid}' needs '{need}', which you skipped; drop one of the two")
                if not available(need)[0]:
                    continue
                if S[need].get("flag") and not flag_on(need) and need not in explicit:
                    continue
                run.add(need)
                why_added.setdefault(need, f"needed by {sid}")
                changed = True
    out = []
    for sid, s in S.items():
        row = {"id": sid, "title": s["title"], "group": s["group"], "state": "off", "reason": ""}
        if sid in skips:
            row.update(state="skipped", reason="you skipped it")
        elif sid in run:
            ok, why = available(sid)
            if not ok:
                row.update(state="unavailable", reason=why)
            elif sid in why_added:
                row.update(state="auto", reason=why_added[sid])
            else:
                row.update(state="run")
        elif S[sid].get("flag") and not flag_on(sid) and (sid in opt or (not explicit and st["select"] == "all")):
            row["reason"] = f"switch on --{S[sid]['flag']} to run it"
        elif explicit or st["select"] != "all":
            row["reason"] = "not part of this study"
        else:
            ok, why = available(sid)
            row.update(state="off" if ok else "unavailable", reason=why or "switched off")
        if row["state"] == "unavailable" and S[sid].get("requires") and sid not in explicit and st["select"] == "all" and entry in S[sid]["entries"]:
            row["state"] = "off"                                # not configured for this pathogen: switched off, not a problem
        out.append(row)
    asked = [r for r in out if r["id"] in base]
    if asked and not any(r["state"] in ("run", "auto") for r in asked):
        raise PlanError("nothing can run: " + "; ".join(f"{r['title']}: {r['reason']}" for r in asked if r["state"] == "unavailable")[:400])
    return out


def running(plan: list[dict]) -> list[str]:
    return [r["id"] for r in plan if r["state"] in ("run", "auto")]


def describe() -> dict:
    sp = spec()
    return {"entries": sp["entries"], "studies": {k: {"title": v["title"], "summary": v["summary"], "set": v.get("set", {})} for k, v in sp["studies"].items()},
            "stages": {k: {"title": v["title"], "group": v["group"], "needs": v["needs"], "does": v["does"], "flag": v.get("flag", "")} for k, v in sp["stages"].items()}}


def capabilities(prof, nextclade_dataset: bool = False, assays: bool = False, ref_protein: bool = False) -> dict:
    """What the pathogen profile (and the settings) can supply: the three stages whose inputs depend on it."""
    has_nc = bool(prof.nextclade_datasets() or prof.region_datasets())
    return {"nextclade_ok": has_nc or nextclade_dataset,
            "assays_ok": bool(assays) and prof.has_module("assays"),
            "antigen_ok": bool(prof.antigen) or ref_protein}


def plan_for(params: dict, prof=None) -> list[dict]:
    """The plan for a dict of pipeline settings (what `nf_args` would send): the entry comes from the input folders given."""
    from . import pathogens
    prof = prof or pathogens.active()
    entry = entry_for(params.get("run_dir"), params.get("fastq_dir"), params.get("fasta_dir"), params.get("alignment_dir"), params.get("tree_dir"))
    caps = capabilities(prof, bool(params.get("nextclade_s") or params.get("nextclade_l") or params.get("nextclade_dataset")),
                        bool(params.get("assays")), bool(params.get("ref_protein")))
    flags = {k: str(v).lower() in ("true", "1", "yes", "on") for k, v in params.items() if str(k).startswith("run_") or k == "nextclade_auto"}
    # a dataset or a reference protein given on its own switches its stage on, as it always has
    if params.get("nextclade_s") or params.get("nextclade_l") or params.get("nextclade_dataset"):
        flags["nextclade_auto"] = True
    if params.get("ref_protein"):
        flags["run_antigen"] = True
    return resolve(params.get("study") or "full", params.get("stages", ""), params.get("skip_stages", ""), entry, flags,
                   has_alignment=bool(params.get("alignment_dir")), **caps)
