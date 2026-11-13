"""Lineage calling that survives recombination, and curation of the reference panel it needs.

Two problems, both documented in the LASV literature and both live in this repository.

**The panel has no curated lineages.** `runs/*/refs/lasv_refs.fasta` is labelled SG1-SG9 /
LG1-LG7: those are single-linkage groups this project computed, not lineages I-VII. Every
lineage-dependent analysis (stratified diversity, vaccine matching, lineage-vs-outcome) is
therefore blocked until the panel carries real designations. `annotation_from_nextclade`
builds that annotation from a Nextclade run over the panel, and `annotation_report` says how
much of the panel it covers - because a partially annotated panel must not be presented as a
curated one.

**A single whole-segment lineage call can be wrong where it matters.** LASV is bisegmented and
recombines within segments, so the S segment can carry an NP from one lineage and a GPC from
another. The clinically relevant question is which lineage the GPC belongs to, because that is
what antibody panels and vaccine immunogens are matched against. A caller that returns one
label per segment hides exactly that case.

So this module calls lineage per REGION and reports discordance as a finding:

  * `window_profile` slides a window along the genome and records the nearest-reference group
    in each, which needs no gene annotation at all;
  * `gene_calls` does the same for named regions when coordinates are supplied;
  * `actionable_call` turns the result into the sentence a clinician or an immunologist needs
    ("GPC = II; whole-S call unreliable: NP = III, putative recombinant").

Nothing here invents a lineage. When the panel is uncurated, every call is reported as a group
with that stated.
"""
from __future__ import annotations

import csv
from pathlib import Path

from .genomes import detect_segment, is_curated_lineage
from .seqio import kmers

# Regions a user may supply, by convention. Coordinates are NOT hard-coded: they depend on the
# reference the table is written against, and a wrong offset would silently call the wrong gene.
KNOWN_REGION_NAMES = ("GPC", "NP", "L", "Z")
CLINICAL_REGION = "GPC"          # the region antibody and vaccine matching is based on


# ---------------------------------------------------------------- panel curation
def read_nextclade(path) -> dict:
    """Nextclade TSV -> {sequence name: clade}. Only non-empty clade calls are kept."""
    out = {}
    with open(path, newline="", encoding="utf-8", errors="replace") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            name = (r.get("seqName") or "").strip()
            clade = (r.get("clade") or r.get("lineage") or "").strip()
            qc = (r.get("qc.overallStatus") or "").strip().lower()
            if name and clade and qc not in ("bad",):
                out[name.split()[0]] = clade
    return out


def annotation_from_nextclade(panel: dict, nextclade: dict, segment_of=None) -> tuple:
    """(annotation rows, report) for `build-refs`, from Nextclade calls over the panel.

    Accessions Nextclade could not call are listed in the report and left out of the
    annotation: a reference with a guessed lineage would poison every downstream comparison."""
    rows, missing = [], []
    for rid, seq in panel.items():
        acc = rid.split("|")[0].split()[0].split(".")[0]
        clade = nextclade.get(rid.split()[0]) or nextclade.get(acc) or nextclade.get(rid.split("|")[0])
        seg = segment_of(rid, seq) if segment_of else detect_segment(rid, seq)
        if not clade:
            missing.append({"accession": acc, "segment": seg, "reason": "no Nextclade call"})
            continue
        rows.append({"accession": acc, "lineage": clade, "segment": seg})
    report = {"panel_size": len(panel), "annotated": len(rows), "unannotated": len(missing),
              "coverage": round(len(rows) / len(panel), 4) if panel else 0.0,
              "curated_labels": sum(1 for r in rows if is_curated_lineage(r["lineage"])),
              "missing": missing}
    report["note"] = ("every label is a curated lineage designation" if rows and
                      report["curated_labels"] == len(rows) else
                      "some labels are not lineage designations (I-VII): they are clade names "
                      "from the dataset and must be checked before being reported as lineages")
    return rows, report


def annotation_report(rows: list, report: dict) -> list:
    """Flat rows for a TSV, so the curation state travels with the panel."""
    by_lineage: dict = {}
    for r in rows:
        by_lineage.setdefault((r["lineage"], r["segment"]), 0)
        by_lineage[(r["lineage"], r["segment"])] += 1
    out = [{"lineage": l, "segment": s, "references": n} for (l, s), n in sorted(by_lineage.items())]
    out.append({"lineage": "TOTAL", "segment": "", "references": report["annotated"],
                "note": f"{report['unannotated']} of {report['panel_size']} references have no call; "
                        f"coverage {report['coverage']:.0%}. {report['note']}"})
    return out


# ---------------------------------------------------------------- region-wise calling
def _ref_index(refs: dict, k: int) -> dict:
    info = {}
    for rid, rs in refs.items():
        parts = rid.split("|")
        info[rid] = {"label": parts[1] if len(parts) > 1 else "?",
                     "segment": parts[2].upper() if len(parts) > 2 else detect_segment(rid, rs),
                     "seq": rs, "kmers": kmers(rs, k)}      # every k-mer of the whole reference, built once
    return info


def _call_region(seq: str, segment: str, ref_info: dict, k: int, start: int, end: int,
                 min_called: int = 60) -> dict:
    """Nearest reference for one slice of a genome, by k-mer containment.

    The score is the share of the slice's k-mers found anywhere in the reference. It does not use
    coordinates, so it needs no alignment and an insertion or deletion does not shift the window
    off its counterpart; and because the denominator is the slice, a reference that is shorter
    than the genome cannot score higher than the part of the slice it actually covers (the old
    score divided by the smaller of the two sets, which over-credited short references)."""
    sub = seq[start:end]
    called = sum(1 for c in sub if c in "ACGT")
    if called < min_called:
        return {"label": "", "containment": "", "margin": "", "called_bases": called,
                "flag": "too_few_called_bases"}
    gk = kmers(sub, k)
    if not gk:
        return {"label": "", "containment": "", "margin": "", "called_bases": called,
                "flag": "no_kmers"}
    scores = []
    for rid, info in ref_info.items():
        if info["segment"] not in (segment, "?"):
            continue
        rk = info.get("kmers") or kmers(info["seq"], k)
        if not rk:
            continue
        scores.append((len(gk & rk) / len(gk), info["label"], rid))
    if not scores:
        return {"label": "", "containment": "", "margin": "", "called_bases": called,
                "flag": "no_reference_for_this_region"}
    scores.sort(reverse=True)
    best = scores[0]
    runner = next((s for s in scores[1:] if s[1] != best[1]), None)
    margin = (best[0] - runner[0]) if runner else ""
    return {"label": best[1], "containment": round(best[0], 4), "best_ref": best[2],
            "runner_up": runner[1] if runner else "", "margin": round(margin, 4) if margin != "" else "",
            "called_bases": called,
            "flag": "ambiguous" if margin != "" and margin < 0.05 else "ok"}


def window_profile(genomes: dict, refs: dict, window: int = 600, step: int = 300, k: int = 13) -> list:
    """Nearest-reference group in each window along each genome.

    This needs no gene annotation, which matters because the panel has none: a lineage that
    changes part-way along a segment is visible as a change of label between windows. That is
    the signature of intra-segmental recombination, and the reason a single whole-segment call
    can be misleading."""
    ref_info = _ref_index(refs, k)
    out = []
    for gid, seq in genomes.items():
        seg = detect_segment(gid, seq)
        L = len(seq)
        for s in range(0, max(1, L - window + 1), step):
            e = min(s + window, L)
            r = _call_region(seq, seg, ref_info, k, s, e)
            out.append({"genome": gid, "segment": seg, "start": s + 1, "end": e, **r})
    return out


def gene_calls(genomes: dict, refs: dict, regions: list, k: int = 13) -> list:
    """Per-region lineage calls. regions: [(name, segment, start1, end1)] 1-based inclusive.

    Coordinates are the caller's: they must match the reference the panel is aligned to. No
    default coordinates are built in, because an off-by-one gene boundary would call the wrong
    gene with full confidence."""
    ref_info = _ref_index(refs, k)
    out = []
    for gid, seq in genomes.items():
        seg = detect_segment(gid, seq)
        for name, rseg, a, b in regions:
            if rseg and rseg.upper() != seg:
                continue
            r = _call_region(seq, seg, ref_info, k, a - 1, b)
            out.append({"genome": gid, "segment": seg, "region": name, "start": a, "end": b, **r})
    return out


def discordance(rows: list, min_margin: float = 0.05, curated: bool = False) -> list:
    """Per genome: do its regions agree on a label?

    Disagreement between well-supported regions of the SAME segment is a putative recombinant;
    between segments it is a putative reassortant. Either way the whole-segment call must not
    be used on its own.

    The across-segment comparison needs curated lineage labels: a data-driven panel names its S
    and L groups in separate namespaces (SG1.. / LG1..), so "S=SG1, L=LG1" is two different
    vocabularies, not two different lineages, and calling it reassortment flagged every genome.
    Without `curated` only the within-segment comparison is made."""
    by: dict = {}
    for r in rows:
        if not r.get("label") or r.get("flag") in ("too_few_called_bases", "no_kmers",
                                                   "no_reference_for_this_region"):
            continue
        sid = str(r["genome"]).split("|")[0]
        by.setdefault(sid, []).append(r)
    out = []
    for sid, rs in sorted(by.items()):
        per_seg: dict = {}
        for r in rs:
            per_seg.setdefault(r["segment"], set()).add(r["label"])
        within = {s: labs for s, labs in per_seg.items() if len(labs) > 1}
        across = (curated and len({l for labs in per_seg.values() for l in labs}) > 1 and len(per_seg) > 1)
        supported = [r for r in rs if r.get("margin") not in ("", None) and r["margin"] >= min_margin]
        verdict = "concordant"
        if within:
            verdict = "putative_recombinant" if any(
                len({r["label"] for r in rs if r["segment"] == s and r in supported}) > 1
                for s in within) else "within_segment_variation_unsupported"
        elif across:
            verdict = "putative_reassortant"
        out.append({"sample_id": sid,
                    "labels_by_segment": "; ".join(f"{s}={','.join(sorted(l))}" for s, l in sorted(per_seg.items())),
                    "regions_compared": len(rs), "well_supported_regions": len(supported),
                    "verdict": verdict,
                    "note": ("a label that changes along one segment is the signature of "
                             "intra-segmental recombination; confirm with RDP5/GARD and read-level "
                             "inspection before reporting it"
                             if verdict.startswith("putative_recomb") else
                             "segments carry different labels: putative reassortment"
                             if verdict == "putative_reassortant" else
                             "regions agree" if verdict == "concordant" else
                             "regions differ but none of the differences is well supported")})
    return out


def actionable_call(rows: list, curated: bool, clinical_region: str = CLINICAL_REGION) -> list:
    """One row per sample stating what the result means for antibody and vaccine matching.

    The point of this table is that a reader cannot take a single lineage label and run with
    it: the call that matters for a monoclonal or a GPC immunogen is the GPC call, and when the
    segment is discordant the whole-segment label is withdrawn rather than qualified."""
    by: dict = {}
    for r in rows:
        sid = str(r["genome"]).split("|")[0]
        by.setdefault(sid, []).append(r)
    disc = {d["sample_id"]: d for d in discordance(rows, curated=curated)}
    out = []
    for sid, rs in sorted(by.items()):
        gpc = next((r for r in rs if str(r.get("region", "")).upper() == clinical_region.upper()), None)
        d = disc.get(sid, {})
        kind = "lineage" if curated else "reference group (NOT a lineage)"
        if gpc and gpc.get("label") and gpc.get("flag") != "ok":
            # a margin below the threshold means the best and second-best groups are nearly tied:
            # that is not a call, whatever label happened to be picked
            call = f"{clinical_region} {kind} = ambiguous ({gpc.get('label')} vs {gpc.get('runner_up_group') or '?'})"
            basis = f"flag {gpc.get('flag')}, containment {gpc['containment']}, margin {gpc['margin']}"
            gpc = None
        elif gpc and gpc.get("label"):
            call = f"{clinical_region} {kind} = {gpc['label']}"
            basis = f"containment {gpc['containment']}, margin {gpc['margin']}"
        else:
            call = f"{clinical_region} {kind} = not called"
            basis = (gpc or {}).get("flag", "no region supplied for the clinical gene")
        action = ("match antibody panels and vaccine immunogens against this call, not against "
                  "a whole-segment label" if gpc and gpc.get("label") else
                  "no clinical call is possible: recover the clinical gene or sequence more deeply")
        if d.get("verdict", "").startswith("putative_recomb"):
            action = ("the whole-segment label is withdrawn for this sample (regions disagree); "
                      "use the " + clinical_region + " call alone and confirm the recombination")
        out.append({"sample_id": sid, "clinical_call": call, "basis": basis,
                    "regions": "; ".join(f"{r.get('region', str(r.get('start')) + '-' + str(r.get('end')))}"
                                         f"={r.get('label') or '?'}" for r in rs),
                    "discordance": d.get("verdict", "not assessed"),
                    "panel_is_curated": int(bool(curated)),
                    "action": action,
                    "caveat": ("" if curated else
                               "the reference panel carries data-driven group labels, not curated "
                               "lineage designations: these calls cannot be reported as lineages")})
    return out


def read_regions(path) -> list:
    """TSV name,segment,start,end -> [(name, segment, start, end)]."""
    out = []
    with open(path, newline="", encoding="utf-8", errors="replace") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            r = {(k or "").strip().lower(): (v or "").strip() for k, v in r.items() if k}
            if not r.get("name") or not r.get("start") or not r.get("end"):
                continue
            out.append((r["name"], (r.get("segment") or "").upper(), int(r["start"]), int(r["end"])))
    if not out:
        raise ValueError(f"no usable regions in {Path(path).name}: expected columns name, segment, start, end")
    return out
