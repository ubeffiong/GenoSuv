"""Protein language-model scores: a ranking of variants to look at, and a check of whether it knows anything.

A protein language model gives every possible substitution in a protein a number saying how unlike the
protein family that substitution is. That number is useful for one thing only here: putting the variants
this run found into an order, so the ones worth a closer look come first. It is not evidence, it is not a
phenotype, and it is the weakest tier the catalogue has.

Three design decisions follow from that, and each is load-bearing.

**The model runs offline, not in the pipeline.** `tools/esm_precompute.py` is run once by a maintainer with
PyTorch installed; it writes a table of scores that ships beside the catalogue. The pipeline and the
dashboard only read that table. So the install stays `numpy` alone, no GPU is needed to analyse a run, and
the scores are a fixed, versioned artefact rather than something that could come out differently on two
machines.

**A score is never a marker.** Scores live in their own file, never merged into `markers.tsv`. Merging them
would manufacture catalogue rows that no source ever made, which is the exact failure the catalogue
workstream exists to prevent. A scored position that is also a sourced marker keeps the source's evidence
tier; the score rides alongside as a number, not as a reason.

**The score has to earn its place on this protein.** A language model trained on everything knows nothing in
particular about Lassa GPC or HIV protease, and whether it is informative here is a question with an answer:
do the positions the catalogue already calls drug-associated score differently from the rest of the protein?
`separation` measures that as the probability that a known marker outscores a random other position - the
rank-based AUC - against a permutation null. Below that, the ranking is reported as not demonstrated on this
protein, and the panel says so rather than listing the top ten anyway.

What this is not. A high score means a substitution is unusual for the protein family, which includes
everything the protein needs to work and has nothing to do with any drug. The model has no notion of drugs,
and a variant at a position no drug touches can score as high as one in a binding pocket. Nothing here
should ever be written as "resistance", and nothing here should change what a report says about a patient.
"""
from __future__ import annotations

import csv
import math
import random
from pathlib import Path

DATA = Path(__file__).resolve().parent / "data" / "amr"
COLUMNS = ("target_id", "position", "wildtype", "alt", "score")
PROVENANCE = ("model", "model_version", "computed", "licence")
MIN_SCORED = 50                      # fewer positions than this and a ranking is a list, not a ranking
MIN_MARKERS = 5                      # fewer known markers than this and separation cannot be measured
DEFAULT_REPLICATES = 999
AMINO = "ACDEFGHIKLMNPQRSTVWY"


def _rows(path: Path):
    if not path.is_file():
        return []
    text = path.read_text(encoding="utf-8-sig", errors="replace")
    delim = "\t" if text.count("\t") >= text.count(",") else ","
    return list(csv.DictReader(text.splitlines(), delimiter=delim))


def load(pathogen: str, base: Path | None = None) -> dict:
    """Scores shipped for a pathogen, with the provenance that makes them readable.

    Returns {'rows', 'provenance', 'note', 'problems', 'empty_reason'}. A table with no provenance is
    returned with every row rejected: a number from an unnamed model at an unrecorded version is not
    reproducible, and an unreproducible number has no place in a catalogue.
    """
    d = (base or DATA) / str(pathogen or "").lower()
    raw = _rows(d / "variant_scores.tsv")
    note = (d / "SCORES.md").read_text(encoding="utf-8", errors="replace") if (d / "SCORES.md").is_file() else ""
    provenance = provenance_of(raw)
    rows, problems = validate(raw, provenance)
    reason = ""
    if not raw:
        reason = (f"No variant-score table ships for '{pathogen}'. That is not a statement that its variants "
                  "are unremarkable: it means nobody has run the precompute for it here. "
                  "See tools/esm_precompute.py.")
    elif not rows:
        reason = "A score table ships but no row in it passed validation; the problems say why."
    return {"rows": rows, "provenance": provenance, "note": note, "problems": problems,
            "empty_reason": reason, "dir": str(d) if d.is_dir() else ""}


def provenance_of(raw) -> dict:
    """The provenance columns carried on the table's own rows.

    They repeat on every row because the file is a TSV a person can open, and a header comment would be a
    second format to parse. The first row is read, since a table whose rows disagree about which model made
    them is not one table.
    """
    first = raw[0] if raw else {}
    return {k: str(first.get(k, "") or "").strip() for k in PROVENANCE}


def validate(raw, provenance: dict | None = None) -> tuple:
    """(usable rows, problems). Provenance first: without it nothing is usable, whatever the numbers say.

    `provenance` defaults to what the rows themselves carry, which is where it lives in a shipped table.
    """
    problems, out, seen = [], [], set()
    provenance = provenance if provenance is not None else provenance_of(raw)
    missing = [k for k in PROVENANCE if not str(provenance.get(k, "")).strip()]
    if raw and missing:
        problems.append({"line": 0, "code": "provenance_missing",
                         "message": ("the score table does not say " + ", ".join(missing)
                                     + "; a number from an unnamed model at an unrecorded version cannot be "
                                       "reproduced, so no row is usable")})
        return [], problems
    for i, r in enumerate(raw, start=2):
        target = str(r.get("target_id", "") or "").strip()
        wild = str(r.get("wildtype", "") or "").strip().upper()
        alt = str(r.get("alt", "") or "").strip().upper()
        if not target:
            problems.append({"line": i, "code": "target_missing", "message": "no target_id"})
            continue
        try:
            position = int(str(r.get("position", "")).strip())
        except (TypeError, ValueError):
            problems.append({"line": i, "code": "position_invalid",
                             "message": f"{target}: position must be a whole number"})
            continue
        if position < 1:
            problems.append({"line": i, "code": "position_invalid",
                             "message": f"{target}:{position} is not a position"})
            continue
        if len(wild) != 1 or wild not in AMINO or len(alt) != 1 or alt not in AMINO:
            problems.append({"line": i, "code": "residue_invalid",
                             "message": f"{target}:{position} {wild}->{alt} is not a pair of amino acids"})
            continue
        try:
            score = float(str(r.get("score", "")).strip())
        except (TypeError, ValueError):
            problems.append({"line": i, "code": "score_invalid",
                             "message": f"{target}:{position}{alt}: score must be a number"})
            continue
        if not math.isfinite(score):
            problems.append({"line": i, "code": "score_invalid",
                             "message": f"{target}:{position}{alt}: score is not finite"})
            continue
        key = (target, position, alt)
        if key in seen:
            problems.append({"line": i, "code": "duplicate",
                             "message": f"{target}:{position}{alt} appears more than once"})
            continue
        seen.add(key)
        out.append({"target_id": target, "position": position, "wildtype": wild, "alt": alt,
                    "score": score})
    return out, problems


def _auc(positive, negative) -> float | None:
    """P(a positive outscores a negative), ties counted as half: the rank-based area under the ROC curve."""
    if not positive or not negative:
        return None
    wins = 0.0
    for a in positive:
        for b in negative:
            wins += 1.0 if a > b else (0.5 if a == b else 0.0)
    return wins / (len(positive) * len(negative))


def separation(rows, markers, replicates: int = DEFAULT_REPLICATES, seed: int = 21,
               min_markers: int = MIN_MARKERS) -> dict:
    """Do the positions the catalogue already calls drug-associated score above the rest of the protein?

    This is the check that decides whether the ranking is reported at all. `markers` are catalogue rows with
    a target and a position; a score is counted as "known" when its position is one of theirs, because a
    catalogue names positions rather than every substitution at them.
    """
    if len(rows) < MIN_SCORED:
        return {"status": "insufficient", "scored": len(rows), "needed": MIN_SCORED,
                "need": (f"{len(rows)} scored substitution(s) is too few to measure whether the ranking "
                         f"knows anything; {MIN_SCORED} are needed."), "exploratory": True}
    known = {(str(m.get("target_id", "")).strip(), int(m["position"]))
             for m in markers if str(m.get("position", "")).strip().lstrip("-").isdigit()}
    positive = [r["score"] for r in rows if (r["target_id"], r["position"]) in known]
    negative = [r["score"] for r in rows if (r["target_id"], r["position"]) not in known]
    if len({(r["target_id"], r["position"]) for r in rows
            if (r["target_id"], r["position"]) in known}) < min_markers:
        return {"status": "insufficient", "markers": len(known), "needed": min_markers,
                "need": (f"the catalogue names {len(known)} position(s) that this table also scores; at "
                         f"least {min_markers} are needed before the ranking can be checked against it"),
                "exploratory": True}
    observed = _auc(positive, negative)
    if observed is None:
        return {"status": "insufficient", "need": "every scored position is a known marker, or none is",
                "exploratory": True}
    rng = random.Random(seed)
    pool = [r["score"] for r in rows]
    n = len(positive)
    at_least = 0
    for _ in range(replicates):
        rng.shuffle(pool)
        got = _auc(pool[:n], pool[n:])
        if got is not None and got >= observed:
            at_least += 1
    p = (1 + at_least) / (replicates + 1)
    return {"status": "ok", "auc": round(observed, 4), "p": round(p, 5), "replicates": replicates,
            "known_positions": len(positive), "other_positions": len(negative),
            "informative": p <= 0.05 and observed > 0.5,
            "reading": (f"a position the catalogue already calls drug-associated outscores a random other "
                        f"position {observed:.0%} of the time, more than chance gives (p = {p:.3g}), so the "
                        "ranking carries information on this protein"
                        if (p <= 0.05 and observed > 0.5) else
                        "positions the catalogue already calls drug-associated score no higher than the rest "
                        "of the protein, so the ranking has not been shown to know anything here"),
            "exploratory": True}


def attach(rows, observed) -> list:
    """Give each observed substitution its score, or None where the table has none for it.

    `observed` are dicts carrying target_id, position and alt. A substitution with no score is kept with a
    score of None rather than dropped: a gap in the table is not evidence that a variant is unremarkable.
    """
    index = {(r["target_id"], r["position"], r["alt"]): r["score"] for r in rows}
    out = []
    for v in observed:
        try:
            position = int(str(v.get("position", "")).strip())
        except (TypeError, ValueError):
            continue
        target = str(v.get("target_id", "") or "").strip()
        alt = str(v.get("alt", "") or "").strip().upper()
        score = index.get((target, position, alt))
        out.append(dict(v, target_id=target, position=position, alt=alt, score=score,
                        scored=score is not None))
    return out


def rank(scored, markers=None, limit: int = 25) -> list:
    """Observed substitutions worst-first by score, with whether the catalogue already names the position.

    A substitution the catalogue already names is kept in the list and marked, rather than filtered out: the
    reader should see that the ranking agrees with what is known before being asked to act on where it does
    not.
    """
    known = {(str(m.get("target_id", "")).strip(), int(m["position"]))
             for m in (markers or []) if str(m.get("position", "")).strip().lstrip("-").isdigit()}
    have = [v for v in scored if v.get("score") is not None]
    have.sort(key=lambda v: (-v["score"], v["target_id"], v["position"], v["alt"]))
    out = []
    for v in have[:limit]:
        out.append(dict(v, already_known=(v["target_id"], v["position"]) in known))
    return out


def run(inputs: dict, params: dict | None = None) -> dict:
    """inputs {'scores', 'provenance', 'markers', 'observed'}; params {'replicates', 'limit'}.

    The order matters: separation is measured first, and where it fails the ranking is withheld rather than
    shown with a caveat under it. A ranking nobody has shown to be informative is a list of numbers, and a
    list of numbers on a page gets acted on.
    """
    params = params or {}
    rows = inputs.get("scores")
    if rows is None:
        return {"status": "insufficient", "need": "needs a table of scored substitutions",
                "exploratory": True}
    if isinstance(rows, list) and rows and isinstance(rows[0], dict) and "score" in rows[0] \
            and not isinstance(rows[0].get("score"), (int, float)):
        rows, problems = validate(rows, inputs.get("provenance"))
    else:
        problems = []
    markers = list(inputs.get("markers") or ())
    got = separation(rows, markers, replicates=int(params.get("replicates", DEFAULT_REPLICATES)),
                     min_markers=int(params.get("min_markers", MIN_MARKERS)))
    out = {"status": got["status"], "separation": got, "scored": len(rows), "problems": problems,
           "provenance": dict(inputs.get("provenance") or {}), "exploratory": True}
    if got["status"] != "ok":
        out["need"] = got["need"]
        return out
    if not got["informative"]:
        out["status"] = "insufficient"
        out["need"] = got["reading"]
        return out
    scored = attach(rows, inputs.get("observed") or ())
    out["ranked"] = rank(scored, markers, limit=int(params.get("limit", 25)))
    out["observed"] = len(scored)
    out["unscored"] = sum(1 for v in scored if not v["scored"])
    return out
