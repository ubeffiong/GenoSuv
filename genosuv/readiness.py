"""Which analyses this dataset can support, and what each blocked one is waiting for.

The landscape review made one thing plain: most of the ambitious LASV analyses are blocked by
data that was never collected, not by missing code. A field that is absent today cannot be
filled in retrospectively, so the useful output is not "this analysis is unavailable" but
"this analysis needs this field, start recording it now".

Each requirement names the analysis, the fields it needs, and what the analysis answers. The
report states, per requirement: READY, PARTIAL (some rows have it) or BLOCKED, with the share
of rows that carry each field.
"""
from __future__ import annotations

# (analysis, required fields, optional fields, what it answers, what to do if blocked)
REQUIREMENTS = [
    ("genome recovery and QC", ["lab_id"], ["ct_gpc"],
     "which samples yield an interpretable genome, and how that depends on viral load",
     "nothing: this is the minimum the toolkit needs"),
    ("turnaround audit", ["collection_date", "sequencing_date"], ["onset_date"],
     "how long a result takes from specimen to sequence, the number a programme is judged on",
     "record the sequencing date on the run sheet; it is not derivable afterwards"),
    ("outcome association", ["outcome", "ct_gpc"], ["age", "sex"],
     "whether any viral feature is associated with death, adjusted for viral load and age",
     "complete outcome ascertainment; an outcome known for a non-random subset cannot be fixed later"),
    ("isolation by distance (Mantel)", ["lga"], ["latitude", "longitude"],
     "whether genetically similar cases are geographically close",
     "record LGA consistently; coordinates (a one-off LGA centroid table) turn this from "
     "same/different place into kilometres"),
    ("nosocomial vs community chains", ["collection_site", "collection_date"], ["hcw"],
     "whether a genomic cluster is a healthcare-associated chain or independent spillovers",
     "record the treating facility per case: a cluster without it cannot be interpreted"),
    ("compartment analysis (persistence)", ["specimen_type"], ["timepoint"],
     "whether the virus differs between blood, semen, CSF and ocular fluid in survivors",
     "record the specimen type for every sample, and the follow-up day for repeat samples"),
    ("within-host longitudinal evolution", ["specimen_type", "timepoint"], [],
     "how the virus changes within one person over time",
     "needs repeat samples from the same person, each with a timepoint"),
    ("One Health / reservoir genomics", ["host_species"], ["latitude", "longitude"],
     "whether human and rodent viruses interleave, and where spillover happens",
     "record host species on every specimen, including the human ones"),
    ("differential diagnosis of PCR-negatives", ["differential_diagnosis"], ["other_tests", "malaria_rdt"],
     "what the PCR-negative suspected cases actually had",
     "record the final or alternative diagnosis; without it the negative pile stays a black box"),
    ("vaccine-era surveillance", ["vaccination_status"], ["collection_date"],
     "whether breakthrough infections differ from infections in unvaccinated cases",
     "add vaccination status now: trials are already running, and this cannot be back-filled"),
    ("sequelae genomics", ["hearing_loss"], ["timepoint"],
     "whether viral features relate to sensorineural hearing loss, the commonest sequela",
     "record the audiological outcome at follow-up"),
    ("ribavirin / treatment effect", ["ribavirin"], ["pre_treatment_sample"],
     "whether treatment confounds intrahost diversity (it is mutagenic)",
     "record ribavirin exposure and whether the sample predates treatment"),
]


def _filled(rows: list, field: str) -> int:
    return sum(1 for r in rows if _v(r, field) not in ("", "UNKNOWN", "NA", "N/A", "NONE"))


def _v(r: dict, field: str) -> str:
    return str(r.get(field, "")).strip().upper() if r.get(field, "") is not None else ""


def _distinct(rows: list, field: str) -> set:
    return {_v(r, field) for r in rows if _v(r, field) not in ("", "UNKNOWN", "NA", "N/A")}


def _person(r: dict) -> str:
    """The person a sample came from: an explicit id column, else the lab id without a trailing
    repeat suffix (ATBU/24/866_2 -> ATBU/24/866). The suffix rule is only a convention."""
    for col in ("person_id", "patient_id", "case_id"):
        if str(r.get(col, "")).strip():
            return str(r[col]).strip()
    lab = str(r.get("lab_id", "")).strip()
    for sep in ("_", "-"):
        head, _, tail = lab.rpartition(sep)
        if head and tail.isalnum() and len(tail) <= 2:
            return head
    return lab


# A column being filled in is not the same as an analysis being possible. Each predicate states what
# the analysis needs from the CONTENT of the rows it will use: more than one value to compare, a
# second compartment, a repeat sample from the same person, enough events. It returns None when the
# data can support the analysis, else the reason it cannot.
def _need_two_values(field, what):
    return lambda rows: None if len(_distinct(rows, field)) >= 2 else \
        f"{field} has only {len(_distinct(rows, field))} distinct value(s); {what} needs at least two"


def _outcome_events(rows):
    known = [_v(r, "outcome") for r in rows if _v(r, "outcome") in ("DEAD", "ALIVE", "DIED", "DISCHARGED", "RECOVERED")]
    dead = sum(1 for o in known if o in ("DEAD", "DIED"))
    alive = len(known) - dead
    if len(known) < 20 or min(dead, alive) < 5:
        return (f"{len(known)} cases with a known outcome ({dead} dead, {alive} alive): fewer than 20, or "
                "fewer than 5 in one outcome, cannot support an adjusted association")
    return None


def _repeat_samples(rows):
    by: dict = {}
    for r in rows:
        by.setdefault(_person(r), []).append(r)
    ok = sum(1 for rs in by.values() if len(rs) >= 2 and len(_distinct(rs, "timepoint")) >= 2)
    return None if ok else "no person has two samples with different timepoints"


def _one_health(rows):
    hosts = _distinct(rows, "host_species")
    human = {h for h in hosts if h in ("HUMAN", "HOMO SAPIENS")}
    return None if (hosts - human) and human else \
        "needs both human and non-human (rodent) specimens; the host_species column has " + (", ".join(sorted(hosts)) or "none")


PREDICATES = {
    "outcome association": _outcome_events,
    "isolation by distance (Mantel)": lambda rows: None if len(_distinct(rows, "lga")) >= 3 else
    f"{len(_distinct(rows, 'lga'))} distinct place(s): Mantel needs at least 3",
    "nosocomial vs community chains": _need_two_values("collection_site", "a facility comparison"),
    "compartment analysis (persistence)": _need_two_values("specimen_type", "a compartment comparison"),
    "within-host longitudinal evolution": _repeat_samples,
    "One Health / reservoir genomics": _one_health,
    "vaccine-era surveillance": _need_two_values("vaccination_status", "a vaccinated/unvaccinated comparison"),
    "sequelae genomics": _need_two_values("hearing_loss", "a comparison"),
    "ribavirin / treatment effect": _need_two_values("ribavirin", "a treated/untreated comparison"),
    "differential diagnosis of PCR-negatives": lambda rows: None if len(rows) >= 5 else
    f"only {len(rows)} PCR-negative case(s) with a differential diagnosis",
}

# Which rows an analysis is judged on. Fields that only exist for sequenced samples must not be
# measured against every row (PCR-negatives and failed libraries never get a sequencing date).
POPULATION = {"genome recovery and QC": "all", "differential diagnosis of PCR-negatives": "negatives"}


def _population(rows: list, analysis: str) -> tuple:
    kind = POPULATION.get(analysis, "sequenced")
    if kind == "negatives" and any(r.get("result") for r in rows):
        return [r for r in rows if _v(r, "result") == "NEGATIVE"], "PCR-negative cases"
    if kind == "sequenced" and any(r.get("genome_status") for r in rows):
        return [r for r in rows if _v(r, "genome_status") in ("PASS", "PARTIAL")], "sequenced cases (genome PASS/PARTIAL)"
    return rows, "all rows"


def report(rows: list) -> list:
    """Per analysis: READY / PARTIAL / BLOCKED.

    READY means the fields are recorded for at least 80% of the rows the analysis uses AND those
    rows can actually support it (a predicate on their content). It does not mean the result will be
    significant, only that the analysis is not impossible on these data. Fields filled but
    uninformative (everyone 'blood', everyone one LGA) give PARTIAL with the reason."""
    out = []
    for analysis, required, optional, question, action in REQUIREMENTS:
        pop, basis = _population(rows, analysis)
        n = len(pop) or 1
        shares = {f: _filled(pop, f) / n for f in required}
        opt_shares = {f: _filled(pop, f) / n for f in optional}
        worst = min(shares.values()) if shares else 1.0
        why = None
        pred = PREDICATES.get(analysis)
        if pred and worst >= 0.8:
            why = pred(pop)
        if not pop:
            status, why = "BLOCKED", f"no {basis} in this table"
        else:
            status = ("READY" if worst >= 0.8 and why is None else "PARTIAL" if worst > 0 else "BLOCKED")
        missing = [f for f, v in shares.items() if v == 0]
        out.append({
            "analysis": analysis, "status": status,
            "answers": question,
            "judged_on": f"{len(pop)} {basis}",
            "required_fields": ", ".join(f"{f} ({shares[f]:.0%})" for f in required),
            "missing_entirely": ", ".join(missing),
            "optional_fields": ", ".join(f"{f} ({opt_shares[f]:.0%})" for f in optional),
            "lowest_coverage": round(worst, 3),
            "why_not_ready": why or "",
            "what_to_do": "" if status == "READY" else (action if not why else why + ". " + action),
        })
    return sorted(out, key=lambda r: ({"BLOCKED": 0, "PARTIAL": 1, "READY": 2}[r["status"]], r["analysis"]))


def summary(rows: list) -> dict:
    rep = report(rows)
    counts: dict = {}
    for r in rep:
        counts[r["status"]] = counts.get(r["status"], 0) + 1
    return {"rows": len(rows), **counts,
            "blocked": [r["analysis"] for r in rep if r["status"] == "BLOCKED"],
            "note": ("a blocked analysis is waiting on a field, not on code: a field that is not "
                     "recorded now cannot be recovered later")}
