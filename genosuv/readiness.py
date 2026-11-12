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
    return sum(1 for r in rows if str(r.get(field, "")).strip() not in ("", "unknown", "Unknown", "NA"))


def report(rows: list) -> list:
    """Per analysis: READY / PARTIAL / BLOCKED, with the share of rows carrying each field."""
    n = len(rows) or 1
    out = []
    for analysis, required, optional, question, action in REQUIREMENTS:
        shares = {f: _filled(rows, f) / n for f in required}
        opt_shares = {f: _filled(rows, f) / n for f in optional}
        worst = min(shares.values()) if shares else 1.0
        status = "READY" if worst >= 0.8 else "PARTIAL" if worst > 0 else "BLOCKED"
        missing = [f for f, v in shares.items() if v == 0]
        out.append({
            "analysis": analysis, "status": status,
            "answers": question,
            "required_fields": ", ".join(f"{f} ({shares[f]:.0%})" for f in required),
            "missing_entirely": ", ".join(missing),
            "optional_fields": ", ".join(f"{f} ({opt_shares[f]:.0%})" for f in optional),
            "lowest_coverage": round(worst, 3),
            "what_to_do": "" if status == "READY" else action,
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
