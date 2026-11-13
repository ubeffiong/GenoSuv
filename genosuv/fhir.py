"""FHIR R4 export of genomic results, so a sequence can return to the patient record.

Why this exists: a genomic result that stops at a TSV never reaches the clinician or the
national HMIS. FHIR is the one interface both SORMAS and DHIS2 instances can usually accept,
and `MolecularSequence` plus a genetics `Observation` is the standard shape for "this specimen
carried this virus, of this lineage, with these findings".

Three deliberate constraints.

**Identity.** A FHIR bundle is patient data. The `Patient` resource is NOT written here: this
export references a patient by an identifier the receiving system already holds (the
laboratory specimen id, or a patient id the caller supplies through a mapping). Inventing
demographics would create a second, divergent record of a person.

**Coded values.** Real FHIR consumers validate codes. The LOINC and SNOMED codes a system
expects depend on its profile and version, so the codes used here are declared in one table at
the top of this module, every resource says which coding it used, and `validate_bundle`
reports anything left as a local code. They must be checked against the receiving system's
implementation guide - a wrong code is worse than a local one, because it silently lands in
the wrong field.

**Sequences.** The nucleotide sequence itself is included only when the caller asks for it:
a consensus genome in a patient record is a disclosure decision, not a formatting one.
"""
from __future__ import annotations

import datetime as dt
import hashlib
import json

# Codes are gathered here so a site can change them in one place and see what it changed.
# LOINC 41852-5 "Microorganism or agent identified" and the genetics observation codes are the
# usual choices; confirm against the receiving implementation guide before production use.
CODES = {
    "virus_identified": {"system": "http://loinc.org", "code": "41852-5",
                         "display": "Microorganism identified"},
    "lineage": {"system": "local", "code": "lasv-lineage",
                "display": "Lassa virus lineage (GPC-based call)"},
    "genome_completeness": {"system": "local", "code": "lasv-genome-completeness",
                            "display": "Consensus genome completeness"},
    "cluster": {"system": "local", "code": "lasv-genomic-cluster",
                "display": "Genomic cluster identifier"},
    "assay_risk": {"system": "local", "code": "lasv-assay-mismatch-risk",
                   "display": "In-silico diagnostic assay mismatch risk"},
    "organism": {"system": "http://snomed.info/sct", "code": "407477005",
                 "display": "Lassa virus (organism)"},
}
LASV_NCBI_TAXON = "11620"


def codes() -> dict:
    """The code table for the active pathogen.

    Lassa virus keeps the table above. For any other pathogen the local codes take its short name instead of `lasv`, the lineage
    display names it, the NCBI taxon is the one stored in its profile, and the SNOMED organism coding is left out (the profile
    holds no SNOMED code, and a wrong code is worse than a text description)."""
    from . import pathogens
    p = pathogens.active()
    c = {k: dict(v) for k, v in CODES.items()}
    if p.id == "lassa":
        return c
    import re
    pre = re.sub(r"[^a-z0-9]+", "-", str(p.get("short") or p.id).lower()).strip("-")
    for k in ("lineage", "genome_completeness", "cluster", "assay_risk"):
        c[k]["code"] = c[k]["code"].replace("lasv", pre, 1)
    c["lineage"]["display"] = f"{p.name} lineage or genotype (call from the pipeline)"
    c["organism"] = {"system": "text", "code": "", "display": p.name}
    return c


def ncbi_taxon() -> str:
    from . import pathogens
    p = pathogens.active()
    return LASV_NCBI_TAXON if p.id == "lassa" else str(p.taxonomy.get("taxid") or "")


def _coding(key: str) -> dict:
    c = codes()[key]
    if c["system"] == "text":
        return {"text": c["display"]}
    return {"coding": [{"system": c["system"], "code": c["code"], "display": c["display"]}],
            "text": c["display"]}


def _local_codes_used() -> list:
    return [k for k, v in codes().items() if v["system"] == "local"]


def _id(*parts) -> str:
    """A stable, non-identifying resource id: the same input always gives the same id, so
    re-sending a bundle updates rather than duplicates."""
    return "gs-" + hashlib.sha256("|".join(str(p) for p in parts).encode()).hexdigest()[:16]


def observation(row: dict, subject_ref: str, specimen_ref: str, key: str, value: dict,
                effective: str = "", discriminator: str = "") -> dict:
    """`discriminator` distinguishes observations of the same kind for one sample (the segment of a
    per-segment completeness). Without it S and L produced the same resource id, which a server
    rejects in a transaction bundle or resolves by letting the second overwrite the first."""
    obs = {"resourceType": "Observation",
           "id": _id("obs", key, row.get("lab_id"), row.get("sample_id"), discriminator),
           "status": "final",
           "category": [{"coding": [{"system": "http://terminology.hl7.org/CodeSystem/observation-category",
                                     "code": "laboratory"}]}],
           "code": _coding(key), "subject": {"reference": subject_ref},
           "specimen": {"reference": specimen_ref}}
    if effective:
        obs["effectiveDateTime"] = effective
    obs.update(value)
    return obs


def molecular_sequence(row: dict, subject_ref: str, specimen_ref: str, segment: str,
                       sequence: str = "", reference: str = "") -> dict:
    """A MolecularSequence for one segment.

    The sequence string is included only when passed in; otherwise the resource records that a
    genome exists, its completeness and where it can be obtained, which is what a clinical
    record usually needs."""
    res = {"resourceType": "MolecularSequence",
           "id": _id("seq", row.get("lab_id"), row.get("sample_id"), segment),
           "type": "rna",
           "subject": {"reference": subject_ref},
           "specimen": {"reference": specimen_ref},
           "identifier": [{"system": "urn:genosuv:sample", "value": f"{row.get('sample_id', '')}|{segment}"}],
           "coordinateSystem": 1,
           "referenceSeq": {"windowStart": 1,
                            "referenceSeqId": {"text": reference or "best-matching reference from the "
                                                                   "GenoSuv panel (see run outputs)"}},
           "extension": [{"url": "urn:genosuv:segment", "valueString": segment},
                         {"url": "urn:genosuv:organism-taxon", "valueString": ncbi_taxon()}]}
    comp = row.get(f"completeness_{segment}")
    if comp not in ("", None):
        res["extension"].append({"url": "urn:genosuv:completeness", "valueString": str(comp)})
    if sequence:
        res["observedSeq"] = sequence
    return res


def bundle(rows: list, patient_ids: dict | None = None, sequences: dict | None = None,
           include_sequences: bool = False, organisation: str = "",
           issued: str | None = None) -> dict:
    """A FHIR transaction Bundle of the genomic results for a run.

    `patient_ids` maps lab_id -> the receiving system's patient identifier. Where it has no
    entry, the specimen's laboratory id is used as the subject identifier and the resource says
    so, so nothing is silently attached to the wrong person."""
    patient_ids = patient_ids or {}
    sequences = sequences or {}
    issued = issued or dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds")
    entries, unmatched = [], 0
    for r in rows:
        if not r.get("sample_id"):
            continue
        lab = r.get("lab_id") or r["sample_id"]
        pid = patient_ids.get(lab)
        if not pid:
            unmatched += 1
        subject_ref = f"Patient?identifier=urn:genosuv:lab-id|{lab}" if not pid else f"Patient/{pid}"
        spec_id = _id("spec", lab)
        specimen = {"resourceType": "Specimen", "id": spec_id,
                    "identifier": [{"system": "urn:genosuv:lab-id", "value": lab}],
                    "subject": {"reference": subject_ref},
                    "type": {"text": r.get("specimen_type") or "blood/serum (assumed)"}}
        if r.get("collection_date"):
            specimen["collection"] = {"collectedDateTime": r["collection_date"]}
        entries.append(specimen)
        specimen_ref = f"Specimen/{spec_id}"

        detected = r.get("genome_status") in ("PASS", "PARTIAL")
        entries.append(observation(
            r, subject_ref, specimen_ref, "virus_identified",
            {"valueCodeableConcept": _coding("organism")} if detected
            else {"dataAbsentReason": {"text": "no interpretable genome recovered"}},
            effective=r.get("sequencing_date") or r.get("collection_date", "")))
        if r.get("lineage"):
            entries.append(observation(r, subject_ref, specimen_ref, "lineage",
                                       {"valueString": r["lineage"],
                                        "note": [{"text": f"source: {r.get('lineage_source', 'unstated')}"}]},
                                       effective=r.get("sequencing_date", "")))
        elif r.get("ref_group"):
            entries.append(observation(r, subject_ref, specimen_ref, "lineage",
                                       {"dataAbsentReason": {"text": "no curated lineage call"},
                                        "note": [{"text": "nearest-reference group "
                                                          f"{r['ref_group']} is NOT a lineage assignment"}]}))
        from . import pathogens
        for seg in pathogens.active().segment_ids:
            comp = r.get(f"completeness_{seg}")
            if comp in ("", None):
                continue
            entries.append(molecular_sequence(
                r, subject_ref, specimen_ref, seg,
                sequence=(sequences.get(f"{r['sample_id']}|{seg}", "") if include_sequences else ""),
                reference=r.get("best_ref", "")))
            try:
                entries.append(observation(r, subject_ref, specimen_ref, "genome_completeness",
                                           {"valueQuantity": {"value": float(comp), "unit": "fraction"},
                                            "note": [{"text": f"segment {seg}"}]},
                                           effective=r.get("sequencing_date", ""), discriminator=seg))
            except (TypeError, ValueError):
                pass
        if r.get("cluster") and r["cluster"] != "singleton":
            entries.append(observation(r, subject_ref, specimen_ref, "cluster",
                                       {"valueString": r["cluster"]}))
        if r.get("assay_risk"):
            entries.append(observation(r, subject_ref, specimen_ref, "assay_risk",
                                       {"valueString": r["assay_risk"]}))
    doc = {"resourceType": "Bundle", "type": "transaction", "timestamp": issued,
           "meta": {"tag": [{"system": "urn:genosuv", "code": "genomic-surveillance"}]},
           "entry": [{"resource": e, "request": {"method": "PUT",
                                                 "url": f"{e['resourceType']}/{e['id']}"}} for e in entries]}
    doc["_genosuv"] = {"resources": len(entries), "samples": len({r.get("sample_id") for r in rows if r.get("sample_id")}),
                       "subjects_without_a_patient_id": unmatched,
                       "sequences_included": bool(include_sequences),
                       "organisation": organisation,
                       "local_codes": _local_codes_used()}
    return doc


def validate_bundle(doc: dict) -> list:
    """Issues a receiving system would raise, before it rejects the bundle."""
    issues = []
    info = doc.get("_genosuv", {})
    if info.get("local_codes"):
        issues.append({"level": "warn", "issue": "local codes in use: "
                                                 + ", ".join(info["local_codes"]),
                       "fix": "map these to the codes in the receiving system's implementation guide "
                              "(genosuv/fhir.py CODES) before production use"})
    # The module's own docstring says a wrong code is worse than a local one. The two coded entries below
    # were written from memory and have not been checked against a terminology server, so say so.
    external = sorted({f"{c['system'].rsplit('/', 1)[-1]}:{c['code']}" for c in codes().values()
                       if c.get("system") not in (None, "local", "text")})
    if external:
        issues.append({"level": "warn", "issue": "external codes not verified against a terminology server: "
                                                 + ", ".join(external),
                       "fix": "look each one up in LOINC / SNOMED CT (or the receiving system's value set) and "
                              "confirm the code and display before production use; valueQuantity also lacks a "
                              "UCUM unit system/code"})
    if info.get("subjects_without_a_patient_id"):
        issues.append({"level": "warn",
                       "issue": f"{info['subjects_without_a_patient_id']} subject(s) are referenced by "
                                "laboratory id rather than patient id",
                       "fix": "supply --patient-ids (TSV lab_id,patient_id) exported from the receiving "
                              "system, or confirm it resolves identifier references"})
    if info.get("sequences_included"):
        issues.append({"level": "warn", "issue": "consensus sequences are included in the bundle",
                       "fix": "confirm that storing genome sequences in the patient record is covered by "
                              "your data-governance agreement"})
    ids = [e["resource"]["id"] for e in doc.get("entry", [])]
    if len(ids) != len(set(ids)):
        issues.append({"level": "error", "issue": "duplicate resource ids in the bundle",
                       "fix": "this is a bug in GenoSuv: report it with the run id"})
    if not doc.get("entry"):
        issues.append({"level": "error", "issue": "the bundle is empty",
                       "fix": "no sample had a sample_id: check the sample table"})
    return issues


def write(path, doc: dict):
    from .util import atomic_write
    atomic_write(path, json.dumps({k: v for k, v in doc.items() if k != "_genosuv"}, indent=1))
    return doc["_genosuv"]
