"""Exports to sequence repositories (GenBank, Pathoplexus) and to surveillance systems
(SORMAS, DHIS2).

Two rules run through this module.

**Disclosure.** Every repository export is built from the anonymised public release
(`export.public_release`): month-precision dates, state-level location, salted pseudonyms,
small cells suppressed. A submission therefore cannot be finer-grained than what the team has
already agreed to publish, and the consent/ethics confirmation is required for all of them.

**Schemas we cannot verify.** The exact column names of the GenBank source-modifier table, the
Pathoplexus metadata fields, the SORMAS import template and a DHIS2 instance's data-element
UIDs all depend on a version or an installation that is not visible from here. Guessing them
produces a file that looks ready and fails on upload - or worse, imports into the wrong
fields. So:

  * column names are emitted as the best known form AND listed in `issues` as needing
    validation against the target system;
  * DHIS2, whose identifiers are per-installation, is not guessed at all: a mapping template
    is produced for the administrator to fill in, and a payload is only built from a mapping
    the user supplies.
"""
from __future__ import annotations

from .export import public_release

VALIDATE_NOTE = ("column names follow the published schema as recalled here and MUST be checked "
                 "against the target system's current template before upload")


def _release(rows, salt, consent_confirmed, k, geo="state"):
    if not consent_confirmed:
        raise ValueError("this export is only produced after you confirm that consent/ethics approval and the "
                         "data-sharing agreement cover public release (--confirm-release)")
    from .export import check_release_params
    check_release_params(salt, k)
    return public_release(rows, salt, geo=geo, k=k)


# ---------------------------------------------------------------- GenBank
def _organism_name() -> str:
    """The organism name for a submission: the verified name from the active pathogen's profile (Lassa keeps its historical one)."""
    from . import pathogens
    p = pathogens.active()
    return "Lassa mammarenavirus" if p.id == "lassa" else str(p.taxonomy.get("organism") or p.name)


def genbank_source_modifiers(rows: list, salt: str, consent_confirmed: bool = False, k: int = 5,
                             organism: str | None = None, country: str = "Nigeria") -> tuple:
    """(rows, issues) for a GenBank/BankIt source-modifier table.

    One row per sequence; `Sequence_ID` must match the FASTA header of the submitted sequence,
    so the aliases here are the same pseudonyms used everywhere else in the release."""
    organism = organism or _organism_name()
    rel = _release(rows, salt, consent_confirmed, k)
    out, issues = [], [VALIDATE_NOTE + " (GenBank source modifiers, segment and collection-date formats)"]
    for r in rel:
        month = r.get("collection_month") or ""
        region = r.get("region") or ""
        geo = country + (("" if region in ("", "withheld") else ": " + region))
        rec = {"Sequence_ID": r["sample_alias"], "Organism": organism,
               "isolate": r["sample_alias"], "host": "Homo sapiens",
               "country": geo,                       # GenBank's qualifier is still 'country' in many templates
               "geo_loc_name": geo,                  # newer submissions use geo_loc_name
               "collection_date": "" if month in ("", "unknown", "withheld") else month,
               "isolation_source": "blood/serum", "note": ""}
        if not rec["collection_date"]:
            rec["note"] = "collection date withheld for privacy (small cell)"
        out.append(rec)
    missing = sum(1 for r in out if not r["collection_date"])
    if missing:
        issues.append(f"{missing} sequence(s) have no collection date after privacy suppression: GenBank "
                      "requires one, so either submit them with a coarser date agreed with the custodian "
                      "or leave them out of this submission")
    issues.append("sequences themselves are not written here: submit the consensus FASTA whose headers "
                  "match Sequence_ID, and confirm the segment of each record")
    return out, issues


# ---------------------------------------------------------------- Pathoplexus
def pathoplexus_metadata(rows: list, salt: str, consent_confirmed: bool = False, k: int = 5,
                         country: str = "Nigeria") -> tuple:
    """(rows, issues) for a Pathoplexus submission's metadata TSV.

    Pathoplexus expects one row per submitted sequence entry, keyed by `submissionId`, and
    asks for the authors/institution of the submission; those are not derivable from the run
    and are left empty with an issue raised, rather than filled with a plausible guess."""
    rel = _release(rows, salt, consent_confirmed, k)
    out, issues = [], [VALIDATE_NOTE + " (Pathoplexus field names and required fields)"]
    for r in rel:
        month = r.get("collection_month") or ""
        region = r.get("region") or ""
        out.append({"submissionId": r["sample_alias"], "country": country,
                    "division": "" if region in ("", "withheld") else region,
                    "sampleCollectionDate": "" if month in ("", "unknown", "withheld") else month,
                    "hostNameScientific": "Homo sapiens",
                    "authors": "", "authorAffiliations": "",
                    "sequencedByOrganisation": "", "collectionDevice": "", "amplicon": "",
                    "note": "date and location generalised for privacy"})
    issues.append("authors, author affiliations and the sequencing organisation are required by "
                  "Pathoplexus and are left empty here: fill them in before submitting")
    issues.append("Pathoplexus distinguishes open and restricted use: choose the licence deliberately, "
                  "it cannot be inferred from the data")
    return out, issues


# ---------------------------------------------------------------- SORMAS
# SORMAS imports are entity CSVs whose headers are dotted property paths. These are the paths
# for a pathogen-test import as documented for recent versions; the version in use must be
# confirmed, which is why every export carries the validation issue.
SORMAS_FIELDS = ("sample.sampleUuid", "sample.labSampleId", "sample.sampleDateTime",
                 "pathogenTest.testType", "pathogenTest.testedDisease",
                 "pathogenTest.testDateTime", "pathogenTest.testResult",
                 "pathogenTest.testResultText", "pathogenTest.lab")


def sormas_disease_code(disease: str | None = None) -> str:
    """The SORMAS disease for the active pathogen, from its profile; refuses where the profile has none rather than guessing."""
    if disease:
        return disease
    from . import pathogens
    p = pathogens.active()
    code = p.reporting.get("sormas_disease")
    if not code:
        raise ValueError(f"no SORMAS disease is recorded for {p.name} in its profile: pass the disease code explicitly")
    return code


def sormas_pathogen_tests(rows: list, lab: str, disease: str | None = None,
                          test_type: str = "SEQUENCING", id_column: str = "lab_id") -> tuple:
    """(rows, issues) for a SORMAS pathogen-test import.

    This export is NOT anonymised: it goes back into the surveillance system that already holds
    the case, keyed by the laboratory sample id, so it must only be used inside that system's
    own governance. It carries no clinical detail beyond the genomic result.
    """
    disease = sormas_disease_code(disease)
    out, issues = [], [VALIDATE_NOTE + " (SORMAS import template for your server version)",
                       "this export is identifiable by design (it joins on the laboratory sample id) and "
                       "must never be published or sent outside the surveillance system"]
    for r in rows:
        key = (r.get(id_column) or "").strip()
        if not key or not r.get("sample_id"):
            continue
        status = r.get("genome_status") or ""
        lineage = r.get("lineage") or ""
        group = r.get("ref_group") or ""
        if status in ("PASS", "PARTIAL"):
            result = "POSITIVE"
            text = f"Whole-genome sequencing: {status} genome"
            text += f"; lineage {lineage}" if lineage else (f"; nearest-reference group {group} "
                                                            "(NOT a lineage assignment)" if group else "")
            if r.get("cluster") and r["cluster"] != "singleton":
                text += f"; genomic cluster {r['cluster']}"
        else:
            result = "INDETERMINATE"
            text = f"Whole-genome sequencing attempted: {status or 'no genome'} (no interpretable genome)"
        out.append({"sample.sampleUuid": "", "sample.labSampleId": key,
                    "sample.sampleDateTime": r.get("collection_date", ""),
                    "pathogenTest.testType": test_type, "pathogenTest.testedDisease": disease,
                    "pathogenTest.testDateTime": r.get("sequencing_date", "") or r.get("collection_date", ""),
                    "pathogenTest.testResult": result, "pathogenTest.testResultText": text,
                    "pathogenTest.lab": lab})
    blank_uuid = sum(1 for r in out if not r["sample.sampleUuid"])
    if blank_uuid:
        issues.append(f"{blank_uuid} row(s) have no SORMAS sample UUID: SORMAS matches on it, so either "
                      "export the UUIDs from SORMAS and join them in, or import by lab sample id if your "
                      "server is configured to accept that")
    if not any(r.get("sequencing_date") for r in rows):
        issues.append("no sequencing_date in the sample table: the test date falls back to the collection "
                      "date, which overstates how quickly the result was available")
    return out, issues


# ---------------------------------------------------------------- DHIS2
def dhis2_fields() -> tuple:
    """DHIS2_FIELDS for the active pathogen: its name and its own segments."""
    from . import pathogens
    p = pathogens.active()
    if p.id == "lassa":
        return DHIS2_FIELDS
    seg = tuple((f"completeness_{s['id']}", f"{s['name']} completeness") for s in p.segments)
    return (("genome_status", "Whole-genome sequencing result"), ("lineage", f"{p.name} lineage or genotype (curated call only)"),
            ("ref_group", "Nearest-reference group (not a lineage)"), ("cluster", "Genomic cluster"), *seg,
            ("assay_risk", "In-silico assay mismatch risk"), ("sequencing_run", "Sequencing run"))


DHIS2_FIELDS = (("genome_status", "Whole-genome sequencing result"),
                ("lineage", "Lassa lineage (curated call only)"),
                ("ref_group", "Nearest-reference group (not a lineage)"),
                ("cluster", "Genomic cluster"),
                ("completeness_S", "S segment completeness"),
                ("completeness_L", "L segment completeness"),
                ("assay_risk", "In-silico assay mismatch risk"),
                ("sequencing_run", "Sequencing run"))


def dhis2_mapping_template() -> list:
    """The mapping an administrator must fill in before any DHIS2 payload can be built.

    A DHIS2 data element is identified by an 11-character UID that exists only in that
    installation. There is no correct value we could supply, and inventing one would either
    fail on import or write into the wrong element."""
    return [{"genosuv_field": f, "description": d, "dhis2_dataElement_uid": "",
             "dhis2_programStage_uid": "", "value_type": "TEXT"} for f, d in dhis2_fields()]


def dhis2_events(rows: list, mapping: list, org_unit_column: str = "lga",
                 org_units: dict | None = None, program: str = "", id_column: str = "lab_id") -> tuple:
    """(events, issues) for the DHIS2 tracker events API, from a filled-in mapping.

    Like the SORMAS export this is identifiable by design and stays inside the surveillance
    system. Any field whose UID is still blank is skipped and reported, so a half-filled
    mapping produces a visibly incomplete payload rather than a silently truncated one."""
    mapped = {m["genosuv_field"]: m for m in mapping
              if (m.get("dhis2_dataElement_uid") or "").strip()}
    unmapped = [m["genosuv_field"] for m in mapping if m["genosuv_field"] not in mapped]
    issues = []
    if unmapped:
        issues.append("no data-element UID for: " + ", ".join(unmapped)
                      + " - these values are NOT included in the payload")
    if not mapped:
        raise ValueError("the DHIS2 mapping has no data-element UIDs: fill in the template "
                         "(`genosuv integration-export --system dhis2-mapping`) with the UIDs from "
                         "your own DHIS2 instance first")
    if not program:
        issues.append("no program UID given: the events cannot be posted until --program is supplied")
    org_units = org_units or {}
    events, missing_ou = [], 0
    stage = next((m.get("dhis2_programStage_uid", "") for m in mapped.values()
                  if m.get("dhis2_programStage_uid")), "")
    for r in rows:
        if not r.get("sample_id"):
            continue
        place = (r.get(org_unit_column) or "").strip()
        ou = org_units.get(place, "")
        if not ou:
            missing_ou += 1
        values = []
        for field, m in mapped.items():
            v = r.get(field, "")
            if v not in ("", None):
                values.append({"dataElement": m["dhis2_dataElement_uid"], "value": str(v)})
        events.append({"program": program, "programStage": stage, "orgUnit": ou,
                       "eventDate": r.get("collection_date", ""), "status": "COMPLETED",
                       "attributeOptionCombo": "",
                       "_lab_id": r.get(id_column, ""),      # for the operator's own reconciliation
                       "dataValues": values})
    if missing_ou:
        issues.append(f"{missing_ou} event(s) have no organisation-unit UID for their {org_unit_column}: "
                      "supply --org-units (TSV place,uid) exported from DHIS2, or they will be rejected")
    issues.append("this payload is identifiable and belongs inside the surveillance system only")
    return events, issues
