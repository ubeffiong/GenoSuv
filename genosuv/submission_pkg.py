"""One-step submission package for ENA and Pathoplexus: files ready to upload, a plain-language validation report, and the upload steps.

What this module does NOT do, on purpose:

* It **never uploads anything and never asks for credentials.** Consent, authorship, data-use terms and the account all stay with the person
  who submits. The README it writes shows the upload commands with `$WEBIN_USER` / `$TOKEN` placeholders.
* It **never builds a package from patient-level data.** Everything starts from `export.public_release` (salted pseudonyms, month-precision
  dates, state-level places, small cells suppressed). It refuses unless the release step was applied: a salt of at least
  `export.MIN_SALT_LENGTH` characters, and, when the run has `13_exports/release/public_release_metadata.csv`, every alias in the package
  must be in that file. It also refuses without `confirm_release=True` (consent / ethics / data-sharing agreement checked).
* It **never invents values the repository requires from a person**: collector name, authors, affiliations, data-use terms, study and
  sample accessions are left as stated blanks/placeholders and listed as BLOCKING problems in `validation_report.tsv`.

Where every format fact came from (checked 2026-11-13; `VERIFIED` below repeats it so the output files carry it):

  ENA checklist ERC000033 (fields, mandatory/recommended, controlled vocabulary, date pattern, INSDC missing-value terms)
      https://www.ebi.ac.uk/ena/browser/api/xml/ERC000033   (read in full; fetchable again with `refresh_checklist`)
  ENA sample XML + submission XML + curl to the Webin drop-box (test server wwwdev, production www)
      https://ena-docs.readthedocs.io/en/latest/submit/samples/programmatic.html
  ENA INSDC missing-value terms
      https://ena-docs.readthedocs.io/en/latest/submit/samples/missing-values.html
  ENA genome-assembly manifest (STUDY, SAMPLE, ASSEMBLYNAME, ASSEMBLY_TYPE, COVERAGE, PROGRAM, PLATFORM mandatory; MOLECULETYPE, DESCRIPTION,
  RUN_REF, MINGAPLENGTH optional; FASTA file field; `webin-cli -context genome -manifest ... -validate|-submit`)
      https://ena-docs.readthedocs.io/en/latest/submit/assembly/genome.html
  Pathoplexus bulk submission (FASTA id = header up to first whitespace; metadata TSV `id` column links to it; `fastaIds` = space-separated
  FASTA ids for multi-segment isolates; one metadata row per isolate; `dataUseTermsType=OPEN|RESTRICTED&restrictedUntil`; the HTTP POST with
  `metadataFile` and `sequenceFile`; dates YYYY-MM-DD / YYYY-MM / YYYY; authors "Last, First; ..." ASCII)
      https://pathoplexus.org/docs/how-to/upload-sequences   and   https://pathoplexus.org/docs/concepts/metadataformat
  Pathoplexus metadata template columns per organism
      https://pathoplexus.org/<organism>/submission/template   (read for west-nile, cchf, ebola-zaire)
  Pathoplexus organism list (what can be submitted at all)
      https://pathoplexus.org/docs  (sidebar and organism search links)

NOT verified (and flagged in the validation report): which Pathoplexus template fields are *enforced* as required (the docs say "some"); that
every Pathoplexus organism's template equals the three that were read; the accepted PLATFORM / PROGRAM strings for webin-cli (free text in the
docs, checked by `webin-cli -validate`); whether ENA wants segments as separate assemblies or as sequences of one assembly (this package
uses one assembly per sample with one FASTA record per segment, which the docs' "clone or isolate" contig-level path allows).
"""
from __future__ import annotations

import csv
import json
import re
import urllib.request
from pathlib import Path
from xml.sax.saxutils import escape

from . import export, pathogens, seqio

CHECKED = "2026-11-13"

VERIFIED = {
    "ena_checklist": ("https://www.ebi.ac.uk/ena/browser/api/xml/ERC000033", CHECKED),
    "ena_sample_xml": ("https://ena-docs.readthedocs.io/en/latest/submit/samples/programmatic.html", CHECKED),
    "ena_missing_values": ("https://ena-docs.readthedocs.io/en/latest/submit/samples/missing-values.html", CHECKED),
    "ena_manifest": ("https://ena-docs.readthedocs.io/en/latest/submit/assembly/genome.html", CHECKED),
    "pathoplexus_upload": ("https://pathoplexus.org/docs/how-to/upload-sequences", CHECKED),
    "pathoplexus_metadata": ("https://pathoplexus.org/docs/concepts/metadataformat", CHECKED),
    "pathoplexus_template": ("https://pathoplexus.org/<organism>/submission/template", CHECKED),
}

# ---------------------------------------------------------------- ENA (ERC000033, read from the live checklist on CHECKED)
ENA_CHECKLIST = "ERC000033"
ENA_MANDATORY = ("collection date", "geographic location (country and/or sea)", "host common name", "host subject id", "host health state",
                 "host sex", "host scientific name", "collector name", "collecting institution", "isolate")
ENA_RECOMMENDED = ("geographic location (region and locality)", "host age", "host disease outcome", "virus identifier",
                   "isolation source host-associated", "sample capture status", "receipt date")
# controlled vocabularies in the checklist (host health state and host sex take the INSDC "missing: ..." terms, NOT "restricted access")
ENA_VOCAB = {
    "host health state": ("diseased", "healthy", "missing: control sample", "missing: data agreement established pre-2023", "missing: endangered species",
                          "missing: human-identifiable", "missing: lab stock", "missing: sample group", "missing: synthetic construct",
                          "missing: third party data", "not applicable", "not collected"),
    "host sex": ("female", "hermaphrodite", "male", "missing: control sample", "missing: data agreement established pre-2023",
                 "missing: endangered species", "missing: human-identifiable", "missing: lab stock", "missing: sample group",
                 "missing: synthetic construct", "missing: third party data", "neuter"),
}
# collection date: the checklist's own pattern (ISO date/range, or an INSDC missing term; "restricted access" is allowed here)
ENA_DATE_RX = re.compile(r"^[12][0-9]{3}(-(0[1-9]|1[0-2])(-(0[1-9]|[12][0-9]|3[01]))?)?$|^(not applicable|not collected|not provided|restricted access|missing)$")
ENA_PLACEHOLDER_STUDY = "TODO_STUDY_ACCESSION"
ENA_PLACEHOLDER_SAMPLE = "TODO_SAMPLE_ACCESSION"
ENA_TEST_URL = "https://wwwdev.ebi.ac.uk/ena/submit/drop-box/submit/"
ENA_PROD_URL = "https://www.ebi.ac.uk/ena/submit/drop-box/submit/"

# ---------------------------------------------------------------- Pathoplexus
# Organisms listed on https://pathoplexus.org/docs on CHECKED (URL slug -> name). Lassa is NOT among them.
PPX_ORGANISMS = {"andv": "Andes Virus [Hantavirus]", "cchf": "Crimean-Congo Hemorrhagic Fever Virus", "chikungunya": "Chikungunya Virus", "dengue": "Dengue Virus",
                 "ebola-bdbv": "Ebola Bundibugyo", "ebola-sudan": "Ebola Sudan", "ebola-zaire": "Ebola Zaire", "hmpv": "HMPV", "marburg": "Marburg Virus",
                 "measles": "Measles Virus", "mpox": "Mpox Virus", "rsv-a": "RSV-A", "rsv-b": "RSV-B", "west-nile": "West Nile Virus",
                 "yellow-fever": "Yellow Fever Virus", "zika": "Zika Virus"}
# GenoSuv pathogen profile id -> Pathoplexus slug (None = ambiguous: the user must choose)
PROFILE_TO_PPX = {"cchfv": "cchf", "chikungunya": "chikungunya", "dengue": "dengue", "ebola": "ebola-zaire", "bundibugyo-ebolavirus": "ebola-bdbv",
                  "sudan-ebolavirus": "ebola-sudan", "marburg": "marburg", "measles": "measles", "mpox": "mpox", "west-nile": "west-nile",
                  "yellow-fever": "yellow-fever", "zika": "zika", "rsv": None}
# template columns read from https://pathoplexus.org/<slug>/submission/template on CHECKED (west-nile, ebola-zaire: single segment; cchf: multi)
PPX_COMMON = ("geoLocCountry", "sampleCollectionDate", "authors", "authorAffiliations", "host", "cultureId", "depthOfCoverage", "geoLocAdmin1", "geoLocAdmin2",
              "sequencingInstrument", "sequencingProtocol", "specimenCollectorSampleId", "versionComment", "comment", "files.rawReads")
PPX_SINGLE = ("id",) + PPX_COMMON
PPX_MULTI = ("id", "fastaIds") + PPX_COMMON
# enforced-required fields are NOT published in the docs we could read; these four lead every template and are treated as required here (UNVERIFIED)
PPX_REQUIRED_ASSUMED = ("id", "geoLocCountry", "sampleCollectionDate", "authors")
PPX_AUTHORS_RX = re.compile(r"^([A-Za-z][A-Za-z .'-]*,\s*([A-Za-z][A-Za-z .'-]*)?;\s*)*[A-Za-z][A-Za-z .'-]*,\s*([A-Za-z][A-Za-z .'-]*)?;?$")


# ---------------------------------------------------------------- inputs
def _read_rows(path) -> list:
    with open(path, newline="", encoding="utf-8") as fh:
        text = fh.read()
    delim = "\t" if text.split("\n", 1)[0].count("\t") else ","
    return list(csv.DictReader(text.splitlines(), delimiter=delim))


def load_sequences(paths) -> dict:
    """{sample_id: {segment: sequence}} from FASTA files/folders whose records are named `<sample>|<segment>` (the pipeline's convention),
    or `<sample>.consensus.fasta` files holding one such record per segment."""
    files = []
    for p in ([paths] if isinstance(paths, (str, Path)) else list(paths)):
        p = Path(p)
        if p.is_dir():
            files += sorted(x for x in p.rglob("*") if x.is_file() and re.search(r"\.(fa|fasta|fna)(\.gz)?$", x.name, re.I))
        elif p.is_file():
            files.append(p)
    out: dict = {}
    for f in files:
        for name, seq in seqio.read_fasta(f).items():
            if "|" not in name:
                continue
            sid, seg = name.split("|", 1)
            out.setdefault(sid, {})[seg.split()[0]] = seq
    return out


def _segments(profile) -> list:
    return list(profile.segment_ids)


def _eligible(rows: list, min_completeness: float, segs: list, include_partial: bool) -> tuple:
    """(rows that may be submitted, {sample_id: [segments that pass]}, excluded reasons). Same row filter as export.public_release."""
    ok, passing, why = [], {}, {"not PCR positive / not sequenced": 0, "genome did not pass QC": 0, "no passing segment": 0}
    for r in rows:
        if not r.get("sample_id"):
            continue
        if r.get("result") != "POSITIVE":
            why["not PCR positive / not sequenced"] += 1
            continue
        if r.get("genome_status") not in (("PASS", "PARTIAL") if include_partial else ("PASS",)):
            why["genome did not pass QC"] += 1
            continue
        good = []
        for s in segs:
            try:
                if float(r.get(f"completeness_{s}") or 0) >= min_completeness:
                    good.append(s)
            except ValueError:
                pass
        if not good:
            why["no passing segment"] += 1
            continue
        passing[r["sample_id"]] = good
        ok.append(r)
    return ok, passing, why


def _require_release(rows_eligible: list, rel: list, results_dir, salt: str) -> None:
    """The anonymisation step must have been applied: a strong salt, and agreement with the run's own release file when there is one."""
    release_csv = None
    if results_dir:
        for p in (Path(results_dir) / "13_exports" / "release" / "public_release_metadata.csv", Path(results_dir) / "public_release_metadata.csv"):
            if p.is_file():
                release_csv = p
                break
    if release_csv:
        known = {r.get("sample_alias") for r in _read_rows(release_csv)}
        missing = [r["sample_alias"] for r in rel if r["sample_alias"] not in known]
        if missing:
            raise ValueError(f"{len(missing)} alias(es) are not in {release_csv.name}: the salt differs from the one used for the release, so these "
                             "pseudonyms would not match what was released. Use the same salt, or re-run the release.")


# ---------------------------------------------------------------- ENA
def ena_sample_rows(rel: list, institution: str, collector: str, taxon: dict, specimen: str = "") -> tuple:
    """(rows, issues) in ERC000033 field labels. `rel` = export.public_release rows."""
    rows, issues = [], []
    for r in rel:
        month = r.get("collection_month", "")
        sex = (r.get("sex") or "").strip().lower()
        withheld_sex = r.get("sex") == "withheld"
        row = {
            "sample_alias": r["sample_alias"], "tax_id": taxon["taxid"], "scientific_name": taxon["organism"],
            "collection date": "restricted access" if month in ("", "unknown", "withheld") else month,
            "geographic location (country and/or sea)": r.get("country") or "not collected",
            "geographic location (region and locality)": "restricted access" if r.get("region") in ("withheld", "", None) else r["region"],
            "host common name": "human", "host scientific name": "Homo sapiens", "host subject id": r["sample_alias"],
            "host health state": "diseased",
            "host sex": sex if sex in ("male", "female") else ("missing: human-identifiable" if withheld_sex else "not collected"),
            "collector name": collector.strip(), "collecting institution": institution.strip(), "isolate": r["sample_alias"],
            "isolation source host-associated": specimen.strip() or "not provided",
        }
        rows.append(row)
        for f in ENA_MANDATORY:
            if not str(row.get(f, "")).strip():
                issues.append(_issue("ena", "BLOCKING", r["sample_alias"], f, "is required by checklist ERC000033 and is empty",
                                     "give it with the matching option (for example --collector-name)" if f == "collector name" else "fill it in"))
        for f, vocab in ENA_VOCAB.items():
            if row[f] not in vocab:
                issues.append(_issue("ena", "BLOCKING", r["sample_alias"], f, f"'{row[f]}' is not an allowed value", "allowed: " + "; ".join(vocab[:6]) + " ..."))
        if not ENA_DATE_RX.match(row["collection date"]):
            issues.append(_issue("ena", "BLOCKING", r["sample_alias"], "collection date", f"'{row['collection date']}' does not match the checklist's date pattern", "use YYYY-MM or YYYY"))
    if rows:
        issues.append(_issue("ena", "CHECK", "", "host health state", "set to 'diseased' for every sample (PCR-positive cases)",
                             "change it in samples.tsv/samples.xml if some are not symptomatic"))
        if not specimen.strip():
            issues.append(_issue("ena", "CHECK", "", "isolation source host-associated", "recommended field left as 'not provided'", "pass --specimen-type (for example 'blood or serum') if known"))
    return rows, issues


def _issue(target, level, sample, field, problem, fix) -> dict:
    return {"target": target, "level": level, "sample": sample, "field": field, "problem": problem, "fix": fix}


def collapse_issues(issues: list) -> list:
    """The same problem on many samples becomes one row ("all 25 samples"), so a run-level gap (no collector name) is one line, not 25."""
    groups: dict = {}
    for i in issues:
        groups.setdefault((i["target"], i["level"], i["field"], i["problem"], i["fix"]), []).append(i["sample"])
    out = []
    for (t, lv, f, pr, fx), samples in groups.items():
        named = [x for x in samples if x]
        if not named:
            label = ""
        elif len(named) == 1:
            label = named[0]
        elif len(named) == len(samples):
            label = f"all {len(samples)} samples"
        else:
            label = ", ".join(named[:3]) + (" ..." if len(named) > 3 else "")
        out.append({"target": t, "level": lv, "sample": label, "field": f, "problem": pr, "fix": fx})
    return out


def ena_sample_xml(rows: list, center_name: str = "") -> str:
    """SAMPLE_SET in the format shown in the ENA docs (TAG/VALUE pairs, ENA-CHECKLIST attribute)."""
    out = ['<?xml version="1.0" encoding="UTF-8"?>', "<SAMPLE_SET>"]
    for r in rows:
        out.append(f'  <SAMPLE alias="{escape(r["sample_alias"])}"' + (f' center_name="{escape(center_name)}"' if center_name else "") + ">")
        out.append(f'    <TITLE>{escape(r["scientific_name"])} from a human case, {escape(r["sample_alias"])}</TITLE>')
        out.append(f'    <SAMPLE_NAME><TAXON_ID>{escape(str(r["tax_id"]))}</TAXON_ID><SCIENTIFIC_NAME>{escape(r["scientific_name"])}</SCIENTIFIC_NAME></SAMPLE_NAME>')
        out.append("    <SAMPLE_ATTRIBUTES>")
        for k, v in r.items():
            if k in ("sample_alias", "tax_id", "scientific_name"):
                continue
            out.append(f"      <SAMPLE_ATTRIBUTE><TAG>{escape(k)}</TAG><VALUE>{escape(str(v))}</VALUE></SAMPLE_ATTRIBUTE>")
        out.append(f"      <SAMPLE_ATTRIBUTE><TAG>ENA-CHECKLIST</TAG><VALUE>{ENA_CHECKLIST}</VALUE></SAMPLE_ATTRIBUTE>")
        out += ["    </SAMPLE_ATTRIBUTES>", "  </SAMPLE>"]
    out.append("</SAMPLE_SET>")
    return "\n".join(out) + "\n"


ENA_SUBMISSION_XML = ('<?xml version="1.0" encoding="UTF-8"?>\n<SUBMISSION>\n  <ACTIONS>\n    <ACTION>\n      <ADD/>\n    </ACTION>\n  </ACTIONS>\n</SUBMISSION>\n')


def ena_manifest(alias: str, fasta_name: str, study: str, sample: str, coverage, program: str, platform: str, molecule: str = "genomic RNA",
                 description: str = "") -> str:
    """A webin-cli genome manifest (two columns, tab-separated). STUDY and SAMPLE are accessions the submitter gets from ENA."""
    cov = "" if coverage in (None, "") else str(coverage)
    L = [("STUDY", study or ENA_PLACEHOLDER_STUDY), ("SAMPLE", sample or ENA_PLACEHOLDER_SAMPLE), ("ASSEMBLYNAME", alias), ("ASSEMBLY_TYPE", "clone or isolate"),
         ("COVERAGE", cov or "TODO_COVERAGE"), ("PROGRAM", program or "TODO_PROGRAM"), ("PLATFORM", platform or "TODO_PLATFORM"), ("MOLECULETYPE", molecule)]
    if description:
        L.append(("DESCRIPTION", description))
    L.append(("FASTA", fasta_name))
    return "\n".join(f"{k}\t{v}" for k, v in L) + "\n"


# ---------------------------------------------------------------- Pathoplexus
def ppx_slug(explicit: str | None = None) -> tuple:
    """(slug or None, note). None when the active pathogen is not on Pathoplexus (Lassa is not)."""
    if explicit:
        if explicit not in PPX_ORGANISMS:
            raise ValueError(f"'{explicit}' is not a Pathoplexus organism (known on {CHECKED}: {', '.join(PPX_ORGANISMS)})")
        return explicit, ""
    pid = pathogens.active().id
    if pid in PROFILE_TO_PPX:
        slug = PROFILE_TO_PPX[pid]
        return (slug, "") if slug else (None, f"'{pid}' covers more than one Pathoplexus organism ({', '.join(k for k in PPX_ORGANISMS if k.startswith('rsv'))}): choose one with --pathoplexus-organism")
    return None, (f"Pathoplexus does not list {pathogens.active().name} among its organisms (checked {CHECKED} at https://pathoplexus.org/docs). "
                  "Nothing can be uploaded there for this pathogen; use ENA / GenBank instead, or ask Pathoplexus (submission@pathoplexus.org) about adding it. "
                  "If you know it is now supported, pass --pathoplexus-organism <slug>.")


def fetch_template(slug: str, timeout: int = 20) -> list:
    """The live column list for an organism (network). Raises on failure; the offline constants are used when the caller catches it."""
    url = f"https://pathoplexus.org/{slug}/submission/template"
    with urllib.request.urlopen(url, timeout=timeout) as r:
        first = r.read().decode("utf-8", "replace").splitlines()[0]
    cols = first.strip().split("\t")
    if not cols or cols[0] != "id":
        raise ValueError(f"{url} did not return a metadata template")
    return cols


def refresh_checklist(timeout: int = 30) -> dict:
    """Re-read ERC000033 from ENA (network): {label: mandatory|recommended|optional}. For checking this module's constants against the live checklist."""
    with urllib.request.urlopen(f"https://www.ebi.ac.uk/ena/browser/api/xml/{ENA_CHECKLIST}", timeout=timeout) as r:
        t = r.read().decode("utf-8", "replace")
    out = {}
    for m in re.finditer(r"<FIELD>[\s\S]*?</FIELD>", t):
        lab, man = re.search(r"<LABEL>(.*?)</LABEL>", m.group(0)), re.search(r"<MANDATORY>(.*?)</MANDATORY>", m.group(0))
        if lab and man:
            out[lab.group(1)] = man.group(1)
    return out


def ppx_rows(rel: list, passing_by_alias: dict, multi: bool, columns: list, authors: str, affiliation: str, instrument: str, protocol: str,
             coverage_by_alias: dict) -> tuple:
    """(rows, issues): one metadata row per isolate, in the template's column order."""
    rows, issues = [], []
    if not authors.strip():
        issues.append(_issue("pathoplexus", "BLOCKING", "", "authors", "no authors were given", "pass --authors \"Surname, Given; Surname, Given\""))
    elif not PPX_AUTHORS_RX.match(authors.strip()):
        issues.append(_issue("pathoplexus", "BLOCKING", "", "authors", "does not look like 'Last, First; Last, First' (ASCII letters only)", "reformat, for example: Okafor, Ngozi; Bello, Musa J."))
    for r in rel:
        a = r["sample_alias"]
        month = r.get("collection_month", "")
        region = r.get("region", "")
        segs = passing_by_alias.get(a, [])
        rec = {c: "" for c in columns}
        rec["id"] = a
        if "fastaIds" in rec:
            rec["fastaIds"] = " ".join(f"{a}_{s}" for s in segs)
        rec["geoLocCountry"] = r.get("country") or ""
        rec["sampleCollectionDate"] = "" if month in ("", "unknown", "withheld") else month
        rec["authors"], rec["authorAffiliations"] = authors.strip(), affiliation.strip()
        rec["host"] = "Homo sapiens"
        rec["geoLocAdmin1"] = "" if region in ("", "withheld") else region
        rec["sequencingInstrument"], rec["sequencingProtocol"] = instrument, protocol
        if coverage_by_alias.get(a):
            rec["depthOfCoverage"] = coverage_by_alias[a]
        rec["comment"] = "date and place generalised for privacy" if (not rec["sampleCollectionDate"] or not rec["geoLocAdmin1"] or month) else ""
        rows.append({c: rec.get(c, "") for c in columns})
        for f in PPX_REQUIRED_ASSUMED:
            if f in columns and not str(rec.get(f, "")).strip():
                issues.append(_issue("pathoplexus", "BLOCKING", a, f, "is empty (treated as required: the list of enforced fields is not published in the docs we could read)",
                                     "Pathoplexus asks to be contacted about legal reasons for withholding a date (submission@pathoplexus.org); otherwise leave this sample out" if f == "sampleCollectionDate" else "fill it in"))
        if not str(rec.get("authorAffiliations", "")).strip() and "authorAffiliations" in columns:
            issues.append(_issue("pathoplexus", "CHECK", a, "authorAffiliations", "empty (optional in the template)", "pass --affiliation"))
    return rows, issues


# ---------------------------------------------------------------- writers
def _write_tsv(rows: list, path: Path, cols: list | None = None) -> None:
    cols = cols or list(dict.fromkeys(k for r in rows for k in r))
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def _write_fasta(records: dict, path: Path) -> None:
    with open(path, "w", encoding="utf-8") as fh:
        for n, s in records.items():
            fh.write(f">{n}\n")
            for i in range(0, len(s), 70):
                fh.write(s[i:i + 70] + "\n")


def _withheld_report(rows_all: list, rel_n: int, why: dict, rel: list, include_partial: bool) -> list:
    w = [{"what": "lab ids, exact dates, LGA, age, outcome, clinical fields", "how": "never part of the package; only the anonymised public release is used"}]
    w += [{"what": f"samples excluded: {k}", "how": f"{v} sample(s)"} for k, v in why.items() if v]
    n_date = sum(1 for r in rel if r.get("collection_month") in ("withheld", "unknown", ""))
    n_geo = sum(1 for r in rel if r.get("region") in ("withheld", ""))
    w.append({"what": "collection dates shown only to the month", "how": f"{n_date} sample(s) have no date at all (small-cell suppression)"})
    w.append({"what": "place shown only to state", "how": f"{n_geo} sample(s) have no place (small-cell suppression)"})
    w.append({"what": "PARTIAL genomes", "how": "included" if include_partial else "excluded (use --include-partial to include)"})
    return w


# ---------------------------------------------------------------- main entry
def build_package(table: str | Path, outdir: str | Path, target: str = "both", *, salt: str, confirm_release: bool, institution: str = "",
                  fasta=None, results_dir: str | Path | None = None, k: int = 5, min_completeness: float = 0.9, include_partial: bool = False,
                  collector: str = "", specimen: str = "", study: str = "", sample_accessions: str | Path | None = None, program: str = "minimap2 + bcftools consensus (reference-guided)",
                  platform: str = "", authors: str = "", affiliation: str = "", terms: str = "", restricted_until: str = "", pathoplexus_organism: str | None = None,
                  instrument: str = "", protocol: str = "", online: bool = False) -> dict:
    """Write one folder per target under `outdir`. Returns {status, targets: {name: {...}}, issues, withheld}. Raises ValueError on a refusal."""
    if target not in ("ena", "pathoplexus", "both"):
        raise ValueError("target must be ena, pathoplexus or both")
    if not confirm_release:
        raise ValueError("a submission package is only produced after you confirm that consent / ethics approval and the data-sharing agreement cover public "
                         "release (--confirm-release). Nothing is uploaded by this command either way.")
    export.check_release_params(salt, k)
    rows = _read_rows(table)
    prof = pathogens.active()
    segs = _segments(prof)
    eligible, passing, why = _eligible(rows, min_completeness, segs, include_partial)
    rel = export.public_release(eligible, salt, geo="state", k=k)
    if not rel:
        raise ValueError("no sample is eligible: a submission needs PCR-positive samples whose genome passed QC (see the sample table's genome_status)")
    # sample_id for each alias (public_release drops sample_id): same salted pseudonym as the release
    alias_of = {r["sample_id"]: export._pseudo(r["lab_id"], salt) for r in eligible}
    sid_of = {a: s for s, a in alias_of.items()}
    _require_release(eligible, rel, results_dir, salt)
    seqs = load_sequences(fasta) if fasta else {}
    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    all_issues, targets = [], {}
    by_alias_segs = {alias_of[s]: [x for x in passing[s]] for s in passing}
    cov = {}
    for r in eligible:
        vals = [r.get(f"mean_depth_{s}") for s in passing[r["sample_id"]] if r.get(f"mean_depth_{s}")]
        try:
            cov[alias_of[r["sample_id"]]] = round(sum(float(v) for v in vals) / len(vals), 1) if vals else ""
        except ValueError:
            cov[alias_of[r["sample_id"]]] = ""

    def records_for(alias: str, sep: str) -> dict:
        s = sid_of[alias]
        return {f"{alias}{sep}{seg}": seqs[s][seg] for seg in by_alias_segs[alias] if s in seqs and seg in seqs[s]}

    no_seq = [a for a in by_alias_segs if not records_for(a, "_")]
    if fasta and no_seq:
        all_issues.append(_issue("both", "BLOCKING", ", ".join(no_seq[:5]) + (" ..." if len(no_seq) > 5 else ""), "sequences",
                                 f"{len(no_seq)} sample(s) have no FASTA record named '<sample_id>|<segment>'", "point --fasta at the consensus FASTA of this run"))
    if not fasta:
        all_issues.append(_issue("both", "BLOCKING", "", "sequences", "no --fasta was given: metadata was written, sequence files were not", "pass the consensus FASTA / folder"))

    # ----- ENA
    if target in ("ena", "both"):
        d = out / "ena"
        (d / "manifests").mkdir(parents=True, exist_ok=True)
        (d / "fasta").mkdir(exist_ok=True)
        taxon = {"taxid": str(prof.taxonomy.get("taxid") or ""), "organism": str(prof.taxonomy.get("organism") or prof.name)}
        ena_rows, issues = ena_sample_rows(rel, institution, collector, taxon, specimen)
        if not taxon["taxid"]:
            issues.append(_issue("ena", "BLOCKING", "", "tax_id", "the pathogen profile has no NCBI taxon id", "add it to the profile"))
        _write_tsv(ena_rows, d / "samples.tsv")
        (d / "samples.xml").write_text(ena_sample_xml(ena_rows), encoding="utf-8")
        (d / "submission.xml").write_text(ENA_SUBMISSION_XML, encoding="utf-8")
        acc = {}
        if sample_accessions and Path(sample_accessions).is_file():
            acc = {r.get("sample_alias") or r.get("alias"): r.get("accession") or r.get("sample_accession") for r in _read_rows(sample_accessions)}
        n_man = 0
        for r in ena_rows:
            a = r["sample_alias"]
            rec = records_for(a, "_")
            if rec:
                _write_fasta(rec, d / "fasta" / f"{a}.fasta")
            (d / "manifests" / f"{a}.manifest.txt").write_text(
                ena_manifest(a, f"../fasta/{a}.fasta", study, acc.get(a, ""), cov.get(a, ""), program, platform,
                             description=f"{taxon['organism']} consensus genome ({'+'.join(by_alias_segs.get(a, []))}), reference-guided"), encoding="utf-8")
            n_man += 1
        if not study:
            issues.append(_issue("ena", "BLOCKING", "", "STUDY", "no study accession (PRJEB...): register a study in the Webin portal first", "pass --study PRJEBxxxxx"))
        if not acc:
            issues.append(_issue("ena", "BLOCKING", "", "SAMPLE", "no sample accessions yet: register samples.xml first (README step 2), then pass the receipt's accessions",
                                 "pass --sample-accessions <tsv with sample_alias and accession>"))
        if not platform:
            issues.append(_issue("ena", "BLOCKING", "", "PLATFORM", "the sequencing platform is mandatory in the manifest", "pass --platform (for example 'Illumina NextSeq 500')"))
        if any(not cov.get(r["sample_alias"]) for r in ena_rows):
            issues.append(_issue("ena", "BLOCKING", "", "COVERAGE", "mean depth is missing for some samples (no mean_depth_<segment> column in the sample table)", "fill COVERAGE in the manifests by hand"))
        issues.append(_issue("ena", "CHECK", "", "PROGRAM / PLATFORM", "free text in the docs; webin-cli validates it", "run webin-cli with -validate first"))
        issues.append(_issue("ena", "CHECK", "", "segments", "one assembly per sample, one FASTA record per segment", "confirm with ENA support if you need segment-level (chromosome) assemblies"))
        issues = collapse_issues(issues)
        _write_tsv(issues, d / "validation_report.tsv", ["target", "level", "sample", "field", "problem", "fix"]) if issues else None
        (d / "README.md").write_text(_ena_readme(len(ena_rows), bool(study), bool(acc), bool(platform)), encoding="utf-8")
        all_issues += issues
        targets["ena"] = {"folder": str(d), "samples": len(ena_rows), "manifests": n_man, "blocking": sum(1 for i in issues if i["level"] == "BLOCKING")}

    # ----- Pathoplexus
    if target in ("pathoplexus", "both"):
        slug, note = ppx_slug(pathoplexus_organism)
        d = out / "pathoplexus"
        if not slug:
            d.mkdir(parents=True, exist_ok=True)
            issue = _issue("pathoplexus", "BLOCKING", "", "organism", note, "use the ENA package instead")
            all_issues.append(issue)
            (d / "NOT_AVAILABLE.txt").write_text(note + "\n", encoding="utf-8")
            targets["pathoplexus"] = {"folder": str(d), "samples": 0, "blocking": 1, "unsupported": True, "note": note}
        else:
            d.mkdir(parents=True, exist_ok=True)
            multi = len(segs) > 1
            columns = list(PPX_MULTI if multi else PPX_SINGLE)
            issues = []
            if online:
                try:
                    live = fetch_template(slug)
                    if live != columns:
                        issues.append(_issue("pathoplexus", "CHECK", "", "template", f"the live template differs from the built-in one (now: {', '.join(live)})", "the live columns were used"))
                    columns = live
                except Exception as e:                    # network is optional
                    issues.append(_issue("pathoplexus", "CHECK", "", "template", f"could not read the live template ({e}); the built-in one from {CHECKED} was used", "retry with network"))
            pr, i2 = ppx_rows(rel, by_alias_segs, multi or "fastaIds" in columns, columns, authors, affiliation, instrument, protocol, cov)
            issues += i2
            if terms not in ("open", "restricted"):
                issues.append(_issue("pathoplexus", "BLOCKING", "", "data use terms", "not chosen: Pathoplexus asks for Open or Restricted use and it cannot be inferred", "pass --data-use-terms open|restricted"))
            if terms == "restricted" and not re.fullmatch(r"\d{4}-\d{2}-\d{2}", restricted_until or ""):
                issues.append(_issue("pathoplexus", "BLOCKING", "", "restrictedUntil", "restricted use needs an ISO date (at most one year ahead)", "pass --restricted-until YYYY-MM-DD"))
            issues = collapse_issues(issues)
            _write_tsv(pr, d / "metadata.tsv", columns)
            fa = {}
            for r in pr:
                fa.update(records_for(r["id"], "_"))
            _write_fasta(fa, d / "sequences.fasta")
            _write_tsv(issues, d / "validation_report.tsv", ["target", "level", "sample", "field", "problem", "fix"]) if issues else None
            (d / "README.md").write_text(_ppx_readme(slug, len(pr), terms, restricted_until), encoding="utf-8")
            all_issues += issues
            targets["pathoplexus"] = {"folder": str(d), "samples": len(pr), "organism": slug, "sequences": len(fa), "blocking": sum(1 for i in issues if i["level"] == "BLOCKING")}

    withheld = _withheld_report(rows, len(rel), why, rel, include_partial)
    _write_tsv(withheld, out / "withheld_report.tsv", ["what", "how"])
    _write_tsv(all_issues, out / "validation_report.tsv", ["target", "level", "sample", "field", "problem", "fix"]) if all_issues else (out / "validation_report.tsv").write_text("target\tlevel\tsample\tfield\tproblem\tfix\n", encoding="utf-8")
    blocking = sum(1 for i in all_issues if i["level"] == "BLOCKING")
    status = {"status": "READY" if not blocking else f"NOT READY: {blocking} blocking problem(s)", "targets": targets, "samples_eligible": len(rel),
              "verified_formats": {k: {"url": u, "checked": c} for k, (u, c) in VERIFIED.items()}, "uploaded": False,
              "note": "Nothing was uploaded and no credentials were used. Read validation_report.tsv, fix the BLOCKING rows, then follow each README."}
    (out / "PACKAGE_STATUS.json").write_text(json.dumps(status, indent=2), encoding="utf-8")
    (out / "README.md").write_text(_top_readme(status, target), encoding="utf-8")
    return dict(status, issues=all_issues, withheld=withheld, folder=str(out))


# ---------------------------------------------------------------- READMEs
def _top_readme(st: dict, target: str) -> str:
    L = ["# Submission package", "", f"**Status: {st['status']}**", "",
         "This folder was built from the anonymised public release only (salted pseudonyms, month-level dates, state-level places, small cells suppressed). "
         "**Nothing has been uploaded, and GenoSuv never asks for or stores your repository credentials.** You decide whether, when and under which terms to upload.", "",
         "1. Read `validation_report.tsv`: rows marked BLOCKING must be fixed first (they are things only you can supply: authors, accessions, terms, platform).",
         "2. Read `withheld_report.tsv`: what was left out and why.",
         "3. Follow `ena/README.md` and/or `pathoplexus/README.md`.", "",
         "## Where the formats come from (checked " + CHECKED + ")", ""]
    L += [f"- {k}: {u}" for k, (u, c) in VERIFIED.items()]
    L += ["", "Not verified: which Pathoplexus fields are enforced as required; accepted PLATFORM / PROGRAM text for ENA (webin-cli checks it); whether ENA prefers per-segment assemblies.", ""]
    return "\n".join(L)


def _ena_readme(n: int, study: bool, acc: bool, platform: bool) -> str:
    return f"""# ENA package ({n} samples)

Nothing here has been uploaded. Use your own Webin account; never put a password in a file you share.
Test first on the test service (data are erased after 24 hours), then production.

## 1. Register a study (once)
In the Webin portal (https://www.ebi.ac.uk/ena/submit/webin/) create a study. You get a `PRJEB...` accession.

## 2. Register the samples (checklist {ENA_CHECKLIST})
`samples.xml` and `submission.xml` follow the format in {VERIFIED['ena_sample_xml'][0]}.
Test service (receipt says it is a TEST submission):

    curl -u "$WEBIN_USER:$WEBIN_PASSWORD" -F "SUBMISSION=@submission.xml" -F "SAMPLE=@samples.xml" "{ENA_TEST_URL}"

If the receipt has success="true", run it again against production ({ENA_PROD_URL}).
The receipt lists each sample's accession (SAMEA... / ERS...): write them to a tab-separated file with the columns `sample_alias` and `accession`.

## 3. Fill the manifests
Re-run `genosuv submit-package` with `--study PRJEB... --sample-accessions that_file.tsv --platform "..."`, or edit `manifests/*.manifest.txt` by hand
(STUDY, SAMPLE, COVERAGE, PROGRAM, PLATFORM must not contain TODO_). Study accession given: {study}; sample accessions given: {acc}; platform given: {platform}.

## 4. Validate, then submit each assembly (webin-cli: https://github.com/enasequence/webin-cli)

    cd manifests
    for M in *.manifest.txt; do
      java -jar webin-cli.jar -username "$WEBIN_USER" -password "$WEBIN_PASSWORD" -context genome -manifest "$M" -validate
    done
    # only when every validation succeeded (add -test to submit to the test service first):
    for M in *.manifest.txt; do
      java -jar webin-cli.jar -username "$WEBIN_USER" -password "$WEBIN_PASSWORD" -context genome -manifest "$M" -submit
    done

Field names, mandatory fields and vocabularies were read from the live checklist on {CHECKED}. `host health state` and `host sex` accept
`missing: human-identifiable` for withheld values; `collection date` accepts `restricted access`.
"""


def _ppx_readme(slug: str, n: int, terms: str, until: str) -> str:
    t = terms if terms in ("open", "restricted") else "<open|restricted>"
    extra = f"&restrictedUntil={until or '<YYYY-MM-DD>'}" if terms == "restricted" else ""
    return f"""# Pathoplexus package ({n} isolates, organism `{slug}`)

Nothing here has been uploaded. Use your own Pathoplexus account and group; GenoSuv never handles your token.

`metadata.tsv` has one row per isolate (`id`); `sequences.fasta` has one record per segment named `<id>_<segment>`; the `fastaIds` column
(multi-segment organisms) lists them. Formats: {VERIFIED['pathoplexus_upload'][0]} (read {CHECKED}).

## Website (simplest)
Log in, choose "Submit sequences", select the organism, drop in `sequences.fasta` and `metadata.tsv`, choose the terms of use yourself
(Open, or Restricted for up to one year), "Upload and proceed to Approval", then approve the processed entries.

## HTTP API
Get a token (https://pathoplexus.org/docs/how-to/authentication-api) and your group id, then:

    curl -X POST "https://backend.pathoplexus.org/{slug}/submit?groupId=$GROUP_ID&dataUseTermsType={t.upper() if terms in ('open', 'restricted') else t}{extra}" \\
      -H "accept: application/json" -H "Authorization: Bearer $TOKEN" \\
      -F "metadataFile=@metadata.tsv" -F "sequenceFile=@sequences.fasta"

To rehearse first, use the demo instance: replace `backend.pathoplexus.org` with `backend-demo.pathoplexus.org`.
You must still review and approve the submission on the website. Terminal Ns are trimmed by Pathoplexus.
"""
