"""NCBI BioSample + GenBank submission files, written for a person to review and submit themselves. GenoSuv never uploads.

Every column below comes from a data file in genosuv/data/submission/ that records, per column, the requirement as the NCBI page states it,
the page URL and the retrieval date (2026-12-10). Nothing that could not be read is encoded:

* BioSample packages Pathogen.cl.1.0 and Virus.1.0: https://www.ncbi.nlm.nih.gov/biosample/docs/packages/<package>/ (attribute tables read in full).
  The Virus.1.0 page itself says viral pathogens should use Pathogen.cl.1.0, so that is the default.
* GenBank source-modifier table: https://www.ncbi.nlm.nih.gov/virus/vssi/docs/submit/ , https://submit.ncbi.nlm.nih.gov/help/genbank/ ,
  https://www.ncbi.nlm.nih.gov/genbank/mods_fastadefline , https://www.ncbi.nlm.nih.gov/genbank/table2asn
* GISAID (EpiCoV / EpiPox / EpiFlu): the public pages do not document the batch-upload columns (the documentation is behind the login), so
  nothing is written for it: UNVERIFIED.

Privacy rules are the same as for submission_pkg: only the anonymised public release (salted pseudonyms of at least export.MIN_SALT_LENGTH
characters, month-level dates, state-level places, small cells suppressed) is used, and only with `confirm_release=True`. The pseudonym is the
sample name / isolate / Sequence_ID. Lab ids, exact dates, LGA, age and clinical fields are never written.
"""
from __future__ import annotations

import csv
import json
from pathlib import Path

from . import export, pathogens
from . import submission_pkg as sp

DATA_DIR = Path(__file__).parent / "data" / "submission"
PACKAGES = {"pathogen-cl": "ncbi_biosample_pathogen_cl", "virus": "ncbi_biosample_virus"}
GENBANK = "ncbi_genbank_source"
README_LINE = "For you to review and submit yourself; GenoSuv never uploads."
UNVERIFIED_TARGETS = {"gisaid": "unverified: the GISAID batch-upload metadata format is not publicly documented on gisaid.org (checked 2026-12-10: "
                                "the Submission Tool CLI4 and help pages list no columns; the templates sit behind the login). No columns are written."}


class SubmissionRefused(ValueError):
    """A required field is missing, or the consent / anonymisation preconditions are not met. The message says what to supply."""


def load_spec(name: str) -> dict:
    return json.loads((DATA_DIR / f"{name}.json").read_text(encoding="utf-8"))


def validate_row(row: dict, spec: dict) -> list:
    """Problems (strings) in one row: mandatory columns that are empty, and 'at least one of' groups with no member filled."""
    out = []
    for c in spec["columns"]:
        if c["requirement"] == "mandatory" and not str(row.get(c["name"], "")).strip():
            out.append(f"'{c['name']}' is mandatory ({c['doc_url']}) and is empty")
    for g, info in spec.get("groups", {}).items():
        if not any(str(row.get(m, "")).strip() for m in info["members"]):
            out.append(f"at least one of {', '.join(repr(m) for m in info['members'])} is required (group {g}; {spec['source_pages'][0]})")
    return out


def validate_rows(rows: list, spec: dict) -> list:
    """[{sample, problem}] for every row; the same problem on every row is the caller's to collapse."""
    return [{"sample": r.get("_id", ""), "problem": p} for r in rows for p in validate_row(r, spec)]


def _geo(r: dict) -> str:
    c, reg = r.get("country") or "", r.get("region") or ""
    if not c:
        return ""
    return f"{c}: {reg}" if reg not in ("", "withheld") else c


def _date(r: dict) -> str:
    m = r.get("collection_month") or ""
    return "" if m in ("", "unknown", "withheld") else m


def biosample_rows(rel: list, package: str, spec: dict, *, collected_by: str, host_disease: str, isolation_source: str, lat_lon: str) -> list:
    """BioSample rows keyed by the spec's attribute names; `_id` is the pseudonym (not an output column)."""
    rows = []
    for r in rel:
        a = r["sample_alias"]
        row = {"_id": a, "isolate": a, "collection date": _date(r), "geographic location": _geo(r), "host": "Homo sapiens",
               "isolation source": isolation_source.strip(), "host subject id": a}
        sex = (r.get("sex") or "").strip().lower()
        if sex in ("male", "female"):
            row["host sex"] = sex
        if package == "pathogen-cl":
            row.update({"collected by": collected_by.strip(), "host disease": host_disease.strip(), "latitude and longitude": lat_lon.strip()})
        else:
            if collected_by.strip():
                row["collected by"] = collected_by.strip()
        rows.append(row)
    return rows


def source_rows(rel: list, passing: dict, sid_of_alias: dict, organism: str, isolation_source: str, multi: bool, seqs: dict) -> list:
    """One source-modifier row per FASTA record (per segment for multi-segment genomes), Sequence_ID = pseudonym[_segment]."""
    rows = []
    for r in rel:
        a = r["sample_alias"]
        for seg in passing.get(a, []):
            if seqs and seg not in seqs.get(sid_of_alias[a], {}):
                continue
            row = {"_id": a, "Sequence_ID": f"{a}_{seg}" if multi else a, "organism": organism, "geo-loc-name": _geo(r), "host": "Homo sapiens",
                   "isolation-source": isolation_source.strip(), "collection-date": _date(r), "isolate": a}
            if multi:
                row["segment"] = seg
            rows.append(row)
    return rows


def _write_tsv(rows: list, cols: list, path: Path) -> None:
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", extrasaction="ignore", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def _columns(spec: dict, rows: list) -> list:
    """Spec columns that are mandatory, in a group, or filled in at least one row (optional empty columns are left out)."""
    return [c["name"] for c in spec["columns"] if c["requirement"] != "optional" or any(str(r.get(c["name"], "")).strip() for r in rows)]


def build_package(table, outdir, *, package: str = "pathogen-cl", salt: str, confirm_release: bool, collected_by: str = "", host_disease: str = "",
                  isolation_source: str = "", lat_lon: str = "", fasta=None, results_dir=None, k: int = 5, min_completeness: float = 0.9,
                  include_partial: bool = False, draft: bool = False) -> dict:
    """Write `outdir/biosample_<package>.tsv`, `outdir/genbank_source_modifiers.tsv` (+ `sequences.fasta` when --fasta), a validation report and
    README.txt. Raises SubmissionRefused when consent is not confirmed, the salt is weak, or a required field is missing (unless draft=True, which
    writes the files anyway and marks the status NOT READY)."""
    if package not in PACKAGES:
        raise SubmissionRefused(f"package must be one of {', '.join(PACKAGES)}")
    if not confirm_release:
        raise SubmissionRefused("an NCBI submission file is only produced after you confirm that consent / ethics approval and the data-sharing "
                                "agreement cover public release (--confirm-release). Nothing is uploaded either way.")
    try:
        export.check_release_params(salt, k)
    except ValueError as e:
        raise SubmissionRefused(str(e)) from None
    bs_spec, gb_spec = load_spec(PACKAGES[package]), load_spec(GENBANK)
    rows_in = sp._read_rows(table)
    prof = pathogens.active()
    segs = sp._segments(prof)
    eligible, passing, _why = sp._eligible(rows_in, min_completeness, segs, include_partial)
    rel = export.public_release(eligible, salt, geo="state", k=k)
    if not rel:
        raise SubmissionRefused("no sample is eligible: a submission needs PCR-positive samples whose genome passed QC")
    try:
        sp._require_release(eligible, rel, results_dir, salt)
    except ValueError as e:
        raise SubmissionRefused(str(e)) from None
    alias_of = {r["sample_id"]: export._pseudo(r["lab_id"], salt) for r in eligible}
    sid_of_alias = {a: s for s, a in alias_of.items()}
    passing_by_alias = {alias_of[s]: v for s, v in passing.items()}
    seqs = sp.load_sequences(fasta) if fasta else {}
    organism = str(prof.taxonomy.get("organism") or prof.name)
    multi = len(segs) > 1

    bs = biosample_rows(rel, package, bs_spec, collected_by=collected_by, host_disease=host_disease, isolation_source=isolation_source, lat_lon=lat_lon)
    gb = source_rows(rel, passing_by_alias, sid_of_alias, organism, isolation_source, multi, seqs)
    # a problem on only SOME samples (typically a date or place withheld by small-cell suppression) leaves those samples out; a problem on all of
    # them is a run-level gap only the submitter can fill, and blocks
    bad = {}
    for r in bs:
        for p in validate_row(r, bs_spec):
            bad.setdefault(r["_id"], []).append(p)
    run_level = {p for ps in bad.values() for p in ps if sum(p in q for q in bad.values()) == len(bs)}
    dropped = {a for a, ps in bad.items() if any(p not in run_level for p in ps)}
    excluded = [{"target": "both", "level": "CHECK", "sample": a, "problem": "left out: " + "; ".join(p for p in bad[a] if p not in run_level)} for a in sorted(dropped)]
    bs = [r for r in bs if r["_id"] not in dropped]
    gb = [r for r in gb if r["_id"] not in dropped]
    problems = [dict(target="biosample", **p) for p in validate_rows(bs, bs_spec)] + [dict(target="genbank", **p) for p in validate_rows(gb, gb_spec)]
    if not bs:
        problems.append({"target": "biosample", "sample": "", "problem": "no sample has every mandatory field (dates or places withheld by small-cell suppression?)"})
    if not gb:
        problems.append({"target": "genbank", "sample": "", "problem": "no sequence rows (no FASTA record named '<sample_id>|<segment>' for any sample)" if fasta else "no sequences to describe"})
    if package == "pathogen-cl" and not lat_lon.strip():
        problems.append({"target": "biosample", "sample": "", "problem": "'latitude and longitude' is mandatory in Pathogen.cl.1.0 and GenoSuv never derives coordinates from patient data: "
                                                                          "supply a coarse value you are willing to publish with --lat-lon, or use --package virus if the samples are not disease-associated"})
    collapsed: dict = {}
    for p in problems:
        collapsed.setdefault((p["target"], p["problem"]), []).append(p["sample"])
    report = [{"target": t, "level": "BLOCKING", "sample": ("all %d samples" % len(s)) if len(s) > 1 else (s[0] if s else ""), "problem": pr} for (t, pr), s in collapsed.items()]
    report += excluded
    report += [{"target": "genbank", "level": "CHECK", "sample": "", "problem": "collection-date is month-level (YYYY-MM): the virus page states DD-Mon-YYYY and does not describe month-only values; BioSample states ISO 8601 is accepted. Check the portal's validator."},
               {"target": "genbank", "level": "CHECK", "sample": "", "problem": "header spelling (geo-loc-name vs geo_loc_name): the modifier list and the portal prose differ; if the portal's own template shows another spelling, rename the header."},
               {"target": "biosample", "level": "CHECK", "sample": "", "problem": "the portal's own template also has columns (e.g. sample name, organism) that the package page does not list: paste these columns into that template; GenoSuv writes only the documented attributes."}]
    blocking = [r for r in report if r["level"] == "BLOCKING"]
    if blocking and not draft:
        raise SubmissionRefused("required fields are missing, nothing was written (use --draft to write an incomplete draft with a report):\n  - " +
                                "\n  - ".join(f"[{r['target']}] {r['problem']}" for r in blocking))

    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    _write_tsv(bs, _columns(bs_spec, bs),out / f"biosample_{package}.tsv")
    gb_cols = ["Sequence_ID"] + [c for c in _columns(gb_spec, gb) if c != "Sequence_ID"]
    _write_tsv(gb, gb_cols, out / "genbank_source_modifiers.tsv")
    n_seq = 0
    if seqs:
        with open(out / "sequences.fasta", "w", encoding="utf-8", newline="\n") as fh:
            for r in gb:
                seg = r.get("segment") or (passing_by_alias[r["_id"]][0])
                s = seqs[sid_of_alias[r["_id"]]][seg]
                fh.write(f">{r['Sequence_ID']}\n")
                fh.writelines(s[i:i + 70] + "\n" for i in range(0, len(s), 70))
                n_seq += 1
    _write_tsv(report, ["target", "level", "sample", "problem"], out / "validation_report.tsv")
    status = {"status": "READY" if not blocking else f"NOT READY: {len(blocking)} blocking problem(s)", "package": bs_spec["package"], "samples": len(bs),
              "sequences": n_seq, "uploaded": False, "retrieved": bs_spec["retrieved"],
              "sources": {"biosample": bs_spec["source_pages"], "genbank": gb_spec["source_pages"]}, "unverified": {"gisaid": UNVERIFIED_TARGETS["gisaid"]}}
    (out / "PACKAGE_STATUS.json").write_text(json.dumps(status, indent=2), encoding="utf-8")
    (out / "README.txt").write_text(_readme(status, package, bs_spec, bool(seqs)), encoding="utf-8")
    return dict(status, issues=report, folder=str(out))


def _readme(st: dict, package: str, spec: dict, has_fasta: bool) -> str:
    return "\n".join([
        README_LINE, "", f"Status: {st['status']}", "",
        "Built from the anonymised public release only (salted pseudonyms, month-level dates, state-level places, small cells suppressed). No lab id, exact date,",
        "LGA, age or clinical field is in these files. Only you decide whether, when and under which consent to submit; no credentials are used here.", "",
        f"1. biosample_{package}.tsv: attributes of BioSample package {spec['package']} ({spec['source_pages'][0]}, read {spec['retrieved']}).",
        "   Open the portal's own template for the package, paste these columns in (the portal template adds sample name and organism columns), then upload on",
        "   https://submit.ncbi.nlm.nih.gov/ (BioSample step).",
        "2. genbank_source_modifiers.tsv: the GenBank source-modifier table (tab-delimited, first column Sequence_ID = the FASTA ids; do not edit the ids).",
        "   Portal: upload it on the Source Modifiers step. table2asn: pass it as the .src file (see https://www.ncbi.nlm.nih.gov/genbank/table2asn).",
        "3. " + ("sequences.fasta: the consensus sequences, ids equal to Sequence_ID." if has_fasta else "no FASTA was given: add your sequences with ids equal to Sequence_ID."),
        "4. Read validation_report.tsv first: BLOCKING rows need something only you can supply; CHECK rows are format points that could not be verified from the docs.", "",
        "Not written: annotation (the 5-column feature table that Bankit/tbl2asn need for most viruses), BioProject, author/publication details, GISAID files (format not public).", ""])
