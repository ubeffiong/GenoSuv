"""Pack 'negatives': the PCR-negative cohort (workstream C) - was the target missed, what else is there, who are these patients, and which samples are worth a
second, unbiased sequencing preparation.

Everything is computed from the results folder. The verdicts (LASV read evidence, other-organism calls) are the pipeline's own: this pack reads
`14_negatives_audit/negatives_audit.tsv` (genosuv.audit.negatives_audit) and `03_taxonomy/pathogen_calls.tsv` (genosuv.pathogen.call) and does not re-derive
weaker ones. A panel whose inputs are missing says what it needs (common.not_assessed).

Decisions that shape this pack (also shown to the reader under 'Reading rules'):
* A detection is a CANDIDATE, never a diagnosis. Without a negative-template / extraction-blank control on the run it is also 'uncontrolled': shown, not called.
* The thresholds printed are the ones the run used (params_used.json, else the code defaults). 'Pre-registered' only has meaning if they were fixed before the
  data were looked at, which a file cannot show; the pack prints a hash and the run time so a reader can check they were not changed afterwards.
* The assay oligos come only from the user's assay table (GenoSuv bundles none). Without it a recovered sample is not split into low-titre and divergent.
* Outcomes are DESCRIPTIVE ONLY, small cells are pooled, and sample-level tables never carry demographics or outcome (anonymous labels, technical fields only).
* Re-prep triage is a transparent rule list, not a score; a missing field is 'undeterminable', never assumed fine. The decision belongs to the laboratory.
"""
from __future__ import annotations

import datetime as dt
import hashlib
import inspect
import json
import re
from collections import Counter, defaultdict

from ..core.dates import iso_date
from .. import assays as assays_mod
from .. import audit, pathogen, stats
from . import common as C
from .common import insufficient, kpi, mask, not_assessed, num, ok, pool_small, table_of

TITLE = "PCR-negative cohort: sequencing resolution"
RULES = [
    ("Candidates, not diagnoses", "Read evidence for LASV or for another organism in a PCR-negative sample is a lead for confirmatory testing. It is not a diagnosis, and a co-detected organism is not necessarily the cause of the illness."),
    ("Controls decide what can be called", "Detections are 'control-adjusted' only when a negative-template or extraction-blank control was sequenced and named in the settings. Without one the same numbers are shown as 'uncontrolled': they cannot be called."),
    ("Thresholds are operational and printed", "The detection thresholds are the settings this run used. 'Pre-registered' means fixed before the data were looked at; the settings hash and run time on the Read recovery tab let you check that, they cannot prove it."),
    ("Drift and low titre are different failures", "A mismatch in a deployed primer or probe (especially the 3' terminal five bases) points to assay drift; clean sites with few reads point to low titre. The suggested remedies differ, and both need confirmation in the laboratory. Assay oligos are only the ones in your own assay table."),
    ("Outcomes are descriptive", "Deaths and survivors among test-negative patients may reflect who was referred, tested and sequenced rather than the illness. Nothing here is tested or adjusted, and small cells are pooled."),
    ("Sample-level tables are technical", "Rows use anonymous labels and show read, assay and quality fields only, never age, sex, place, dates or outcome. The key from label to sample ID is written to a separate restricted file."),
    ("Triage is yours to decide", "Re-prep tiers apply a short, visible rule list with operational defaults. A criterion whose field is missing is 'undeterminable', never assumed met. The laboratory makes the decision."),
]
EXPLORATORY = "Exploratory: computed from this run's own files; not validated on real data unless a validation record says so."

# optional quality fields: the first column name found in the sample table is used
QC_FIELDS = {
    "rin": ["rin", "rna_integrity", "rna_integrity_number"],
    "residual_volume": ["residual_volume_ul", "residual_volume", "volume_ul", "residual_ul"],
    "library_complexity": ["library_complexity", "unique_read_fraction", "unique_fraction", "complexity"],
    "batch": ["batch", "extraction_batch", "plate", "run_batch", "library_batch"],
}
DEFAULT_REPREP = {"reprep_min_rin": 5.0, "reprep_max_days": 14.0, "reprep_min_volume_ul": 10.0, "reprep_min_complexity": 0.3,
                  "reprep_sample_types": "whole blood, blood, plasma, serum, csf"}
CALLS_LASV = ("LIKELY_MISSED_LASV", "POSSIBLE_LOW_LEVEL_LASV")
CALL_LABEL = {"LIKELY_MISSED_LASV": "Recovered: strong read evidence", "POSSIBLE_LOW_LEVEL_LASV": "Recovered: low-level read evidence",
              "SIGNAL_AT_CONTAMINATION_FLOOR": "Signal at the contamination floor (not called)", "NO_LASV_EVIDENCE": "No LASV read evidence",
              "NO_MAPPING_DATA": "No mapping data"}
AGE_BANDS_6 = [(0, 5, "0-4"), (5, 15, "5-14"), (15, 30, "15-29"), (30, 45, "30-44"), (45, 60, "45-59"), (60, 200, "60+")]
AGE_BANDS_3 = [(0, 15, "0-14"), (15, 45, "15-44"), (45, 200, "45+")]
TIME_BANDS = [(0, 2, "0-1 d"), (2, 4, "2-3 d"), (4, 8, "4-7 d"), (8, 15, "8-14 d"), (15, 31, "15-30 d"), (31, 10 ** 6, "over 30 d")]
RIN_BANDS = [(0, 5, "RIN below 5"), (5, 7, "RIN 5 to <7"), (7, 100, "RIN 7 or more")]


def _band(v, bands):
    for lo, hi, lab in bands:
        if lo <= v < hi:
            return lab
    return None


def _outcome(v) -> str:
    s = str(v or "").strip().lower()
    if re.match(r"(dead|died|death|fatal|deceased|expired)", s):
        return "Died"
    if re.match(r"(alive|surviv|recover|discharg)", s):
        return "Survived"
    return "Unknown"


def _sex(v) -> str:
    s = str(v or "").strip().lower()
    return "Male" if s in ("m", "male") else "Female" if s in ("f", "female") else "Unknown"


def _date(v):
    return iso_date(v)


def wilson(k: int, n: int):
    if not n:
        return None
    lo, hi = stats.wilson(k, n)
    return [round(lo, 3), round(hi, 3)]


class _S:
    """Shared, lazily computed inputs for the panels of this pack."""

    def __init__(self, R, **opts):
        self.R, self.k = R, R.k
        self.opts = opts
        self.rows = R.table
        self.neg = [r for r in self.rows if str(r.get("result", "")).strip().upper() == "NEGATIVE"]
        self.neg_ids = {r["sample_id"] for r in self.neg}
        self.by_id = {r["sample_id"]: r for r in self.neg}
        self.lab = R.labels
        self.cols = {f: self._find(f) for f in QC_FIELDS}
        # sequencing evidence
        self.ms_rows = R.tsv("11_summary/mapstats_all.tsv")
        self.ms = {r.get("sample", ""): r for r in self.ms_rows}
        p = R.params
        ids = p.get("ntc_ids") or ""
        self.ntc_ids = [x.strip() for x in (ids if isinstance(ids, str) else ",".join(map(str, ids))).split(",") if x.strip()]
        self.ntc_seen = [n for n in self.ntc_ids if n in self.ms]
        self.control = bool(self.ntc_seen)
        self.audit_rows, self.audit_source = self._audit()
        self.audit = {r["sample_id"]: r for r in self.audit_rows}
        self.path_rows = [r for r in R.tsv("03_taxonomy/pathogen_calls.tsv") if r.get("sample") in self.neg_ids]
        self.path_all = R.tsv("03_taxonomy/pathogen_calls.tsv")
        self.have_taxonomy = R.exists("03_taxonomy/pathogen_calls.tsv")
        self.assay_sum = R.tsv("09_assays/assay_summary.tsv")
        self.assay_mm = R.tsv("09_assays/assay_oligo_mismatches.tsv")
        self.have_assays = bool(self.assay_sum)
        self.assay_table = self._assay_table()
        self.th = self._thresholds()
        self._lasv = None
        self._cls = None

    # ---- helpers
    def _find(self, field):
        if not self.rows:
            return None
        heads = {h.lower(): h for h in self.rows[0]}
        for a in QC_FIELDS[field]:
            if a in heads:
                return heads[a]
        return None

    def val(self, row, field):
        c = self.cols.get(field)
        return row.get(c, "") if c else ""

    def label(self, sid) -> str:
        return self.lab(sid)

    def _audit(self):
        rows = self.R.tsv("14_negatives_audit/negatives_audit.tsv")
        if rows:
            return rows, "pipeline output (14_negatives_audit)"
        if self.ms_rows and self.neg:
            try:
                return audit.negatives_audit(self.R.table, self.ms_rows, self.ntc_ids), "recomputed here with the code's default thresholds (the audit step produced no file)"
            except Exception:                                                                    # noqa: BLE001
                return [], ""
        return [], ""

    def _assay_table(self):
        p = str(self.R.params.get("assays") or "").strip()
        if not p:
            return {}
        try:
            return {(a["assay"], a["oligo"]): a for a in assays_mod.load_assays(p)}
        except Exception:                                                                        # noqa: BLE001
            return {}

    def _thresholds(self) -> dict:
        p = self.R.params
        sig = inspect.signature(audit.negatives_audit).parameters
        rule = dict(pathogen.DEFAULT_RULE)

        def pick(key, default):
            v = num(p.get(key))
            return default if v is None else v
        aud = {"min_breadth_10x": pick("neg_min_breadth10", sig["min_breadth10"].default), "min_breadth_1x": pick("neg_min_breadth1", sig["min_breadth1"].default),
               "min_fold_over_control": pick("neg_min_fold", sig["min_fold"].default)}
        aud_def = {"min_breadth_10x": sig["min_breadth10"].default, "min_breadth_1x": sig["min_breadth1"].default, "min_fold_over_control": sig["min_fold"].default}
        pat = {"min_reads": pick("min_reads", rule["min_reads"]), "min_rpm": pick("min_rpm", rule["min_rpm"]), "min_fold_over_control": pick("ntc_fold", rule["ntc_fold"])}
        pat_def = {"min_reads": rule["min_reads"], "min_rpm": rule["min_rpm"], "min_fold_over_control": rule["ntc_fold"]}
        record = {"lasv_audit": aud, "other_organisms": pat, "control_ids": sorted(self.ntc_ids)}
        digest = hashlib.sha256(json.dumps(record, sort_keys=True).encode()).hexdigest()
        full = {k: v for k, v in sorted(p.items()) if "salt" not in k.lower()}
        return {"audit": aud, "pathogen": pat, "audit_default": aud, "defaults_equal": aud == aud_def and pat == pat_def, "record": record, "hash": digest,
                "settings_hash": hashlib.sha256(json.dumps(full, sort_keys=True, default=str).encode()).hexdigest()}

    def run_time(self) -> str:
        for rel in ("14_negatives_audit/negatives_audit.tsv", "03_taxonomy/pathogen_calls.tsv"):
            f = self.R.path(rel)
            if f.is_file():
                return dt.datetime.fromtimestamp(f.stat().st_mtime).strftime("%Y-%m-%d %H:%M")
        return ""

    # ---- LASV recovery
    @property
    def lasv(self) -> dict:
        """sample_id -> dict(call, reads, rpm, ...) for every negative with an audit verdict."""
        if self._lasv is None:
            out = {}
            for sid in self.neg_ids:
                a = self.audit.get(sid)
                if a is None:
                    continue
                m = self.ms.get(sid, {})
                tot, mp = num(m.get("total_reads")), num(m.get("mapped_reads"))
                out[sid] = {"call": a.get("call", ""), "reads": mp, "total": tot, "rpm": (mp / tot * 1e6) if tot and mp is not None else None,
                            "b1": num(a.get("breadth_1X")), "b10": num(a.get("breadth_10X")), "fold": a.get("fold_over_ntc", ""), "notes": a.get("notes", "")}
            self._lasv = out
        return self._lasv

    def lasv_candidates(self) -> list:
        return sorted(sid for sid, v in self.lasv.items() if v["call"] in CALLS_LASV)

    @property
    def assay_class(self) -> dict:
        """sample_id -> 'divergent' | 'clean' | 'undeterminable' | 'no_genome' for every sample with an assay result. 'divergent' = at least one scored oligo
        carries a mismatch; 'clean' only when every oligo of every assay was fully called with zero mismatches."""
        if self._cls is None:
            per = defaultdict(list)
            for r in self.assay_sum:
                per[str(r.get("genome", "")).split("|")[0]].append(r)
            out = {}
            for sid, rs in per.items():
                if any((num(r.get("mismatches")) or 0) > 0 for r in rs):
                    out[sid] = "divergent"
                elif all(r.get("risk") == "NONE" for r in rs):
                    out[sid] = "clean"
                else:
                    out[sid] = "undeterminable"
            self._cls = out
        return self._cls

    def cls_of(self, sid) -> str:
        return self.assay_class.get(sid, "no_genome")

    # ---- other organisms
    def detected(self) -> dict:
        """sample_id -> sorted list of taxa the pipeline called (candidates)."""
        d = defaultdict(set)
        for r in self.path_rows:
            if str(r.get("detected")) == "1":
                d[r["sample"]].add(r["taxon"])
        return {k: sorted(v) for k, v in d.items()}

    def organisms(self, sid) -> list:
        out = []
        if sid in self.lasv and self.lasv[sid]["call"] in CALLS_LASV:
            out.append("LASV")
        out += self.detected().get(sid, [])
        return out

    def unresolved(self) -> list:
        """Negatives with neither a LASV candidate nor an organism candidate (a signal at the contamination floor counts as unresolved)."""
        return sorted(sid for sid in self.neg_ids if not self.organisms(sid) and (sid in self.ms or sid in self.audit))

    def lineage_text(self, sid) -> str:
        r = self.by_id.get(sid, {})
        field, curated = self.R.lineage_field()
        v = str(r.get(field, "") or "").strip()
        if C.blank(v):
            return "not assigned"
        return v if curated else f"{v} (nearest-reference group, not a lineage)"


def _safe(fn, pid, title):
    def run(S):
        try:
            return fn(S)
        except Exception as e:                                                                   # noqa: BLE001 - degrade and say why
            return not_assessed(pid, title, f"this panel could not be computed from the files found ({type(e).__name__}: {str(e)[:120]})")
    return run


def _no_cohort(pid, title, cap=""):
    return not_assessed(pid, title, "the sample table has no sample with result NEGATIVE that was sequenced (check the metadata 'result' column and that the sample table exists)",
                        "sample information table (result column)", cap)


def _need_field(pid, title, field, cap=""):
    names = " / ".join(QC_FIELDS.get(field, [field])[:2])
    return not_assessed(pid, title, f"needs a '{names}' column in the sample-information table (none was found)", "metadata column: " + QC_FIELDS.get(field, [field])[0], cap)


def _ctl_note(S) -> str:
    if S.control:
        return f"Control-adjusted against {len(S.ntc_seen)} negative control(s)."
    if S.ntc_ids:
        return "Control ids are set but have no data in this run: UNCONTROLLED, cannot be called."
    return "No negative-template or extraction-blank control named (setting ntc_ids): UNCONTROLLED, cannot be called."


def _dist_by_outcome(S, pid, title, cap, fn, order=None):
    """Categories of one field, grouped by outcome, with small cells pooled."""
    by = defaultdict(Counter)
    for r in S.neg:
        c = fn(r)
        if c:
            by[_outcome(r.get("outcome"))][c] += 1
    if not by:
        return None
    rows, hid = C.compose(by, S.k, "Other outcome groups")
    if not rows:
        return insufficient(pid, title, len(S.neg), S.k, f"every outcome group has fewer than k={S.k} samples", cap)
    cats = [c for c in (order or []) if any(c in r["parts"] for r in rows)] + [c for c in sorted({c for r in rows for c in r["parts"]}) if c not in (order or [])]
    tab = table_of(["Outcome", "Samples"] + cats, [[r["group"], r["total"]] + [r["parts"].get(c, 0) for c in cats] for r in rows])
    return ok(pid, title, cap, type="nstack", rows=rows, cats=cats, hidden=hid, table=tab,
              note=f"Groups below {S.k} are pooled; categories below {S.k} inside a group are pooled as 'Other'. Descriptive only.")


# ================================================================= tab 1: cohort overview
def p_cohort(S):
    pid, title = "cohort_definition", "Who is in this analysis"
    if not S.rows:
        return not_assessed(pid, title, "no sample table was found (the pipeline step 'summary' must have run, with metadata)", "sample information table")
    pos = sum(1 for r in S.rows if str(r.get("result", "")).strip().upper() == "POSITIVE")
    other = len(S.rows) - len(S.neg) - pos
    meta = S.R.tsv("00_prepare/metadata.clean.tsv")
    meta_neg = sum(1 for r in meta if str(r.get("result", "")).strip().upper() == "NEGATIVE") if meta else None
    items = [["Definition used", "sample-table rows whose PCR result is NEGATIVE, as recorded in the sample-information table. Which assay targets were negative is not recorded per target here; the case definition (for example a suspected case negative on every assay used) comes from your protocol."],
             ["Sequenced samples in the table", len(S.rows)], ["In this analysis (result NEGATIVE)", len(S.neg)],
             ["Left out: PCR-positive", pos], ["Left out: result missing or something else", other]]
    if meta_neg is not None:
        items.append(["PCR-negative in the metadata but not matched to a sequenced sample", max(0, meta_neg - len(S.neg))])
    items.append(["Negative control", _ctl_note(S)])
    return ok(pid, title, "The cohort is defined from the data. Every number in this pack counts these samples only.", type="card", items=items,
              table=table_of(["Item", "Value"], items))


def p_age(S):
    pid, title = "coh_age", "Age by outcome"
    cap = "Descriptive only. Age bands of the cohort, split by outcome."
    if not S.neg:
        return _no_cohort(pid, title, cap)
    ages = [num(r.get("age")) for r in S.neg]
    if sum(a is not None for a in ages) == 0:
        return not_assessed(pid, title, "needs an age column in the sample-information table", "metadata column: age", cap)
    bands = AGE_BANDS_6 if len(S.neg) >= 60 else AGE_BANDS_3
    r = _dist_by_outcome(S, pid, title, cap, lambda row: (_band(num(row.get("age")), bands) or "Unknown") if num(row.get("age")) is not None else "Unknown", [b[2] for b in bands] + ["Unknown"])
    return r or _no_cohort(pid, title, cap)


def p_sex(S):
    pid, title = "coh_sex", "Sex by outcome"
    cap = "Descriptive only. Male and female counts within each outcome group."
    if not S.neg:
        return _no_cohort(pid, title, cap)
    if all(_sex(r.get("sex")) == "Unknown" for r in S.neg):
        return not_assessed(pid, title, "needs a sex column in the sample-information table", "metadata column: sex", cap)
    return _dist_by_outcome(S, pid, title, cap, lambda r: _sex(r.get("sex")), ["Female", "Male", "Unknown"])


def p_type(S):
    pid, title = "coh_type", "Sample type"
    cap = "Specimen types received. Whole blood and plasma suit metagenomics; dried blood spots recover less nucleic acid."
    if not S.neg:
        return _no_cohort(pid, title, cap)
    if all(C.blank(r.get("specimen_type")) for r in S.neg):
        return not_assessed(pid, title, "needs a specimen-type column in the sample-information table", "metadata column: specimen_type", cap)
    c = Counter(str(r.get("specimen_type") or "").strip().lower() or "unknown" for r in S.neg)
    kept, pooled, _ = pool_small(dict(c), S.k)
    rows = [{"label": s, "n": n} for s, n in sorted(kept.items(), key=lambda t: -t[1])] + ([{"label": "Below k (pooled)", "n": pooled}] if pooled else [])
    return ok(pid, title, cap, type="countbars", rows=rows, table=table_of(["Sample type", "Samples"], [[r["label"], r["n"]] for r in rows]),
              note=f"Types with fewer than {S.k} samples are pooled.")


def _times(S):
    out = {}
    for r in S.neg:
        a, b = _date(r.get("collection_date")), _date(r.get("sequencing_date"))
        if a and b and b >= a:
            out[r["sample_id"]] = (b - a).days
    return out


def p_time(S):
    pid, title = "coh_time", "Collection to processing time"
    cap = "Days between collection and sequencing. Long delays degrade RNA and lower the chance of detecting an organism."
    if not S.neg:
        return _no_cohort(pid, title, cap)
    t = _times(S)
    if not t:
        return not_assessed(pid, title, "needs both a collection date and a sequencing date for the samples", "metadata columns: collection_date, sequencing_date", cap)
    c = Counter(_band(d, TIME_BANDS) for d in t.values())
    rows = [{"label": lab, "n": c.get(lab, 0)} for _, _, lab in TIME_BANDS if c.get(lab, 0)]
    kept, pooled, hid = pool_small({r["label"]: r["n"] for r in rows}, S.k)
    shown = [{"label": r["label"], "n": r["n"]} for r in rows if r["label"] in kept] + ([{"label": "Below k (pooled)", "n": pooled}] if pooled else [])
    return ok(pid, title, cap, type="countbars", rows=shown, table=table_of(["Band", "Samples"], [[r["label"], r["n"]] for r in shown]),
              note=f"{len(t)} of {len(S.neg)} samples have both dates. Bands below {S.k} are pooled.")


def _summ(vals):
    v = sorted(x for x in vals if x is not None)
    if not v:
        return None
    def g(x):
        x = round(x, 3)
        return int(x) if x == int(x) else x
    return {"n": len(v), "median": g(stats.median(v)), "q1": g(stats.quantile(v, 0.25)), "q3": g(stats.quantile(v, 0.75))}


def p_quality(S):
    pid, title = "coh_quality", "Sample and library quality"
    cap = "The inputs to the re-prep decision. Fields the laboratory did not record are listed, not guessed."
    if not S.neg:
        return _no_cohort(pid, title, cap)
    rows, missing = [], []
    reads = [num(S.ms.get(sid, {}).get("total_reads")) for sid in S.neg_ids]
    tests = [("Reads after cleaning", reads, "reads (from the mapping statistics)")]
    for f, label in (("rin", "RIN"), ("residual_volume", "Residual volume (uL)"), ("library_complexity", "Library complexity")):
        if S.cols[f]:
            tests.append((label, [num(S.val(r, f)) for r in S.neg], S.cols[f]))
        else:
            missing.append(f"{label}: add a '{QC_FIELDS[f][0]}' column")
    days = list(_times(S).values())
    if days:
        tests.append(("Days collection to sequencing", days, "collection_date, sequencing_date"))
    else:
        missing.append("Days collection to sequencing: add collection_date and sequencing_date")
    for label, vals, src in tests:
        sm = _summ(vals)
        if sm and sm["n"] >= S.k:
            rows.append([label, sm["n"], sm["median"], f"{sm['q1']} to {sm['q3']}", src])
        elif sm:
            rows.append([label, f"<{S.k}", "hidden", "hidden", src])
    if not rows:
        return not_assessed(pid, title, "no quality field could be summarised", "", cap)
    return ok(pid, title, cap, type="table", table=table_of(["Field", "Samples with a value", "Median", "Middle half (IQR)", "Source"], rows), missing=missing)


# ================================================================= tab 2: LASV read recovery
def p_thresholds(S):
    pid, title = "rec_thresholds", "Detection thresholds and control status"
    cap = "The thresholds are the settings this run used. They are operational defaults, not validated limits."
    th = S.th
    items = [["LASV evidence: breadth at 10x at least", th["audit"]["min_breadth_10x"]], ["LASV evidence: breadth at 1x at least", th["audit"]["min_breadth_1x"]],
             ["LASV evidence: fold over the negative control at least", th["audit"]["min_fold_over_control"]],
             ["Other organisms: reads at least", th["pathogen"]["min_reads"]], ["Other organisms: reads per million at least", th["pathogen"]["min_rpm"]],
             ["Other organisms: fold over the negative control at least", th["pathogen"]["min_fold_over_control"]],
             ["Breadth for other organisms", "not measured: Kraken2 classifies reads and does not give coverage"],
             ["Same as the shipped defaults", "yes" if th["defaults_equal"] else "NO - changed from the defaults"],
             ["Negative control", _ctl_note(S)], ["Verdicts read from", S.audit_source or "no audit output found"]]
    return ok(pid, title, cap, type="card", items=items, table=table_of(["Item", "Value"], items), control=S.control,
              hash=th["hash"], settings_hash=th["settings_hash"], run_time=S.run_time(),
              note="'Pre-registered' means fixed before the data were looked at. A file cannot show that. The hash below covers exactly the thresholds and control ids above; "
                   "record it (and when it was fixed) in a protocol you can date, and compare it with this run's hash later.")


def p_reads(S):
    pid, title = "rec_reads", "LASV-mapping reads per sample"
    cap = "Each dot is a sample (anonymous label), placed by reads mapping to the LASV panel on a log scale; colour = the pipeline's verdict."
    if not S.neg:
        return _no_cohort(pid, title, cap)
    if not S.lasv:
        return not_assessed(pid, title, "needs the mapping statistics and the negatives audit (step 'negatives audit': sample table + mapping statistics)", "step: negatives audit", cap)
    pts = sorted(({"label": S.label(sid), "reads": v["reads"] or 0, "rpm": round(v["rpm"], 3) if v["rpm"] is not None else None, "call": v["call"],
                   "b1": v["b1"], "b10": v["b10"]} for sid, v in S.lasv.items()), key=lambda p: (-p["reads"], p["label"]))
    return ok(pid, title, cap, type="dotstrip", points=pts, calls={k: CALL_LABEL[k] for k in CALL_LABEL}, controlled=S.control,
              table=table_of(["Sample", "Reads", "RPM", "Breadth 1x", "Breadth 10x", "Verdict"], [[p["label"], p["reads"], p["rpm"], p["b1"], p["b10"], CALL_LABEL.get(p["call"], p["call"])] for p in pts]),
              note=_ctl_note(S))


def p_categories(S):
    pid, title = "rec_categories", "Recovery categories"
    cap = "The pipeline's verdict for every PCR-negative sample, from read evidence control-adjusted when a control exists."
    if not S.lasv:
        return not_assessed(pid, title, "needs the negatives audit output", "step: negatives audit", cap) if S.neg else _no_cohort(pid, title, cap)
    c = Counter(v["call"] for v in S.lasv.values())
    kept, pooled, hid = pool_small({CALL_LABEL.get(k, k): n for k, n in c.items()}, S.k)
    rows = [{"label": k, "n": n} for k, n in sorted(kept.items(), key=lambda t: -t[1])] + ([{"label": "Below k (pooled)", "n": pooled}] if pooled else [])
    return ok(pid, title, cap, type="countbars", rows=rows, table=table_of(["Category", "Samples"], [[r["label"], r["n"]] for r in rows]),
              note=_ctl_note(S) + f" Categories below {S.k} are pooled.")


def p_recovered(S):
    pid, title = "rec_detail", "Samples with LASV read evidence"
    cap = "Candidates for confirmatory testing. Sample-level fields are technical only."
    ids = S.lasv_candidates()
    if not S.lasv:
        return not_assessed(pid, title, "needs the negatives audit output", "step: negatives audit", cap)
    if not ids:
        return insufficient(pid, title, 0, 1, "no sample met the evidence rule", cap)
    rows = []
    for sid in ids:
        v = S.lasv[sid]
        rows.append([S.label(sid), CALL_LABEL[v["call"]], v["reads"], round(v["rpm"], 2) if v["rpm"] is not None else "", v["b1"], v["b10"], v["fold"],
                     {"divergent": "oligo mismatch", "clean": "oligo sites clean", "undeterminable": "oligo sites not fully called", "no_genome": "no genome to check"}[S.cls_of(sid)] if S.have_assays else "needs the assay table",
                     S.lineage_text(sid), v["notes"]])
    return ok(pid, title, cap, type="table", table=table_of(["Sample", "Verdict", "Reads", "RPM", "Breadth 1x", "Breadth 10x", "Fold over control", "Primer/probe sites", "Lineage or group", "Notes"], rows),
              note=_ctl_note(S))


# ================================================================= tab 3: assay drift
def _need_assays(pid, title, cap=""):
    return not_assessed(pid, title, "needs your own assay table (primers and probes you have verified), so GenoSuv can score them against the consensus genomes. GenoSuv bundles no oligo sequences",
                        "setting: assays (template: genosuv/data/assays_template.tsv)", cap)


def _p3(row, length):
    """Positions of one oligo's mismatches counted from its 3' end (1 = 3' terminal); the '*' mark is the pipeline's own 3'-terminal-5 flag."""
    out = []
    plus = row.get("strand", "+") != "-"
    for tok in str(row.get("positions", "")).split(","):
        tok = tok.strip()
        if not tok:
            continue
        pos = int(tok.rstrip("*"))
        p3 = (length - pos + 1) if (plus and length) else pos
        out.append({"p3": p3, "term": tok.endswith("*")})
    return out


def _oligo_len(S, row):
    a = S.assay_table.get((row.get("assay"), row.get("oligo")))
    return len(a["sequence"]) if a else 0


def p_breakdown(S):
    pid, title = "drift_breakdown", "Divergent or low titre?"
    cap = "Of the samples with LASV read evidence: clean primer and probe sites (a titre failure) versus at least one mismatch (a possible assay-drift failure)."
    if not S.have_assays:
        return _need_assays(pid, title, cap)
    ids = S.lasv_candidates()
    if not ids:
        return insufficient(pid, title, 0, 1, "no sample with LASV read evidence", cap)
    c = Counter(S.cls_of(s) for s in ids)
    lab = {"divergent": "Divergent (oligo mismatch)", "clean": "Low titre (oligo sites clean)", "undeterminable": "Undeterminable (sites not fully called)", "no_genome": "No genome to check"}
    kept, pooled, _ = pool_small({lab[k]: n for k, n in c.items()}, S.k)
    rows = [{"label": k, "n": n} for k, n in sorted(kept.items(), key=lambda t: -t[1])] + ([{"label": "Below k (pooled)", "n": pooled}] if pooled else [])
    return ok(pid, title, cap, type="countbars", rows=rows, table=table_of(["Group", "Samples"], [[r["label"], r["n"]] for r in rows]),
              note="Suggested remedies, to be confirmed in the laboratory: low titre - re-prepare and sequence deeper; divergent - review the assay design. 'Undeterminable' is expected when low coverage leaves N under an oligo.")


def _divergent(S):
    return [s for s in S.lasv_candidates() if S.cls_of(s) == "divergent"]


def _mm_rows(S, sid):
    return [r for r in S.assay_mm if str(r.get("genome", "")).split("|")[0] == sid and (num(r.get("mismatches")) or 0) > 0]


def p_map(S):
    pid, title = "drift_map", "Mismatch map: divergent samples"
    cap = "Mismatches across the deployed oligo set, by position from the oligo's 3' end (1 = 3' terminal). Red marks the 3' terminal five bases."
    if not S.have_assays:
        return _need_assays(pid, title, cap)
    ids = _divergent(S)
    if not ids:
        return insufficient(pid, title, 0, 1, "no sample with LASV read evidence carries an oligo mismatch", cap)
    oligos = sorted({(r["assay"], r["oligo"], r.get("role", ""), r.get("segment", "")) for s in ids for r in _mm_rows(S, s)})
    idx = {o[:2]: i for i, o in enumerate(oligos)}
    rows, trows = [], []
    for sid in sorted(ids, key=lambda s: S.label(s)):
        cells = {}
        for r in _mm_rows(S, sid):
            ps = _p3(r, _oligo_len(S, r))
            cells[str(idx[(r["assay"], r["oligo"])])] = ps
            trows.append([S.label(sid), r["assay"], r["oligo"], r.get("role", ""), r.get("segment", ""), int(num(r.get("mismatches")) or 0),
                          ", ".join(f"{p['p3']}{'*' if p['term'] else ''}" for p in ps), r.get("status", "")])
        rows.append({"label": S.label(sid), "cells": cells})
    note = "Positions are from the 3' end." if S.assay_table else "The assay table could not be read here, so positions are shown from the oligo's 5' end as the pipeline reported them."
    return ok(pid, title, cap, type="oligomap", oligos=[{"assay": a, "oligo": o, "role": r, "segment": s} for a, o, r, s in oligos], rows=rows,
              table=table_of(["Sample", "Assay", "Oligo", "Role", "Segment", "Mismatches", "Positions (3' end = 1; * = 3' terminal 5)", "Status"], trows), note=note)


def p_calls(S):
    pid, title = "drift_calls", "Divergent sample calls"
    cap = "Lineage (or nearest-reference group) with the mismatch count for each divergent sample. A drift signal is judged against the lineage the assay was designed on."
    if not S.have_assays:
        return _need_assays(pid, title, cap)
    ids = _divergent(S)
    if not ids:
        return insufficient(pid, title, 0, 1, "no sample with LASV read evidence carries an oligo mismatch", cap)
    rows = []
    for sid in sorted(ids, key=lambda s: S.label(s)):
        mm = _mm_rows(S, sid)
        three = sum(str(r.get("positions", "")).count("*") for r in mm)
        rows.append([S.label(sid), S.lineage_text(sid), sum(num(r.get("mismatches")) or 0 for r in mm), three, len(mm)])
    return ok(pid, title, cap, type="table", table=table_of(["Sample", "Lineage or group", "Mismatches (all oligos)", "At the 3' end", "Oligos affected"], rows))


def p_mmdetail(S):
    pid, title = "drift_detail", "Mismatch detail per sample"
    cap = "Position-by-position callout, counted from the 3' end of each oligo (1 = 3' terminal)."
    m = p_map(S)
    if m["status"] != "ok":
        return {**m, "id": pid, "title": title, "caption": cap}
    return ok(pid, title, cap, type="table", table=m["table"])


# ================================================================= tab 4: other organisms
def _need_taxonomy(pid, title, cap=""):
    return not_assessed(pid, title, "needs the other-organism screen: a Kraken2 database (setting kraken_db) and a target list (kraken_targets)", "settings: kraken_db, kraken_targets", cap)


def _cstat(S, r) -> str:
    """Plain call status of one (sample, taxon) row, in the pipeline's own terms."""
    det = str(r.get("detected")) == "1"
    th = S.th["pathogen"]
    if det:
        return "candidate (control-adjusted)" if S.control else "candidate (UNCONTROLLED: cannot be called)"
    rd, rpm, nm = num(r.get("reads")) or 0, num(r.get("rpm")) or 0, num(r.get("ntc_max_rpm")) or 0
    if rd < th["min_reads"]:
        return "below the read minimum"
    if rpm < th["min_rpm"]:
        return "below the RPM minimum"
    if nm and rpm < th["min_fold_over_control"] * nm:
        return "at the contamination floor"
    return "not called"


def p_freq(S):
    pid, title = "aet_freq", "Other organisms: how many samples"
    cap = "Samples meeting the detection rule, per organism, among the PCR-negative cohort. LASV read evidence is shown alongside."
    if not S.neg:
        return _no_cohort(pid, title, cap)
    if not S.have_taxonomy and not S.lasv:
        return _need_taxonomy(pid, title, cap)
    c = Counter()
    for taxa in S.detected().values():
        for t in taxa:
            c[t] += 1
    if S.lasv:
        c["LASV (read recovery)"] = len(S.lasv_candidates())
    if not c:
        return insufficient(pid, title, 0, 1, "no organism met the detection rule", cap, uncontrolled=not S.control)
    kept, pooled, _ = pool_small(dict(c), S.k)
    rows = [{"label": t, "n": n} for t, n in sorted(kept.items(), key=lambda x: -x[1])] + ([{"label": "Below k (pooled)", "n": pooled}] if pooled else [])
    return ok(pid, title, cap, type="countbars", rows=rows, uncontrolled=not S.control, table=table_of(["Organism", "Samples"], [[r["label"], r["n"]] for r in rows]),
              note=("These are CANDIDATES. " + _ctl_note(S) + f" Organisms below {S.k} samples are pooled."))


def p_scatter(S):
    pid, title = "aet_scatter", "Detection space: reads and reads per million"
    cap = "Every organism call in the screen: reads against reads per million. Points inside the shaded region meet the rule's minimums; the control rule is applied on top."
    if not S.have_taxonomy:
        return _need_taxonomy(pid, title, cap)
    rows = [r for r in S.path_rows if num(r.get("reads"))]
    if not rows:
        return insufficient(pid, title, 0, 1, "no organism read was found in the PCR-negative samples", cap)
    th = S.th["pathogen"]
    taxa = sorted({r["taxon"] for r in rows})
    pts = [{"label": S.label(r["sample"]), "taxon": r["taxon"], "reads": num(r.get("reads")), "rpm": num(r.get("rpm")), "breadth": num(r.get("breadth")),
            "detected": str(r.get("detected")) == "1", "ntc_rpm": num(r.get("ntc_max_rpm")) or 0} for r in rows]
    return ok(pid, title, cap, type="scatter_rule", points=pts, taxa=taxa, rule={"min_reads": th["min_reads"], "min_rpm": th["min_rpm"], "fold": th["min_fold_over_control"]},
              uncontrolled=not S.control, table=table_of(["Sample", "Organism", "Reads", "RPM", "Control max RPM", "Status"], [[p["label"], p["taxon"], p["reads"], p["rpm"], p["ntc_rpm"], _cstat(S, r)] for p, r in zip(pts, rows)]),
              note="Breadth of coverage is not available for this screen (Kraken2 classifies reads, it does not measure coverage). " + _ctl_note(S))


def p_amatrix(S):
    pid, title = "aet_matrix", "Sample by organism"
    cap = "Rows are samples (anonymous), columns are organisms. Dark = meets the rule, light = reads present but not called."
    if not S.have_taxonomy:
        return _need_taxonomy(pid, title, cap)
    rows = [r for r in S.path_rows if num(r.get("reads"))]
    det = S.detected()
    if not rows or not det:
        return insufficient(pid, title, len(det), 1, "no sample has an organism call", cap)
    taxa = sorted({t for ts in det.values() for t in ts})
    samples = sorted(det, key=lambda s: S.label(s))
    sub = {(r["sample"], r["taxon"]) for r in rows if str(r.get("detected")) != "1"}
    cells = [{"label": S.label(s), "v": [2 if t in det[s] else 1 if (s, t) in sub else 0 for t in taxa]} for s in samples]
    return ok(pid, title, cap, type="sampmatrix", cols=taxa, rows=cells, levels={"2": "meets the rule", "1": "reads present, not called"}, uncontrolled=not S.control,
              table=table_of(["Sample"] + taxa, [[c["label"]] + ["called" if v == 2 else "sub-threshold" if v == 1 else "" for v in c["v"]] for c in cells]), note=_ctl_note(S))


def p_adetail(S):
    pid, title = "aet_detail", "Organism call detail"
    cap = "Every organism read found in the cohort with its reads, reads per million, the control's reads per million, the control-adjusted value and the status."
    if not S.have_taxonomy:
        return _need_taxonomy(pid, title, cap)
    rows = [r for r in S.path_rows if num(r.get("reads"))]
    if not rows:
        return insufficient(pid, title, 0, 1, "no organism read was found in the PCR-negative samples", cap)
    out = []
    for r in sorted(rows, key=lambda r: (-int(str(r.get("detected")) == "1"), -(num(r.get("rpm")) or 0))):
        rpm, nm = num(r.get("rpm")) or 0, num(r.get("ntc_max_rpm")) or 0
        out.append([S.label(r["sample"]), r["taxon"], num(r.get("reads")), rpm, nm, round(max(0.0, rpm - nm), 3), _cstat(S, r)])
    return ok(pid, title, cap, type="table", table=table_of(["Sample", "Organism", "Reads", "RPM", "Control max RPM", "Control-adjusted RPM", "Status"], out), note=_ctl_note(S))


# ================================================================= tab 5: co-detections
def p_comatrix(S):
    pid, title = "cod_matrix", "Organisms found together"
    cap = "Pairs of organisms (including LASV read evidence) found in the same sample. Cell = samples carrying both; counts below k are hidden."
    if not S.neg:
        return _no_cohort(pid, title, cap)
    both = {s: S.organisms(s) for s in S.neg_ids}
    both = {s: v for s, v in both.items() if len(v) >= 2}
    if not both:
        return insufficient(pid, title, 0, 1, "no sample carries two organisms", cap)
    orgs = sorted({o for v in both.values() for o in v})
    cell = Counter()
    for v in both.values():
        for i, a in enumerate(v):
            for b in v[i + 1:]:
                cell[tuple(sorted((a, b)))] += 1
    grid = [[None if a == b else mask(cell.get(tuple(sorted((a, b))), 0), S.k) for b in orgs] for a in orgs]
    return ok(pid, title, cap, type="pairmatrix", orgs=orgs, grid=grid, uncontrolled=not S.control, table=table_of(["Organism"] + orgs, [[a] + [("" if v is None else v) for v in row] for a, row in zip(orgs, grid)]),
              note="A co-detection may be true co-infection, a contaminated reagent lot or carry-over from a high-load sample. " + _ctl_note(S))


def p_batch(S):
    pid, title = "cod_batch", "Contamination check against the control"
    cap = "For each organism: the control's highest reads per million against the highest sample value. Above the rule's fraction = contamination-suspect."
    if not S.neg:
        return _no_cohort(pid, title, cap)
    if not S.control:
        return not_assessed(pid, title, "needs a negative-template or extraction-blank control sequenced with the run and named in the settings (one per extraction batch is best)", "setting: ntc_ids", cap)
    if not S.have_taxonomy:
        return _need_taxonomy(pid, title, cap)
    frac = 1.0 / (S.th["pathogen"]["min_fold_over_control"] or 10.0)
    by = defaultdict(lambda: [0.0, 0.0])
    for r in S.path_all:
        t = r.get("taxon")
        by[t][0] = max(by[t][0], num(r.get("ntc_max_rpm")) or 0)
        if r.get("sample") in S.neg_ids:
            by[t][1] = max(by[t][1], num(r.get("rpm")) or 0)
    rows = [[t, round(v[0], 3), round(v[1], 3), round(v[0] / v[1], 3) if v[1] else "", "contamination-suspect" if v[1] and v[0] / v[1] > frac else "ok"] for t, v in sorted(by.items())]
    if not rows:
        return insufficient(pid, title, 0, 1, "no organism reads in the screen", cap)
    batch = "batch" if S.cols["batch"] else None
    note = (f"The flag fraction is 1 divided by the fold-over-control setting ({frac:.2f}). "
            + ("A batch column exists but the controls are not in the sample table, so contamination cannot be assigned to a batch." if batch else "No batch information in the sample table: contamination cannot be localised to a batch or plate."))
    return ok(pid, title, cap, type="table", table=table_of(["Organism", "Control max RPM", "Highest sample RPM", "Control / sample", "Status"], rows), flag_col=4, note=note)


def p_codetected(S):
    pid, title = "cod_samples", "Samples with more than one organism"
    cap = "Each sample with two or more organisms, with its batch (if recorded) and whether the organism is contamination-suspect."
    if not S.neg:
        return _no_cohort(pid, title, cap)
    both = {s: S.organisms(s) for s in S.neg_ids}
    both = {s: v for s, v in both.items() if len(v) >= 2}
    if not both:
        return insufficient(pid, title, 0, 1, "no sample carries two organisms", cap)
    sus = set()
    if S.control:
        frac = 1.0 / (S.th["pathogen"]["min_fold_over_control"] or 10.0)
        mx = defaultdict(float)
        for r in S.path_rows:
            mx[r["taxon"]] = max(mx[r["taxon"]], num(r.get("rpm")) or 0)
        for r in S.path_all:
            if mx.get(r["taxon"]) and (num(r.get("ntc_max_rpm")) or 0) / mx[r["taxon"]] > frac:
                sus.add(r["taxon"])
    rows = [[S.label(s), ", ".join(v), (S.val(S.by_id[s], "batch") or "no batch info") if S.cols["batch"] else "no batch info",
             ("contamination-suspect: " + ", ".join(t for t in v if t in sus)) if sus & set(v) else ("none flagged" if S.control else "uncontrolled")] for s, v in sorted(both.items(), key=lambda t: S.label(t[0]))]
    return ok(pid, title, cap, type="table", table=table_of(["Sample", "Organisms", "Batch", "Contamination status"], rows), note=_ctl_note(S))


# ================================================================= tab 6: unresolved
def _wilson_rows(S, strata: dict):
    """strata {label: (n, unresolved)} -> rows [label, n, unresolved, fraction, ci] with strata below k pooled."""
    kept, pooled, hid = pool_small({k: v[0] for k, v in strata.items()}, S.k)
    rows = []
    for lab in sorted(kept, key=lambda x: str(x)):
        n, u = strata[lab]
        rows.append({"label": lab, "n": n, "u": u, "frac": round(u / n, 3), "ci": wilson(u, n)})
    if pooled:
        n = sum(strata[h][0] for h in hid)
        u = sum(strata[h][1] for h in hid)
        rows.append({"label": "Other strata (pooled)", "n": n, "u": u, "frac": round(u / n, 3), "ci": wilson(u, n)})
    return rows


def _strat(S, pid, title, cap, fn, need_field=None):
    if not S.neg:
        return _no_cohort(pid, title, cap)
    unres = set(S.unresolved())
    if not (S.ms or S.audit):
        return not_assessed(pid, title, "needs the sequencing results (mapping statistics) for the negatives", "step: mapping", cap)
    strata = defaultdict(lambda: [0, 0])
    for sid in S.neg_ids:
        if sid not in S.ms and sid not in S.audit:
            continue
        lab = fn(S.by_id[sid], sid)
        if lab is None:
            continue
        strata[lab][0] += 1
        strata[lab][1] += int(sid in unres)
    if not strata:
        return _need_field(pid, title, need_field, cap) if need_field else not_assessed(pid, title, "the stratifying field is missing", "", cap)
    rows = _wilson_rows(S, {k: tuple(v) for k, v in strata.items()})
    if not rows:
        return insufficient(pid, title, sum(v[0] for v in strata.values()), S.k, f"every stratum has fewer than k={S.k} samples", cap)
    return ok(pid, title, cap, type="fraction", rows=rows, table=table_of(["Stratum", "Samples", "Unresolved", "Fraction", "95% interval (Wilson)"],
              [[r["label"], r["n"], r["u"], r["frac"], f"{r['ci'][0]} to {r['ci'][1]}" if r["ci"] else ""] for r in rows]),
              note=f"Unresolved = no LASV candidate and no other-organism candidate. Strata below {S.k} are pooled. Wilson intervals; no test is applied.")


def p_unr_type(S):
    return _strat(S, "unr_type", "Unresolved fraction by sample type", "Share of samples left without any call, by specimen type.",
                  lambda r, sid: (str(r.get("specimen_type") or "").strip().lower() or None), "specimen_type") if any(not C.blank(r.get("specimen_type")) for r in S.neg) else \
        not_assessed("unr_type", "Unresolved fraction by sample type", "needs a specimen-type column in the sample-information table", "metadata column: specimen_type")


def p_unr_rin(S):
    pid, title = "unr_rin", "Unresolved fraction by RIN"
    if not S.cols["rin"]:
        return _need_field(pid, title, "rin", "Share of samples left without any call, by RNA integrity band.")
    return _strat(S, pid, title, "Share of samples left without any call, by RNA integrity band (operational bands).",
                  lambda r, sid: _band(num(S.val(r, "rin")), RIN_BANDS) if num(S.val(r, "rin")) is not None else None, "rin")


def p_unr_time(S):
    pid, title = "unr_time", "Unresolved fraction by time to processing"
    t = _times(S)
    if not t:
        return not_assessed(pid, title, "needs both a collection date and a sequencing date", "metadata columns: collection_date, sequencing_date", "Share of samples left without any call, by days from collection to sequencing.")
    return _strat(S, pid, title, "Share of samples left without any call, by days from collection to sequencing.", lambda r, sid: _band(t[sid], TIME_BANDS) if sid in t else None)


def p_unr_lib(S):
    pid, title = "unr_lib", "Unresolved fraction by library complexity"
    if not S.cols["library_complexity"]:
        return _need_field(pid, title, "library_complexity", "Share of samples left without any call, by library complexity (thirds of the observed range).")
    vals = sorted(v for v in (num(S.val(r, "library_complexity")) for r in S.neg) if v is not None)
    if len(vals) < 3 * S.k:
        return insufficient(pid, title, len(vals), 3 * S.k, "too few values to form thirds of at least k samples", "Share of samples left without any call, by library complexity.")
    a, b = stats.quantile(vals, 1 / 3), stats.quantile(vals, 2 / 3)

    def lab(r, sid):
        v = num(S.val(r, "library_complexity"))
        return None if v is None else ("lowest third" if v <= a else "middle third" if v <= b else "highest third")
    return _strat(S, pid, title, "Share of samples left without any call, by library complexity (thirds of the observed range).", lab, "library_complexity")


def p_unr_table(S):
    pid, title = "unr_table", "Stratified unresolved fractions"
    cap = "All available strata in one table."
    parts = [p_unr_type(S), p_unr_rin(S), p_unr_time(S), p_unr_lib(S)]
    rows = []
    for p in parts:
        if p["status"] == "ok":
            name = p["title"].replace("Unresolved fraction by ", "")
            rows += [[name] + r for r in p["table"]["rows"]]
    if not rows:
        return not_assessed(pid, title, "none of the stratifying fields (specimen type, RIN, dates, library complexity) is available", "metadata columns", cap)
    return ok(pid, title, cap, type="table", table=table_of(["Stratified by", "Stratum", "Samples", "Unresolved", "Fraction", "95% interval (Wilson)"], rows))


# ================================================================= tab 7: outcome description (descriptive only)
def p_out_desc(S):
    pid, title = "out_description", "Description by outcome"
    cap = "Counts only. No test, no adjustment. Outcome 'Unknown' is its own group."
    if not S.neg:
        return _no_cohort(pid, title, cap)
    blocks = []
    for name, panel in (("Age band", p_age(S)), ("Sex", p_sex(S)), ("Sample type", None)):
        if panel is not None and panel["status"] == "ok":
            blocks.append({"name": name, "rows": panel["rows"], "cats": panel["cats"], "table": panel["table"]})
    st = _dist_by_outcome(S, pid, title, cap, lambda r: (str(r.get("specimen_type") or "").strip().lower() or None))
    if st and st["status"] == "ok":
        blocks.append({"name": "Sample type", "rows": st["rows"], "cats": st["cats"], "table": st["table"]})
    if not blocks:
        return insufficient(pid, title, len(S.neg), S.k, "every outcome group has fewer than k samples, or no demographic fields exist", cap)
    tab = table_of(["Variable", "Outcome", "Category", "Samples"], [[b["name"], r["group"], c, r["parts"].get(c, 0)] for b in blocks for r in b["rows"] for c in b["cats"]])
    return ok(pid, title, cap, type="describe", blocks=blocks, table=tab, note=f"Cells below {S.k} are pooled, so most cells are hidden in a small cohort. That is intended.")


def p_out_orgs(S):
    pid, title = "out_organisms", "Candidate organisms by outcome"
    cap = "Organisms with read evidence, by outcome. Candidates only; not a statement about cause."
    if not S.neg:
        return _no_cohort(pid, title, cap)
    by = defaultdict(Counter)
    for sid in S.neg_ids:
        for o in S.organisms(sid):
            by[o][_outcome(S.by_id[sid].get("outcome"))] += 1
    if not by:
        return insufficient(pid, title, 0, 1, "no organism has read evidence", cap)
    rows, hid = C.compose(by, S.k, "Other organisms")
    if not rows:
        return insufficient(pid, title, sum(sum(v.values()) for v in by.values()), S.k, f"every organism has fewer than k={S.k} samples", cap)
    cats = sorted({c for r in rows for c in r["parts"]})
    return ok(pid, title, cap, type="nstack", rows=rows, cats=cats, hidden=hid, uncontrolled=not S.control,
              table=table_of(["Organism", "Samples"] + cats, [[r["group"], r["total"]] + [r["parts"].get(c, 0) for c in cats] for r in rows]), note=_ctl_note(S))


def p_out_schematic(S):
    pid, title = "out_schematic", "Why outcomes among test-negatives can mislead (schematic)"
    cap = "A schematic, not data. It marks the steps at which patients are selected before an outcome is recorded."
    n_seq, n_known = len(S.neg), sum(1 for r in S.neg if _outcome(r.get("outcome")) != "Unknown")
    stages = [{"label": "Everyone with a febrile illness", "note": "not observed in this dataset"},
              {"label": "Seen at a facility that sends samples", "note": "selection 1: who can reach a referral site"},
              {"label": "Suspected case, tested by PCR", "note": "selection 2: who is thought to need a test"},
              {"label": "Result NEGATIVE", "note": "the cohort's entry condition"},
              {"label": "Sample sequenced", "note": f"selection 3: which negatives are kept and sequenced ({n_seq} here)"},
              {"label": "Outcome recorded", "note": f"selection 4: who is followed up ({n_known} of {n_seq} here have a known outcome)"}]
    return ok(pid, title, cap, type="schematic", stages=stages, schematic=True,
              note="Sicker patients tend to be referred, tested and recorded; milder ones may never reach the cohort. Deaths among test-negatives therefore describe who was selected as much as the illness.")


def p_out_table(S):
    pid, title = "out_table", "Outcome by what was found"
    cap = "Each outcome group split into mutually exclusive findings. Descriptive only."
    if not S.neg:
        return _no_cohort(pid, title, cap)
    by = defaultdict(Counter)
    unr = set(S.unresolved())
    for sid in S.neg_ids:
        orgs = S.organisms(sid)
        lasv = "LASV" in orgs
        oth = any(o != "LASV" for o in orgs)
        cat = "LASV and other organism" if lasv and oth else "LASV read evidence" if lasv else "Other organism only" if oth else "Unresolved" if sid in unr else "No sequencing result"
        by[_outcome(S.by_id[sid].get("outcome"))][cat] += 1
    rows, hid = C.compose(by, S.k, "Other outcome groups")
    if not rows:
        return insufficient(pid, title, len(S.neg), S.k, f"every outcome group has fewer than k={S.k} samples", cap)
    cats = sorted({c for r in rows for c in r["parts"]})
    return ok(pid, title, cap, type="nstack", rows=rows, cats=cats, hidden=hid, uncontrolled=not S.control,
              table=table_of(["Outcome", "Samples"] + cats, [[r["group"], r["total"]] + [r["parts"].get(c, 0) for c in cats] for r in rows]),
              note=f"Cells below {S.k} are pooled. " + _ctl_note(S))


# ================================================================= tab 8: re-prep triage
def _reprep_cfg(S) -> dict:
    cfg = dict(DEFAULT_REPREP)
    for k in cfg:
        v = S.R.params.get(k, S.opts.get(k))
        if v not in (None, ""):
            cfg[k] = v if k == "reprep_sample_types" else (num(v) if num(v) is not None else cfg[k])
    return cfg


def _criteria(S, sid, cfg, times) -> dict:
    r = S.by_id[sid]
    out = {}
    v = num(S.val(r, "rin")) if S.cols["rin"] else None
    out["RIN"] = "undeterminable" if v is None else ("met" if v >= cfg["reprep_min_rin"] else "missed")
    d = times.get(sid)
    out["Time to processing"] = "undeterminable" if d is None else ("met" if d <= cfg["reprep_max_days"] else "missed")
    v = num(S.val(r, "residual_volume")) if S.cols["residual_volume"] else None
    out["Residual volume"] = "undeterminable" if v is None else ("met" if v >= cfg["reprep_min_volume_ul"] else "missed")
    v = num(S.val(r, "library_complexity")) if S.cols["library_complexity"] else None
    if v is not None and v > 1:
        v = v / 100.0
    out["Library complexity"] = "undeterminable" if v is None else ("met" if v >= cfg["reprep_min_complexity"] else "missed")
    t = str(r.get("specimen_type") or "").strip().lower()
    good = [x.strip().lower() for x in str(cfg["reprep_sample_types"]).split(",") if x.strip()]
    out["Sample type"] = "undeterminable" if not t else ("met" if any(g in t for g in good) else "missed")
    return out


def _tier(c: dict) -> str:
    missed = [k for k, v in c.items() if v == "missed"]
    met = sum(1 for v in c.values() if v == "met")
    if "Sample type" in missed or "Residual volume" in missed or len(missed) >= 2:
        return "Not suitable"
    if not missed and met >= 3:
        return "Priority"
    return "Possible"


def _next_step(c: dict) -> str:
    miss = [k for k, v in c.items() if v == "missed"]
    if "Sample type" in miss:
        return "Ask whether a more suitable specimen (whole blood, plasma or serum) can still be obtained; otherwise a targeted assay for the leading differential diagnoses."
    if "Residual volume" in miss:
        return "No material left for a new preparation: request a new sample if the patient is still reachable, or use a different assay on stored extract."
    if "RIN" in miss or "Time to processing" in miss:
        return "RNA is probably degraded: unbiased re-preparation is unlikely to help. Consider targeted PCR for other pathogens and clinical review of alternative diagnoses."
    return "Review clinically with the treating team and consider targeted testing for alternative diagnoses."


def _triage(S):
    cfg = _reprep_cfg(S)
    times = _times(S)
    rows = {}
    for sid in S.unresolved():
        c = _criteria(S, sid, cfg, times)
        rows[sid] = {"criteria": c, "tier": _tier(c), "met": sum(v == "met" for v in c.values()), "missed": sum(v == "missed" for v in c.values()),
                     "und": sum(v == "undeterminable" for v in c.values()), "reads": num(S.ms.get(sid, {}).get("total_reads"))}
    return cfg, rows


RULE_TEXT = ("Tier rule (operational, not validated): 'Not suitable' if the sample type or the residual volume criterion is missed, or two or more criteria are missed; "
             "'Priority' if no criterion is missed and at least three are met; otherwise 'Possible'. A criterion whose field is missing is 'undeterminable' and never counts as met.")


def p_rp_scatter(S):
    pid, title = "rp_scatter", "Re-prep suitability"
    cap = "Unresolved samples by how many criteria they meet and their sequencing depth. Colour = tier."
    if not S.neg:
        return _no_cohort(pid, title, cap)
    cfg, rows = _triage(S)
    if not rows:
        return insufficient(pid, title, 0, 1, "no unresolved sample", cap)
    pts = [{"label": S.label(s), "met": v["met"], "missed": v["missed"], "und": v["und"], "reads": v["reads"], "tier": v["tier"]} for s, v in sorted(rows.items(), key=lambda t: S.label(t[0]))]
    return ok(pid, title, cap, type="scatter_tier", points=pts, table=table_of(["Sample", "Criteria met", "Missed", "Undeterminable", "Reads", "Tier"], [[p["label"], p["met"], p["missed"], p["und"], p["reads"], p["tier"]] for p in pts]), note=RULE_TEXT)


def p_rp_tiers(S):
    pid, title = "rp_tiers", "Re-prep tiers"
    cap = "How many unresolved samples fall in each tier. The laboratory makes the decision."
    if not S.neg:
        return _no_cohort(pid, title, cap)
    cfg, rows = _triage(S)
    if not rows:
        return insufficient(pid, title, 0, 1, "no unresolved sample", cap)
    c = Counter(v["tier"] for v in rows.values())
    kept, pooled, _ = pool_small(dict(c), S.k)
    out = [{"label": k, "n": n} for k, n in sorted(kept.items(), key=lambda t: ("Priority", "Possible", "Not suitable").index(t[0]))] + ([{"label": "Below k (pooled)", "n": pooled}] if pooled else [])
    crit = [["Minimum RIN", cfg["reprep_min_rin"]], ["Longest time to processing (days)", cfg["reprep_max_days"]], ["Minimum residual volume (uL)", cfg["reprep_min_volume_ul"]],
            ["Minimum library complexity (0-1)", cfg["reprep_min_complexity"]], ["Suitable sample types", cfg["reprep_sample_types"]]]
    return ok(pid, title, cap, type="countbars", rows=out, criteria=crit, table=table_of(["Tier", "Samples"], [[r["label"], r["n"]] for r in out]),
              note=RULE_TEXT + f" Tiers below {S.k} are pooled. These are operational defaults, not validated.")


def p_rp_candidates(S):
    pid, title = "rp_candidates", "Re-prep candidate table"
    cap = "Every unresolved sample with each criterion shown as met, missed or undeterminable."
    if not S.neg:
        return _no_cohort(pid, title, cap)
    cfg, rows = _triage(S)
    if not rows:
        return insufficient(pid, title, 0, 1, "no unresolved sample", cap)
    order = {"Priority": 0, "Possible": 1, "Not suitable": 2}
    names = ["Sample type", "RIN", "Time to processing", "Residual volume", "Library complexity"]
    out = [[S.label(s), v["tier"]] + [v["criteria"][n] for n in names] for s, v in sorted(rows.items(), key=lambda t: (order[t[1]["tier"]], S.label(t[0])))]
    return ok(pid, title, cap, type="criteria_table", columns=["Sample", "Tier"] + names, table=table_of(["Sample", "Tier"] + names, out), note=RULE_TEXT)


def p_rp_alt(S):
    pid, title = "rp_alternatives", "Not suitable: alternative next steps"
    cap = "For each sample that is not suitable for unbiased re-preparation, a suggested next step. Suggestions, not instructions."
    if not S.neg:
        return _no_cohort(pid, title, cap)
    cfg, rows = _triage(S)
    ns = {s: v for s, v in rows.items() if v["tier"] == "Not suitable"}
    if not ns:
        return insufficient(pid, title, 0, 1, "no sample is classed as not suitable", cap)
    out = [[S.label(s), ", ".join(k for k, x in v["criteria"].items() if x == "missed"), _next_step(v["criteria"])] for s, v in sorted(ns.items(), key=lambda t: S.label(t[0]))]
    return ok(pid, title, cap, type="table", table=table_of(["Sample", "Criteria missed", "Suggested next step"], out))


# ================================================================= assembly
def _kpis(S):
    k = S.k
    cands = S.lasv_candidates()
    div = _divergent(S) if S.have_assays else []
    det = S.detected()
    unr = S.unresolved()
    _, tri = _triage(S) if S.neg else (None, {})
    prio = [s for s, v in tri.items() if v["tier"] == "Priority"]
    unc = "" if S.control else "uncontrolled"
    return {"n": len(S.neg), "lasv": len(cands), "div": len(div), "oth": len(det), "unr": len(unr), "prio": len(prio),
            "kpis": [kpi("PCR-negative samples", len(S.neg)), kpi("LASV read evidence", mask(len(cands), k), "candidates", unc), kpi("Divergent (oligo mismatch)", mask(len(div), k) if S.have_assays else "needs assay table", "candidates"),
                     kpi("Other-organism candidates", mask(len(det), k) if S.have_taxonomy else "needs screen", "samples", unc), kpi("Unresolved", mask(len(unr), k), "no call"),
                     kpi("Re-prep priority", mask(len(prio), k), "tier Priority")]}


_STANDALONE_LASV = re.compile(r"(?<![A-Za-z_])LASV(?![A-Za-z_])")


def _relabel(node, name: str):
    """The panel texts were written for Lassa virus. For another pathogen, show its short name where the text says LASV. The audit's call codes
    (LIKELY_MISSED_LASV and so on) are file values the page matches on, so a word that touches a letter or an underscore is left alone."""
    if isinstance(node, str):
        return _STANDALONE_LASV.sub(name, node)
    if isinstance(node, list):
        return [_relabel(x, name) for x in node]
    if isinstance(node, dict):
        return {k: _relabel(v, name) for k, v in node.items()}
    return node


def build(R, **opts) -> dict:
    pack = _build(R, **opts)
    prof = getattr(R, "profile", None)
    name = str((prof.get("short") if prof is not None and hasattr(prof, "get") else "") or "").strip()
    return _relabel(pack, name) if name and name != "LASV" else pack


def _build(R, **opts) -> dict:
    S = _S(R, **opts)
    funcs = [("cohort_definition", p_cohort), ("coh_age", p_age), ("coh_sex", p_sex), ("coh_type", p_type), ("coh_time", p_time), ("coh_quality", p_quality),
             ("rec_thresholds", p_thresholds), ("rec_reads", p_reads), ("rec_categories", p_categories), ("rec_detail", p_recovered),
             ("drift_map", p_map), ("drift_breakdown", p_breakdown), ("drift_calls", p_calls), ("drift_detail", p_mmdetail),
             ("aet_freq", p_freq), ("aet_scatter", p_scatter), ("aet_matrix", p_amatrix), ("aet_detail", p_adetail),
             ("cod_matrix", p_comatrix), ("cod_batch", p_batch), ("cod_samples", p_codetected),
             ("unr_type", p_unr_type), ("unr_rin", p_unr_rin), ("unr_time", p_unr_time), ("unr_lib", p_unr_lib), ("unr_table", p_unr_table),
             ("out_description", p_out_desc), ("out_organisms", p_out_orgs), ("out_schematic", p_out_schematic), ("out_table", p_out_table),
             ("rp_scatter", p_rp_scatter), ("rp_tiers", p_rp_tiers), ("rp_candidates", p_rp_candidates), ("rp_alternatives", p_rp_alt)]
    panels = {pid: _safe(fn, pid, pid.replace("_", " ").capitalize())(S) for pid, fn in funcs}
    K = _kpis(S)
    kp = K["kpis"]
    tabs = [
        {"id": "cohort", "title": "1 · Cohort overview", "kpis": kp[:1], "panels": ["cohort_definition", "coh_age", "coh_sex", "coh_type", "coh_time", "coh_quality"]},
        {"id": "recovery", "title": "2 · LASV read recovery", "kpis": [kp[1]], "panels": ["rec_thresholds", "rec_reads", "rec_categories", "rec_detail"]},
        {"id": "drift", "title": "3 · Assay drift", "kpis": [kp[2]], "panels": ["drift_breakdown", "drift_map", "drift_calls", "drift_detail"]},
        {"id": "aetiology", "title": "4 · Alternative aetiologies", "kpis": [kp[3]], "panels": ["aet_freq", "aet_scatter", "aet_matrix", "aet_detail"]},
        {"id": "codetection", "title": "5 · Co-detections", "kpis": [], "panels": ["cod_matrix", "cod_batch", "cod_samples"]},
        {"id": "unresolved", "title": "6 · Unresolved fraction", "kpis": [kp[4]], "panels": ["unr_type", "unr_rin", "unr_time", "unr_lib", "unr_table"]},
        {"id": "outcome", "title": "7 · Outcome description", "kpis": [], "panels": ["out_description", "out_organisms", "out_schematic", "out_table"]},
        {"id": "reprep", "title": "8 · Re-prep triage", "kpis": [kp[5]], "panels": ["rp_scatter", "rp_tiers", "rp_candidates", "rp_alternatives"]},
    ]
    pack = C.pack_payload("negatives", TITLE, tabs, panels, [{"title": a, "text": b} for a, b in RULES])
    pack["strip"] = [{"l": k["l"] + (" · uncontrolled" if k.get("flag") == "uncontrolled" else ""), "v": k["v"]} for k in kp]
    pack["kpis"] = {"n": K["n"], "all": kp}
    pack["control"] = S.control
    pack["exploratory"] = EXPLORATORY
    return pack


# the framework finds this module through dashboard.OPTIONAL_PACK_MODULES and registers the pack
PACK = {"kind": "negatives", "build": build, "js": "pack_negatives.js"}
