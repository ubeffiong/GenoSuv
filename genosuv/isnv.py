"""Intrahost single-nucleotide variants (iSNVs) from a multi-sample-capable VCF with AD/ADF/ADR.

Expected producer: bcftools mpileup -a FORMAT/AD,FORMAT/ADF,FORMAT/ADR -Q 20 -d 10000 | bcftools call -mv -A --ploidy 1
Filters (all explicit, all reported): depth, minor allele frequency, alt read count, strand bias.
Caveats: capture/amplicon data bias frequencies; amplicon data needs primer clipping first; ribavirin-exposed
samples have mutagenic pressure (flagged, not excluded); thresholds below ~100x and ~3% are mostly noise."""
from __future__ import annotations

import gzip
import math
from pathlib import Path

from . import stats


def _open(p):
    return gzip.open(p, "rt") if str(p).endswith(".gz") else open(p)


def _ints(s):
    out = []
    for x in (s or "").split(","):
        try:
            out.append(int(x))
        except ValueError:
            out.append(0)
    return out


def load_primer_bed(path) -> list:
    """BED (chrom, start0, end0) of amplicon primer sites; iSNVs inside them are artefacts of primer sequence."""
    out = []
    with open(path) as fh:
        for line in fh:
            p = line.split()
            if len(p) >= 3 and not line.startswith(("#", "track", "browser")):
                out.append((p[0], int(p[1]), int(p[2])))
    return out


# Columns of isnv_calls.tsv (the ones every row carries; later steps add replicate_support and similar).
CALL_COLUMNS = ("sample", "chrom", "pos", "ref", "alt", "depth", "alt_reads", "alt_freq", "status", "reason", "caller")


def call_vcf(path, sample: str, min_depth=100, min_af=0.03, min_alt=5, sb_p=0.001, major_af=0.5,
             primer_sites: list | None = None, sample_column: str | None = None) -> list:
    """Per-alt iSNV rows from one VCF.

    `sample_column`: which VCF sample column to read (default: the one whose name matches
    `sample`, else the first). Reading column 1 unconditionally silently analysed the wrong
    sample for any multi-sample VCF.

    Note on recall: `bcftools call -mv` is a consensus caller and rarely emits alleles in the
    3-10% range, so the sensitivity of this table at low frequencies is unvalidated. The
    caller used is recorded in every row so a low iSNV count is not mistaken for low
    intrahost diversity."""
    rows = []
    primer_sites = primer_sites or []
    col = None
    with _open(path) as fh:
        for line in fh:
            if line.startswith("##"):
                continue
            if line.startswith("#CHROM"):
                names = line.rstrip("\n").split("\t")[9:]
                want = sample_column or sample
                col = names.index(want) if want in names else 0
                if len(names) > 1 and want not in names:
                    rows.append({"sample": sample, "chrom": "", "pos": 0, "ref": "", "alt": "", "depth": 0,
                                 "alt_reads": 0, "alt_freq": "", "status": "NOTE", "caller": "bcftools",
                                 "reason": f"VCF has {len(names)} sample columns and none is named "
                                           f"'{want}'; the first ({names[0]}) was used"})
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 10:
                continue
            chrom, pos, ref, alts = p[0], int(p[1]), p[3], p[4].split(",")
            fmt = p[8].split(":")
            val = dict(zip(fmt, p[9 + (col or 0)].split(":")))
            ad, adf, adr = _ints(val.get("AD")), _ints(val.get("ADF")), _ints(val.get("ADR"))
            if not ad:
                continue
            depth = sum(ad)
            for k, alt in enumerate(alts, 1):
                if k >= len(ad) or alt in (".", "<*>", "<NON_REF>"):
                    continue
                af = ad[k] / depth if depth else 0.0
                status, reason = "PASS", ""
                if any(c == chrom and a < pos <= b for c, a, b in primer_sites):
                    status, reason = "FILTERED", "primer_site"
                elif depth < min_depth:
                    status, reason = "FILTERED", "low_depth"
                elif ad[k] < min_alt:
                    status, reason = "FILTERED", "low_alt_reads"
                elif af < min_af:
                    status, reason = "FILTERED", "low_frequency"
                elif af >= major_af:
                    status, reason = "FILTERED", "major_allele(consensus-level)"
                else:
                    if adf and adr and len(adf) > k and len(adr) > k:
                        fe = stats.fisher_exact(adf[0], adr[0], adf[k], adr[k])
                        if fe["p"] < sb_p:
                            status, reason = "FILTERED", "strand_bias"
                rows.append({"sample": sample, "chrom": chrom, "pos": pos, "ref": ref, "alt": alt, "depth": depth,
                             "alt_reads": ad[k], "alt_freq": round(af, 4), "status": status, "reason": reason,
                             "caller": "bcftools call -mv -A"})
            # Reference-supporting minor alleles: where the consensus differs from the
            # reference, reads still carrying the reference base are iSNVs too, and were
            # previously invisible because only ALT alleles were reported.
            if ad and len(ad) > 1 and sum(ad):
                af_ref = ad[0] / sum(ad)
                if min_af <= af_ref < major_af and ad[0] >= min_alt and sum(ad) >= min_depth:
                    rows.append({"sample": sample, "chrom": chrom, "pos": pos, "ref": ref, "alt": ref,
                                 "depth": sum(ad), "alt_reads": ad[0], "alt_freq": round(af_ref, 4),
                                 "status": "PASS", "reason": "reference_supporting_minor_allele",
                                 "caller": "bcftools call -mv -A"})
    return rows


# ---------------------------------------------------------------- technical replicates
def read_replicates(path) -> dict:
    """{sample: group} from a TSV/CSV with a `sample` column and a `group` column (samples that share a group are repeat libraries of ONE specimen).

    Raises ValueError for a file that does not have both columns, so a typo cannot silently switch the check off."""
    import csv
    text = Path(path).read_text(encoding="utf-8-sig")
    delim = "\t" if "\t" in text.splitlines()[0] else ","
    rd = csv.DictReader(text.splitlines(), delimiter=delim)
    heads = {(h or "").strip().lower(): h for h in (rd.fieldnames or [])}
    if "sample" not in heads or "group" not in heads:
        raise ValueError(f"{path}: the replicate table needs the columns 'sample' and 'group' (found: {', '.join(rd.fieldnames or []) or 'none'})")
    out = {}
    for r in rd:
        s, g = (r.get(heads["sample"]) or "").strip(), (r.get(heads["group"]) or "").strip()
        if s and g:
            out[s] = g
    return out


def apply_replicates(rows_by_sample: dict, groups: dict, min_replicates: int = 2, tolerance: float = 0.10) -> list:
    """Require a minor allele to be seen again in a repeat library of the same specimen.

    A specimen sequenced more than once gives the cheapest filter against read error and library artefacts: a real minority variant should be
    called in the repeat too, at a similar frequency; an artefact usually is not. For every group of two or more samples that have rows here:
    a PASS call is kept when it is also a PASS call (same chrom, position, allele) in at least `min_replicates` - 1 OTHER members of the group
    with frequencies within `tolerance` (absolute) of it. Otherwise it becomes FILTERED with reason `not_replicated`. Every row of a grouped
    sample gets `replicate_support` = "<libraries that confirm it>/<libraries in the group>" (counting itself); other samples are left alone.

    Returns one summary row per group. A group of one is not a replicate group: nothing is filtered and the summary says so. This lowers
    sensitivity by design: an allele below the depth threshold in the repeat library cannot confirm it, and is not counted as contradicting it."""
    by_group: dict = {}
    for s in rows_by_sample:
        g = groups.get(s)
        if g:
            by_group.setdefault(g, []).append(s)
    summary = []
    for g, members in sorted(by_group.items()):
        if len(members) < 2:
            summary.append({"group": g, "samples": ",".join(members), "libraries": 1, "pass_calls": sum(1 for r in rows_by_sample[members[0]] if r["status"] == "PASS"),
                            "confirmed": "", "not_replicated": "", "note": "only one library in this group: not a replicate group, nothing was filtered"})
            continue
        key = lambda r: (r.get("chrom"), r.get("pos"), r.get("alt"))
        passing = {s: {key(r): float(r.get("alt_freq") or 0) for r in rows_by_sample[s] if r["status"] == "PASS"} for s in members}
        conf = dropped = 0
        for s in members:
            for r in rows_by_sample[s]:
                if r["status"] == "NOTE":
                    continue
                n_ok = 1 if r["status"] == "PASS" else 0
                for o in members:
                    if o != s and r["status"] == "PASS":
                        f = passing[o].get(key(r))
                        if f is not None and abs(f - float(r.get("alt_freq") or 0)) <= tolerance:
                            n_ok += 1
                r["replicate_support"] = f"{n_ok}/{len(members)}" if r["status"] == "PASS" else ""
                if r["status"] == "PASS":
                    if n_ok >= max(2, min_replicates):
                        conf += 1
                    else:
                        r["status"], r["reason"] = "FILTERED", "not_replicated"
                        dropped += 1
        summary.append({"group": g, "samples": ",".join(members), "libraries": len(members), "pass_calls": conf + dropped, "confirmed": conf, "not_replicated": dropped,
                        "note": f"a call must be PASS in {max(2, min_replicates)} libraries within {tolerance:.0%} (absolute) frequency"})
    return summary


def summarize(rows_by_sample: dict, table: list | None = None, genome_len: dict | None = None) -> list:
    """Per-sample iSNV burden and Shannon entropy of retained minor alleles; ribavirin flag from metadata."""
    meta = {r["sample_id"]: r for r in (table or []) if r.get("sample_id")}
    out = []
    for s, rows in rows_by_sample.items():
        keep = [r for r in rows if r["status"] == "PASS"]
        notes = [r["reason"] for r in rows if r["status"] == "NOTE"]
        freqs = [r["alt_freq"] for r in keep]
        ent = -sum(f * math.log(f) + (1 - f) * math.log(1 - f) for f in freqs if 0 < f < 1)
        m = meta.get(s, {})
        riba = (m.get("ribavirin") or "").strip().lower()
        out.append({"sample": s, "n_isnv": len(keep), "mean_minor_freq": round(sum(freqs) / len(freqs), 4) if freqs else "",
                    "minor_allele_entropy": round(ent, 4), "n_filtered": len(rows) - len(keep),
                    "outcome": m.get("outcome", ""), "ct_gpc": m.get("ct_gpc", ""),
                    "ribavirin_exposed": "yes" if riba in ("yes", "y", "true", "1") else ("no" if riba else "unknown"),
                    "caller_recall_caveat": "bcftools call -mv rarely emits 3-10% alleles: a low count here "
                                            "is not evidence of low intrahost diversity",
                    "note": "; ".join(notes + (["ribavirin exposure confounds iSNV interpretation"]
                                               if riba in ("yes", "y", "true", "1") else []))})
    return out

def compartment_tracking(rows_by_sample: dict, table: list, min_af: float = 0.03) -> tuple:
    """(compartment_rows, trajectory_rows) for survivors sampled more than once.

    Two questions the landscape calls out and this toolkit could not answer:
      * does the virus differ between compartments (blood, semen, CSF, ocular fluid)?
      * how does it change within one person over time?

    Both need the metadata to carry `specimen_type` and `timepoint` and to link repeat samples
    to one person (the lab_id's case key). Where those are absent the result says so rather
    than silently analysing one sample per person.
    """
    meta = {r["sample_id"]: r for r in table if r.get("sample_id")}
    by_case: dict = {}
    for sid, rows in rows_by_sample.items():
        m = meta.get(sid, {})
        case = (m.get("lab_id") or sid).rsplit("_", 1)[0]
        keep = [r for r in rows if r.get("status") == "PASS" and (r.get("alt_freq") or 0) >= min_af]
        by_case.setdefault(case, []).append({
            "sample": sid, "compartment": (m.get("specimen_type") or "").strip() or "unrecorded",
            "timepoint": m.get("timepoint", ""), "collection_date": m.get("collection_date", ""),
            "isnvs": {(r["chrom"], r["pos"], r["alt"]): r["alt_freq"] for r in keep}})
    comp_rows, traj = [], []
    for case, samples in sorted(by_case.items()):
        if len(samples) < 2:
            continue
        comps = {s["compartment"] for s in samples}
        tps = {str(s["timepoint"]) for s in samples if str(s["timepoint"]).strip()}
        kind = ("compartments" if len(comps) > 1 else
                "timepoints" if len(tps) > 1 else "repeat samples (neither compartment nor timepoint recorded)")
        for a in range(len(samples)):
            for b in range(a + 1, len(samples)):
                x, y = samples[a], samples[b]
                shared = set(x["isnvs"]) & set(y["isnvs"])
                only_x = set(x["isnvs"]) - set(y["isnvs"])
                only_y = set(y["isnvs"]) - set(x["isnvs"])
                comp_rows.append({
                    "case": case, "comparison": kind,
                    "sample_a": x["sample"], "compartment_a": x["compartment"], "timepoint_a": x["timepoint"],
                    "sample_b": y["sample"], "compartment_b": y["compartment"], "timepoint_b": y["timepoint"],
                    "shared_isnvs": len(shared), "only_in_a": len(only_x), "only_in_b": len(only_y),
                    "jaccard": round(len(shared) / len(set(x["isnvs"]) | set(y["isnvs"])), 3)
                               if (x["isnvs"] or y["isnvs"]) else "",
                    "note": ("compartment-specific variants are a hypothesis: confirm that both samples "
                             "had enough depth at the differing sites before interpreting them"
                             if kind == "compartments" else
                             "within-host change over time; ribavirin exposure is mutagenic and confounds it")})
        for s in samples:
            for (chrom, pos, alt), af in sorted(s["isnvs"].items()):
                traj.append({"case": case, "sample": s["sample"], "compartment": s["compartment"],
                             "timepoint": s["timepoint"], "collection_date": s["collection_date"],
                             "chrom": chrom, "pos": pos, "alt": alt, "alt_freq": af})
    return comp_rows, traj
