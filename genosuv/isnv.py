"""Intrahost single-nucleotide variants (iSNVs) from a multi-sample-capable VCF with AD/ADF/ADR.

Expected producer: bcftools mpileup -a FORMAT/AD,FORMAT/ADF,FORMAT/ADR -Q 20 -d 10000 | bcftools call -mv -A --ploidy 1
Filters (all explicit, all reported): depth, minor allele frequency, alt read count, strand bias.
Caveats: capture/amplicon data bias frequencies; amplicon data needs primer clipping first; ribavirin-exposed
samples have mutagenic pressure (flagged, not excluded); thresholds below ~100x and ~3% are mostly noise."""
from __future__ import annotations

import gzip
import math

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
