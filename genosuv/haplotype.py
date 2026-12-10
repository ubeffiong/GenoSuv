"""Read-backed LINKAGE of minority variants (gap G18, second half). Not a haplotype assembler.

What this does. Given the reads of one sample (SAM text, e.g. `samtools view -h` output) and the minority variants of that sample (the
`isnv_calls.tsv` table), it asks, for every pair of variant sites that the same read, or the same read pair, covers: do the two minority
alleles sit on the same reads (linked), never on the same reads (exclusive), or is there not enough spanning evidence to say (untestable)?

What it does NOT do. It does not assemble haplotypes, does not phase beyond the span of one fragment (a few hundred bases), does not
model sequencing error beyond a base-quality gate, and does not correct for PCR duplicates that were not marked or for amplicon
structure (reads from one amplicon are not independent). The p-values are descriptive: a Fisher exact test on counts of reads that are not
fully independent, uncorrected for the number of pairs. A "two haplotypes" pattern is a hypothesis; a mixed infection, a recombinant,
a PCR chimera, an index-hopping contaminant and a mapping artefact in a repeat region can all produce it.

SAM rules used (SAM v1 specification, section 1.4 and 1.6): POS is 1-based and is the first base of the first M/=/X block; M, = and X
consume query and reference; I and S consume query only; D and N consume reference only; H and P consume neither. SEQ and QUAL are
'*' when unavailable. FLAG bits 0x4 unmapped, 0x100 secondary, 0x200 QC fail, 0x400 duplicate, 0x800 supplementary: all skipped.
A site inside a soft clip is not covered. A site inside a deletion/skip is not counted, and neither is a site whose aligned base is
directly next to an insertion, deletion or skip (the alignment there is ambiguous), so an indel never turns into a fake allele.
When both mates of a pair cover a site they count once, and only if they agree; a disagreement drops that site for that fragment.
"""
from __future__ import annotations

import datetime as dt
import json
import math
import re
from bisect import bisect_left, bisect_right
from collections import Counter
from itertools import combinations
from pathlib import Path

from . import stats

# defaults are operational, not validated cut-offs (the simulation record says what was checked)
MIN_MAPQ = 20
MIN_BASEQ = 20
MIN_SPAN = 20          # fragments spanning both sites needed to test a pair
MIN_MINOR = 3          # fragments carrying each minor allele inside that span
ALPHA = 0.01           # Fisher exact threshold for a linked or exclusive call (uncorrected, descriptive)
EXCL_FRAC = 0.05       # exclusive: co-occurrence at most this share of the rarer allele's fragments (read error allowance)
MAX_SITES = 500
SKIP_FLAGS = 0x4 | 0x100 | 0x200 | 0x400 | 0x800
CALLS = ("linked", "exclusive", "unresolved", "untestable")
VALIDATION_KEY = "haplotype_linkage"
CAVEAT = ("Linkage of minority alleles on the same reads is a hypothesis, not a haplotype call. Not validated on real data; "
          "validated on simulation only.")

_CIGAR = re.compile(r"(\d+)([MIDNSHP=X])")


# ------------------------------------------------------------------------------------------------ sites
def load_sites(path, sample: str | None = None, include_reference_supporting: bool = True) -> list:
    """PASS minority alleles from an isnv_calls.tsv as site dicts {chrom, pos, ref, alt, freq, klass}.

    `sample`: which sample's rows to take. If omitted and the table holds more than one sample this raises ValueError (linking alleles
    from different samples is meaningless). klass is 'alt_allele' or 'reference_supporting' (the minor allele IS the reference base)."""
    import csv
    with open(path, newline="", encoding="utf-8-sig") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    samples = sorted({r.get("sample", "") for r in rows if r.get("status") == "PASS"})
    if sample is None and len(samples) > 1:
        raise ValueError(f"{path} holds PASS calls from {len(samples)} samples; pass --sample to say which one")
    out, seen = [], set()
    for r in rows:
        if r.get("status") != "PASS" or not r.get("chrom") or (sample is not None and r.get("sample") != sample):
            continue
        try:
            pos, freq = int(r["pos"]), float(r.get("alt_freq") or 0)
        except (KeyError, ValueError):
            continue
        ref, alt = (r.get("ref") or "").upper(), (r.get("alt") or "").upper()
        if len(ref) != 1 or len(alt) != 1 or alt not in "ACGT" or ref not in "ACGT":
            continue                                    # indels and symbolic alleles are not linked here
        if alt == ref and not include_reference_supporting:
            continue
        k = (r["chrom"], pos, alt)
        if k in seen:
            continue
        seen.add(k)
        out.append({"chrom": r["chrom"], "pos": pos, "ref": ref, "alt": alt, "freq": freq,
                    "klass": "reference_supporting" if alt == ref else "alt_allele"})
    out.sort(key=lambda s: (s["chrom"], s["pos"], s["alt"]))
    return out


def check_sites(sites: list, ref_seqs: dict | None) -> tuple:
    """(usable sites, dropped list). With a reference, a site whose recorded reference base differs from the FASTA is dropped
    ('ref_mismatch': the table and the reference are not the same coordinate system), as is a site off the end or on an unknown contig."""
    if ref_seqs is None:
        return list(sites), []
    good, bad = [], []
    for s in sites:
        seq = ref_seqs.get(s["chrom"])
        if seq is None:
            bad.append(dict(s, reason="chrom_not_in_reference"))
        elif not (1 <= s["pos"] <= len(seq)):
            bad.append(dict(s, reason="position_outside_reference"))
        elif seq[s["pos"] - 1].upper() != s["ref"]:
            bad.append(dict(s, reason="ref_mismatch"))
        else:
            good.append(s)
    return good, bad


# ------------------------------------------------------------------------------------------------ reads
def parse_cigar(c: str):
    """[(length, op)] or None when the string is not a valid CIGAR ('*' and malformed strings give None)."""
    if not c or c == "*":
        return None
    ops = _CIGAR.findall(c)
    if not ops or "".join(f"{n}{o}" for n, o in ops) != c:
        return None
    return [(int(n), o) for n, o in ops]


def read_sites(pos: int, cigar: list, seq: str, qual: str, site_pos: list, min_baseq: int = MIN_BASEQ) -> dict:
    """{site_pos: base or reason} for the sites that one alignment touches.

    `site_pos` is the sorted list of 1-based site positions on this read's contig. The value is an upper-case ACGT base, or one of
    'deleted' (inside D/N), 'indel_adjacent', 'low_baseq', 'non_acgt'. Sites not covered by an aligned block (outside the read, or in a
    soft clip) are absent. Positions are only ever read from M/=/X blocks, so soft clips cannot leak in."""
    out = {}
    ref, q = pos, 0
    n_ops = len(cigar)
    for i, (n, op) in enumerate(cigar):
        if op in "M=X":
            lo, hi = bisect_left(site_pos, ref), bisect_right(site_pos, ref + n - 1)
            for sp in site_pos[lo:hi]:
                off = sp - ref
                near_indel = ((off == 0 and i > 0 and cigar[i - 1][1] in "IDN") or
                              (off == n - 1 and i + 1 < n_ops and cigar[i + 1][1] in "IDN"))
                if near_indel:
                    out[sp] = "indel_adjacent"
                    continue
                b = seq[q + off].upper()
                if b not in "ACGT":
                    out[sp] = "non_acgt"
                elif qual == "*" or ord(qual[q + off]) - 33 < min_baseq:
                    out[sp] = "low_baseq"
                else:
                    out[sp] = b
            ref += n
            q += n
        elif op in "DN":
            lo, hi = bisect_left(site_pos, ref), bisect_right(site_pos, ref + n - 1)
            for sp in site_pos[lo:hi]:
                out[sp] = "deleted"
            ref += n
        elif op in "IS":
            q += n
    return out


def _state(site: dict, base: str):
    if base == site["alt"]:
        return "M"                                       # the minority allele
    if site["alt"] != site["ref"] and base != site["ref"]:
        return "T"                                       # a third base: neither of the two alleles of this site
    return "O"


def count_pairs(sam_lines, sites: list, min_mapq: int = MIN_MAPQ, min_baseq: int = MIN_BASEQ) -> tuple:
    """(pair_counts, tallies). pair_counts[(i, j)] = [n_MM, n_MO, n_OM, n_OO] for sites i < j (indices into `sites`), counted per FRAGMENT
    (read name): both mates of a pair that cover a site give one observation of it. tallies counts what was skipped and why."""
    by_chrom: dict = {}
    for k, s in enumerate(sites):
        by_chrom.setdefault(s["chrom"], {}).setdefault(s["pos"], []).append(k)
    sorted_pos = {c: sorted(d) for c, d in by_chrom.items()}
    tally: Counter = Counter()
    frag: dict = {}                                      # qname -> {site idx: set of bases/reasons}
    for line in sam_lines:
        if not line or line[0] == "@":
            continue
        f = line.rstrip("\r\n").split("\t")
        if len(f) < 11:
            tally["malformed_line"] += 1
            continue
        tally["alignments"] += 1
        try:
            flag, mapq, pos = int(f[1]), int(f[4]), int(f[3])
        except ValueError:
            tally["malformed_line"] += 1
            continue
        if flag & SKIP_FLAGS:
            tally["skipped_flag"] += 1
            continue
        if f[2] not in by_chrom:
            tally["other_contig"] += 1
            continue
        if mapq < min_mapq:
            tally["skipped_mapq"] += 1
            continue
        cig, seq, qual = parse_cigar(f[5]), f[9], f[10]
        if cig is None or seq == "*" or sum(n for n, o in cig if o in "MIS=X") != len(seq) or (qual != "*" and len(qual) != len(seq)):
            tally["malformed_alignment"] += 1
            continue
        got = read_sites(pos, cig, seq, qual, sorted_pos[f[2]], min_baseq)
        if not got:
            tally["covers_no_site"] += 1
            continue
        tally["covers_site"] += 1
        d = frag.setdefault(f[0], {})
        for sp, val in got.items():
            for k in by_chrom[f[2]][sp]:
                d.setdefault(k, set()).add(val)
    counts: dict = {}
    for d in frag.values():
        st = {}
        for k, vals in d.items():
            if len(vals) > 1:
                tally["site_mate_disagree_or_bad"] += 1
                continue
            v = next(iter(vals))
            if v not in "ACGT" or len(v) != 1:
                tally["site_" + v] += 1
                continue
            s = _state(sites[k], v)
            if s == "T":
                tally["site_third_allele"] += 1
                continue
            st[k] = s
        for i, j in combinations(sorted(st), 2):
            c = counts.setdefault((i, j), [0, 0, 0, 0])
            c[(0 if st[i] == "M" else 2) + (0 if st[j] == "M" else 1)] += 1
    tally["fragments_with_site"] = len(frag)
    return counts, dict(tally)


# ------------------------------------------------------------------------------------------------ statistics
def link_stats(n_mm: int, n_mo: int, n_om: int, n_oo: int) -> dict:
    """Linkage numbers from the 2x2 table of fragments (rows: allele of site A, M = minority, O = other; columns: site B).

    D = p(AB) - p(A)p(B); r2 = D^2 / (p(A)(1-p(A))p(B)(1-p(B))); D' = D / Dmax (sign-aware). p_b_given_a is the share of fragments
    carrying A's minority allele that also carry B's, with a Wilson 95% interval, and likewise given A is not minor. fisher_p is the exact
    two-sided test of independence. None where undefined (a monomorphic site in the span)."""
    n = n_mm + n_mo + n_om + n_oo
    na, nb = n_mm + n_mo, n_mm + n_om
    out = {"n_span": n, "n_a_minor": na, "n_b_minor": nb, "D": None, "r2": None, "d_prime": None, "fisher_p": None,
           "p_b_given_a": None, "p_b_given_a_lo": None, "p_b_given_a_hi": None,
           "p_b_given_not_a": None, "p_b_given_not_a_lo": None, "p_b_given_not_a_hi": None}
    if n == 0:
        return out
    pa, pb, pab = na / n, nb / n, n_mm / n
    d = pab - pa * pb
    out["D"] = d
    den = pa * (1 - pa) * pb * (1 - pb)
    if den > 0:
        out["r2"] = d * d / den
        dmax = min(pa * (1 - pb), (1 - pa) * pb) if d >= 0 else min(pa * pb, (1 - pa) * (1 - pb))
        out["d_prime"] = d / dmax if dmax > 0 else None
    out["fisher_p"] = stats.fisher_exact(n_mm, n_mo, n_om, n_oo)["p"]
    if na:
        out["p_b_given_a"] = n_mm / na
        out["p_b_given_a_lo"], out["p_b_given_a_hi"] = stats.wilson(n_mm, na)
    if n - na:
        out["p_b_given_not_a"] = n_om / (n - na)
        out["p_b_given_not_a_lo"], out["p_b_given_not_a_hi"] = stats.wilson(n_om, n - na)
    return out


def classify(table, min_span: int = MIN_SPAN, min_minor: int = MIN_MINOR, alpha: float = ALPHA, excl_frac: float = EXCL_FRAC) -> tuple:
    """(call, reason) for one pair. call is one of CALLS.

    untestable: no spanning fragments, fewer than min_span, or either minority allele seen on fewer than min_minor spanning fragments.
    linked: both seen together on at least min_minor fragments, more often than independence predicts (D > 0), Fisher p < alpha.
    exclusive: co-occurrence on at most excl_frac of the rarer allele's fragments (an allowance for read error), D < 0, Fisher p < alpha.
    unresolved: testable but neither."""
    mm, mo, om, oo = table
    n = mm + mo + om + oo
    if n == 0:
        return "untestable", "no_spanning_reads"
    if n < min_span:
        return "untestable", "too_few_spanning_reads"
    na, nb = mm + mo, mm + om
    if na < min_minor or nb < min_minor:
        return "untestable", "too_few_minor_reads_in_span"
    ls = link_stats(*table)
    if ls["D"] is not None and ls["fisher_p"] is not None and ls["fisher_p"] < alpha:
        if ls["D"] > 0 and mm >= min_minor:
            return "linked", "minor_alleles_co_occur"
        if ls["D"] < 0 and mm <= excl_frac * min(na, nb):
            return "exclusive", "minor_alleles_do_not_co_occur"
    return "unresolved", "no_association_at_this_threshold"


def link_sites(sam_lines, sites: list, min_mapq: int = MIN_MAPQ, min_baseq: int = MIN_BASEQ, min_span: int = MIN_SPAN,
               min_minor: int = MIN_MINOR, alpha: float = ALPHA, excl_frac: float = EXCL_FRAC, sample: str = "") -> dict:
    """All pairs of sites (different position; two alleles at one position cannot be on one read) with counts, statistics and a call.

    Returns {pairs: [row dicts], tallies, sites: n, hint: mixed_hint(...)}. Pairs spanned by no read are still listed, as untestable."""
    if len(sites) > MAX_SITES:
        raise ValueError(f"{len(sites)} sites exceeds the limit of {MAX_SITES}: raise the iSNV depth or frequency threshold first")
    counts, tally = count_pairs(sam_lines, sites, min_mapq, min_baseq)
    pairs = []
    for i, j in combinations(range(len(sites)), 2):
        a, b = sites[i], sites[j]
        if a["chrom"] == b["chrom"] and a["pos"] == b["pos"]:
            continue
        tab = counts.get((i, j), [0, 0, 0, 0])
        call, why = classify(tab, min_span, min_minor, alpha, excl_frac)
        row = {"sample": sample, "chrom_a": a["chrom"], "pos_a": a["pos"], "ref_a": a["ref"], "alt_a": a["alt"], "class_a": a["klass"],
               "freq_a": a["freq"], "chrom_b": b["chrom"], "pos_b": b["pos"], "ref_b": b["ref"], "alt_b": b["alt"],
               "class_b": b["klass"], "freq_b": b["freq"],
               "pair_class": "+".join(sorted((a["klass"], b["klass"]))),
               "distance": abs(b["pos"] - a["pos"]) if a["chrom"] == b["chrom"] else "",
               "n_both_minor": tab[0], "n_a_only": tab[1], "n_b_only": tab[2], "n_neither": tab[3]}
        row.update(link_stats(*tab))
        row.update({"call": call, "reason": why, "_i": i, "_j": j})
        pairs.append(row)
    return {"pairs": pairs, "tallies": tally, "sites": len(sites), "hint": mixed_hint(pairs, len(sites))}


# ------------------------------------------------------------------------------------------------ mixed-infection hint
def mixed_hint(pairs: list, n_sites: int) -> dict:
    """Does the pattern look like two internally linked sets of minority alleles that never occur together?

    Sets are the connected components of the 'linked' pairs. The hint is raised when the two largest components (each with at least two
    sites) are internally complete (every pair inside a set is linked) and every pair between them is exclusive. It is worded as a
    hypothesis, with the counts, and never as a call. 'single_linked_set' means all testable minority alleles co-occur (one minority
    haplotype fits); 'no_pattern' and 'not_testable' say nothing more than that."""
    parent = list(range(n_sites))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x
    by_call = Counter(p["call"] for p in pairs)
    for p in pairs:
        if p["call"] == "linked":
            parent[find(p["_i"])] = find(p["_j"])
    comps: dict = {}
    for k in range(n_sites):
        comps.setdefault(find(k), []).append(k)
    sets = sorted((c for c in comps.values() if len(c) >= 2), key=lambda c: -len(c))
    counts = {"sites": n_sites, "pairs": len(pairs), **{c: by_call.get(c, 0) for c in CALLS}}
    base = {"counts": counts, "caveat": "A hypothesis from read linkage alone, not a call: mixed infection, recombination, PCR chimeras, "
                                        "contamination or mapping artefacts in repeats can give the same pattern."}
    if by_call.get("linked", 0) + by_call.get("exclusive", 0) == 0:
        return dict(base, status="not_testable" if by_call.get("unresolved", 0) == 0 else "no_pattern",
                    text="No pair of minority alleles could be called linked or exclusive." if by_call.get("unresolved", 0) == 0
                    else "No linked or exclusive pairs: no pattern.")
    if len(sets) >= 2:
        s1, s2 = sets[0], sets[1]
        idx = {(p["_i"], p["_j"]): p["call"] for p in pairs}
        get = lambda a, b: idx.get((min(a, b), max(a, b)))
        within = [get(a, b) for s in (s1, s2) for a, b in combinations(s, 2)]
        cross = [get(a, b) for a in s1 for b in s2]
        within_ok = all(c == "linked" for c in within)
        cross_ex = sum(1 for c in cross if c == "exclusive")
        if within_ok and cross and cross_ex == len(cross):
            return dict(base, status="two_haplotype_pattern", sets=[len(s1), len(s2)], cross_pairs_exclusive=cross_ex,
                        within_pairs_linked=len(within),
                        text=f"Consistent with two co-circulating haplotypes (hypothesis, not a call): two sets of minority alleles "
                             f"({len(s1)} and {len(s2)} sites), {len(within)} within-set pairs all linked, {cross_ex} between-set pairs all exclusive.")
        return dict(base, status="no_pattern", text=f"{len(sets)} linked sets, but not all within-set pairs are linked and all between-set pairs exclusive "
                                                     f"({sum(1 for c in within if c == 'linked')} of {len(within)} within, {cross_ex} of {len(cross)} between): no two-haplotype pattern.")
    if len(sets) == 1 and by_call.get("exclusive", 0) == 0:
        return dict(base, status="single_linked_set", sets=[len(sets[0])],
                    text=f"{len(sets[0])} minority alleles co-occur on the same reads (a single minority set fits); not a haplotype call.")
    return dict(base, status="no_pattern", text="Linked and exclusive pairs exist but do not form two internally linked, mutually exclusive sets.")


# ------------------------------------------------------------------------------------------------ files
COLUMNS = ["sample", "chrom_a", "pos_a", "ref_a", "alt_a", "class_a", "freq_a", "chrom_b", "pos_b", "ref_b", "alt_b", "class_b", "freq_b",
           "pair_class", "distance", "n_span", "n_both_minor", "n_a_only", "n_b_only", "n_neither", "n_a_minor", "n_b_minor", "D", "r2", "d_prime",
           "p_b_given_a", "p_b_given_a_lo", "p_b_given_a_hi", "p_b_given_not_a", "p_b_given_not_a_lo", "p_b_given_not_a_hi", "fisher_p", "call", "reason"]


def _fmt(v):
    if v is None:
        return ""
    if isinstance(v, float):
        return f"{v:.6g}"
    return str(v)


def write_links(result: dict, path) -> None:
    with open(path, "w", encoding="utf-8", newline="") as fh:
        fh.write("\t".join(COLUMNS) + "\n")
        for p in result["pairs"]:
            fh.write("\t".join(_fmt(p.get(c)) for c in COLUMNS) + "\n")


def status_record(result: dict, params: dict, dropped: list, validation: dict | None = None) -> dict:
    """haplotype_status.json: what was run, what was skipped, and the validation status label (validated on simulation only)."""
    pc: dict = {}
    for p in result["pairs"]:
        pc.setdefault(p["pair_class"], Counter())[p["call"]] += 1
    return {"schema": 1, "method": "read-backed linkage of minority alleles on shared fragments (not haplotype assembly)",
            "parameters": params, "sites_used": result["sites"], "sites_dropped": [{k: d[k] for k in ("chrom", "pos", "alt", "reason")} for d in dropped],
            "pairs": {c: sum(1 for p in result["pairs"] if p["call"] == c) for c in CALLS},
            "pairs_by_class": {k: {c: v.get(c, 0) for c in CALLS} for k, v in sorted(pc.items())},
            "read_tallies": result["tallies"], "mixed_infection_hint": result["hint"],
            "validation": validation_label(validation), "caveat": CAVEAT}


def validation_label(record: dict | None = None) -> str:
    from . import modelcheck
    ent = (record or modelcheck.load_record()).get("models", {}).get(VALIDATION_KEY) or {}
    st = ent.get("status", "not_run")
    if st == "validated_on_simulation":
        return f"Validated on simulation only, not on real data ({ent.get('date', 'undated')})."
    if st == "failed":
        return "FAILED its simulation check; do not rely on these calls. Not validated on real data."
    return "Not validated, not even on simulation (no run is recorded). Not validated on real data."


# ------------------------------------------------------------------------------------------------ simulator
_BASES = "ACGT"


def _rc(s):
    return s.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def simulate(scenario: str, depth: int, read_len: int, seed: int, ref_len: int = 900, n_sites: int = 6, freq: float = 0.25,
             frag_mean: int = 300, frag_sd: int = 30, error: float = 0.002, mapq: int = 60, chrom: str = "sim") -> dict:
    """Paired-end reads from known haplotypes, as SAM lines, with the truth for every site pair.

    scenarios
      linked       one minority haplotype (all n_sites alleles together) at `freq`, the rest reference.
      exclusive    two minority haplotypes, the first half of the sites on one and the second half on the other, each at `freq`.
      independent  every site carries its minority allele independently at `freq` (no linkage at all): the false-call control.
    Fragments are placed uniformly, mates are read_len long (forward at the start, reverse at the end; they overlap when the fragment is
    shorter than 2 * read_len), each base is substituted with probability `error`, qualities are 40, alignments are `<len>M`.
    Returns {sam, ref, sites, truth: {(i, j): 'linked'|'exclusive'|'independent'}, scenario, depth, read_len}."""
    import random
    rnd = random.Random(seed)
    ref = "".join(rnd.choice(_BASES) for _ in range(ref_len))
    first = 300
    spacing = 50
    pos = [first + spacing * k for k in range(n_sites)]
    alts = [_BASES[(_BASES.index(ref[p - 1]) + 1 + (k % 3)) % 4] for k, p in enumerate(pos)]
    sites = [{"chrom": chrom, "pos": p, "ref": ref[p - 1], "alt": a, "freq": freq, "klass": "alt_allele"} for p, a in zip(pos, alts)]
    half = n_sites // 2
    truth = {}
    for i, j in combinations(range(n_sites), 2):
        if scenario == "linked":
            truth[(i, j)] = "linked"
        elif scenario == "exclusive":
            truth[(i, j)] = "linked" if (i < half) == (j < half) else "exclusive"
        else:
            truth[(i, j)] = "independent"
    if scenario == "linked":
        hap_sets = [(freq, set(range(n_sites)))]
    elif scenario == "exclusive":
        hap_sets = [(freq, set(range(half))), (freq, set(range(half, n_sites)))]
    elif scenario == "independent":
        hap_sets = None
    else:
        raise ValueError(f"unknown scenario {scenario!r}")
    n_frag = max(1, int(depth * ref_len / (2 * read_len)))
    sam = [f"@SQ\tSN:{chrom}\tLN:{ref_len}"]
    for f in range(n_frag):
        flen = max(read_len, int(rnd.gauss(frag_mean, frag_sd)))
        flen = min(flen, ref_len)
        start = rnd.randint(1, ref_len - flen + 1)
        seq = list(ref[start - 1:start - 1 + flen])
        if hap_sets is None:
            carried = {k for k in range(n_sites) if rnd.random() < freq}
        else:
            u, acc, carried = rnd.random(), 0.0, set()
            for fr, ss in hap_sets:
                acc += fr
                if u < acc:
                    carried = ss
                    break
        for k in carried:
            off = pos[k] - start
            if 0 <= off < flen:
                seq[off] = alts[k]
        for k in range(flen):
            if rnd.random() < error:
                seq[k] = rnd.choice([b for b in _BASES if b != seq[k]])
        seq = "".join(seq)
        m1, m2 = seq[:read_len], seq[-read_len:]
        p2 = start + flen - read_len
        q = "I" * read_len
        sam.append(f"r{f}\t99\t{chrom}\t{start}\t{mapq}\t{read_len}M\t=\t{p2}\t{flen}\t{m1}\t{q}")
        sam.append(f"r{f}\t147\t{chrom}\t{p2}\t{mapq}\t{read_len}M\t=\t{start}\t{-flen}\t{m2}\t{q}")
    return {"sam": sam, "ref": {chrom: ref}, "sites": sites, "truth": truth, "scenario": scenario, "depth": depth, "read_len": read_len}


# ------------------------------------------------------------------------------------------------ simulate and recover
DEPTHS = (100, 300, 1000, 3000)
READ_LENS = (75, 150, 250)
BASELINE = {"depth": 1000, "read_len": 150}
CRITERIA = {"baseline": "depth 1000, read length 150", "min_linked_recall": 0.90, "min_exclusive_recall": 0.90,
            "max_false_call_rate_independent": 0.05, "min_pairs_per_scenario": 100,
            "rule": "at the baseline, at least 90% of planted linked pairs are called linked, at least 90% of planted exclusive pairs are "
                    "called exclusive, and at most 5% of pairs of independent alleles are called linked or exclusive"}


def recover(scenario: str, depth: int, read_len: int, reps: int, seed: int, **kw) -> dict:
    """Run `reps` simulated samples of one scenario and tally calls against the planted truth."""
    tot: Counter = Counter()
    for r in range(reps):
        sim = simulate(scenario, depth, read_len, seed + r, **kw)
        res = link_sites(sim["sam"], sim["sites"])
        for p in res["pairs"]:
            t = sim["truth"][(p["_i"], p["_j"])]
            tot[(t, p["call"])] += 1
    out = {"scenario": scenario, "depth": depth, "read_len": read_len, "replicates": reps}
    for t in ("linked", "exclusive", "independent"):
        n = sum(v for (tt, _), v in tot.items() if tt == t)
        out[f"{t}_pairs"] = n
        out[f"{t}_untestable"] = tot[(t, "untestable")]
        out[f"{t}_called_linked"] = tot[(t, "linked")]
        out[f"{t}_called_exclusive"] = tot[(t, "exclusive")]
    return out


def _rate(a, b):
    return a / b if b else None


def run_validation(reps: int = 20, seed: int = 5000, depths=DEPTHS, read_lens=READ_LENS) -> dict:
    """Grid of depth x read length over the three scenarios, plus the gated baseline verdict. The baseline cell is always run."""
    cells = []
    for d in sorted(set(depths) | {BASELINE["depth"]}):
        for rl in sorted(set(read_lens) | {BASELINE["read_len"]}):
            row = {"depth": d, "read_len": rl}
            for sc in ("linked", "exclusive", "independent"):
                r = recover(sc, d, rl, reps, seed)
                if sc == "linked":
                    row.update(linked_pairs=r["linked_pairs"], linked_recall=_rate(r["linked_called_linked"], r["linked_pairs"]),
                               linked_untestable=_rate(r["linked_untestable"], r["linked_pairs"]))
                elif sc == "exclusive":
                    row.update(exclusive_pairs=r["exclusive_pairs"],
                               exclusive_recall=_rate(r["exclusive_called_exclusive"], r["exclusive_pairs"]),
                               exclusive_untestable=_rate(r["exclusive_untestable"], r["exclusive_pairs"]),
                               within_set_linked_recall=_rate(r["linked_called_linked"], r["linked_pairs"]),
                               wrong_direction=_rate(r["exclusive_called_linked"] + r["linked_called_exclusive"],
                                                     r["exclusive_pairs"] + r["linked_pairs"]))
                else:
                    row.update(independent_pairs=r["independent_pairs"],
                               false_call_rate=_rate(r["independent_called_linked"] + r["independent_called_exclusive"], r["independent_pairs"]),
                               independent_untestable=_rate(r["independent_untestable"], r["independent_pairs"]))
            cells.append(row)
    base = next(c for c in cells if c["depth"] == BASELINE["depth"] and c["read_len"] == BASELINE["read_len"])
    why = []
    for key, lim, kind in (("linked_recall", CRITERIA["min_linked_recall"], "min"), ("exclusive_recall", CRITERIA["min_exclusive_recall"], "min"),
                           ("false_call_rate", CRITERIA["max_false_call_rate_independent"], "max")):
        v = base.get(key)
        if v is None or (kind == "min" and v < lim) or (kind == "max" and v > lim):
            why.append(f"{key} {v if v is None else round(v, 3)} fails the {'minimum' if kind == 'min' else 'maximum'} {lim}")
    for key in ("linked_pairs", "exclusive_pairs", "independent_pairs"):
        if base.get(key, 0) < CRITERIA["min_pairs_per_scenario"]:
            why.append(f"only {base.get(key, 0)} {key} at the baseline (at least {CRITERIA['min_pairs_per_scenario']} needed)")
    return {"cells": cells, "baseline": base, "passed": not why, "why_failed": why, "replicates": reps, "seed": seed}


def build_entry(res: dict, today: dt.date | None = None) -> dict:
    """The model_validation.json entry (same keys as the rt_cori entry; `coverage` is not applicable and stays null)."""
    return {"status": "validated_on_simulation" if res["passed"] else "failed",
            "date": (today or dt.date.today()).isoformat(),
            "simulated": "paired-end reads from planted haplotypes (one linked minority haplotype; two mutually exclusive minority haplotypes; "
                         "independent alleles as a false-call control), 6 sites 50 bases apart, minority frequency 0.25 per haplotype, "
                         "substitution error 0.002, fragment length about 300",
            "replicates": res["replicates"], "trials": res["baseline"].get("linked_pairs", 0), "coverage": None,
            "failure_reasons": res["why_failed"],
            "parameters": {"depths": sorted({c["depth"] for c in res["cells"]}), "read_lengths": sorted({c["read_len"] for c in res["cells"]}),
                           "min_span": MIN_SPAN, "min_minor": MIN_MINOR, "alpha": ALPHA, "exclusive_fraction": EXCL_FRAC,
                           "min_mapq": MIN_MAPQ, "min_baseq": MIN_BASEQ, "base_seed": res["seed"], "baseline": BASELINE},
            "criteria": CRITERIA,
            "baseline_result": res["baseline"],
            "sensitivity": {f"depth{c['depth']}_len{c['read_len']}": c for c in res["cells"]},
            "claim": "Read-backed linkage and exclusivity of minority alleles are recovered on simulated paired reads when the minority alleles "
                     "sit on whole haplotypes, the sites are within a fragment, and read error is a small independent substitution rate. Low depth "
                     "and short reads leave pairs untestable (see sensitivity). Simulation only: no real reads, no PCR duplicates, no amplicon "
                     "structure, no mapping errors, no recombination. Outputs stay 'hypothesis only'."}


def write_record(entry: dict, path=None) -> dict:
    """Merge the haplotype_linkage entry into the validation record (other models untouched)."""
    from . import modelcheck
    p = Path(path) if path else modelcheck.RECORD_PATH
    rec = modelcheck.load_record(p)
    rec["models"][VALIDATION_KEY] = entry
    p.write_text(json.dumps(rec, indent=1, sort_keys=False) + "\n", encoding="utf-8")
    return rec


def merge_outputs(links_paths, status_paths, outdir) -> dict:
    """Combine per-sample outputs into one haplotype_links.tsv (one header, a `sample` column) and one haplotype_status.json.

    The merged status carries counts only: how many samples, the pair calls summed, and how many samples fall in each mixed-infection hint
    status (no sample names), so a reader of the folder (the dashboard) never needs the per-sample file names."""
    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    n_rows = 0
    with open(out / "haplotype_links.tsv", "w", encoding="utf-8", newline="") as fh:
        fh.write("\t".join(COLUMNS) + "\n")
        for p in sorted(map(str, links_paths)):
            with open(p, encoding="utf-8") as src:
                lines = src.read().splitlines()
            if lines and lines[0].split("\t") != COLUMNS:
                raise ValueError(f"{p}: not a haplotype_links table")
            for ln in lines[1:]:
                fh.write(ln + "\n")
                n_rows += 1
    hints: Counter = Counter()
    pairs: Counter = Counter()
    by_class: dict = {}
    for p in sorted(map(str, status_paths)):
        st = json.loads(Path(p).read_text(encoding="utf-8"))
        hints[(st.get("mixed_infection_hint") or {}).get("status", "not_testable")] += 1
        pairs.update(st.get("pairs") or {})
        for k, v in (st.get("pairs_by_class") or {}).items():
            by_class.setdefault(k, Counter()).update(v)
    rec = {"schema": 1, "merged": True, "samples": sum(hints.values()), "pair_rows": n_rows,
           "pairs": {c: pairs.get(c, 0) for c in CALLS}, "pairs_by_class": {k: dict(v) for k, v in sorted(by_class.items())},
           "hint_counts": dict(hints), "validation": validation_label(), "caveat": CAVEAT}
    (out / "haplotype_status.json").write_text(json.dumps(rec, indent=1) + "\n", encoding="utf-8")
    return rec


# ------------------------------------------------------------------------------------------------ one-call entry point
def run_files(sam, ref, isnv, outdir, sample: str | None = None, **kw) -> tuple:
    """Read a SAM ('-' = stdin, a path, optionally .gz), the reference FASTA and the iSNV table; write haplotype_links.tsv and
    haplotype_status.json into `outdir`. Returns (result, status record, paths)."""
    import gzip
    import sys
    from . import seqio
    params = {k: kw[k] for k in ("min_mapq", "min_baseq", "min_span", "min_minor", "alpha", "excl_frac") if k in kw}
    sites = load_sites(isnv, sample)
    refseqs = seqio.read_fasta(ref) if ref else None
    sites, dropped = check_sites(sites, refseqs)
    if sam == "-":
        res = link_sites(sys.stdin, sites, sample=sample or "", **params)
    else:
        fh = gzip.open(sam, "rt") if str(sam).endswith(".gz") else open(sam, "rt")
        with fh:
            res = link_sites(fh, sites, sample=sample or "", **params)
    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    write_links(res, out / "haplotype_links.tsv")
    full = {"min_mapq": MIN_MAPQ, "min_baseq": MIN_BASEQ, "min_span": MIN_SPAN, "min_minor": MIN_MINOR, "alpha": ALPHA, "excl_frac": EXCL_FRAC}
    full.update(params)
    st = status_record(res, full, dropped)
    (out / "haplotype_status.json").write_text(json.dumps(st, indent=1) + "\n", encoding="utf-8")
    return res, st, {"links": str(out / "haplotype_links.tsv"), "status": str(out / "haplotype_status.json")}
