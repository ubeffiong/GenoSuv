"""IUPAC consensus calling from per-position allele counts (default OFF; validated on simulation only).

The shipped consensus (workflows/modules/processes.nf, MAP_CONSENSUS) writes a variant only when a majority of reads carry it and masks
unresolved sites as N. This module is a separate, opt-in caller: a position whose minor allele is frequent enough AND deep enough gets
the IUPAC code for the alleles seen, instead of the major base.

Rules, per position (counts of A, C, G, T and deletion):
  * total depth below `min_depth`                -> N (no evidence; never the reference base)
  * otherwise the major allele is kept, and every other allele with frequency >= `min_maf` AND count >= `min_minor_depth` is added
  * one allele kept                              -> that base (a lone deletion is written '-', which keeps coordinates)
  * two or three bases kept                      -> R Y S W K M / B D H V
  * all four bases, or a deletion mixed with a base (no IUPAC code exists) -> N
  * a position with no input line between the first and last seen position (or up to `length`) -> N
The reference base is never read except to turn the '.' and ',' characters of a samtools mpileup into a base; it is not written out for an
unresolved site.

The thresholds are defaults, not validated cutoffs. `validate_on_simulation` measures sensitivity and false positives on simulated
reads only; no real mixed sample was tested. Standard library plus numpy.
"""
from __future__ import annotations

import gzip
import json
from pathlib import Path

import numpy as np

DEFAULT_MIN_MAF = 0.2          # default, not a validated cutoff
DEFAULT_MIN_MINOR_DEPTH = 5    # default, not a validated cutoff
DEFAULT_MIN_DEPTH = 10         # same as the workflow's min_depth

BASES = "ACGT"
_DEL = 4                       # index of the deletion count
IUPAC = {
    frozenset("AG"): "R", frozenset("CT"): "Y", frozenset("CG"): "S", frozenset("AT"): "W", frozenset("GT"): "K", frozenset("AC"): "M",
    frozenset("CGT"): "B", frozenset("AGT"): "D", frozenset("ACT"): "H", frozenset("ACG"): "V",
}
CODE_TO_BASES = {v: "".join(sorted(k)) for k, v in IUPAC.items()}
STATUS = "validated on simulation only"


def check_thresholds(min_maf: float, min_minor_depth: int, min_depth: int) -> None:
    if not 0.0 < min_maf <= 0.5:
        raise ValueError(f"min_maf {min_maf} must be above 0 and at most 0.5")
    if min_minor_depth < 1:
        raise ValueError("min_minor_depth must be at least 1")
    if min_depth < 1:
        raise ValueError("min_depth must be at least 1")


# ------------------------------------------------------------------ parsers
def _new():
    return [0, 0, 0, 0, 0]


def parse_mpileup(lines) -> tuple[dict, dict]:
    """samtools mpileup text -> ({chrom: {pos: [A, C, G, T, del]}}, notes). Positions are 1-based.

    '.' and ',' count as the reference base of that line; '*' and '#' as a deletion; '^' and the quality char after it, '$',
    and '+n/-n' indel strings are consumed without counting; N, '<' and '>' are not counted."""
    out: dict = {}
    notes = {"lines": 0, "bad_lines": 0}
    for ln in lines:
        ln = ln.rstrip("\r\n")
        if not ln or ln.startswith("#"):
            continue
        f = ln.split("\t")
        if len(f) < 5:
            notes["bad_lines"] += 1
            continue
        try:
            pos = int(f[1])
        except ValueError:
            notes["bad_lines"] += 1
            continue
        notes["lines"] += 1
        ref = f[2].upper()
        cnt = _new()
        s, i = f[4], 0
        while i < len(s):
            c = s[i]
            if c == "^":
                i += 2
                continue
            if c in "+-":
                j = i + 1
                while j < len(s) and s[j].isdigit():
                    j += 1
                n = int(s[i + 1:j]) if j > i + 1 else 0
                i = j + n
                continue
            if c in ".,":
                if ref in BASES:
                    cnt[BASES.index(ref)] += 1
            elif c.upper() in BASES:
                cnt[BASES.index(c.upper())] += 1
            elif c in "*#":
                cnt[_DEL] += 1
            i += 1
        out.setdefault(f[0], {})[pos] = cnt
    return out, notes


def parse_vcf(lines) -> tuple[dict, dict]:
    """VCF text -> the same structure, from FORMAT/AD of the first sample. SNV alleles only: indel alleles and symbolic alleles
    (<*>, <NON_REF>) are not counted and are tallied in the notes. A record without AD is skipped and tallied."""
    out: dict = {}
    notes = {"records": 0, "skipped_no_ad": 0, "skipped_indel_alleles": 0, "bad_lines": 0}
    for ln in lines:
        ln = ln.rstrip("\r\n")
        if not ln or ln.startswith("#"):
            continue
        f = ln.split("\t")
        if len(f) < 10:
            notes["bad_lines"] += 1
            continue
        try:
            pos = int(f[1])
        except ValueError:
            notes["bad_lines"] += 1
            continue
        notes["records"] += 1
        keys = f[8].split(":")
        if "AD" not in keys:
            notes["skipped_no_ad"] += 1
            continue
        vals = f[9].split(":")
        k = keys.index("AD")
        if k >= len(vals):
            notes["skipped_no_ad"] += 1
            continue
        try:
            ad = [0 if x == "." else int(x) for x in vals[k].split(",")]
        except ValueError:
            notes["skipped_no_ad"] += 1
            continue
        alleles = [f[3].upper()] + ([] if f[4] in (".", "") else f[4].upper().split(","))
        cnt = out.setdefault(f[0], {}).setdefault(pos, _new())
        for a, n in zip(alleles, ad):
            if len(a) == 1 and a in BASES:
                cnt[BASES.index(a)] += n
            elif n > 0 and a not in ("N", "*"):
                notes["skipped_indel_alleles"] += 1
    return out, notes


def _open(path):
    p = str(path)
    return gzip.open(p, "rt") if p.endswith(".gz") else open(p, "rt")


def parse_file(path, fmt: str = "auto") -> tuple[dict, dict]:
    """Read a VCF (.vcf, .vcf.gz) or samtools mpileup text file. fmt: auto | vcf | mpileup."""
    name = str(path).lower()
    if fmt == "auto":
        fmt = "vcf" if name.endswith((".vcf", ".vcf.gz")) else "mpileup"
    if fmt not in ("vcf", "mpileup"):
        raise ValueError("format must be auto, vcf or mpileup")
    with _open(path) as fh:
        counts, notes = (parse_vcf if fmt == "vcf" else parse_mpileup)(fh)
    notes["format"] = fmt
    return counts, notes


# ------------------------------------------------------------------ calling
def call_position(cnt, min_depth=DEFAULT_MIN_DEPTH, min_maf=DEFAULT_MIN_MAF, min_minor_depth=DEFAULT_MIN_MINOR_DEPTH) -> tuple[str, str]:
    """One position -> (symbol, reason). Reason is one of: low_depth, major, iupac, ambiguous (no code exists), deletion."""
    depth = sum(cnt)
    if depth < min_depth:
        return "N", "low_depth"
    top = max(range(5), key=lambda k: (cnt[k], -k))
    keep = {top}
    for k in range(5):
        if k != top and cnt[k] >= min_minor_depth and cnt[k] / depth >= min_maf:
            keep.add(k)
    if len(keep) == 1:
        return ("-", "deletion") if top == _DEL else (BASES[top], "major")
    if _DEL in keep or len(keep) == 4:
        return "N", "ambiguous"
    return IUPAC[frozenset(BASES[k] for k in keep)], "iupac"


def call_consensus(counts: dict, min_depth=DEFAULT_MIN_DEPTH, min_maf=DEFAULT_MIN_MAF, min_minor_depth=DEFAULT_MIN_MINOR_DEPTH,
                   lengths: dict | None = None) -> dict:
    """{chrom: {pos: counts}} -> {"consensus": {chrom: seq}, "sites": [IUPAC / ambiguous call rows], "summary": {...}}.

    Sequence starts at position 1 (unseen leading positions are N) and runs to `lengths[chrom]` if given, else to the last position seen."""
    check_thresholds(min_maf, min_minor_depth, min_depth)
    cons, sites = {}, []
    summ = {"min_depth": min_depth, "min_maf": min_maf, "min_minor_depth": min_minor_depth, "positions": 0, "iupac": 0,
            "ambiguous_N": 0, "low_depth_N": 0, "no_data_N": 0, "deletions": 0}
    for chrom, d in counts.items():
        n = max(max(d, default=0), (lengths or {}).get(chrom, 0))
        seq = ["N"] * n
        summ["no_data_N"] += n - len(d)
        for pos, cnt in d.items():
            if pos < 1:
                raise ValueError(f"{chrom}: position {pos} is not 1-based")
            sym, why = call_position(cnt, min_depth, min_maf, min_minor_depth)
            seq[pos - 1] = sym
            summ["positions"] += 1
            if why == "low_depth":
                summ["low_depth_N"] += 1
            elif why == "ambiguous":
                summ["ambiguous_N"] += 1
            elif why == "deletion":
                summ["deletions"] += 1
            elif why == "iupac":
                summ["iupac"] += 1
            if why in ("iupac", "ambiguous"):
                dp = sum(cnt)
                sites.append({"chrom": chrom, "pos": pos, "call": sym, "depth": dp,
                              **{b: cnt[i] for i, b in enumerate(BASES)}, "del": cnt[_DEL],
                              "minor_freq": round(sorted(cnt)[-2] / dp, 4)})
        cons[chrom] = "".join(seq)
    return {"consensus": cons, "sites": sites, "summary": summ}


def write_fasta(cons: dict, path, name_suffix: str = "") -> None:
    with open(path, "w", newline="\n") as fh:
        for k, s in cons.items():
            fh.write(f">{k}{name_suffix}\n")
            for i in range(0, len(s), 70):
                fh.write(s[i:i + 70] + "\n")


# ------------------------------------------------------------------ simulation and validation
def simulate_mpileup(n_sites: int, depth: int, vaf: float, error: float = 0.005, seed: int = 1, chrom: str = "sim") -> tuple[str, list]:
    """Simulate reads over `n_sites` positions: the reference base is planted, and when vaf > 0 a second base is carried by each read
    with probability vaf; each read base is then miscalled with probability `error` (uniform over the other three). Returns
    (mpileup text, [(major_base, minor_base_or_None)] per site). Reads are drawn one by one, so counts are binomial, not fixed."""
    rng = np.random.default_rng(seed)
    out, truth = [], []
    for i in range(n_sites):
        a, b = rng.choice(list(BASES), size=2, replace=False)
        has_minor = vaf > 0
        minor_n = int(rng.binomial(depth, vaf)) if has_minor else 0
        origin = np.array([b] * minor_n + [a] * (depth - minor_n))
        flip = rng.random(depth) < error
        for j in np.nonzero(flip)[0]:
            origin[j] = rng.choice([x for x in BASES if x != origin[j]])
        s = "".join("." if r == a else r for r in origin)
        out.append(f"{chrom}\t{i + 1}\t{a}\t{depth}\t{s}\t{'I' * depth}")
        truth.append((str(a), str(b) if has_minor else None))
    return "\n".join(out) + "\n", truth


def validate_on_simulation(depths=(10, 20, 50, 100, 500), vafs=(0.05, 0.1, 0.2, 0.3, 0.5), n_sites: int = 400, error: float = 0.005,
                           min_depth=DEFAULT_MIN_DEPTH, min_maf=DEFAULT_MIN_MAF, min_minor_depth=DEFAULT_MIN_MINOR_DEPTH, seed: int = 7) -> dict:
    """Sensitivity and false positives against planted mixtures, by depth and VAF.

    sensitivity: share of mixed sites (planted VAF) called with the exact IUPAC code of the two planted bases.
    false_positive_rate: share of pure sites (VAF 0, only sequencing error) given any IUPAC or ambiguous symbol.
    Simulation only: read errors are uniform and independent, with no mapping error, strand bias or amplicon dropout."""
    check_thresholds(min_maf, min_minor_depth, min_depth)
    rows = []
    for di, d in enumerate(depths):
        for vi, v in enumerate([0.0] + list(vafs)):
            text, truth = simulate_mpileup(n_sites, d, v, error, seed + 1000 * di + vi)
            counts, _ = parse_mpileup(text.splitlines())
            cons = call_consensus(counts, min_depth, min_maf, min_minor_depth)["consensus"]["sim"]
            ok = fp = 0
            for i, (a, b) in enumerate(truth):
                sym = cons[i]
                if v > 0:
                    ok += sym == IUPAC[frozenset(a + b)]
                else:
                    fp += sym != a
            row = {"depth": d, "vaf": v, "sites": n_sites}
            if v > 0:
                row["sensitivity"] = round(ok / n_sites, 4)
            else:
                row["false_positive_rate"] = round(fp / n_sites, 4)
            rows.append(row)
    return {"status": STATUS,
            "note": "Simulated reads with uniform independent errors; no real mixed sample, no mapping error, strand bias or amplicon dropout "
                    "was tested. The thresholds are defaults, not validated cutoffs.",
            "parameters": {"error_rate": error, "min_depth": min_depth, "min_maf": min_maf, "min_minor_depth": min_minor_depth,
                           "sites_per_cell": n_sites, "seed": seed},
            "results": rows}


def validation_markdown(rec: dict) -> str:
    lines = [f"Status: {rec['status']}", rec["note"], "", "| depth | planted VAF | sensitivity | false-positive rate |", "|---|---|---|---|"]
    for r in rec["results"]:
        lines.append(f"| {r['depth']} | {r['vaf']} | {r.get('sensitivity', '')} | {r.get('false_positive_rate', '')} |")
    return "\n".join(lines) + "\n"


# ------------------------------------------------------------------ duplicate marking guard (mirrors workflows/lib/ToolArgs.groovy)
def check_markdup(mark_duplicates: bool, primer_bed, override: bool = False) -> bool:
    """True when duplicates should be marked. Refuses amplicon data (a primer BED is set) unless the override is given: amplicons from
    one scheme share start and end by design, so position-based duplicate marking would flag nearly every read as a duplicate."""
    if not mark_duplicates:
        return False
    if primer_bed and str(primer_bed).strip() not in ("", "null", "NO_FILE") and not override:
        raise ValueError("mark_duplicates is on but a primer BED is set (amplicon data). Amplicons start and end at the same positions "
                         "by design, so position-based duplicate marking would flag most reads as duplicates and remove real depth. "
                         "Turn mark_duplicates off, or set mark_duplicates_amplicon_override=true if you accept that.")
    return True


def run(path, fmt="auto", min_depth=DEFAULT_MIN_DEPTH, min_maf=DEFAULT_MIN_MAF, min_minor_depth=DEFAULT_MIN_MINOR_DEPTH, outdir=".", prefix="consensus_iupac") -> dict:
    counts, notes = parse_file(path, fmt)
    res = call_consensus(counts, min_depth, min_maf, min_minor_depth)
    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    write_fasta(res["consensus"], out / f"{prefix}.fasta")
    cols = ["chrom", "pos", "call", "depth", "A", "C", "G", "T", "del", "minor_freq"]
    with open(out / f"{prefix}.sites.tsv", "w", newline="\n") as fh:
        fh.write("\t".join(cols) + "\n")
        for s in res["sites"]:
            fh.write("\t".join(str(s[c]) for c in cols) + "\n")
    res["parse_notes"] = notes
    res["status"] = STATUS
    (out / f"{prefix}.summary.json").write_text(json.dumps({"summary": res["summary"], "parse_notes": notes, "status": STATUS,
                                                            "note": "Thresholds are defaults, validated on simulation only."}, indent=2))
    return res
