"""Compare GenoSuv's outputs on one sample set with the outputs of a reference pipeline.

The reference pipeline (viralrecon, V-pipe, INSaFLU, ViralFlow, ...) is run elsewhere. This module takes explicit
files: a consensus FASTA, a VCF and a lineage table per side, plus a runtime in seconds per side. It assumes nothing
about any tool's directory layout.

Every measure here is CONCORDANCE between two pipelines. Neither pipeline is the truth, so none of it is accuracy.
Disagreements are always written out in full (consensus positions capped per sample, with a flag).
"""
from __future__ import annotations

import gzip
import json
from pathlib import Path

NEITHER = "neither pipeline is truth; this is concordance, not accuracy"
CAP = 200
BASES = set("ACGT")
IUPAC = set("ACGTRYSWKMBDHV")


def _fasta(path) -> dict:
    p = str(path)
    opener = gzip.open if p.endswith(".gz") else open
    out, name, buf = {}, None, []
    with opener(p, "rt", encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                if name is not None:
                    out.setdefault(name, "".join(buf).upper())
                name, buf = line[1:].split()[0] if line[1:].split() else "", []
            elif name is not None:
                buf.append(line)
    if name is not None:
        out.setdefault(name, "".join(buf).upper())
    return out


def consensus_agreement(ours_fasta, theirs_fasta, cap: int = CAP) -> dict:
    """Compare equal-length sequences with the same name, position by position (no alignment)."""
    a, b = _fasta(ours_fasta), _fasta(theirs_fasta)
    shared = sorted(set(a) & set(b))
    samples = []
    for name in shared:
        x, y = a[name], b[name]
        if len(x) != len(y):
            samples.append({"sample": name, "status": "length_mismatch", "ours_length": len(x), "theirs_length": len(y)})
            continue
        both = mism = 0
        mismatches, ours_called_theirs_n, theirs_called_ours_n, iupac = [], [], [], []
        for i, (p, q) in enumerate(zip(x, y), start=1):
            if p == q:
                if p in BASES:
                    both += 1
                continue
            if p in BASES and q in BASES:
                both += 1
                mism += 1
                mismatches.append({"pos": i, "ours": p, "theirs": q})
            elif p == "N" and q in BASES:
                theirs_called_ours_n.append({"pos": i, "ours": p, "theirs": q})
            elif q == "N" and p in BASES:
                ours_called_theirs_n.append({"pos": i, "ours": p, "theirs": q})
            elif p == "N" or q == "N" or p in "-" or q in "-":
                pass  # N versus an ambiguity code or a gap: neither side called a base; not a base disagreement
            else:
                iupac.append({"pos": i, "ours": p, "theirs": q})
        trunc = any(len(l) > cap for l in (mismatches, ours_called_theirs_n, theirs_called_ours_n, iupac))
        samples.append({
            "sample": name, "status": "compared", "length": len(x), "positions_both_acgt": both,
            "mismatches": mism, "identity": (both - mism) / both if both else None,
            "called_ours_n_theirs": len(ours_called_theirs_n), "called_theirs_n_ours": len(theirs_called_ours_n),
            "iupac_vs_base": len(iupac),
            "mismatch_positions": mismatches[:cap], "called_ours_n_theirs_positions": ours_called_theirs_n[:cap],
            "called_theirs_n_ours_positions": theirs_called_ours_n[:cap], "iupac_positions": iupac[:cap],
            "truncated": trunc, "cap": cap})
    return {"samples": samples, "only_ours": sorted(set(a) - set(b)), "only_theirs": sorted(set(b) - set(a)),
            "n_shared": len(shared)}


def _vcf(path, min_af=None, pass_only=True) -> set:
    p = str(path)
    opener = gzip.open if p.endswith(".gz") else open
    out = set()
    with opener(p, "rt", encoding="utf-8") as fh:
        for line in fh:
            if not line.strip() or line.startswith("#"):
                continue
            f = line.rstrip("\r\n").split("\t")
            if len(f) < 5:
                continue
            if pass_only and len(f) > 6 and f[6] not in ("PASS", ".", ""):
                continue
            alts = f[4].split(",")
            info = {}
            if len(f) > 7:
                for kv in f[7].split(";"):
                    k, _, v = kv.partition("=")
                    info[k] = v
            afs = info.get("AF", "").split(",") if info.get("AF") else []
            for i, alt in enumerate(alts):
                if alt in (".", "*", ""):
                    continue
                if min_af is not None:
                    try:
                        af = float(afs[i] if i < len(afs) else afs[0])
                    except (ValueError, IndexError):
                        af = None
                    if af is None or af < min_af:
                        continue
                try:
                    out.add((f[0], int(f[1]), f[3], alt))
                except ValueError:
                    continue
    return out


def variant_concordance(ours_vcf, theirs_vcf, min_af=None, pass_only: bool = True) -> dict:
    a, b = _vcf(ours_vcf, min_af, pass_only), _vcf(theirs_vcf, min_af, pass_only)
    shared, oo, ot = a & b, a - b, b - a
    d = lambda s: [{"chrom": c, "pos": p, "ref": r, "alt": al} for c, p, r, al in sorted(s)]
    union = len(a | b)
    return {"n_ours": len(a), "n_theirs": len(b), "shared": len(shared), "only_ours": len(oo), "only_theirs": len(ot),
            "precision_vs_theirs": len(shared) / len(a) if a else None,
            "recall_vs_theirs": len(shared) / len(b) if b else None,
            "jaccard": len(shared) / union if union else None,
            "min_af": min_af, "pass_only": pass_only,
            "only_ours_variants": d(oo), "only_theirs_variants": d(ot), "shared_variants": d(shared)}


def _norm(x) -> str:
    return str(x).strip().lower()


def lineage_concordance(ours_rows, theirs_rows, id_col: str, label_col: str) -> dict:
    """Same id column and label column on both sides. (genosuv.concordance.compare is tied to the screen's
    genome/segment/lineage columns, so it does not fit.)"""
    def table(rows):
        return {str(r[id_col]).split("|")[0]: r[label_col] for r in rows
                if r.get(id_col) not in (None, "") and r.get(label_col) not in (None, "")}
    a, b = table(ours_rows), table(theirs_rows)
    ids = sorted(set(a) & set(b))
    rows = [{"sample": i, "ours": a[i], "theirs": b[i], "agree": int(_norm(a[i]) == _norm(b[i]))} for i in ids]
    off = {}
    for r in rows:
        if not r["agree"]:
            off[(r["ours"], r["theirs"])] = off.get((r["ours"], r["theirs"]), 0) + 1
    n = len(rows)
    agree = sum(r["agree"] for r in rows)
    return {"n": n, "agree": agree, "agreement": agree / n if n else None, "rows": rows,
            "off_diagonal": [{"ours": k[0], "theirs": k[1], "n": v} for k, v in sorted(off.items())],
            "only_ours": sorted(set(a) - set(b)), "only_theirs": sorted(set(b) - set(a))}


def _try(fn, reason_missing, *paths):
    if any(p is None for p in paths):
        return {"not_assessed": reason_missing}
    for p in paths:
        if not Path(p).exists():
            return {"not_assessed": f"file not found: {p}"}
    return fn()


def compare(ours_consensus=None, theirs_consensus=None, ours_vcf=None, theirs_vcf=None,
            ours_lineage=None, theirs_lineage=None, id_col: str = "sample", label_col: str = "lineage",
            ours_seconds=None, theirs_seconds=None, theirs_name: str = "reference", min_af=None) -> dict:
    def rd(p):
        from . import metadata
        return metadata.read_rows(p)
    res = {"neither_is_truth": True, "theirs_name": theirs_name,
           "consensus": _try(lambda: consensus_agreement(ours_consensus, theirs_consensus),
                             "needs both a consensus FASTA from GenoSuv and one from the reference", ours_consensus, theirs_consensus),
           "variants": _try(lambda: variant_concordance(ours_vcf, theirs_vcf, min_af),
                            "needs both a VCF from GenoSuv and one from the reference", ours_vcf, theirs_vcf),
           "lineage": _try(lambda: lineage_concordance(rd(ours_lineage), rd(theirs_lineage), id_col, label_col),
                           "needs both a lineage table from GenoSuv and one from the reference", ours_lineage, theirs_lineage),
           "runtime": {"ours_seconds": ours_seconds, "theirs_seconds": theirs_seconds}}
    return res


def _f(v):
    return "" if v is None else (f"{v:.6g}" if isinstance(v, float) else str(v))


def rows_of(res: dict) -> list:
    """One row per metric: sample, metric, ours, theirs, value, note."""
    R = []

    def add(sample, metric, ours, theirs, value, note=""):
        R.append({"sample": sample, "metric": metric, "ours": _f(ours), "theirs": _f(theirs), "value": _f(value), "note": note})
    c = res.get("consensus", {})
    if "not_assessed" in c:
        add("all", "consensus_agreement", "", "", "not assessed", c["not_assessed"])
    else:
        if not c["samples"]:
            add("all", "consensus_agreement", "", "", "not assessed", "no sample name appears in both FASTA files")
        for s in c["samples"]:
            n = s["sample"]
            if s["status"] == "length_mismatch":
                add(n, "consensus_length_mismatch", s["ours_length"], s["theirs_length"], "length_mismatch",
                    "lengths differ; no alignment is done, so no identity is reported")
                continue
            add(n, "consensus_identity", "", "", s["identity"], f"over {s['positions_both_acgt']} positions both call A/C/G/T; " + NEITHER)
            add(n, "consensus_mismatches", "", "", s["mismatches"], "positions where both call a different base; " + NEITHER)
            add(n, "called_ours_n_theirs", "", "", s["called_ours_n_theirs"], "we call a base, reference has N")
            add(n, "called_theirs_n_ours", "", "", s["called_theirs_n_ours"], "reference calls a base, we have N")
            add(n, "iupac_vs_base", "", "", s["iupac_vs_base"], "an ambiguity code on one side against a different code or base on the other")
            for key, lab in (("mismatch_positions", "mismatch"), ("called_ours_n_theirs_positions", "ours_base_theirs_N"),
                             ("called_theirs_n_ours_positions", "theirs_base_ours_N"), ("iupac_positions", "iupac_vs_base")):
                for d in s[key]:
                    add(n, f"disagreement_{lab}", d["ours"], d["theirs"], d["pos"], "position (1-based)")
            if s["truncated"]:
                add(n, "disagreement_list_truncated", "", "", s["cap"], f"position lists capped at {s['cap']} per category; counts above are complete")
        for who in ("only_ours", "only_theirs"):
            for n in c[who]:
                add(n, "consensus_sample_unmatched", "present" if who == "only_ours" else "", "present" if who == "only_theirs" else "",
                    "not compared", "name appears in one FASTA only")
    v = res.get("variants", {})
    if "not_assessed" in v:
        add("all", "variant_concordance", "", "", "not assessed", v["not_assessed"])
    else:
        add("all", "variants_shared", v["n_ours"], v["n_theirs"], v["shared"], "ours and theirs are the variant counts; " + NEITHER)
        add("all", "variants_only_ours", "", "", v["only_ours"], NEITHER)
        add("all", "variants_only_theirs", "", "", v["only_theirs"], NEITHER)
        add("all", "variant_precision_vs_theirs", "", "", v["precision_vs_theirs"], "shared / ours; " + NEITHER)
        add("all", "variant_recall_vs_theirs", "", "", v["recall_vs_theirs"], "shared / theirs; " + NEITHER)
        add("all", "variant_jaccard", "", "", v["jaccard"], "shared / union; " + NEITHER)
        for key, side in (("only_ours_variants", "only_ours"), ("only_theirs_variants", "only_theirs")):
            for d in v[key]:
                allele = f"{d['ref']}>{d['alt']}"
                add("all", f"discordant_variant_{side}", allele if side == "only_ours" else "",
                    allele if side == "only_theirs" else "", f"{d['chrom']}:{d['pos']}", "called by one side only (REF>ALT); " + NEITHER)
    li = res.get("lineage", {})
    if "not_assessed" in li:
        add("all", "lineage_concordance", "", "", "not assessed", li["not_assessed"])
    elif li["n"] == 0:
        add("all", "lineage_concordance", "", "", "not assessed", "no sample id appears in both lineage tables")
    else:
        add("all", "lineage_agreement", "", "", li["agreement"], f"{li['agree']} of {li['n']} shared samples; " + NEITHER)
        for r in li["rows"]:
            if not r["agree"]:
                add(r["sample"], "lineage_disagreement", r["ours"], r["theirs"], "disagree", NEITHER)
    rt = res.get("runtime", {})
    o, t = rt.get("ours_seconds"), rt.get("theirs_seconds")
    if o is None and t is None:
        add("all", "runtime_seconds", "", "", "not assessed", "no runtime was given for either side")
    else:
        add("all", "runtime_seconds", o, t, (t / o) if (o and t is not None) else "",
            "value is theirs / ours; wall time on possibly different hardware and settings")
    return R


def write(outdir, result: dict) -> dict:
    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    rows = rows_of(result)
    cols = ["sample", "metric", "ours", "theirs", "value", "note"]
    with open(out / "pipeline_comparison.tsv", "w", encoding="utf-8", newline="") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(str(r[c]).replace("\t", " ").replace("\n", " ") for c in cols) + "\n")
    (out / "pipeline_comparison.json").write_text(json.dumps(result, indent=1, sort_keys=True, default=str), encoding="utf-8")
    return {"tsv": str(out / "pipeline_comparison.tsv"), "json": str(out / "pipeline_comparison.json"), "rows": len(rows)}
