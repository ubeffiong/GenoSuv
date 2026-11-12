"""Compare the local GenoSuv demultiplexer with Illumina's BCL Convert on the same run, metric by metric.

Both sides write the same report files (Demultiplex_Stats.csv, Quality_Metrics.csv, Top_Unknown_Barcodes.csv, Index_Hopping_Counts.csv),
so one reader serves both. Checks (each pass / warn / fail / skipped, with the measured value and the threshold):

  samples            the same samples appear on both sides
  assigned reads     total reads assigned to samples
  per-sample counts  samples whose read counts differ by more than the tolerance
  undetermined       share of reads left unassigned
  index mismatches   share of perfect-index / one-mismatch reads
  quality            mean quality score and % Q30 (overall and per sample)
  unknown barcodes   overlap of the most frequent unassigned index pairs (both orientations of index 2 are tried)
  index hopping      reads whose i7 and i5 belong to different samples (informational: definitions may differ)
  read identity      the first N reads of every sample, base by base (only when both sides have the same FASTQs)

Verdict: AGREE (no warn/fail), REVIEW (warnings), DIFFERENT (a failed check). Quality values and read headers are not compared read by
read. An x:y position is not part of our headers.
"""
from __future__ import annotations

import csv
import gzip
import json
import math
from collections import defaultdict
from pathlib import Path

COMP = str.maketrans("ACGTN", "TGCAN")


def _rc(s: str) -> str:
    return (s or "").upper().translate(COMP)[::-1]


# ---------------------------------------------------------------- locating and reading report files
def find_report(d: Path, name: str) -> Path | None:
    d = Path(d)
    for c in (d / name, d / "Reports" / name):
        if c.exists():
            return c
    raw = d / "illumina_raw"
    if raw.exists():
        for c in raw.rglob(name):
            return c
    return None


def _read(path: Path) -> list[dict]:
    with open(path, encoding="utf-8-sig", newline="") as f:
        rows = list(csv.reader(f))
    # Illumina files can start with a few banner lines: the header is the first row that has a SampleID/Lane/index column
    if not rows:                         # an empty or truncated download must not crash the comparison
        return []
    h = next((i for i, r in enumerate(rows) if any(c.strip().lower() in ("sampleid", "sample_id", "lane", "index") for c in r)), 0)
    head = [c.strip().lower() for c in rows[h]]
    return [dict(zip(head, [c.strip() for c in r])) for r in rows[h + 1:] if any(c.strip() for c in r)]


def _num(x) -> float:
    try:
        return float(str(x).replace(",", "").replace("%", "") or 0)
    except ValueError:
        return 0.0


def _g(row: dict, *names, default=""):
    for n in names:
        if n in row:
            return row[n]
    return default


def load_side(d: Path) -> dict:
    """Everything the comparison needs from one side's folder (ours or Illumina's)."""
    d = Path(d)
    out: dict = {"dir": str(d), "samples": {}, "und": None, "total": None, "quality": {}, "unknown": [], "hop": None, "files": {}}
    p = find_report(d, "Demultiplex_Stats.csv")
    if p:
        out["files"]["Demultiplex_Stats.csv"] = str(p)
        tot_und = 0
        lanes: dict = defaultdict(lambda: {"reads": 0, "und": 0})
        for r in _read(p):
            sid = _g(r, "sampleid", "sample_id")
            n = int(_num(_g(r, "# reads", "reads")))
            lane = _g(r, "lane")
            if sid.lower() == "undetermined":
                tot_und += n
                lanes[lane]["und"] += n
                continue
            s = out["samples"].setdefault(sid, {"reads": 0, "perfect": 0, "one": 0, "two": 0})
            s["reads"] += n
            s["perfect"] += int(_num(_g(r, "# perfect index reads")))
            s["one"] += int(_num(_g(r, "# one mismatch index reads")))
            s["two"] += int(_num(_g(r, "# two mismatch index reads")))
            lanes[lane]["reads"] += n
        out["und"] = tot_und
        out["total"] = sum(s["reads"] for s in out["samples"].values()) + tot_und
        out["lanes"] = dict(lanes)
    elif (d / "demux_stats.tsv").exists():                       # our older output without Reports/
        with open(d / "demux_stats.tsv", encoding="utf-8") as f:
            for r in csv.DictReader(f, delimiter="\t"):
                s = out["samples"].setdefault(r["sample"], {"reads": 0, "perfect": 0, "one": 0, "two": 0})
                s["reads"] += int(r["reads"])
        out["files"]["demux_stats.tsv"] = str(d / "demux_stats.tsv")
    p = find_report(d, "Quality_Metrics.csv")
    if p:
        out["files"]["Quality_Metrics.csv"] = str(p)
        for r in _read(p):
            sid = _g(r, "sampleid", "sample_id")
            if sid.lower() == "undetermined":
                continue
            q = out["quality"].setdefault(sid, {"yield": 0, "q30": 0, "qsum": 0})
            q["yield"] += int(_num(_g(r, "yield")))
            q["q30"] += int(_num(_g(r, "yieldq30")))
            q["qsum"] += int(_num(_g(r, "qualityscoresum")))
    p = find_report(d, "Top_Unknown_Barcodes.csv")
    if p:
        out["files"]["Top_Unknown_Barcodes.csv"] = str(p)
        agg: dict = defaultdict(int)
        for r in _read(p):
            agg[(_g(r, "index").upper(), _g(r, "index2").upper())] += int(_num(_g(r, "# reads")))
        out["unknown"] = sorted(((n, a, b) for (a, b), n in agg.items()), reverse=True)
    p = find_report(d, "Index_Hopping_Counts.csv")
    if p:
        out["files"]["Index_Hopping_Counts.csv"] = str(p)
        rows = _read(p)
        out["hop"] = sum(int(_num(_g(r, "# reads"))) for r in rows if not _g(r, "sampleid", "sample_id"))
    return out


# ---------------------------------------------------------------- legacy count helpers (kept: used by tests and older callers)
def local_counts(outdir: Path) -> dict:
    return {k: v["reads"] for k, v in load_side(outdir)["samples"].items()}


def illumina_counts(outdir: Path) -> tuple[dict, int | None]:
    s = load_side(outdir)
    if "Demultiplex_Stats.csv" not in s["files"]:
        raise FileNotFoundError(f"{Path(outdir) / 'Demultiplex_Stats.csv'} not found (it is downloaded with the BCL Convert output)")
    return {k: v["reads"] for k, v in s["samples"].items()}, s["und"]


def _corr(x, y):
    n = len(x)
    if n < 3:
        return None
    mx, my = sum(x) / n, sum(y) / n
    sxx, syy = sum((a - mx) ** 2 for a in x), sum((b - my) ** 2 for b in y)
    if sxx == 0 or syy == 0:
        return None
    return sum((a - mx) * (b - my) for a, b in zip(x, y)) / math.sqrt(sxx * syy)


def compare_counts(local: dict, ill: dict, tol_pct: float = 1.0, min_reads: int = 100) -> dict:
    ids = sorted(set(local) | set(ill))
    rows = []
    for s in ids:
        a, b = local.get(s), ill.get(s)
        if a is None and b == 0:      # a sample with no reads may be absent from one side's table: 0 vs missing agree
            a = 0
        if b is None and a == 0:
            b = 0
        d = None if a is None or b is None else (a - b)
        pct = None if d is None or max(a, b) == 0 else 100 * d / max(a, b)
        rows.append({"sample": s, "local": a, "illumina": b, "diff": d, "pct_diff": None if pct is None else round(pct, 3)})
    both = [r for r in rows if r["local"] is not None and r["illumina"] is not None]
    big = [r for r in both if r["pct_diff"] is not None and abs(r["pct_diff"]) > tol_pct and max(r["local"], r["illumina"]) >= min_reads]
    tl, ti = sum(r["local"] for r in both), sum(r["illumina"] for r in both)
    return {"rows": rows, "n_both": len(both), "only_local": [r["sample"] for r in rows if r["illumina"] is None],
            "only_illumina": [r["sample"] for r in rows if r["local"] is None], "total_local": tl, "total_illumina": ti,
            "total_pct_diff": round(100 * (tl - ti) / max(tl, ti), 4) if max(tl, ti) else 0.0,
            "pearson_r": _corr([r["local"] for r in both], [r["illumina"] for r in both]),
            "n_outliers": len(big), "outliers": [r["sample"] for r in big], "tol_pct": tol_pct}


def _first_reads(path: Path, n: int):
    out = []
    with gzip.open(path, "rt") as f:
        while len(out) < n:
            h = f.readline()
            if not h:
                break
            s = f.readline().strip()
            f.readline(); f.readline()
            out.append(s)
    return out


def compare_deep(local_dir: Path, ill_dir: Path, samples, n: int = 1000) -> dict:
    same = tot = 0
    per = {}
    for s in samples:
        for mate in (1, 2):
            a, b = Path(local_dir) / f"{s}_R{mate}.fastq.gz", Path(ill_dir) / f"{s}_R{mate}.fastq.gz"
            if not (a.exists() and b.exists()):
                continue
            ra, rb = _first_reads(a, n), _first_reads(b, n)
            k = min(len(ra), len(rb))
            eq = sum(1 for i in range(k) if ra[i] == rb[i])
            same += eq; tot += k
            per[f"{s}_R{mate}"] = (eq, k)
    return {"reads_compared": tot, "identical": same, "identical_pct": round(100 * same / tot, 4) if tot else None,
            "samples_compared": len({k.rsplit('_R', 1)[0] for k in per}),
            "samples_with_difference": sorted({k.rsplit("_R", 1)[0] for k, (e, t) in per.items() if e != t})}


# ---------------------------------------------------------------- the full comparison
def _chk(name, status, value, threshold, note=""):
    return {"name": name, "status": status, "value": value, "threshold": threshold, "note": note}


def _grade(v, ok, warn):
    return "pass" if v <= ok else "warn" if v <= warn else "fail"


def full_compare(local_dir: Path, ill_dir: Path, deep: int = 0, tol_pct: float = 1.0, min_reads: int = 100) -> dict:
    L, I = load_side(local_dir), load_side(ill_dir)
    if "Demultiplex_Stats.csv" not in I["files"]:
        raise FileNotFoundError(f"Illumina's Demultiplex_Stats.csv was not found under {ill_dir} (it is downloaded with the BCL Convert output)")
    lc = {k: v["reads"] for k, v in L["samples"].items()}
    ic = {k: v["reads"] for k, v in I["samples"].items()}
    cc = compare_counts(lc, ic, tol_pct, min_reads)
    res = dict(cc)
    res["illumina_undetermined"] = I["und"]
    checks = []
    # samples
    miss = len(cc["only_local"]) + len(cc["only_illumina"])
    checks.append(_chk("Same samples on both sides", "pass" if not miss else "fail", f"{cc['n_both']} shared, {len(cc['only_local'])} only local, {len(cc['only_illumina'])} only Illumina", "0 missing"))
    # assigned reads
    a = abs(cc["total_pct_diff"])
    checks.append(_chk("Total assigned reads", _grade(a, 0.1, 1.0), f"local {cc['total_local']:,} vs Illumina {cc['total_illumina']:,} ({cc['total_pct_diff']}%)", "<= 0.1% pass, <= 1% warn"))
    checks.append(_chk("Per-sample read counts", "pass" if cc["n_outliers"] == 0 else "warn" if cc["n_outliers"] <= 2 else "fail",
                       f"{cc['n_outliers']} sample(s) differ by > {tol_pct}% (Pearson r {None if cc['pearson_r'] is None else round(cc['pearson_r'], 6)})", "0 outliers", ", ".join(cc["outliers"][:12])))
    # undetermined
    if L["total"] and I["total"] and L["und"] is not None and I["und"] is not None:
        pl, pi = 100 * L["und"] / L["total"], 100 * I["und"] / I["total"]
        res["undetermined"] = {"local_pct": round(pl, 4), "illumina_pct": round(pi, 4)}
        checks.append(_chk("Undetermined reads", _grade(abs(pl - pi), 0.1, 1.0), f"local {pl:.3f}% vs Illumina {pi:.3f}% of passing-filter reads", "<= 0.1 pp pass, <= 1 pp warn"))
    else:
        checks.append(_chk("Undetermined reads", "skipped", "no Undetermined row on one side", ""))
    # mismatch composition
    if any(s["perfect"] + s["one"] for s in L["samples"].values()) and any(s["perfect"] + s["one"] for s in I["samples"].values()):
        def comp(side):
            tot = sum(s["reads"] for s in side["samples"].values())
            return (100 * sum(s["perfect"] for s in side["samples"].values()) / tot if tot else 0, 100 * sum(s["one"] for s in side["samples"].values()) / tot if tot else 0)
        (pp, po), (ip, io) = comp(L), comp(I)
        res["mismatch"] = {"local_perfect_pct": round(pp, 4), "illumina_perfect_pct": round(ip, 4), "local_one_pct": round(po, 4), "illumina_one_pct": round(io, 4)}
        checks.append(_chk("Index mismatch composition", _grade(abs(pp - ip), 0.5, 2.0), f"perfect: local {pp:.2f}% vs Illumina {ip:.2f}%; one mismatch: {po:.2f}% vs {io:.2f}%", "<= 0.5 pp pass, <= 2 pp warn"))
    else:
        checks.append(_chk("Index mismatch composition", "skipped", "perfect/one-mismatch counts missing on one side", ""))
    # quality
    if L["quality"] and I["quality"]:
        def qtot(side):
            y = sum(q["yield"] for q in side["quality"].values())
            return (100 * sum(q["q30"] for q in side["quality"].values()) / y if y else 0, sum(q["qsum"] for q in side["quality"].values()) / y if y else 0, y)
        (lq30, lmq, ly), (iq30, imq, iy) = qtot(L), qtot(I)
        per = []
        for s in set(L["quality"]) & set(I["quality"]):
            a_, b_ = L["quality"][s], I["quality"][s]
            if a_["yield"] and b_["yield"]:
                per.append(abs(100 * a_["q30"] / a_["yield"] - 100 * b_["q30"] / b_["yield"]))
        res["quality"] = {"local_q30": round(lq30, 3), "illumina_q30": round(iq30, 3), "local_mean_q": round(lmq, 3), "illumina_mean_q": round(imq, 3),
                          "max_sample_q30_diff": round(max(per), 3) if per else None, "yield_local": ly, "yield_illumina": iy}
        checks.append(_chk("Quality (% Q30, mean score)", _grade(max(abs(lq30 - iq30), abs(lmq - imq)), 1.0, 3.0),
                           f"% Q30 local {lq30:.2f} vs Illumina {iq30:.2f}; mean Q {lmq:.2f} vs {imq:.2f}; worst sample {max(per):.2f} pp" if per else f"% Q30 {lq30:.2f} vs {iq30:.2f}",
                           "<= 1 pp pass, <= 3 pp warn", "Illumina counts the passing-filter bases of every cycle; small differences come from no-call handling."))
    else:
        checks.append(_chk("Quality (% Q30, mean score)", "skipped", "Quality_Metrics.csv missing on one side", ""))
    # unknown barcodes
    if L["unknown"] and I["unknown"]:
        def top(side, k=10, flip=False):
            return {(a_, _rc(b_) if flip else b_): n for n, a_, b_ in side["unknown"][:k]}
        la = top(L)
        best = None
        for flip in (False, True):
            ia = top(I, 10, flip)
            inter = set(la) & set(ia)
            jac = len(inter) / len(set(la) | set(ia)) if (la or ia) else 0
            if best is None or jac > best[0]:
                best = (jac, flip, inter, ia)
        jac, flip, inter, ia = best
        res["unknown"] = {"jaccard_top10": round(jac, 3), "index2_reverse_complemented_to_match": flip, "shared": len(inter),
                          "local_top": [(a_, b_, n) for n, a_, b_ in L["unknown"][:5]], "illumina_top": [(a_, b_, n) for n, a_, b_ in I["unknown"][:5]]}
        checks.append(_chk("Most frequent unknown barcodes (top 10)", "pass" if jac >= 0.7 else "warn" if jac >= 0.4 else "fail",
                           f"{len(inter)} of 10 shared (Jaccard {jac:.2f}){'; index 2 orientation differs, matched after reverse-complement' if flip else ''}", ">= 0.7 pass, >= 0.4 warn"))
    else:
        checks.append(_chk("Most frequent unknown barcodes (top 10)", "skipped", "Top_Unknown_Barcodes.csv missing on one side", ""))
    # hopping (informational)
    if L["hop"] is not None and I["hop"] is not None:
        res["hopping"] = {"local": L["hop"], "illumina": I["hop"]}
        checks.append(_chk("Index hopping (informational)", "info", f"local {L['hop']:,} reads vs Illumina {I['hop']:,} reads with a mixed i7/i5 pair",
                           "no threshold", "Definitions can differ (which combinations are 'expected'); a large gap is worth reading in the reports."))
    else:
        checks.append(_chk("Index hopping (informational)", "skipped", "Index_Hopping_Counts.csv missing on one side", ""))
    # read identity
    if deep:
        d = compare_deep(local_dir, ill_dir, [r["sample"] for r in cc["rows"] if r["local"] and r["illumina"]], deep)
        res["deep"] = d
        if d["reads_compared"]:
            checks.append(_chk(f"Read identity (first {deep} reads per sample)", "pass" if d["identical_pct"] >= 99.99 else "warn" if d["identical_pct"] >= 99 else "fail",
                               f"{d['identical_pct']}% of {d['reads_compared']:,} reads identical across {d['samples_compared']} sample(s)", ">= 99.99% pass, >= 99% warn",
                               "Sequence only. Valid when both sides processed the same clusters in the same order."))
        else:
            checks.append(_chk(f"Read identity (first {deep} reads per sample)", "skipped", "no sample has FASTQ files on both sides", ""))
    else:
        checks.append(_chk("Read identity", "skipped", "not requested", ""))
    res["checks"] = checks
    sts = [c["status"] for c in checks]
    # A check that could not run is not agreement. The per-sample read-count comparison is the
    # substantive check; without it (or with other checks skipped) the verdict is INCOMPLETE,
    # never AGREE, so a comparison run against missing reports cannot read as "all good".
    skipped = [c["name"] for c in checks if c["status"] == "skipped"]
    decisive = [c for c in checks if c["name"].startswith("Per-sample read counts")]
    ran_decisive = bool(decisive) and all(c["status"] != "skipped" for c in decisive)
    if "fail" in sts:
        res["verdict"] = "DIFFERENT"
    elif skipped or not ran_decisive:
        res["verdict"] = "INCOMPLETE"
    elif "warn" in sts:
        res["verdict"] = "REVIEW"
    else:
        res["verdict"] = "AGREE"
    res["skipped_checks"] = skipped
    res["verdict_text"] = {
        "AGREE": "The two demultiplexers agree, and every check could be run.",
        "REVIEW": "Mostly consistent, with warnings worth reading.",
        "INCOMPLETE": ("Not all checks could be run"
                       + (f" ({len(skipped)} skipped: " + "; ".join(skipped[:4]) + ")" if skipped else "")
                       + ". The comparison neither confirms nor refutes agreement: supply the missing "
                         "reports or FASTQ files and run it again."),
        "DIFFERENT": "A check failed: the two demultiplexers disagree. Look at sample-sheet orientation, cycles and index settings.",
    }[res["verdict"]]
    res["files"] = {"local": L["files"], "illumina": I["files"]}
    return res


def run(local_dir: Path, ill_dir: Path, out_dir: Path, deep: int = 0, tol_pct: float = 1.0, min_reads: int = 100) -> dict:
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    res = full_compare(local_dir, ill_dir, deep, tol_pct, min_reads)
    with open(out_dir / "demux_comparison.tsv", "w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["sample", "local", "illumina", "diff", "pct_diff"], delimiter="\t")
        w.writeheader(); w.writerows(res["rows"])
    (out_dir / "demux_comparison.json").write_text(json.dumps({k: v for k, v in res.items() if k != "rows"}, indent=1, default=str), encoding="utf-8")
    sym = {"pass": "PASS", "warn": "WARN", "fail": "FAIL", "skipped": "skipped", "info": "info"}
    lines = ["# Local demultiplexer vs Illumina BCL Convert", "", f"**Verdict: {res['verdict']}**: {res['verdict_text']}", "",
             "| Check | Result | Measured | Threshold |", "|---|---|---|---|"]
    for c in res["checks"]:
        lines.append(f"| {c['name']} | {sym[c['status']]} | {c['value']} | {c['threshold']} |")
    lines += ["", "Differences of a few reads per sample are expected (no-call handling and index tie rules differ); large or systematic "
              "differences point at a sample-sheet, index-orientation or cycle problem on one side."]
    notes = [c for c in res["checks"] if c.get("note")]
    if notes:
        lines += ["", "Notes:"] + [f"- {c['name']}: {c['note']}" for c in notes]
    (out_dir / "demux_comparison.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    return res
