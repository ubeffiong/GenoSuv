"""Sentences generated from a panel's own numbers, for any panel that carries a `table` (every ok panel does).

`analyse(table)` looks at the table's shape (counts by group, a time series, estimates with intervals, a matrix, paired numbers, ...) and returns a
neutral description with the exact n and, where the maths allows, an interval. It never says "significant", never claims a cause, and says when a
number is withheld by the small-cell rule. Panels whose meaning needs more than the table register their own `reading` in the pack's registry.

Everything here is deterministic: the same table gives the same sentences.
"""
from __future__ import annotations

import math
import re

# ---------------------------------------------------------------- values
_NUM = re.compile(r"^\s*[-+]?\d[\d,]*(\.\d+)?(e[-+]?\d+)?\s*%?\s*$", re.I)
_SUPP = re.compile(r"^\s*<\s*\d+\s*$")


def num(v):
    if v is None or isinstance(v, bool):
        return None
    if isinstance(v, (int, float)):
        return float(v) if math.isfinite(float(v)) else None
    s = str(v)
    if _NUM.match(s):
        try:
            return float(s.replace(",", "").replace("%", "").strip())
        except ValueError:
            return None
    return None


def is_suppressed(v) -> bool:
    return isinstance(v, str) and bool(_SUPP.match(v))


def n_fmt(x) -> str:
    if x is None:
        return "?"
    if abs(x - round(x)) < 1e-9:
        return f"{int(round(x)):,}"
    return f"{x:.3g}" if abs(x) < 10 else f"{x:,.1f}"


def v_fmt(x, d=2) -> str:
    if x is None:
        return "?"
    if abs(x) >= 1000:
        return f"{x:,.0f}"
    if abs(x) >= 100:
        return f"{x:.0f}"
    if abs(x) >= 10:
        return f"{x:.1f}"
    t = f"{x:.{d}f}"
    return t.rstrip("0").rstrip(".") if "." in t else t


def pct(p, d=None) -> str:
    v = 100 * p
    d = (1 if v < 10 else 0) if d is None else d
    return f"{v:.{d}f}%"


def wilson(k, n, z=1.96):
    if not n:
        return None
    p = k / n
    den = 1 + z * z / n
    c = (p + z * z / (2 * n)) / den
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    return max(0.0, c - h), min(1.0, c + h)


def pearson(xs, ys):
    n = len(xs)
    if n < 4:
        return None
    mx, my = sum(xs) / n, sum(ys) / n
    sxx = sum((x - mx) ** 2 for x in xs)
    syy = sum((y - my) ** 2 for y in ys)
    if sxx <= 0 or syy <= 0:
        return None
    r = sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / math.sqrt(sxx * syy)
    r = max(-0.999999, min(0.999999, r))
    if n < 8:
        return r, None, None
    z, se = math.atanh(r), 1 / math.sqrt(n - 3)
    return r, math.tanh(z - 1.96 * se), math.tanh(z + 1.96 * se)


def median(a):
    a = sorted(a)
    n = len(a)
    return None if not n else (a[n // 2] if n % 2 else (a[n // 2 - 1] + a[n // 2]) / 2)


# ---------------------------------------------------------------- column roles
COUNT_RE = re.compile(r"^(n|genomes?|samples?|pairs|records?|tips|count|cases|oligos?|sequences|events|carriers?|n_\w+|\w+ n|total|number.*)$", re.I)
PCT_RE = re.compile(r"(%|percent|share|fraction|proportion|filled|\bpct\b)", re.I)
LO_RE = re.compile(r"^(lower|lo|low|ci[ _]?low\w*|ci[ _]?lo|lower[ _]?\w*|\w+[ _]lo|\w+ lower|\w+ 5th|5th|2\.5th)$", re.I)
HI_RE = re.compile(r"^(upper|hi|high|ci[ _]?high\w*|ci[ _]?hi|upper[ _]?\w*|\w+[ _]hi|\w+ upper|\w+ 95th|95th|97\.5th)$", re.I)
POOLED_RE = re.compile(r"^(other|others|other places|unknown|below k|pooled|<\s*\d+|\(blank\)|\(.*pooled.*\))", re.I)


def unit_of(col) -> str:
    n = str(col["name"]).strip().lower()
    return "records" if n in ("n", "total", "count") or n.startswith("n_") else n


TIME_RE = re.compile(r"^(period|month|quarter|year|week|date|time|calendar)\b", re.I)
POINT_RE = re.compile(r"^(slope|estimate|or|odds ratio|effect|difference|mean difference|log[- ]odds|beta|coefficient|rate|growth|r|mean|median)\b", re.I)
RATIO_RE = re.compile(r"(odds|\bor\b|ratio|fold)", re.I)


def _cols(table):
    cols = list(table.get("columns") or [])
    rows = table.get("rows") or []
    info = []
    for j, c in enumerate(cols):
        vals = [r[j] if j < len(r) else "" for r in rows]
        nums = [num(v) for v in vals]
        k = sum(1 for x in nums if x is not None)
        supp = sum(1 for v in vals if is_suppressed(v))
        filled = sum(1 for v in vals if str(v).strip() != "")
        info.append({"name": str(c), "j": j, "vals": vals, "nums": nums, "numeric": filled > 0 and (k + supp) / max(filled, 1) >= 0.6 and k > 0, "supp": supp})
    return info


def _label(rows, info):
    for c in info:
        if not c["numeric"]:
            return c
    return None


# ---------------------------------------------------------------- shapes
KV_FIRST = {"item", "setting", "field", "metric", "name", "parameter", "statistic"}
KV_SECOND = {"value", "value used", "count", "result", "rows"}


def analyse(table: dict) -> dict:
    """{shape, n, sentences[], suppressed} from a panel's table. The sentences are neutral and carry the exact n."""
    cols = table.get("columns") or []
    rows = table.get("rows") or []
    out = {"shape": "empty", "n": len(rows), "sentences": [], "suppressed": 0}
    if not rows or not cols:
        return out
    info = _cols(table)
    out["suppressed"] = sum(c["supp"] for c in info)
    first = info[0]
    numeric = [c for c in info if c["numeric"]]
    if len(cols) in (2, 3) and first["name"].strip().lower() in KV_FIRST and str(cols[1]).strip().lower() in KV_SECOND:
        out["shape"] = "kv"
        shown = "; ".join(f"{r[0]}: {r[1]}" for r in rows[:5] if len(r) > 1 and str(r[1]).strip() != "")
        out["sentences"] = [f"{len(rows)} item{'s' if len(rows) != 1 else ''} listed: {shown}" + (" and more." if len(rows) > 5 else ".")]
        return out
    # a matrix: first header holds a backslash or slash, e.g. "S \ L", "From \ To"
    if re.search(r"[\\/]", first["name"]) and len(numeric) >= 2 and len(numeric) == len(info) - 1:
        out["shape"] = "matrix"
        out["sentences"] = _matrix(info, rows)
    elif TIME_RE.match(first["name"]) and numeric:
        out["shape"] = "series"
        out["sentences"] = _series(info, rows)
    elif _effect_cols(info):
        out["shape"] = "effects"
        out["sentences"] = _effects(info, rows)
    else:
        cnt = next((c for c in numeric if COUNT_RE.match(c["name"].strip())), None)
        lab = _label(rows, info)
        cats = [c for c in numeric if c is not cnt and not PCT_RE.search(c["name"]) and not COUNT_RE.match(c["name"].strip())]
        if lab and cnt and len(cats) >= 2 and _additive(cnt, cats, len(rows)):
            out["shape"] = "wide_composition"
            out["sentences"] = _wide(lab, cnt, cats, rows)
        elif lab and cnt:
            out["shape"] = "composition"
            out["sentences"] = _composition(lab, cnt, rows, info)
        elif len(numeric) >= 2 and len(rows) >= 8 and not lab:
            out["shape"] = "paired"
            out["sentences"] = _paired(numeric, rows)
        elif numeric:
            out["shape"] = "values"
            out["sentences"] = _values(lab, numeric, rows)
        else:
            out["shape"] = "list"
            out["sentences"] = _list(info, rows)
    if out["suppressed"]:
        out["sentences"].append(f"{out['suppressed']} cell{'s are' if out['suppressed'] != 1 else ' is'} withheld by the small-cell rule, so shown totals may not add up.")
    return out


def _additive(cnt, cats, nrows) -> bool:
    ok_rows = 0
    for i in range(nrows):
        t = cnt["nums"][i]
        s = sum((c["nums"][i] or 0) for c in cats)
        if t is not None and t > 0 and abs(s - t) <= max(1.0, 0.02 * t):
            ok_rows += 1
    return ok_rows >= max(1, math.ceil(0.7 * nrows))


def _composition(lab, cnt, rows, info):
    pairs = [(lab["vals"][i], cnt["nums"][i]) for i in range(len(rows)) if cnt["nums"][i] is not None]
    total = sum(v for _, v in pairs)
    if not pairs or total <= 0:
        return [f"{len(rows)} row{'s' if len(rows) != 1 else ''}; no counts to summarise."]
    pairs.sort(key=lambda t: -t[1])
    named = [t for t in pairs if not POOLED_RE.match(str(t[0]).strip())] or pairs
    top, tv = named[0]
    lo_hi = wilson(tv, total)
    s = [f"{n_fmt(total)} {unit_of(cnt)} in total across {len(pairs)} group{'s' if len(pairs) != 1 else ''}; the largest is {top} with {n_fmt(tv)} ({pct(tv / total)}"
         + (f", 95% CI {pct(lo_hi[0])} to {pct(lo_hi[1])}" if lo_hi and total >= 10 else "") + ")."]
    if len(named) > 1:
        bot, bv = named[-1]
        s.append(f"The smallest named group is {bot} with {n_fmt(bv)} ({pct(bv / total)}).")
    pooled = [t for t in pairs if t not in named]
    if pooled:
        s.append(f"Pooled or unlabelled groups hold {n_fmt(sum(v for _, v in pooled))} ({pct(sum(v for _, v in pooled) / total)}).")
    return s


def _wide(lab, cnt, cats, rows):
    total = sum(v for v in cnt["nums"] if v is not None)
    sums = {c["name"]: sum(v for v in c["nums"] if v is not None) for c in cats}
    ranked = sorted(sums.items(), key=lambda t: -t[1])
    named = [t for t in ranked if not POOLED_RE.match(t[0].strip())] or ranked
    top, tv = named[0]
    ci = wilson(tv, total)
    s = [f"Across {n_fmt(total)} {unit_of(cnt)} in {len(rows)} row{'s' if len(rows) != 1 else ''}, {top} is the largest category with {n_fmt(tv)} ({pct(tv / total)}"
         + (f", 95% CI {pct(ci[0])} to {pct(ci[1])}" if ci and total >= 10 else "") + ")."]
    big = max(range(len(rows)), key=lambda i: cnt["nums"][i] or 0)
    bt = cnt["nums"][big] or 0
    if bt and len(rows) > 1:
        lead = max([c for c in cats if not POOLED_RE.match(c["name"].strip())] or cats, key=lambda c: c["nums"][big] or 0)
        s.append(f"The largest row is {lab['vals'][big]} with {n_fmt(bt)} ({pct(bt / total)} of all); its most common category is {lead['name']} ({pct((lead['nums'][big] or 0) / bt)}).")
    return s


def _series(info, rows):
    tcol = info[0]
    num_cols = [c for c in info[1:] if c["numeric"]]
    cnt = next((c for c in num_cols if COUNT_RE.match(c["name"].strip())), None)
    cats = [c for c in num_cols if c is not cnt and not PCT_RE.search(c["name"])]
    labels = [str(v) for v in tcol["vals"]]
    if cnt and len(cats) >= 2 and _additive(cnt, cats, len(rows)):
        ranked = sorted([c for c in cats if not POOLED_RE.match(c["name"].strip())] or cats, key=lambda c: -sum(v or 0 for v in c["nums"]))
        top = ranked[0]
        i0 = next((i for i in range(len(rows)) if (cnt["nums"][i] or 0) > 0), 0)
        i1 = max(i for i in range(len(rows)) if (cnt["nums"][i] or 0) > 0) if any((cnt["nums"][i] or 0) > 0 for i in range(len(rows))) else len(rows) - 1
        s0, s1 = (top["nums"][i0] or 0) / (cnt["nums"][i0] or 1), (top["nums"][i1] or 0) / (cnt["nums"][i1] or 1)
        w0, w1 = wilson(top["nums"][i0] or 0, cnt["nums"][i0] or 0), wilson(top["nums"][i1] or 0, cnt["nums"][i1] or 0)
        s = [f"{n_fmt(sum(v or 0 for v in cnt['nums']))} {unit_of(cnt)} in total over {len(rows)} periods. {top['name']} is the most common overall; its share goes from {pct(s0)} in {labels[i0]} (n = {n_fmt(cnt['nums'][i0])}"
             + (f", CI {pct(w0[0])} to {pct(w0[1])}" if w0 and (cnt['nums'][i0] or 0) >= 10 else "") + f") to {pct(s1)} in {labels[i1]} (n = {n_fmt(cnt['nums'][i1])}"
             + (f", CI {pct(w1[0])} to {pct(w1[1])}" if w1 and (cnt['nums'][i1] or 0) >= 10 else "") + ")."]
        if (cnt["nums"][i0] or 0) < 10 or (cnt["nums"][i1] or 0) < 10:
            s.append("At least one of those two periods has fewer than 10 records, so the change is uncertain.")
        return s
    main = cnt or (num_cols[0] if num_cols else None)
    if not main:
        return [f"{len(rows)} periods."]
    pts = [(labels[i], main["nums"][i]) for i in range(len(rows)) if main["nums"][i] is not None]
    if not pts:
        return [f"{len(rows)} periods."]
    hi = max(pts, key=lambda t: t[1])
    lo = min(pts, key=lambda t: t[1])
    s = [f"{main['name']} over {len(pts)} periods: first {n_fmt(pts[0][1])} ({pts[0][0]}), last {n_fmt(pts[-1][1])} ({pts[-1][0]}); highest {n_fmt(hi[1])} in {hi[0]}, lowest {n_fmt(lo[1])} in {lo[0]}."]
    if cnt is main:
        s[0] = s[0] + f" Total {n_fmt(sum(v for _, v in pts))}."
    return s


def _effect_cols(info):
    names = [c["name"] for c in info]
    lo = next((c for c in info if c["numeric"] and LO_RE.match(c["name"].strip())), None)
    hi = next((c for c in info if c["numeric"] and HI_RE.match(c["name"].strip())), None)
    if not (lo and hi):
        return None
    pt = next((c for c in info if c["numeric"] and c is not lo and c is not hi and POINT_RE.match(c["name"].strip())), None)
    if pt is None:
        j = lo["j"] - 1
        pt = info[j] if j >= 0 and info[j]["numeric"] else None
    return (pt, lo, hi) if pt else None


def _effects(info, rows):
    pt, lo, hi = _effect_cols(info)
    lab = _label(rows, info)
    ratio = bool(RATIO_RE.search(pt["name"]))
    null = 1.0 if ratio else 0.0
    k = len(rows)
    items = []
    for i in range(k):
        e, a, b = pt["nums"][i], lo["nums"][i], hi["nums"][i]
        if e is None or a is None or b is None:
            continue
        items.append((lab["vals"][i] if lab else f"row {i + 1}", e, a, b))
    if not items:
        return [f"{k} estimates, none with an interval."]
    excl = [t for t in items if t[2] > null or t[3] < null]
    big = max(items, key=lambda t: abs(math.log(t[1]) if ratio and t[1] > 0 else t[1] - null))
    s = [f"{len(items)} estimate{'s' if len(items) != 1 else ''}; {len(excl)} interval{'s' if len(excl) != 1 else ''} {'exclude' if len(excl) != 1 else 'excludes'} {n_fmt(null)}."
         f" The largest is {big[0]}: {v_fmt(big[1])} (95% interval {v_fmt(big[2])} to {v_fmt(big[3])}), and this interval {'excludes' if (big[2] > null or big[3] < null) else 'includes'} {n_fmt(null)}."]
    if len(items) > 4:
        s.append("Many intervals are shown at once, so a few can exclude the null by chance alone.")
    return s


def _matrix(info, rows):
    labels = [str(v) for v in info[0]["vals"]]
    cols = info[1:]
    cells = []
    for i in range(len(rows)):
        for c in cols:
            v = c["nums"][i]
            if v is not None:
                cells.append((labels[i], c["name"], v))
    total = sum(v for *_, v in cells)
    if total <= 0:
        return ["The matrix has no counts."]
    names = {c["name"] for c in cols}
    diag = sum(v for a, b, v in cells if a == b)
    s = []
    if names & set(labels):
        ci = wilson(diag, total)
        s.append(f"{n_fmt(diag)} of {n_fmt(total)} ({pct(diag / total)}"
                 + (f", 95% CI {pct(ci[0])} to {pct(ci[1])}" if ci and total >= 10 else "") + ") fall on the diagonal, where the row and column categories agree.")
        off = [(a, b, v) for a, b, v in cells if a != b and v > 0]
        if off:
            a, b, v = max(off, key=lambda t: t[2])
            s.append(f"The largest off-diagonal cell is {a} to {b} with {n_fmt(v)}.")
    else:
        a, b, v = max(cells, key=lambda t: t[2])
        s.append(f"{n_fmt(total)} in total; the largest cell is {a} to {b} with {n_fmt(v)} ({pct(v / total)}).")
    return s


def _paired(numeric, rows):
    a, b = numeric[0], numeric[1]
    pts = [(a["nums"][i], b["nums"][i]) for i in range(len(rows)) if a["nums"][i] is not None and b["nums"][i] is not None]
    if len(pts) < 4:
        return [f"{len(pts)} complete pairs, too few to describe a relationship."]
    r = pearson([p[0] for p in pts], [p[1] for p in pts])
    if r is None:
        return [f"{len(pts)} points; one of the two variables does not vary."]
    s = f"{len(pts)} points: {a['name']} (median {v_fmt(median([p[0] for p in pts]))}) against {b['name']} (median {v_fmt(median([p[1] for p in pts]))}); Pearson r = {r[0]:.2f}"
    s += f" (95% CI {r[1]:.2f} to {r[2]:.2f})." if r[1] is not None else " (too few points for an interval)."
    return [s, "A correlation describes how two columns move together; moving together does not show why."]


YEAR_RE = re.compile(r"year|date", re.I)


def _plain(x) -> str:
    return f"{x:.1f}".rstrip("0").rstrip(".") if x is not None else "?"


def _values(lab, numeric, rows):
    out = []
    for main in numeric[:2]:
        n_fmt = _plain if YEAR_RE.search(main["name"]) else globals()["n_fmt"]
        v_fmt = _plain if YEAR_RE.search(main["name"]) else globals()["v_fmt"]
        pts = [(lab["vals"][i] if lab else f"row {i + 1}", main["nums"][i]) for i in range(len(rows)) if main["nums"][i] is not None]
        if not pts:
            continue
        hi = max(pts, key=lambda t: t[1])
        lo = min(pts, key=lambda t: t[1])
        out.append(f"{main['name']} over {len(pts)} row{'s' if len(pts) != 1 else ''}: median {v_fmt(median([v for _, v in pts]))}, highest {n_fmt(hi[1])} ({hi[0]}), lowest {n_fmt(lo[1])} ({lo[0]}).")
    return out or [f"{len(rows)} rows."]


def _list(info, rows):
    cat = next((c for c in info if not c["numeric"]), info[0])
    counts: dict = {}
    for v in cat["vals"]:
        v = str(v).strip() or "(blank)"
        counts[v] = counts.get(v, 0) + 1
    ranked = sorted(counts.items(), key=lambda t: -t[1])
    top = ", ".join(f"{k} ({n})" for k, n in ranked[:3])
    return [f"{len(rows)} row{'s' if len(rows) != 1 else ''}; most frequent in '{cat['name']}': {top}."]


# ---------------------------------------------------------------- default text by shape and renderer
SIGNIFICANCE = {
    "composition": ["Shares come with Wilson 95% intervals that treat the records as a simple random sample: they describe counting noise, not sampling bias (who got sequenced).",
                    "A difference between two shares is only worth discussing when their intervals do not overlap and both groups have at least the minimum n for this panel."],
    "wide_composition": ["Shares come with Wilson 95% intervals that treat the records as a simple random sample: they describe counting noise, not sampling bias (who got sequenced).",
                         "Rows with few records give wide, unstable shares; compare rows only when each has at least the minimum n."],
    "series": ["Change between two periods is read together with the number of records in each: a share based on fewer than 10 records can move a lot by chance.",
               "A rise or fall is a description of the sequenced samples, not of how many people were infected."],
    "effects": ["Read an estimate with its interval: an interval that includes the null value (0 for differences and slopes, 1 for ratios) means the data do not rule it out, not that there is no effect.",
                "When many intervals are shown, a few will exclude the null by chance; treat single exceptions as leads."],
    "matrix": ["Cells on the diagonal are agreement; off-diagonal cells are disagreement worth a look, not a verdict.",
               "Small counts in a cell are unstable; withheld cells are not zero."],
    "paired": ["A correlation coefficient is shown with a Fisher-z 95% interval when there are at least 8 points; a wide interval means the relationship is poorly determined.",
               "Correlation is not causation, and a few extreme points can drive r."],
    "values": ["Values are shown as computed; compare them with the thresholds named in 'How it is computed' where there are any."],
    "kv": ["The values are listed as computed; compare them with the thresholds named under 'How it is computed' where there are any."],
    "list": ["This panel lists records; there is no statistic to interpret beyond the counts."],
    "empty": [],
}

TYPE_HOW = {
    "heat": "Each cell is one value from the table below; darker means a larger value. Rows and columns are the two groupings named on the axes.",
    "matrix": "Each cell counts records that fall in the row category and the column category together.",
    "tree": "The tree is read from the tree file written by the pipeline and drawn as a rectangular tree; branch lengths are in substitutions per site unless a date axis is shown.",
    "scatter": "Each point is one record; the two axes are the columns named on them.",
    "forest": "Each row is an estimate with its 95% interval; the line marks the null value.",
    "bars": "Each bar is one row of the table below.",
    "table": "The table lists the records exactly as computed.",
    "hist": "Records are counted into bins along the horizontal axis; the bar height is the count in each bin.",
    "tiles": "Each tile is one place; its colour or label summarises the records from that place. Positions are a layout, not geography.",
    "module": "These cards show result files written by an optional pipeline step, as the step wrote them.",
    "dotwhisker": "Each row is one estimate: the dot is the value and the line through it is its 95% interval. The number beside it is how many records the estimate rests on.",
    "funnel": "Each bar is a step, drawn as a share of the first step; the difference between two bars is how many records were lost between them.",
    "ctsummary": "The cards hold the agreement statistics; the strip below draws the mean difference between the two targets and the range where most differences fall.",
    "delaydist": "The cards hold the median and the middle half of the delays; the bars below count the records in each band of days.",
    "metadata_table": "The first table counts how often each field is recorded; the second counts records that are missing exactly the same set of fields.",
    "pipeperf": "The cards summarise the whole run; the chart below ranks processes by how long their slower tasks took.",
    "plan": "The bar shows how the stages of this run were split between selected, skipped and unavailable; the table lists each stage.",
    "demux": "Each bar is one library, sorted largest first; the dashed line is the share each library would hold if the run were loaded evenly.",
    "qcdist": "Each row is one measure across the samples: the box is the middle half, the line in it the median, the whiskers the 10th to 90th percentile.",
    "amr_inputs": "The first table lists what was screened; the others list the files that were read and any rows that could not be used.",
    "covtrack": "The reference runs along the horizontal axis; each bar is a stretch of it, split into the share of genomes that called it, masked it or stopped before it.",
    "nndist": "Each bar counts the genomes whose nearest comparable relative differs at that many positions.",
    "clusterscan": "Each line is one linkage rule; the horizontal axis is the threshold and the vertical axis the number of groups it produces.",
    "pg_intro": "Each place has two bars: the genomes sequenced there, and the fewest arrivals the tree needs to explain them.",
    "pg_stability": "Each bar is one movement between places, drawn as the share of balanced repeats in which it appeared.",
    "pg_cards": "Each card is one cluster: the filled marks are the evidence this run holds for it.",
    "amr_catalogue": "The first table says what this run has; the second lists the public databases a catalogue can come from, with their licences.",
    "amr_track": "The protein runs along the axis: regions above it, a lollipop per marker showing carriers over readable genomes, and the readable fraction underneath.",
    "amr_grid": "Rows are markers and columns are groups; each cell is carriers over readable genomes in that group, in whichever view is selected.",
    "amr_novel": "Each bar is one residue of the screened regions; the band underneath is how many genomes could read it, and opening one shows the residues seen there.",
    "amr_minor": "Bars for how many samples could be assessed, bands for the frequencies seen, and curves for what a given depth could have found at all.",
    "amr_spread": "Each lineage row is a carrier share with its interval; the dumbbell puts a marker's carriers and its fewest origins on one line.",
    "amr_spacetime": "A map and a ranking of places, a share per quarter, and the two crossed in a table, all for the marker selected above."
}

GENERIC_CAUTIONS = [
    "This panel describes the samples that were sequenced; they are not a random sample of all cases.",
    "Groups with fewer records than the small-cell limit are pooled or withheld, so counts may not add up and a withheld cell is not zero.",
    "Thresholds tagged 'operational default' are working choices, not validated cut-offs.",
]
