"""Workstream B for the analytical dashboard: in-silico assay evaluation (the 'assays' pack).

Pure functions: a results folder in, panel descriptions out (JSON-serialisable dicts). The page that draws them is part of the
dashboard framework (genosuv/dashboard.py); nothing here makes a chart or reads a network.

What this pack is, and is not
* It uses ONLY the user's own assay table (setting `assays`; template: genosuv/data/assays_template.tsv). GenoSuv bundles no primer or probe
  sequences, so there are no built-in assay names: every name, sequence and position shown comes from that table ("as supplied").
* Mismatch burden is the repo's own definition (genosuv/assays.py): internal mismatch = 1, mismatch in the 3' terminal 5 nt = 3, summed over
  the oligos of an assay. The 3' terminal-5-nt count is kept separately. The 3' count used for regression and flagging counts PRIMERS
  (F and R) only: a primer extends from its 3' end, a probe does not, so a probe's 3' window is a different thing. Probe mismatches are
  reported beside it, never mixed into it. (assays.assay_summary counts probes too for its HIGH risk call; that call is unchanged.)
* Everything about Ct is association in a confounded setting (viral load and lineage move both the Ct and the mismatches). Effects are
  cycles per 3' mismatch with a 95% confidence interval (OLS, HC3-robust standard errors, Student t) and a permutation p-value (fixed seed;
  Freedman-Lane style for the adjusted model). Samples are only analysed when every oligo of the assay was fully called: an N under an
  oligo makes a mismatch count a lower bound, which would bias a regression.
* Thresholds (delta-Ct 3.0, minimum samples) are operational defaults, not validated cut-offs.
* A model that cannot say anything says so: panels are `ok`, `insufficient` (data exist but too few, with the minimum stated) or
  `not_assessed` (an input is missing, with the exact prerequisite). Nothing is drawn from two points; nothing is simulated.
* Privacy: sample rows get deterministic anonymous labels (S001...). The mapping goes to a separate restricted list that the caller writes
  to its own file and never embeds. No dates, places or free text are emitted. Group cells (lineage) smaller than k are suppressed.
"""
from __future__ import annotations

import csv
import json
import math
import re
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

from . import assays as _assays
from . import audit, stats

PACK = "assays"
TEMPLATE = "genosuv/data/assays_template.tsv"
THREE_PRIME_WINDOW = _assays.THREE_PRIME_WINDOW

DEFAULTS = {
    "assay_dct_threshold": 3.0,        # |delta Ct| above which a sample is called discordant (operational default, not validated)
    "assay_lod_ct": None,              # optional limit-of-detection Ct of the assay, for the what-if only
    "assay_min_mismatch_samples": 5,   # samples that must carry a 3' primer mismatch before an effect is estimated
    "assay_min_n": 10,                 # samples with a Ct before a regression is attempted
    "assay_heatmap_rows": 40,
    "k_anonymity": 5,
    "dashboard_show_ids": False,
    "perm": 5000,
    "seed": 1,
    "min_breadth10": 0.5,              # the negatives audit's own defaults (genosuv/audit.py); stated in the captions
    "min_breadth1": 0.10,
}

TABS = [
    ("assays", "1 · Assays & oligo map"),
    ("burden", "2 · Mismatch burden"),
    ("asymmetry", "3 · Target asymmetry"),
    ("lineage", "4 · Lineage dependence"),
    ("ct", "5 · Mismatch–Ct"),
    ("discordance", "6 · Discordance"),
    ("falseneg", "7 · Candidate false negatives"),
]

READING_RULES = [
    {"title": "Burden", "text": "A mismatch in the last 5 nt of a primer's 3' end counts 3 and an internal one counts 1 (the repo's operational weighting, not a calibrated one). "
                               "The 3' count used for statistics counts primers only; probe mismatches are shown separately."},
    {"title": "Association, not cause", "text": "Mismatches and Ct are both moved by viral load and by lineage. The adjusted model removes the other target's Ct (a viral-load proxy), "
                                                "which helps but does not remove confounding; if the other target also carries mismatches its Ct is a biased proxy, so a restricted sensitivity analysis is shown."},
    {"title": "Only fully called oligo sets are analysed", "text": "An N under an oligo makes a mismatch count a lower bound, so those samples are listed but not entered into any regression."},
    {"title": "Operational thresholds", "text": "|ΔCt| above the stated value and the minimum numbers of samples are operational defaults, not validated cut-offs. Change them and say what you used."},
    {"title": "Probable mismatch case", "text": "It needs both a ΔCt beyond the threshold AND a 3' primer mismatch in the lagging target. Without the second, the sample is discordant for some other reason "
                                                "(low load, inhibition, sampling, a different assay) and is shown as not explained by mismatch."},
    {"title": "Candidate false negatives are leads", "text": "They come from the negatives audit's read evidence; with no negative-template control on the run that evidence is not control-adjusted "
                                                              "and no sample is called missed."},
    {"title": "In silico is not wet-lab", "text": "A predicted mismatch needs a re-test with corrected oligos before it changes any diagnostic decision."},
]


# ------------------------------------------------------------------ small helpers
def _f(v):
    try:
        x = float(v)
    except (TypeError, ValueError):
        return None
    return x if math.isfinite(x) else None


def _read_tsv(p) -> list:
    p = Path(p)
    if not p.is_file():
        return []
    with open(p, newline="", encoding="utf-8", errors="replace") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _json(p):
    try:
        return json.loads(Path(p).read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return None


def _nat(s) -> list:
    return [int(t) if t.isdigit() else t.lower() for t in re.split(r"(\d+)", str(s))]


def anon_labels(ids) -> dict:
    """Deterministic anonymous labels: S001, S002... in natural sort order of the ids (zero padded to the count)."""
    ids = sorted({str(i) for i in ids if str(i)}, key=_nat)
    w = max(3, len(str(len(ids))))
    return {sid: f"S{n:0{w}d}" for n, sid in enumerate(ids, 1)}


def clean(o):
    """JSON-safe copy: numpy scalars to python, NaN/inf to None, tuples to lists."""
    if isinstance(o, dict):
        return {str(k): clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple, set)):
        return [clean(v) for v in o]
    if isinstance(o, np.generic):
        o = o.item()
    if isinstance(o, float):
        return o if math.isfinite(o) else None
    return o


def holm(pvals: list) -> list:
    """Holm step-down adjusted p-values (None stays None)."""
    idx = [i for i, p in enumerate(pvals) if p is not None]
    order = sorted(idx, key=lambda i: pvals[i])
    m, out, run = len(order), list(pvals), 0.0
    for rank, i in enumerate(order):
        run = max(run, (m - rank) * pvals[i])
        out[i] = min(1.0, run)
    return out


_T975 = {1: 12.706, 2: 4.303, 3: 3.182, 4: 2.776, 5: 2.571, 6: 2.447, 7: 2.365, 8: 2.306, 9: 2.262, 10: 2.228, 11: 2.201, 12: 2.179, 13: 2.160,
         14: 2.145, 15: 2.131, 16: 2.120, 17: 2.110, 18: 2.101, 19: 2.093, 20: 2.086, 21: 2.080, 22: 2.074, 23: 2.069, 24: 2.064, 25: 2.060,
         26: 2.056, 27: 2.052, 28: 2.048, 29: 2.045, 30: 2.042, 40: 2.021, 60: 2.000, 120: 1.980}


def t_crit(df: int) -> float:
    """Two-sided 95% Student t quantile (table, interpolated in 1/df; 1.96 beyond 120)."""
    if df < 1:
        return float("nan")
    if df > 120:
        return 1.96
    if df in _T975:
        return _T975[df]
    lo = max(k for k in _T975 if k < df)
    hi = min(k for k in _T975 if k > df)
    w = (1 / df - 1 / hi) / (1 / lo - 1 / hi)
    return _T975[hi] + w * (_T975[lo] - _T975[hi])


def ols_hc3(X, y):
    """OLS with HC3 heteroscedasticity-robust standard errors. None when the design is singular or n <= p."""
    X, y = np.asarray(X, float), np.asarray(y, float)
    n, p = X.shape
    if n <= p or np.linalg.matrix_rank(X) < p:
        return None
    inv = np.linalg.inv(X.T @ X)
    beta = inv @ X.T @ y
    e = y - X @ beta
    h = np.minimum(np.einsum("ij,jk,ik->i", X, inv, X), 0.999999)
    meat = (X * ((e / (1 - h)) ** 2)[:, None]).T @ X
    V = inv @ meat @ inv
    se = np.sqrt(np.maximum(np.diag(V), 0.0))
    tc = t_crit(n - p)
    return {"beta": beta, "se": se, "lo": beta - tc * se, "hi": beta + tc * se, "V": V, "n": n, "df": n - p}


def _partial(v, Z):
    coef = np.linalg.lstsq(Z, v, rcond=None)[0]
    return v - Z @ coef


def perm_p(x, y, Z, B: int = 5000, seed: int = 1):
    """Permutation p-value for the coefficient of x in y ~ x + Z (Z holds the intercept and any covariates): residualise both on Z,
    permute x's residuals (Freedman-Lane), compare |slope|. Fixed seed so the page is reproducible."""
    x, y, Z = np.asarray(x, float), np.asarray(y, float), np.asarray(Z, float)
    rx, ry = _partial(x, Z), _partial(y, Z)
    den = float((rx ** 2).sum())
    if den <= 1e-12:
        return None
    b = abs(float(rx @ ry) / den)
    rng, n, done, hit = np.random.default_rng(seed), len(rx), 0, 0
    step = max(1, 200000 // max(n, 1))
    while done < B:
        m = min(step, B - done)
        idx = rng.random((m, n)).argsort(axis=1)
        hit += int((np.abs((rx[idx] @ ry) / den) >= b - 1e-12).sum())
        done += m
    return (hit + 1) / (B + 1)


def fit_effect(x, y, covars=None, *, min_carriers: int, min_n: int, B: int, seed: int, carrier=lambda v: v > 0, unit="3′ mismatch") -> dict:
    """The effect of x on y (cycles per unit of x), or an `insufficient` verdict that says why and what the minimum is."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    n = len(x)
    car = int(sum(1 for v in x if carrier(v)))
    base = {"n": n, "n_carriers": car, "unit": unit}
    if n < min_n:
        return {**base, "status": "insufficient", "have": n, "minimum": min_n, "reason": f"only {n} samples with a Ct and a fully called assay (minimum {min_n})"}
    if car < min_carriers:
        return {**base, "status": "insufficient", "have": car, "minimum": min_carriers, "reason": f"only {car} samples carry a {unit} (minimum {min_carriers})"}
    if n - car < 3:
        return {**base, "status": "insufficient", "have": n - car, "minimum": 3, "reason": f"almost every sample carries a {unit} (only {n - car} without), so there is no comparison group"}
    cols = [np.ones(n), x] + ([np.asarray(c, float) for c in covars] if covars else [])
    X = np.column_stack(cols)
    fit = ols_hc3(X, y)
    if fit is None:
        return {**base, "status": "insufficient", "reason": "the model could not be fitted (no variation in the predictors)"}
    Z = np.column_stack([c for i, c in enumerate(cols) if i != 1])
    out = {**base, "status": "ok", "effect": float(fit["beta"][1]), "lo": float(fit["lo"][1]), "hi": float(fit["hi"][1]), "se": float(fit["se"][1]),
           "p_perm": perm_p(x, y, Z, B, seed), "df": fit["df"], "intercept": float(fit["beta"][0])}
    if not covars:       # a fitted line with a confidence band on the integer grid of the predictor
        grid = sorted({float(v) for v in x})
        band = []
        for g in grid:
            v = np.array([1.0, g])
            mu, sd = float(v @ fit["beta"]), float(math.sqrt(max(v @ fit["V"] @ v, 0.0)))
            band.append({"x": g, "fit": mu, "lo": mu - t_crit(fit["df"]) * sd, "hi": mu + t_crit(fit["df"]) * sd})
        out["band"] = band
    return out


# ------------------------------------------------------------------ inputs
def settings(run_dir: Path | None, opts: dict) -> dict:
    """options given > params_used.json of the run > defaults; numbers coerced, bad values fall back to the default."""
    P = (_json(run_dir / "params_used.json") if run_dir else None) or {}
    out = {}
    for k, d in DEFAULTS.items():
        v = opts.get(k, P.get(k, d))
        if k == "assay_lod_ct":
            v = _f(v) if str(v or "").strip() != "" else None
        elif isinstance(d, bool):
            v = str(v).strip().lower() in ("1", "true", "yes", "on") if not isinstance(v, bool) else v
        elif isinstance(d, int):
            x = _f(v)
            v = int(x) if x is not None else d
        elif isinstance(d, float):
            x = _f(v)
            v = x if x is not None else d
        out[k] = v
    out["assay_dct_threshold"] = max(0.1, out["assay_dct_threshold"])
    out["k_anonymity"] = max(2, out["k_anonymity"])
    out["assay_min_mismatch_samples"] = max(2, out["assay_min_mismatch_samples"])
    out["pathogen"] = str(opts.get("pathogen") or P.get("pathogen") or "")
    out["assays_path"] = str(opts.get("assays") or P.get("assays") or "")
    return out


def load_inputs(results: Path, run_dir: Path | None, S: dict, assays_table=None) -> dict:
    res = Path(results)
    path = None
    for cand in (assays_table, S.get("assays_path"), res / "09_assays" / "assays_used.tsv"):
        if cand and Path(str(cand)).is_file():
            path = Path(str(cand))
            break
    table, table_error = [], ""
    if path:
        try:
            table = _assays.load_assays(path)
        except Exception as e:                       # a malformed table must not take the page down
            table_error = f"the assay table could not be read ({type(e).__name__}: {e})"
    return {
        "samples": _read_tsv(res / "11_summary" / "sample_table.tsv"),
        "oligo_rows": _read_tsv(res / "09_assays" / "assay_oligo_mismatches.tsv"),
        "summary_rows": _read_tsv(res / "09_assays" / "assay_summary.tsv"),
        "negatives": _read_tsv(res / "14_negatives_audit" / "negatives_audit.tsv"),
        "qc": _read_tsv(res / "05_genome_qc" / "consensus_qc.tsv"),
        "table": table, "table_name": path.name if path else "", "table_error": table_error,
    }


# ------------------------------------------------------------------ evaluation
def _parse_positions(pos: str, length, strand: str) -> list:
    """[(distance from the oligo's 3' end (1 = terminal nt), is_3prime_window)].  assays.py counts positions along the scanned
    strand, which for strand '-' is the oligo read from its 3' end; for '+' it is 5'->3', so the 3' distance needs the length."""
    out = []
    for tok in (pos or "").split(","):
        tok = tok.strip()
        if not tok:
            continue
        star = tok.endswith("*")
        try:
            p = int(tok.rstrip("*"))
        except ValueError:
            continue
        d3 = p if strand == "-" else (length - p + 1 if length else None)
        out.append((d3, star))
    return out


def _ct_column(assay: str, seg: str, declared: str, columns: set) -> str:
    if declared and declared in columns:
        return declared
    col = audit._default_ct_column(assay, {"x": {"segment": seg}})
    return col


def evaluate(inp: dict, S: dict) -> dict:
    """Everything the panels need, computed once."""
    table = inp["table"]
    meta = {r["sample_id"]: r for r in inp["samples"] if r.get("sample_id")}
    cols = set(inp["samples"][0].keys()) if inp["samples"] else set()
    oligo_len = {(a["assay"], a["oligo"]): len(a["sequence"]) for a in table}
    t_info = {(a["assay"], a["oligo"]): a for a in table}
    assays: dict = {}
    for a in table:
        d = assays.setdefault(a["assay"], {"name": a["assay"], "segment": "", "oligos": [], "ct_col": "", "design_lineage": ""})
        d["oligos"].append(a["oligo"])
        if a.get("segment") not in ("", "*", None):
            d["segment"] = a["segment"]
        d["ct_col"] = d["ct_col"] or (a.get("ct_column") or "").strip()
        d["design_lineage"] = d["design_lineage"] or (a.get("design_lineage") or "").strip()
    for r in inp["oligo_rows"]:                 # assays seen only in the results (no table): keep what the results say
        d = assays.setdefault(r["assay"], {"name": r["assay"], "segment": r.get("segment", ""), "oligos": [], "ct_col": "", "design_lineage": ""})
        d["segment"] = d["segment"] or r.get("segment", "")
        if r["oligo"] not in d["oligos"]:
            d["oligos"].append(r["oligo"])
    for name, d in assays.items():
        d["ct_col"] = _ct_column(name, d["segment"], d["ct_col"], cols)

    oligos, agg = [], {}
    for r in inp["oligo_rows"]:
        g = r.get("genome", "")
        if g.count("|") != 1:                   # reference-panel ids have two or more bars
            continue
        sid = g.split("|")[0]
        key = (r["assay"], r["oligo"])
        length = oligo_len.get(key)
        st, strand = r.get("status", ""), r.get("strand", "")
        mm, w = (int(float(r["mismatches"])) if _f(r.get("mismatches")) is not None else 0), (_f(r.get("weighted")) or 0.0)
        pos = _parse_positions(r.get("positions", ""), length, strand) if st in ("ok", "uncertain") else []
        rec = {"sid": sid, "assay": r["assay"], "oligo": r["oligo"], "role": (r.get("role") or "").upper(), "segment": r.get("segment", ""), "strand": strand,
               "start": int(float(r["start"])) if _f(r.get("start")) is not None else None, "status": st, "mm": mm, "w": w, "pos": pos, "len": length}
        oligos.append(rec)
        a = agg.setdefault((sid, r["assay"]), {"sid": sid, "assay": r["assay"], "segment": r.get("segment", ""), "n_oligos": 0, "n_ok": 0, "n_unc": 0, "n_nl": 0, "n_bad": 0,
                                               "mm": 0, "w": 0.0, "n3_primer": 0, "n3_probe": 0, "mid": 0})
        a["n_oligos"] += 1
        if st == "ok":
            a["n_ok"] += 1
        elif st == "uncertain":
            a["n_unc"] += 1
        elif st == "site_not_located":
            a["n_nl"] += 1
        else:
            a["n_bad"] += 1
        if st in ("ok", "uncertain"):
            n3 = sum(1 for _, star in pos if star)
            a["mm"] += mm
            a["w"] += w
            if rec["role"] == "P":
                a["n3_probe"] += n3
            else:
                a["n3_primer"] += n3
            a["mid"] += mm - n3
    seg_len = defaultdict(list)                  # real segment lengths from the genome QC, so the oligo map is drawn on the real scale
    for r in inp.get("qc", []):
        if _f(r.get("length")):
            seg_len[r.get("segment", "")].append(_f(r["length"]))
    for a in agg.values():
        a["full"] = a["n_oligos"] > 0 and a["n_ok"] == a["n_oligos"]
        a["placed"] = a["n_ok"] + a["n_unc"] > 0
    return {"seg_len": {k: stats.median(v) for k, v in seg_len.items()}, "assays": assays, "oligos": oligos, "agg": agg, "meta": meta, "t_info": t_info, "oligo_len": oligo_len, "cols": cols}


def _is_pos(r) -> bool:
    return str(r.get("result", "")).strip().upper() == "POSITIVE"


def _ct(meta_row, col) -> float | None:
    if not meta_row or not col:
        return None
    if str(meta_row.get(col + "_censoring", "") or "").strip():       # '>40', '<15': not a measured Ct
        return None
    return _f(meta_row.get(col))


def _lineage_groups(ev: dict, k: int) -> tuple:
    """(label per sample, kind) where kind says whether the labels are curated lineages or nearest-reference groups."""
    meta = ev["meta"]
    has_lin = any((r.get("lineage") or "").strip() for r in meta.values())
    kind = "lineage" if has_lin else "ref_group"
    lab = {}
    for sid, r in meta.items():
        v = (r.get("lineage") or "").strip() if has_lin else (r.get("ref_group") or "").strip()
        lab[sid] = v or "unassigned"
    cnt = Counter(lab.values())
    return lab, kind, cnt


# ------------------------------------------------------------------ panel constructors
def panel(pid, tab, title, caption, chart, data=None, *, status="ok", needs="", table=None, notes=None, n=None, minimum=None):
    p = {"id": pid, "tab": tab, "title": title, "caption": caption, "chart": chart, "status": status}
    if n is not None:
        p["n"], p["minimum"] = n, minimum
    if data is not None:
        p["data"] = data
    if needs:
        p["needs"] = needs
    if table is not None:
        p["table"] = table
    if notes:
        p["notes"] = notes
    return p


def na(pid, tab, title, caption, needs):
    return panel(pid, tab, title, caption, "none", status="not_assessed", needs=needs)


def insuff(pid, tab, title, caption, why, n=None, minimum=None):
    return panel(pid, tab, title, caption, "none", status="insufficient", needs=why, n=n, minimum=minimum)


def _tbl(columns, rows):
    return {"columns": columns, "rows": rows}


def _gc(seq: str) -> float:
    s = [c for c in seq.upper() if c in "ACGT"]
    return round(100.0 * sum(c in "GC" for c in s) / len(s), 1) if s else float("nan")


def _ptxt(p):
    """A p-value as text for tables: never '0'."""
    return "" if p is None else ("<0.001" if p < 0.001 else f"{p:.3f}")


def _round(v, n=3):
    return None if v is None or (isinstance(v, float) and not math.isfinite(v)) else round(v, n)


# ------------------------------------------------------------------ tab 1: assays and oligo map
def tab_assays(ev, S, lab) -> list:
    T = "assays"
    a_all, olig = ev["assays"], ev["oligos"]
    out = []
    by_oligo = defaultdict(list)
    for o in olig:
        by_oligo[(o["assay"], o["oligo"])].append(o)
    rows_map, rows_tab, rows_sum = [], [], []
    seg_len = defaultdict(int)
    for (assay, oligo), recs in by_oligo.items():
        placed = [r for r in recs if r["status"] in ("ok", "uncertain") and r["start"]]
        starts = sorted(r["start"] for r in placed)
        modal = Counter(starts).most_common(1)[0][0] if starts else None
        strand = Counter(r["strand"] for r in placed).most_common(1)[0][0] if placed else ""
        L = ev["oligo_len"].get((assay, oligo))
        info = ev["t_info"].get((assay, oligo), {})
        seq = info.get("sequence", "")
        role = recs[0]["role"]
        seg = recs[0]["segment"]
        if modal and L:
            seg_len[seg] = max(seg_len[seg], modal + L)
        rows_map.append({"assay": assay, "oligo": oligo, "role": role, "segment": seg, "start": modal, "end": (modal + L - 1) if modal and L else None,
                         "strand": strand, "len": L, "spread": (starts[-1] - starts[0]) if starts else None, "n": len(placed)})
        st = Counter(r["status"] for r in recs)
        ok = [r for r in recs if r["status"] == "ok"]
        n3 = sum(1 for r in ok for _, star in r["pos"] if star)
        mm = sum(r["mm"] for r in ok)
        rows_tab.append([assay, oligo, role, seg, seq or "(not in the table)", L or "", _gc(seq) if seq else "", modal or "", strand, len(recs), st.get("ok", 0), st.get("uncertain", 0),
                         st.get("site_not_located", 0) + st.get("uncallable", 0)])
        rows_sum.append({"assay": assay, "oligo": oligo, "role": role, "n_ok": len(ok), "mean_mm": (mm / len(ok)) if ok else None,
                         "mean_3p": (n3 / len(ok)) if ok else None, "frac_3p": (n3 / mm) if mm else None,
                         "n_not_located": st.get("site_not_located", 0) + st.get("uncallable", 0), "n_uncertain": st.get("uncertain", 0)})
    rows_map.sort(key=lambda r: (r["segment"], r["start"] or 10 ** 9))
    # segments with a known length from the results themselves (the longest consensus the oligos were placed on is not stored: use the span of placements)
    for sg, ln in ev.get("seg_len", {}).items():
        seg_len[sg] = max(seg_len.get(sg, 0), int(ln))
    out.append(panel("oligo_map", T, "Oligo map on the consensus genome",
                     "Positions from the in-silico placement on the sample consensus sequences (median start; spread = range across samples). Forward primers point right, "
                     "reverse primers left, probes are rectangles. Sequences and names are the ones you supplied.", "oligo_map",
                     {"oligos": rows_map, "segments": {s: {"span": l} for s, l in seg_len.items()}}, table=_tbl(
                         ["assay", "oligo", "role", "segment", "start", "end", "strand", "length", "spread", "n_placed"],
                         [[r["assay"], r["oligo"], r["role"], r["segment"], r["start"], r["end"], r["strand"], r["len"], r["spread"], r["n"]] for r in rows_map])))
    out.append(panel("oligo_table", T, "Oligo table (as supplied)",
                     "Sequences exactly as in your assay table; length and GC content are computed here. 'not located' = the binding site could not be placed on that "
                     "consensus (absent, truncated or too divergent): that is not evidence that the assay matches.", "table", None,
                     table=_tbl(["assay", "oligo", "role", "segment", "sequence", "length", "GC %", "start", "strand", "samples", "ok", "N under oligo", "not located"],
                                sorted(rows_tab, key=lambda r: (r[0], r[2], r[1])))))
    rows_sum.sort(key=lambda r: (r["assay"], r["role"], r["oligo"]))
    out.append(panel("oligo_summary", T, "Per-oligo mismatch summary",
                     f"Mean mismatches per fully called sample, and the share of mismatches inside the 3′ terminal {THREE_PRIME_WINDOW} nt. Oligos with N under them or without a "
                     "located site are counted separately, not as clean.", "bars",
                     {"categories": [f"{r['assay']}·{r['oligo']}" for r in rows_sum],
                      "series": [{"name": "mean mismatches per sample", "values": [_round(r["mean_mm"]) for r in rows_sum]},
                                 {"name": f"share in 3′ terminal {THREE_PRIME_WINDOW} nt", "values": [_round(r["frac_3p"]) for r in rows_sum], "axis": "right"}]},
                     table=_tbl(["assay", "oligo", "role", "samples (ok)", "mean mismatches", "mean 3′ mismatches", "share in 3′ window", "N under oligo", "not located"],
                                [[r["assay"], r["oligo"], r["role"], r["n_ok"], _round(r["mean_mm"]), _round(r["mean_3p"]), _round(r["frac_3p"]), r["n_uncertain"], r["n_not_located"]]
                                 for r in rows_sum])))
    return out + _assay_performance(ev, S)


def _assay_performance(ev, S) -> list:
    T = "assays"
    rows, per = [], defaultdict(list)
    for (sid, assay), a in ev["agg"].items():
        per[assay].append(a)
    meta = ev["meta"]
    for assay, recs in sorted(per.items()):
        full = [a for a in recs if a["full"]]
        n3 = [a for a in full if a["n3_primer"] > 0]
        lo, hi = stats.wilson(len(n3), len(full)) if full else (float("nan"), float("nan"))
        info = ev["assays"].get(assay, {})
        rows.append({"assay": assay, "segment": info.get("segment", ""), "samples": len(recs), "fully_called": len(full), "with_3p_primer": len(n3),
                     "pct_3p": _round(100 * len(n3) / len(full), 1) if full else None, "ci": [_round(100 * lo, 1), _round(100 * hi, 1)] if full else None,
                     "mean_w": _round(sum(a["w"] for a in full) / len(full)) if full else None,
                     "uncertain": sum(1 for a in recs if a["n_unc"]), "not_located": sum(1 for a in recs if a["n_nl"])})
    return [panel("assay_summary", T, "Assay performance summary",
                  "Per assay: samples with every oligo fully called, how many carry a 3′ primer mismatch (Wilson 95% interval) and the mean 3′-weighted burden. This is the "
                  "in-silico picture only; the empirical Ct shift per 3′ mismatch (with its interval) is on tab 5. No sensitivity percentage is claimed.", "table",
                  None, table=_tbl(["assay", "segment", "samples", "fully called", "with ≥1 3′ primer mismatch", "% (95% CI)", "mean weighted burden", "N under oligo", "site not located"],
                                   [[r["assay"], r["segment"], r["samples"], r["fully_called"], r["with_3p_primer"],
                                     (f"{r['pct_3p']} ({r['ci'][0]}–{r['ci'][1]})" if r["pct_3p"] is not None else ""), r["mean_w"], r["uncertain"], r["not_located"]] for r in rows]),
                  notes=rows)]


# ------------------------------------------------------------------ tab 2: burden
def tab_burden(ev, S, lab) -> list:
    T = "burden"
    out, olig, N = [], ev["oligos"], S["assay_heatmap_rows"]
    cols = sorted({(o["assay"], o["oligo"]) for o in olig}, key=lambda c: (c[0], c[1]))
    by = defaultdict(dict)
    for o in olig:
        by[o["sid"]][(o["assay"], o["oligo"])] = o
    tot = {sid: sum(o["w"] for o in d.values() if o["status"] in ("ok", "uncertain")) for sid, d in by.items()}
    top = sorted(by, key=lambda s: (-tot[s], _nat(s)))[:N]
    hm_rows = []
    for sid in top:
        cells = []
        for c in cols:
            o = by[sid].get(c)
            if not o or o["status"] not in ("ok", "uncertain"):
                cells.append({"v": None, "s": (o or {}).get("status", "")})
            else:
                cells.append({"v": o["mm"], "h": any(star for _, star in o["pos"]), "s": o["status"]})
        hm_rows.append({"label": lab.get(sid, "?"), "cells": cells, "burden": _round(tot[sid])})
    out.append(panel("heatmap", T, f"Per-sample mismatch heatmap (top {len(hm_rows)} by burden)",
                     "Rows are samples by anonymous label, columns are oligos. Cell value = mismatches; an orange border (and a “3′” mark) marks a mismatch in the 3′ terminal 5 nt. Hatched = N under the "
                     "oligo (count is a lower bound); blank = not placed.", "heatmap",
                     {"cols": [f"{a}·{o}" for a, o in cols], "rows": hm_rows}, table=_tbl(["sample"] + [f"{a}·{o}" for a, o in cols],
                                                                                          [[r["label"]] + [("" if c["v"] is None else c["v"]) for c in r["cells"]] for r in hm_rows])))
    # 3' vs internal per oligo
    cats, n3s, mids = [], [], []
    per = defaultdict(lambda: [0, 0, 0])
    for o in olig:
        if o["status"] != "ok":
            continue
        n3 = sum(1 for _, star in o["pos"] if star)
        p = per[(o["assay"], o["oligo"])]
        p[0] += 1
        p[1] += n3
        p[2] += o["mm"] - n3
    for c in cols:
        n, a3, am = per[c]
        cats.append(f"{c[0]}·{c[1]}")
        n3s.append(_round(a3 / n) if n else None)
        mids.append(_round(am / n) if n else None)
    out.append(panel("three_vs_mid", T, "3′-terminal vs internal mismatches per oligo",
                     f"Mean mismatches per fully called sample, split into the 3′ terminal {THREE_PRIME_WINDOW} nt (orange) and the rest. The 3′ part is what the weighting treats as most "
                     "damaging; internal mismatches are mostly tolerated, which is an expectation, not a measurement made here.", "stacked",
                     {"categories": cats, "unit": "mean mismatches per sample", "series": [{"name": "3′ terminal", "values": n3s, "kind": "three"}, {"name": "internal", "values": mids, "kind": "mid"}]},
                     table=_tbl(["oligo", "mean 3′", "mean internal"], [[c, a, b] for c, a, b in zip(cats, n3s, mids)])))
    # position distribution (distance from the 3' end)
    if any(o["len"] is None for o in olig if o["status"] == "ok" and o["role"] != "R" and o["pos"]) or not ev["oligo_len"]:
        out.append(na("positions", T, "Mismatch position distribution", "Where along the oligo the mismatches fall, counted from the 3′ end.",
                      f"needs the assay table (setting assays; template {TEMPLATE}) so oligo lengths are known"))
    else:
        maxlen = max([o["len"] or 0 for o in olig] or [0])
        cnt = {"primer": [0] * (maxlen + 1), "probe": [0] * (maxlen + 1)}
        expo = {"primer": [0] * (maxlen + 1), "probe": [0] * (maxlen + 1)}
        for o in olig:
            if o["status"] != "ok" or not o["len"]:
                continue
            kind = "probe" if o["role"] == "P" else "primer"
            for d in range(1, o["len"] + 1):
                expo[kind][d] += 1
            for d3, _ in o["pos"]:
                if d3:
                    cnt[kind][d3] += 1
        xs = list(range(1, maxlen + 1))
        ser = []
        for kind in ("primer", "probe"):
            vals = [_round(cnt[kind][d] / expo[kind][d], 4) if expo[kind][d] else None for d in xs]
            if any(v for v in vals):
                ser.append({"name": kind + "s", "values": vals})
        out.append(panel("positions", T, "Mismatch position distribution",
                         f"Mismatches per placement at each distance from the oligo's 3′ end (1 = terminal nucleotide), pooled over fully called placements; the 3′ window "
                         f"(1–{THREE_PRIME_WINDOW}) is shaded. Primers and probes are kept apart because their 3′ ends mean different things.", "bars",
                         {"categories": [str(x) for x in xs], "series": ser, "highlight": [1, THREE_PRIME_WINDOW]},
                         table=_tbl(["distance from 3′ end"] + [s["name"] for s in ser], [[x] + [s["values"][i] for s in ser] for i, x in enumerate(xs)])))
    # per-sample detail table (all samples with any mismatch; the CSV carries all of them)
    det = []
    agg = ev["agg"]
    for (sid, assay), a in sorted(agg.items(), key=lambda kv: (_nat(kv[0][0]), kv[0][1])):
        if not a["placed"]:
            continue
        det.append([lab.get(sid, "?"), assay, a["mm"], a["n3_primer"], a["n3_probe"], a["mid"], _round(a["w"]),
                    "fully called" if a["full"] else (f"N under {a['n_unc']} oligo(s)" if a["n_unc"] else f"{a['n_nl'] + a['n_bad']} oligo(s) not placed")])
    cap_n = 300
    det.sort(key=lambda r: (-(r[6] or 0), r[0], r[1]))
    shown = det[:cap_n]
    out.append(panel("detail", T, "Per-sample mismatch detail",
                     "One row per sample and assay. 3′ primer and 3′ probe mismatches are separate columns; the weighted burden is the repo's score (3′ = 3, internal = 1)."
                     + (f" Showing the {cap_n} highest of {len(det)} rows (the page stays light; the full per-sample assay tables are in 09_assays)." if len(det) > cap_n else ""),
                     "table", None, table=_tbl(["sample", "assay", "mismatches", "3′ primer", "3′ probe", "internal", "weighted burden", "call status"], shown)))
    return out


# ------------------------------------------------------------------ tab 3: target asymmetry
def _pair(ev):
    """(assay for colA, colB, colA, colB): the pair of targets compared. Default GPC (ct_gpc) vs L (ct_l); otherwise the two Ct columns present."""
    by_col = defaultdict(list)
    for name, d in ev["assays"].items():
        if d["ct_col"]:
            by_col[d["ct_col"]].append(name)
    cols = [c for c in ("ct_gpc", "ct_l") if c in by_col] if {"ct_gpc", "ct_l"} <= set(by_col) else sorted(by_col)[:2]
    if len(cols) < 2:
        return None
    pick = []
    for c in cols:
        best = max(by_col[c], key=lambda n: sum(1 for (sid, a), r in ev["agg"].items() if a == n and r["full"]))
        pick.append(best)
    return {"cols": cols, "assays": pick, "others": {c: [n for n in by_col[c] if n != p] for c, p in zip(cols, pick)}}


def _tlabel(col: str) -> str:
    return {"ct_gpc": "GPC (S)", "ct_l": "L"}.get(col, col.replace("ct_", "").upper())


def tab_asymmetry(ev, S, lab) -> list:
    T = "asymmetry"
    pr = _pair(ev)
    need = "needs assays for two targets (for example one on S/GPC and one on L), each with its own Ct column in the sample table"
    titles = [("pair_bars", "Target burden: first vs second target"), ("pair_scatter", "Paired sample-level asymmetry")]
    out = []
    if not pr:
        out = [na(pid, T, t, "Compares the 3′-weighted burden of two targets sample by sample.", need) for pid, t in titles]
    else:
        (a1, a2), (c1, c2) = pr["assays"], pr["cols"]
        pts = []
        for sid in sorted({s for (s, a) in ev["agg"]}, key=_nat):
            r1, r2 = ev["agg"].get((sid, a1)), ev["agg"].get((sid, a2))
            if r1 and r2 and r1["full"] and r2["full"]:
                pts.append((sid, r1["w"], r2["w"]))
        if len(pts) < S["assay_min_n"]:
            out = [insuff(pid, T, t, "Compares the 3′-weighted burden of two targets sample by sample.",
                          f"only {len(pts)} samples have both targets fully called (minimum {S['assay_min_n']})") for pid, t in titles]
        else:
            x = np.array([p[1] for p in pts])
            y = np.array([p[2] for p in pts])
            d = x - y
            rng = np.random.default_rng(S["seed"])
            signs = rng.choice([-1.0, 1.0], size=(S["perm"], len(d)))
            obs = abs(d.mean())
            p_sign = (1 + int((np.abs((signs * d).mean(axis=1)) >= obs - 1e-12).sum())) / (S["perm"] + 1)
            se = d.std(ddof=1) / math.sqrt(len(d)) if len(d) > 1 else float("nan")
            tc = t_crit(len(d) - 1)
            out.append(panel("pair_bars", T, f"Target burden: {_tlabel(c1)} vs {_tlabel(c2)}",
                             f"Mean 3′-weighted burden of {a1} ({_tlabel(c1)}) and {a2} ({_tlabel(c2)}) over {len(pts)} samples with both fully called. Difference "
                             f"({_tlabel(c1)} − {_tlabel(c2)}) = {d.mean():.2f} (95% CI {d.mean() - tc * se:.2f} to {d.mean() + tc * se:.2f}; sign-flip permutation p = {p_sign:.3f}). "
                             "A difference says the oligo sets differ in fit to these genomes; it does not say which region evolves faster (different oligos sample different bases).", "bars",
                             {"categories": [f"{a1} ({_tlabel(c1)})", f"{a2} ({_tlabel(c2)})"], "series": [{"name": "mean weighted burden", "values": [_round(x.mean()), _round(y.mean())]}]},
                             table=_tbl(["target", "assay", "mean weighted burden", "n"], [[_tlabel(c1), a1, _round(x.mean()), len(x)], [_tlabel(c2), a2, _round(y.mean()), len(y)]]),
                             notes={"diff": _round(d.mean()), "lo": _round(d.mean() - tc * se), "hi": _round(d.mean() + tc * se), "p_perm": _round(p_sign, 4), "n": len(d)}))
            out.append(panel("pair_scatter", T, "Paired sample-level asymmetry",
                             f"Each point is a sample (jittered to show overlap). x = {_tlabel(c2)} burden, y = {_tlabel(c1)} burden; points above the diagonal carry more burden on {_tlabel(c1)}. "
                             f"{int((d > 0).sum())} above, {int((d < 0).sum())} below, {int((d == 0).sum())} equal.", "scatter",
                             {"points": [{"x": b, "y": a_, "label": lab.get(s, "?")} for s, a_, b in pts], "xlabel": f"{_tlabel(c2)} weighted burden", "ylabel": f"{_tlabel(c1)} weighted burden",
                              "diagonal": True, "jitter": True},
                             table=_tbl(["sample", f"{_tlabel(c1)} burden", f"{_tlabel(c2)} burden"], [[lab.get(s, "?"), a_, b] for s, a_, b in pts])))
    # by assay and role
    cats, F, R, P = [], [], [], []
    for assay in sorted(ev["assays"]):
        full = [a for (sid, an), a in ev["agg"].items() if an == assay and a["full"]]
        if not full:
            continue
        roles = {"F": [], "R": [], "P": []}
        for o in ev["oligos"]:
            if o["assay"] == assay and o["status"] == "ok":
                roles.setdefault(o["role"], []).append(o["w"])
        cats.append(f"{assay} ({_tlabel(ev['assays'][assay]['ct_col'])})")
        F.append(_round(sum(roles["F"]) / len(roles["F"])) if roles["F"] else None)
        R.append(_round(sum(roles["R"]) / len(roles["R"])) if roles["R"] else None)
        P.append(_round(sum(roles["P"]) / len(roles["P"])) if roles["P"] else None)
    if cats:
        out.append(panel("assay_target", T, "Target asymmetry by assay",
                         "Mean weighted burden per oligo placement, by assay and oligo role. Each assay is shown against the target its Ct column measures.", "stacked",
                         {"categories": cats, "unit": "mean weighted burden per oligo", "series": [{"name": "forward primer", "values": F}, {"name": "reverse primer", "values": R}, {"name": "probe", "values": P}]},
                         table=_tbl(["assay", "forward primer", "reverse primer", "probe"], [[c, a, b, d] for c, a, b, d in zip(cats, F, R, P)])))
    else:
        out.append(na("assay_target", T, "Target asymmetry by assay", "Mean burden by assay and oligo role.", "needs at least one assay with a fully called sample"))
    return out


# ------------------------------------------------------------------ tab 4: lineage
def tab_lineage(ev, S, lab_anon) -> list:
    T, k = "lineage", S["k_anonymity"]
    grp, kind, cnt = _lineage_groups(ev, k)
    kname = "lineage" if kind == "lineage" else "nearest-reference group (NOT a lineage)"
    cap_kind = "" if kind == "lineage" else " These are data-driven nearest-reference groups of the supplied panel, not lineages: do not report them as such."
    pair = _pair(ev)
    targets = [(n, d) for n, d in sorted(ev["assays"].items())]
    out = []
    # burden by group, per assay
    series, rows = [], []
    for assay, d in targets:
        for g in sorted(cnt):
            vals = [a["w"] for (sid, an), a in ev["agg"].items() if an == assay and a["full"] and grp.get(sid) == g]
            if len(vals) < k:
                rows.append({"assay": assay, "group": g, "n": len(vals), "suppressed": True})
                continue
            rows.append({"assay": assay, "group": g, "n": len(vals), "q05": _round(stats.quantile(vals, .05)), "q25": _round(stats.quantile(vals, .25)),
                         "q50": _round(stats.quantile(vals, .5)), "q75": _round(stats.quantile(vals, .75)), "q95": _round(stats.quantile(vals, .95)), "suppressed": False})
    shown = [r for r in rows if not r["suppressed"]]
    design = {n: d["design_lineage"] for n, d in targets if d["design_lineage"]}
    if not shown:
        out.append(insuff("burden_by_group", T, f"3′-weighted burden by {kname}", "Distribution of per-sample burden within each group.",
                          f"no group has at least k = {k} fully called samples (smaller cells are suppressed)"))
    else:
        out.append(panel("burden_by_group", T, f"3′-weighted burden by {kname}",
                         f"Quantile bars (5–95%, box 25–75%, line = median) of the per-sample weighted burden within each group, per assay; n beside each bar. Groups with fewer than k = {k} "
                         f"samples are suppressed. Assays are usually designed on one lineage; "
                         + ("the assay table names the design lineage for: " + ", ".join(f"{n} → {v}" for n, v in design.items()) + "." if design else
                            "the assay table has no design_lineage column, so burden is shown against the nearest-reference group only.") + cap_kind, "quantiles",
                         {"rows": rows, "group_kind": kind, "design": design, "k": k},
                         table=_tbl(["assay", "group", "n", "5%", "25%", "median", "75%", "95%"],
                                    [[r["assay"], r["group"], r["n"]] + ([f"<{k}"] * 5 if r["suppressed"] else [r["q05"], r["q25"], r["q50"], r["q75"], r["q95"]]) for r in rows])))
    # first vs second target by group (medians)
    if not pair:
        out.append(na("pair_by_group", T, f"First vs second target burden by {kname}", "Median burden of each target within each group.",
                      "needs assays for two targets, each with a Ct column in the sample table"))
    else:
        (a1, a2), (c1, c2) = pair["assays"], pair["cols"]
        gl = []
        for g in sorted(cnt):
            v1 = [a["w"] for (sid, an), a in ev["agg"].items() if an == a1 and a["full"] and grp.get(sid) == g]
            v2 = [a["w"] for (sid, an), a in ev["agg"].items() if an == a2 and a["full"] and grp.get(sid) == g]
            if min(len(v1), len(v2)) < k:
                gl.append({"group": g, "n1": len(v1), "n2": len(v2), "suppressed": True})
            else:
                gl.append({"group": g, "n1": len(v1), "n2": len(v2), "m1": _round(stats.median(v1)), "m2": _round(stats.median(v2)), "suppressed": False})
        if not any(not r["suppressed"] for r in gl):
            out.append(insuff("pair_by_group", T, f"{_tlabel(c1)} vs {_tlabel(c2)} burden by {kname}", "Median burden of each target within each group.",
                              f"no group has at least k = {k} fully called samples for both targets"))
        else:
            out.append(panel("pair_by_group", T, f"{_tlabel(c1)} vs {_tlabel(c2)} burden by {kname}",
                             f"Median weighted burden of {a1} ({_tlabel(c1)}) and {a2} ({_tlabel(c2)}) within each group; groups below k = {k} suppressed. If one target's fit degrades faster "
                             "across divergent groups, the lines separate." + cap_kind, "pairs",
                             {"groups": gl, "labels": [_tlabel(c1), _tlabel(c2)]},
                             table=_tbl(["group", f"n {_tlabel(c1)}", f"n {_tlabel(c2)}", f"median {_tlabel(c1)}", f"median {_tlabel(c2)}"],
                                        [[r["group"], r["n1"], r["n2"]] + ([f"<{k}"] * 2 if r["suppressed"] else [r["m1"], r["m2"]]) for r in gl])))
    # matrix group x oligo
    cols = sorted({(o["assay"], o["oligo"]) for o in ev["oligos"] if o["status"] == "ok"})
    cells = {}
    for o in ev["oligos"]:
        if o["status"] != "ok":
            continue
        g = grp.get(o["sid"])
        if g is not None:
            cells.setdefault((g, (o["assay"], o["oligo"])), []).append(o["mm"])
    groups = [g for g in sorted(cnt) if any(len(cells.get((g, c), [])) >= k for c in cols)]
    if not groups:
        out.append(insuff("matrix", T, f"{kname.capitalize()} × oligo mismatch matrix", "Mean mismatches per oligo within each group.",
                          f"no group has at least k = {k} fully called samples (smaller cells are suppressed)"))
    else:
        mat = [[(_round(sum(cells[(g, c)]) / len(cells[(g, c)])) if len(cells.get((g, c), [])) >= k else None) for c in cols] for g in groups]
        ns = [[len(cells.get((g, c), [])) for c in cols] for g in groups]
        out.append(panel("matrix", T, f"{kname.capitalize()} × oligo mismatch matrix",
                         f"Mean mismatches per sample for each oligo within each group. High cells mark oligos poorly matched to that group. Cells with fewer than k = {k} samples "
                         "are blank (suppressed)." + cap_kind, "matrix",
                         {"rows": groups, "cols": [f"{a}·{o}" for a, o in cols], "values": mat, "n": ns, "k": k},
                         table=_tbl(["group"] + [f"{a}·{o}" for a, o in cols], [[g] + [("" if v is None else v) for v in row] for g, row in zip(groups, mat)])))
    return out


# ------------------------------------------------------------------ tab 5: mismatch vs Ct
def _assay_ct_points(ev, S, assay: str):
    d = ev["assays"][assay]
    pts = []
    for sid, m in ev["meta"].items():
        if not _is_pos(m):
            continue
        a = ev["agg"].get((sid, assay))
        ct = _ct(m, d["ct_col"])
        if a is None or ct is None or not a["full"]:
            continue
        pts.append((sid, a["n3_primer"], a["w"], ct))
    return pts


def tab_ct(ev, S, lab) -> tuple:
    T = "ct"
    out, reg_rows, ctsum = [], [], []
    pr = _pair(ev)
    other_of = {}
    if pr:
        (a1, a2), (c1, c2) = pr["assays"], pr["cols"]
        other_of = {a1: (a2, c2), a2: (a1, c1)}
    fits = {}
    for assay in sorted(ev["assays"]):
        d = ev["assays"][assay]
        tl = _tlabel(d["ct_col"])
        pts = _assay_ct_points(ev, S, assay)
        title = f"{assay}: 3′ primer mismatches vs {tl} Ct"
        cap = (f"Positives with a measured (uncensored) {tl} Ct and every oligo of {assay} fully called. x = number of 3′-terminal primer mismatches, y = Ct. Line = OLS fit with its 95% band "
               "(HC3-robust). Association only: viral load and lineage confound it.")
        if not d["ct_col"] or not ev["meta"] or not any(d["ct_col"] in m for m in list(ev["meta"].values())[:1]):
            out.append(na(f"ct_{assay}", T, title, cap, f"needs a Ct column for this assay in the sample table (looked for {d['ct_col'] or 'one matching the assay segment'}; or a ct_column in the assay table)"))
            fits[assay] = None
            continue
        x = [p[1] for p in pts]
        y = [p[3] for p in pts]
        f = fit_effect(x, y, min_carriers=S["assay_min_mismatch_samples"], min_n=S["assay_min_n"], B=S["perm"], seed=S["seed"])
        fw = fit_effect([p[2] for p in pts], y, min_carriers=S["assay_min_mismatch_samples"], min_n=S["assay_min_n"], B=S["perm"], seed=S["seed"], unit="weighted-burden unit")
        fits[assay] = (f, fw, pts)
        wrapped = {"points": [{"x": p[1], "y": p[3], "label": lab.get(p[0], "?")} for p in pts], "xlabel": "3′ primer mismatches", "ylabel": f"{tl} Ct", "jitter": True}
        if f["status"] != "ok":
            out.append(panel(f"ct_{assay}", T, title, cap, "scatter", wrapped, status="insufficient", needs=f["reason"] + ". No line is drawn rather than a fit that the data cannot support.",
                             n=f.get("have"), minimum=f.get("minimum"),
                             table=_tbl(["sample", "3′ primer mismatches", "weighted burden", "Ct"], [[lab.get(p[0], "?"), p[1], _round(p[2]), p[3]] for p in pts])))
        else:
            wrapped.update({"band": f["band"]})
            out.append(panel(f"ct_{assay}", T, title,
                             cap + f" Effect = {f['effect']:+.2f} cycles per 3′ mismatch (95% CI {f['lo']:+.2f} to {f['hi']:+.2f}; permutation p = {f['p_perm']:.3f}; n = {f['n']}, "
                                   f"{f['n_carriers']} with ≥1 3′ mismatch).", "scatter", wrapped, notes={k: f[k] for k in ("effect", "lo", "hi", "p_perm", "n", "n_carriers")},
                             table=_tbl(["sample", "3′ primer mismatches", "weighted burden", "Ct"], [[lab.get(p[0], "?"), p[1], _round(p[2]), p[3]] for p in pts])))
        # adjusted for the other target's Ct
        if assay in other_of:
            oa, oc = other_of[assay]
            pts2, cov, restricted = [], [], []
            for sid, n3, w, ct in pts:
                oct_ = _ct(ev["meta"].get(sid), oc)
                if oct_ is None:
                    continue
                pts2.append((sid, n3, ct))
                cov.append(oct_)
                orec = ev["agg"].get((sid, oa))
                restricted.append(orec is not None and orec["full"] and orec["n3_primer"] == 0)
            adj = fit_effect([p[1] for p in pts2], [p[2] for p in pts2], [cov], min_carriers=S["assay_min_mismatch_samples"], min_n=S["assay_min_n"], B=S["perm"], seed=S["seed"])
            idx = [i for i, r in enumerate(restricted) if r]
            adj_r = fit_effect([pts2[i][1] for i in idx], [pts2[i][2] for i in idx], [[cov[i] for i in idx]], min_carriers=S["assay_min_mismatch_samples"], min_n=S["assay_min_n"],
                               B=S["perm"], seed=S["seed"]) if idx else {"status": "insufficient", "reason": "no samples with a clean other target", "n": 0, "n_carriers": 0}
            fits[assay] = (f, fw, pts, adj, adj_r, _tlabel(oc))
        else:
            fits[assay] = (f, fw, pts, None, None, "")
    # adjusted panels + regression table
    p_for_holm = {"unadjusted": [], "adjusted": []}
    for assay, v in fits.items():
        if not v:
            continue
        f, fw, pts, adj, adj_r, otl = v
        reg_rows.append([assay, "unadjusted, 3′ primer mismatches", f])
        reg_rows.append([assay, "unadjusted, weighted burden", fw])
        if adj is not None:
            reg_rows.append([assay, f"adjusted for {otl} Ct", adj])
            reg_rows.append([assay, f"adjusted for {otl} Ct, other target clean", adj_r])
    for family in ("unadjusted, 3′ primer mismatches", "adjusted for"):
        sel = [r for r in reg_rows if r[1].startswith(family) and "clean" not in r[1] and r[2].get("status") == "ok"]
        for r, p in zip(sel, holm([r[2]["p_perm"] for r in sel])):
            r[2]["p_holm"] = p
    tab_rows = []
    for assay, model, f in reg_rows:
        if f.get("status") == "ok":
            tab_rows.append([assay, model, f["n"], f["n_carriers"], f"{f['effect']:+.2f}", f"{f['lo']:+.2f} to {f['hi']:+.2f}", _ptxt(f["p_perm"]), _ptxt(f.get("p_holm")) if "p_holm" in f else "", ""])
        else:
            tab_rows.append([assay, model, f.get("n", 0), f.get("n_carriers", 0), "", "", "", "", "insufficient: " + f.get("reason", "")])
    # adjusted panel per assay
    for assay, v in fits.items():
        if not v:
            continue
        f, fw, pts, adj, adj_r, otl = v
        tl = _tlabel(ev["assays"][assay]["ct_col"])
        t = f"{assay}: effect adjusted for the {otl or 'other target'} Ct"
        base = (f"Coefficient of the 3′ primer mismatch count in Ct ~ mismatches + {otl} Ct (the other target's Ct stands in for viral load). HC3-robust 95% CI; permutation p (Freedman–Lane). "
                "If the other target also carries mismatches its Ct is a biased proxy: the 'other target clean' row restricts to samples where it does not.")
        if adj is None:
            out.append(na(f"adj_{assay}", T, t, base, "needs a second target with its own assay and Ct column"))
        elif adj["status"] != "ok":
            out.append(insuff(f"adj_{assay}", T, t, base, adj["reason"], adj.get("have"), adj.get("minimum")))
        else:
            rows_ = [{"name": "unadjusted", "effect": f["effect"], "lo": f["lo"], "hi": f["hi"], "n": f["n"]} if f["status"] == "ok" else None,
                     {"name": f"adjusted for {otl} Ct", "effect": adj["effect"], "lo": adj["lo"], "hi": adj["hi"], "n": adj["n"]},
                     {"name": "…other target clean", "effect": adj_r.get("effect"), "lo": adj_r.get("lo"), "hi": adj_r.get("hi"), "n": adj_r.get("n")} if adj_r.get("status") == "ok" else None]
            out.append(panel(f"adj_{assay}", T, t, base + f" Adjusted effect {adj['effect']:+.2f} cycles (95% CI {adj['lo']:+.2f} to {adj['hi']:+.2f}; p = {adj['p_perm']:.3f}; n = {adj['n']}).",
                             "forest", {"rows": [r for r in rows_ if r], "unit": "cycles per 3′ mismatch"},
                             table=_tbl(["model", "effect (cycles)", "low", "high", "n"], [[r["name"], _round(r["effect"], 2), _round(r["lo"], 2), _round(r["hi"], 2), r["n"]] for r in rows_ if r])))
    out.append(panel("regression_table", T, "Regression summary",
                     "Effect on Ct in cycles per 3′ primer mismatch (or per weighted-burden unit) with HC3-robust 95% CI and permutation p; Holm-adjusted p within each family of tests "
                     "(one test per assay). Rows without an estimate say why. Correlation in a confounded setting: no causal claim.", "table", None,
                     table=_tbl(["assay", "model", "n", "with ≥1 3′ mismatch", "effect (cycles)", "95% CI", "p (permutation)", "p (Holm)", "note"], tab_rows)))
    # Ct summary per assay/ct column
    cs = []
    for assay in sorted(ev["assays"]):
        d = ev["assays"][assay]
        pts = _assay_ct_points(ev, S, assay)
        if not pts:
            cs.append([assay, _tlabel(d["ct_col"]), 0, "", "", "", "", ""])
            continue
        cts = [p[3] for p in pts]
        with_ = [p[3] for p in pts if p[1] > 0]
        without = [p[3] for p in pts if p[1] == 0]
        cs.append([assay, _tlabel(d["ct_col"]), len(pts), _round(stats.median(cts), 2), f"{_round(stats.quantile(cts, .25), 2)}–{_round(stats.quantile(cts, .75), 2)}",
                   len(with_), _round(stats.median(with_), 2) if with_ else "", _round(stats.median(without), 2) if without else ""])
    out.append(panel("ct_summary", T, "Per-target Ct summary",
                     "Ct distribution of PCR-positives with a measured Ct and a fully called assay, and the medians with and without a 3′ primer mismatch (descriptive; the effect estimate is above).",
                     "table", None, table=_tbl(["assay", "target", "n", "median Ct", "IQR", "with ≥1 3′ mismatch", "median Ct (with)", "median Ct (without)"], cs)))
    return out, fits, reg_rows


def lod_whatif(fits: dict, ev, S) -> list:
    """Model-based what-if, only when the user gave a limit-of-detection Ct: positives within one effect-size of the limit."""
    lod = S.get("assay_lod_ct")
    if lod is None:
        return []
    rows = []
    for assay, v in fits.items():
        if not v:
            continue
        f, pts = v[0], v[2]
        if f.get("status") != "ok" or f["effect"] <= 0:
            continue
        cts = [p[3] for p in pts]
        near = [c for c in cts if lod - f["effect"] <= c <= lod]
        near_lo = [c for c in cts if lod - max(f["lo"], 0) <= c <= lod] if f["lo"] > 0 else []
        rows.append([assay, _round(f["effect"], 2), len(cts), len(near), _round(100 * len(near) / len(cts), 1), len(near_lo)])
    return rows


# ------------------------------------------------------------------ tab 6: discordance
def tab_discordance(ev, S, lab, fits) -> list:
    T = "discordance"
    thr = S["assay_dct_threshold"]
    pr = _pair(ev)
    titles = ["dct_hist", "dct_vs_burden", "explained", "flagged"]
    need = "needs assays for two targets, each with a Ct column in the sample table (default: GPC and L)"
    cap0 = {"dct_hist": "Distribution of ΔCt between the two targets.", "dct_vs_burden": "ΔCt against the net 3′ primer mismatch difference.",
            "explained": "How many discordant samples carry a 3′ primer mismatch in the lagging target.", "flagged": "Samples beyond the ΔCt threshold."}
    names = {"dct_hist": "ΔCt distribution", "dct_vs_burden": "ΔCt vs 3′ mismatch difference", "explained": "Explained fraction", "flagged": "Flagged discordant samples"}
    if not pr:
        return [na(p, T, names[p], cap0[p], need) for p in titles]
    (a1, a2), (c1, c2) = pr["assays"], pr["cols"]
    l1, l2 = _tlabel(c1), _tlabel(c2)
    recs = []
    for sid, m in ev["meta"].items():
        if not _is_pos(m):
            continue
        x1, x2 = _ct(m, c1), _ct(m, c2)
        if x1 is None or x2 is None:
            continue
        recs.append((sid, x1, x2, x1 - x2))
    if len(recs) < S["assay_min_n"]:
        return [insuff(p, T, names[p], cap0[p], f"only {len(recs)} positives have a measured Ct on both targets (minimum {S['assay_min_n']})") for p in titles]
    d = np.array([r[3] for r in recs])
    lo_b, hi_b = math.floor(d.min()), math.ceil(d.max())
    bins = []
    for b in range(int(lo_b), int(hi_b) + 1):
        n = int(((d >= b) & (d < b + 1)).sum()) + (int((d == hi_b).sum()) if b == hi_b else 0)
        bins.append({"lo": b, "hi": b + 1, "n": n, "flag": (b >= thr) or (b + 1 <= -thr)})
    out = [panel("dct_hist", T, f"ΔCt distribution ({l1} − {l2})",
                 f"Positive ΔCt = {l1} lags (later amplification). {len(recs)} positives with both Cts. Samples beyond ±{thr:g} cycles are flagged (orange): an operational default, not a validated "
                 "cut-off (setting assay_dct_threshold). Median ΔCt " + f"{float(np.median(d)):+.2f}; a median far from 0 means one assay runs systematically later, which is a calibration "
                 "difference between assays, not a mismatch finding.", "hist", {"bins": bins, "thresholds": [-thr, thr], "xlabel": f"ΔCt = Ct({l1}) − Ct({l2})"},
                 table=_tbl(["bin from", "bin to", "samples", "flagged"], [[b["lo"], b["hi"], b["n"], b["flag"]] for b in bins]))]
    # per sample classification
    cls, flagged = {}, []
    for sid, x1, x2, dc in recs:
        lag_assay, other_assay = (a1, a2) if dc > 0 else (a2, a1)
        lag_l = l1 if dc > 0 else l2
        r_lag = ev["agg"].get((sid, lag_assay))
        r_oth = ev["agg"].get((sid, other_assay))
        if r_lag is None or not r_lag["placed"] or r_lag["n_nl"] or r_lag["n_bad"]:
            cat = "undeterminable"
        elif r_lag["n3_primer"] >= 1:
            cat = "probable_mismatch"
        elif r_lag["n_unc"]:
            cat = "undeterminable"
        else:
            cat = "not_explained"
        cls[sid] = {"dct": dc, "lag": lag_l, "cat": cat, "r_lag": r_lag, "r_oth": r_oth, "flag": abs(dc) > thr}
    flagged = [(sid, c) for sid, c in cls.items() if c["flag"]]
    n_prob = sum(1 for _, c in flagged if c["cat"] == "probable_mismatch")
    n_not = sum(1 for _, c in flagged if c["cat"] == "not_explained")
    n_und = sum(1 for _, c in flagged if c["cat"] == "undeterminable")
    # signed regression: dCt ~ (n3_A - n3_B)
    sp = [(sid, c["r_lag"], c) for sid, c in cls.items()]
    xs, ys, labs = [], [], []
    for sid, x1, x2, dc in recs:
        r1, r2 = ev["agg"].get((sid, a1)), ev["agg"].get((sid, a2))
        if r1 and r2 and r1["full"] and r2["full"]:
            xs.append(r1["n3_primer"] - r2["n3_primer"])
            ys.append(dc)
            labs.append(sid)
    fx = fit_effect(xs, ys, min_carriers=S["assay_min_mismatch_samples"], min_n=S["assay_min_n"], B=S["perm"], seed=S["seed"], carrier=lambda v: v != 0, unit="net 3′ mismatch")
    pts = [{"x": x, "y": y, "label": lab.get(s, "?")} for x, y, s in zip(xs, ys, labs)]
    cap = (f"Each point is a positive with both Cts and both assays fully called. x = 3′ primer mismatches on {l1} minus those on {l2}; y = ΔCt. If mismatches delay amplification, the slope "
           f"is positive (cycles per net 3′ mismatch). Thresholds ±{thr:g} drawn for reference.")
    if fx["status"] != "ok":
        out.append(panel("dct_vs_burden", T, "ΔCt vs 3′ mismatch difference", cap, "scatter", {"points": pts, "xlabel": f"3′ mismatches {l1} − {l2}", "ylabel": "ΔCt", "jitter": True, "hlines": [-thr, thr]},
                         status="insufficient", needs=fx["reason"] + ". No line is drawn.", n=fx.get("have"), minimum=fx.get("minimum")))
    else:
        out.append(panel("dct_vs_burden", T, "ΔCt vs 3′ mismatch difference",
                         cap + f" Slope {fx['effect']:+.2f} cycles per net 3′ mismatch (95% CI {fx['lo']:+.2f} to {fx['hi']:+.2f}; permutation p = {fx['p_perm']:.3f}; n = {fx['n']}).", "scatter",
                         {"points": pts, "xlabel": f"3′ mismatches {l1} − {l2}", "ylabel": "ΔCt", "jitter": True, "band": fx["band"], "hlines": [-thr, thr]},
                         notes={k: fx[k] for k in ("effect", "lo", "hi", "p_perm", "n")},
                         table=_tbl(["sample", "net 3′ mismatches", "ΔCt"], [[p["label"], p["x"], _round(p["y"], 2)] for p in pts])))
    # explained fraction
    det = n_prob + n_not
    base_cap = ("Among flagged samples with a determinable lagging target: the share carrying ≥1 3′ primer mismatch in that target (Wilson 95% CI). To judge it against chance, the same "
                "share is computed among all other positives, taking the higher-Ct target as 'lagging'.")
    if not flagged:
        out.append(insuff("explained", T, "Explained fraction", base_cap, f"no positive has |ΔCt| above {thr:g}"))
    else:
        lo, hi = stats.wilson(n_prob, det) if det else (float("nan"), float("nan"))
        non = [(sid, c) for sid, c in cls.items() if not c["flag"] and c["cat"] in ("probable_mismatch", "not_explained") and abs(c["dct"]) > 0]
        b_with = sum(1 for _, c in non if c["cat"] == "probable_mismatch")
        fe = stats.fisher_exact(n_prob, n_not, b_with, len(non) - b_with) if det and non else None
        res = {"flagged": len(flagged), "probable": n_prob, "not_explained": n_not, "undeterminable": n_und, "fraction": _round(n_prob / det, 3) if det else None,
               "ci": [_round(lo, 3), _round(hi, 3)] if det else None, "background_n": len(non), "background_with": b_with,
               "background_fraction": _round(b_with / len(non), 3) if non else None,
               "background_ci": [_round(v, 3) for v in stats.wilson(b_with, len(non))] if non else None, "fisher_p": _round(fe["p"], 4) if fe else None, "odds_ratio": _round(fe["odds_ratio"], 2) if fe else None}
        out.append(panel("explained", T, "Explained fraction", base_cap, "counts", res,
                         table=_tbl(["measure", "value"], [["flagged discordant (|ΔCt| > %g)" % thr, len(flagged)], ["probable mismatch case", n_prob], ["discordant, not explained by mismatch", n_not],
                                                           ["undeterminable (lagging target not fully called or not placed)", n_und],
                                                           ["explained fraction (determinable only)", res["fraction"]], ["95% CI (Wilson)", f"{res['ci'][0]}–{res['ci'][1]}" if res["ci"] else ""],
                                                           ["background: unflagged positives with a 3′ mismatch in the lagging target", f"{b_with} of {len(non)}"],
                                                           ["Fisher exact p (flagged vs background)", _ptxt(fe["p"]) if fe else ""]])))
    # flagged table
    frows = []
    for sid, c in sorted(flagged, key=lambda kv: -abs(kv[1]["dct"])):
        catname = {"probable_mismatch": "probable mismatch case", "not_explained": "discordant, not explained by mismatch", "undeterminable": "undeterminable"}[c["cat"]]
        rl, ro = c["r_lag"], c["r_oth"]
        frows.append([lab.get(sid, "?"), _round(c["dct"], 2), c["lag"], (rl["n3_primer"] if rl and rl["placed"] else ""), (ro["n3_primer"] if ro and ro["placed"] else ""),
                      ("fully called" if rl and rl["full"] else ("N under oligo" if rl and rl["n_unc"] else "not placed" if rl else "no assay row")), catname])
    out.append(panel("flagged", T, "Flagged discordant samples",
                     f"Positives with |ΔCt| > {thr:g}. 'Probable mismatch case' needs a 3′ primer mismatch in the lagging target (the one with the higher Ct); otherwise the discordance is shown as not "
                     "explained by mismatch (low viral load, inhibition, sampling and assay calibration are all candidates). Rows use anonymous labels.", "table", None,
                     table=_tbl(["sample", "ΔCt", "lagging target", "3′ primer mm (lagging)", "3′ primer mm (other)", "lagging target call", "classification"], frows)))
    return out


# ------------------------------------------------------------------ tab 7: candidate false negatives
_CAND = ("LIKELY_MISSED_LASV", "POSSIBLE_LOW_LEVEL_LASV")


def _note_flags(notes: str) -> list:
    out = []
    for n in (notes or "").split(";"):
        n = n.strip()
        if not n:
            continue
        n = re.sub(r"\(.*?\)", "", n)
        out.append(n.replace("_", " "))
    return out


def tab_falseneg(ev, S, lab) -> list:
    T = "falseneg"
    neg = ev.get("negatives") or []
    titles = {"fn_table": "RT-PCR negatives with sequencing reads", "fn_profile": "Mismatch profile of the candidates", "fn_decomp": "Detection-gap decomposition"}
    if not neg:
        return [na(p, T, t, "Candidate false negatives from the negatives audit.",
                   "needs PCR-negative samples with mapping statistics: the negatives audit (14_negatives_audit) runs when the sample table has PCR-negatives and reads") for p, t in titles.items()]
    ntc = ("no_ntc" if any("no_negative_control_available" in (r.get("notes") or "") for r in neg) else
           "clean" if any("negative_control_clean" in (r.get("notes") or "") for r in neg) else "adjusted")
    banner = {"no_ntc": "No negative-template control on this run: the read evidence is NOT control-adjusted, so no sample is called missed. Every row is a lead to re-test.",
              "clean": "A negative-template control with no target reads was present: read evidence is control-adjusted (no contamination floor).",
              "adjusted": "Read evidence is adjusted against the run's negative-template control."}[ntc]
    cands = [r for r in neg if r.get("call") in _CAND]
    rows, prof, dec = [], [], Counter()
    for r in sorted(cands, key=lambda r: (r["call"] != "LIKELY_MISSED_LASV", _nat(r["sample_id"]))):
        sid = r["sample_id"]
        recs = {a: ev["agg"].get((sid, a)) for a in ev["assays"]}
        clean = [a for a, x in recs.items() if x and x["full"] and x["n3_primer"] == 0]
        hit = [a for a, x in recs.items() if x and x["placed"] and x["n3_primer"] >= 1]
        evaluable = bool(clean or hit)
        mism = evaluable and not clean
        lowload = r["call"] == "POSSIBLE_LOW_LEVEL_LASV"
        cat = "undeterminable" if not evaluable else "mismatch_explained" if mism else "low_load_compatible" if lowload else "unexplained"
        dec[cat] += 1
        rows.append([lab.get(sid, "?"), {"LIKELY_MISSED_LASV": "likely missed (audit verdict)", "POSSIBLE_LOW_LEVEL_LASV": "possible low-level signal (audit verdict)"}.get(r["call"], r["call"]), _round(_f(r.get("breadth_1X")), 3), _round(_f(r.get("breadth_10X")), 3), r.get("fold_over_ntc", ""),
                     "; ".join(_note_flags(r.get("notes"))), {"mismatch_explained": "mismatch-explained", "low_load_compatible": "low-viral-load-compatible", "unexplained": "unexplained",
                                                             "undeterminable": "undeterminable"}[cat]])
        for a, x in recs.items():
            prof.append({"label": lab.get(sid, "?"), "assay": a, "n3": (x["n3_primer"] if x and x["placed"] else None), "w": (_round(x["w"]) if x and x["placed"] else None),
                         "status": ("fully called" if x and x["full"] else "N under oligo" if x and x["n_unc"] else "not placed" if x else "no assay row")})
    cap1 = (banner + " Verdicts are the negatives audit's own (read breadth against the control and the index-hopping floor); candidates are samples the audit called 'likely missed' or 'possible low-level signal'. "
            f"Audit defaults: breadth ≥ {S['min_breadth10']:g} at 10× for likely, ≥ {S['min_breadth1']:g} at 1× for possible. Candidate false negative = a lead, never a finding.")
    out = [panel("fn_table", T, titles["fn_table"], cap1, "table", {"control": ntc, "n_negatives": len(neg), "n_candidates": len(cands)},
                 table=_tbl(["sample", "audit verdict", "breadth ≥1×", "breadth ≥10×", "fold over control", "audit notes", "decomposition"], rows),
                 status="ok" if cands else "insufficient", needs="" if cands else f"the audit found no candidate among {len(neg)} PCR-negatives")]
    if not cands:
        out += [insuff("fn_profile", T, titles["fn_profile"], "3′ burden in each target's oligo set for the candidates.", "no candidate false negatives"),
                insuff("fn_decomp", T, titles["fn_decomp"], "Candidates by probable cause.", "no candidate false negatives")]
        return out
    out.append(panel("fn_profile", T, titles["fn_profile"],
                     "For each candidate: 3′ primer mismatches and weighted burden of every assay's oligo set on the (usually low-coverage) consensus. Blank = the oligo site was not placed; "
                     "'N under oligo' means the count is a lower bound.", "table", {"rows": prof},
                     table=_tbl(["sample", "assay", "3′ primer mismatches", "weighted burden", "call status"], [[p["label"], p["assay"], p["n3"] if p["n3"] is not None else "", p["w"] if p["w"] is not None else "", p["status"]] for p in prof])))
    out.append(panel("fn_decomp", T, titles["fn_decomp"],
                     "Rules, applied in this order. Undeterminable: no assay's oligo set could be evaluated on the consensus. Mismatch-explained: every evaluable assay carries ≥1 3′ primer "
                     "mismatch and none is clean (the data do not record which targets each negative was tested with, so all assays in the table are assumed tested). Low-viral-load-compatible: "
                     "otherwise, and the audit's evidence is only low-level (breadth below the 10× criterion). Unexplained: the rest. These are probable causes to test, not diagnoses.", "bars",
                     {"categories": ["mismatch-explained", "low-viral-load-compatible", "unexplained", "undeterminable"],
                      "series": [{"name": "candidates", "values": [dec["mismatch_explained"], dec["low_load_compatible"], dec["unexplained"], dec["undeterminable"]]}]},
                     table=_tbl(["category", "candidates"], [["mismatch-explained", dec["mismatch_explained"]], ["low-viral-load-compatible", dec["low_load_compatible"]],
                                                              ["unexplained", dec["unexplained"]], ["undeterminable", dec["undeterminable"]]])))
    return out


# ------------------------------------------------------------------ assembly
def not_assessed_pack(why: str) -> dict:
    return {"pack": PACK, "status": "not_assessed", "title": "In-silico assay evaluation", "needs": why,
            "how": [f"Provide your own assay table (setting `assays`; start from {TEMPLATE}): one row per primer or probe with assay, oligo, role (F, R or P), segment and sequence.",
                    "Only sequences you have verified against the source paper or kit insert belong in it. GenoSuv ships none, because an unverified oligo would give a wrong conclusion.",
                    "Commercial kits that do not disclose their oligos cannot be evaluated in silico; use the Ct columns (GPC and L) to compare targets empirically instead.",
                    "Run the pipeline again with the table set; this page then fills in."],
            "tabs": [], "kpis": [], "reading_rules": READING_RULES}


def build(results_dir, run_dir=None, **opts) -> tuple:
    """(pack, restricted_id_map). `pack` is JSON-safe and carries no identifiers; `restricted_id_map` (label, sample_id, lab_id rows) must go to its own
    restricted file and never into the page."""
    labels_fn = opts.pop("labels", None)
    res = Path(results_dir)
    run = Path(run_dir) if run_dir else res.parent
    S = settings(run, opts)
    inp = load_inputs(res, run, S, opts.get("assays_table"))
    if not inp["samples"]:
        return not_assessed_pack("the sample table (11_summary/sample_table.tsv) was not found: run the pipeline through the summary step"), []
    if inp["table_error"]:
        return not_assessed_pack(inp["table_error"]), []
    if not inp["table"] and not inp["oligo_rows"]:
        return not_assessed_pack("no assay table was supplied and no assay results exist (setting `assays`)"), []
    if not inp["oligo_rows"]:
        return not_assessed_pack("the assay results (09_assays/assay_oligo_mismatches.tsv) were not found: the assay step did not run, or no sample genome carried a target segment"), []
    ev = evaluate(inp, S)
    ev["negatives"] = inp["negatives"]
    ids = [r["sample_id"] for r in inp["samples"] if r.get("sample_id")]
    if labels_fn is not None:                   # the dashboard framework's own labels, so every pack shows the same S001 for the same sample
        lab = {sid: labels_fn(sid) for sid in ids}
        labels = {}
    else:
        labels = anon_labels(ids)
        show = S["dashboard_show_ids"]
        lab = {sid: (sid if show else l) for sid, l in labels.items()}
    tabs_panels = []
    t1, t2, t3, t4 = tab_assays(ev, S, lab), tab_burden(ev, S, lab), tab_asymmetry(ev, S, lab), tab_lineage(ev, S, lab)
    t5, fits, regs = tab_ct(ev, S, lab)
    t6 = tab_discordance(ev, S, lab, fits)
    t7 = tab_falseneg(ev, S, lab)
    what = lod_whatif(fits, ev, S)
    if S["assay_lod_ct"] is not None:
        t5.append(panel("lod_whatif", "ct", f"What-if: positives within one effect-size of the limit of detection (Ct {S['assay_lod_ct']:g})",
                        "Model-based, not an observation: if the fitted effect (cycles per 3′ mismatch) were causal, a positive whose Ct is within that many cycles of your limit of detection "
                        "would be lost by one more 3′ mismatch. Shown only for assays with an estimated positive effect.", "table", None,
                        table=_tbl(["assay", "effect (cycles)", "positives", "within effect of the limit", "% of positives", "…using the CI's lower bound"], what),
                        status="ok" if what else "insufficient", needs="" if what else "no assay has an estimated positive effect"))
    panels = {"assays": t1, "burden": t2, "asymmetry": t3, "lineage": t4, "ct": t5, "discordance": t6, "falseneg": t7}
    # KPIs
    agg = ev["agg"]
    full_by_sid = defaultdict(list)
    for (sid, a), r in agg.items():
        if r["full"]:
            full_by_sid[sid].append(r)
    n_eval = len(full_by_sid)
    n_any3 = sum(1 for rs in full_by_sid.values() if any(r["n3_primer"] > 0 for r in rs))
    flagged = next((p for p in t6 if p["id"] == "explained"), {})
    fd = flagged.get("data") or {}
    fn = next((p for p in t7 if p["id"] == "fn_table"), {})
    fnd = fn.get("data") or {}
    lo, hi = stats.wilson(n_any3, n_eval) if n_eval else (float("nan"), float("nan"))
    kpis = [{"label": "genomes evaluated", "value": n_eval, "hint": "every oligo of ≥1 assay fully called"},
            {"label": "assays", "value": len(ev["assays"])}, {"label": "oligos", "value": len({(o["assay"], o["oligo"]) for o in ev["oligos"]})},
            {"label": "with a 3′ primer mismatch", "value": f"{100 * n_any3 / n_eval:.0f}%" if n_eval else "–", "hint": f"{n_any3} of {n_eval}" + (f" (95% CI {100 * lo:.0f}–{100 * hi:.0f}%)" if n_eval else "")},
            {"label": "discordant (|ΔCt| > %g)" % S["assay_dct_threshold"], "value": fd.get("flagged", "–")},
            {"label": "probable mismatch cases", "value": fd.get("probable", "–")},
            {"label": ("candidate leads (no control)" if fnd.get("control") == "no_ntc" else "candidate false negatives"), "value": fnd.get("n_candidates", "–")}]
    pack = {"pack": PACK, "status": "ok", "title": "In-silico assay evaluation", "pathogen": S["pathogen"], "kpis": kpis,
            "tabs": [{"id": tid, "title": title, "panels": panels[tid]} for tid, title in TABS], "reading_rules": READING_RULES,
            "settings": {k: S[k] for k in ("assay_dct_threshold", "assay_lod_ct", "assay_min_mismatch_samples", "assay_min_n", "k_anonymity")},
            "source": {"assay_table": inp["table_name"] or "(not available: only the assay results were found)", "samples": len(ids)}}
    restricted = [{"label": labels[r["sample_id"]], "sample_id": r["sample_id"], "lab_id": r.get("lab_id", "")} for r in inp["samples"] if r.get("sample_id")] if labels else []
    return clean(pack), restricted
