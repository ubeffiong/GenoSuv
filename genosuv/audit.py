"""Negatives audit, Ct-vs-mismatch analysis and co-detection summaries.

None of these establish causation: a LASV read signal in a PCR-negative is a lead for
re-testing, a mismatch is a hypothesis, and a co-detected organism is not necessarily the cause."""
from __future__ import annotations

import datetime as dt

from . import stats


def _f(v):
    try:
        return float(v)
    except (TypeError, ValueError):
        return None


def _best(row: dict, prefix: str):
    vals = [_f(v) for k, v in row.items() if k.startswith(prefix) and _f(v) is not None]
    return max(vals) if vals else None


def _frac(m: dict):
    t, a = _f(m.get("total_reads")), _f(m.get("mapped_reads"))
    return a / t if t and a is not None else None


def negatives_audit(rows: list, mapstats: list, ntc_ids=(), min_breadth10=0.5, min_breadth1=0.10,
                    min_fold=10.0, late_days=7, early_days=2, hopping: dict | None = None,
                    max_hop_fraction: float = 0.01) -> list:
    """Per PCR-negative sample: LASV read evidence, control-adjusted, plus timing/assay context.

    A clean negative control (zero LASV-mapping reads) must not suppress the audit: with
    ntc_frac == 0 there is no contamination floor, so every sample with signal is *above*
    the control. Dividing by it would be a division by zero and previously made the
    fold-change unavailable, which called every negative NO_LASV_EVIDENCE.

    `hopping` optionally maps sample_id -> index-hopping read fraction (from the demux
    reports); a signal at or below the hopping floor is flagged, not called."""
    ms = {r["sample"]: r for r in mapstats}
    ntc_fracs = [_frac(ms[n]) for n in ntc_ids if n in ms and _frac(ms[n]) is not None]
    ntc_frac = max(ntc_fracs) if ntc_fracs else None
    clean_control = ntc_frac is not None and ntc_frac <= 0
    out = []
    for r in rows:
        if r.get("result") != "NEGATIVE" or not r.get("sample_id"):
            continue
        m = ms.get(r["sample_id"])
        if m is None:
            out.append({"sample_id": r["sample_id"], "lab_id": r.get("lab_id", ""), "call": "NO_MAPPING_DATA",
                        "notes": "no mapping statistics for this sample"})
            continue
        frac, b1, b10 = _frac(m), _best(m, "breadth_1X_"), _best(m, "breadth_10X_")
        if clean_control:
            fold = float("inf") if frac else None
            above_ntc = True
        else:
            fold = (frac / ntc_frac) if (frac is not None and ntc_frac) else None
            above_ntc = ntc_frac is None or (fold is not None and fold >= min_fold)
        hop = None if hopping is None else _f(hopping.get(r["sample_id"]))
        above_hop = hop is None or frac is None or frac > max(hop, 0.0)
        if b10 is not None and b10 >= min_breadth10 and above_ntc and above_hop:
            call = "LIKELY_MISSED_LASV"
        elif b1 is not None and b1 >= min_breadth1 and above_ntc and above_hop:
            call = "POSSIBLE_LOW_LEVEL_LASV"
        elif (b1 is not None and b1 >= min_breadth1) and not (above_ntc and above_hop):
            call = "SIGNAL_AT_CONTAMINATION_FLOOR"
        else:
            call = "NO_LASV_EVIDENCE"
        notes = []
        if ntc_frac is None:
            notes.append("no_negative_control_available:calls_not_control_adjusted")
        elif clean_control:
            notes.append("negative_control_clean(zero_mapped):no_contamination_floor")
        if hop is not None and not above_hop:
            notes.append(f"at_or_below_index_hopping_floor({hop:.2g})")
        if hop is not None and max_hop_fraction and hop > max_hop_fraction:
            notes.append(f"high_index_hopping({hop:.2g})")
        days = None
        try:
            if r.get("onset_date") and r.get("collection_date"):
                days = (dt.date.fromisoformat(r["collection_date"]) - dt.date.fromisoformat(r["onset_date"])).days
        except ValueError:
            pass
        if days is not None:
            if days > late_days:
                notes.append(f"late_sample({days}d_after_onset)")
            elif days <= early_days:
                notes.append(f"early_sample({days}d_after_onset)")
        if r.get("assay_risk") == "HIGH":
            notes.append("primer_probe_mismatch_risk")
        out.append({"sample_id": r["sample_id"], "lab_id": r.get("lab_id", ""), "mapped_fraction": "" if frac is None else round(frac, 6),
                    "fold_over_ntc": "" if fold is None else ("inf" if fold == float("inf") else round(fold, 1)), "breadth_1X": "" if b1 is None else round(b1, 4),
                    "breadth_10X": "" if b10 is None else round(b10, 4), "days_onset_to_collection": "" if days is None else days,
                    "outcome": r.get("outcome", ""), "call": call, "notes": ";".join(notes)})
    return out


def _default_ct_column(assay: str, rows_for_assay: dict) -> str:
    """Pick the Ct column that matches the assay's target segment.

    An L-segment assay must not be correlated against the GPC (S segment) Ct: the two targets
    have different sensitivities, so mixing them manufactures or hides associations."""
    segs = {str(a.get("segment", "")).upper() for a in rows_for_assay.values()}
    segs.discard("")
    if segs == {"L"}:
        return "ct_l"
    if segs == {"S"}:
        return "ct_gpc"
    name = (assay or "").upper()
    if "GPC" in name or "_S" in name or name.endswith("S"):
        return "ct_gpc"
    if "LPOL" in name or "POL" in name or "_L" in name or name.endswith("L"):
        return "ct_l"
    return "ct_gpc"


def ct_vs_mismatch(rows: list, assay_summary: list, assay_ct: dict | None = None) -> list:
    """Correlate Ct with weighted mismatch burden per assay among PCR-positives.

    assay_ct maps assay name -> Ct column (default ct_gpc). Higher Ct with more mismatches supports reduced
    sensitivity; it still needs wet-lab confirmation."""
    assay_ct = dict(assay_ct or {})
    pos = {r["sample_id"]: r for r in rows if r.get("result") == "POSITIVE" and r.get("sample_id")}
    by_assay: dict = {}
    for a in assay_summary:
        sid = a["genome"].split("|")[0]
        if sid in pos:
            by_assay.setdefault(a["assay"], {})[sid] = a
    out = []
    for assay, d in by_assay.items():
        col = assay_ct.get(assay) or _default_ct_column(assay, d)
        ct, w, mm = [], [], []
        for sid, a in d.items():
            c = _f(pos[sid].get(col))
            if c is None:
                continue
            ct.append(c)
            w.append(_f(a["weighted"]) or 0.0)
            mm.append(_f(a["mismatches"]) or 0)
        sp = stats.spearman(w, ct)
        with_mm = [c for c, m in zip(ct, mm) if m > 0]
        without = [c for c, m in zip(ct, mm) if m == 0]
        mw = stats.mann_whitney(with_mm, without)
        out.append({"assay": assay, "ct_column": col, "n": len(ct), "n_with_mismatch": len(with_mm),
                    "median_ct_with_mismatch": round(stats.median(with_mm), 2) if with_mm else "",
                    "median_ct_without": round(stats.median(without), 2) if without else "",
                    "spearman_rho_weighted_vs_ct": round(sp["rho"], 3) if sp["rho"] == sp["rho"] else "",
                    "spearman_p": round(sp["p"], 4) if sp["p"] == sp["p"] else "",
                    "mann_whitney_p": round(mw["p"], 4) if mw["p"] == mw["p"] else "",
                    "interpretation": "association only; confirm with wet-lab re-test using mismatch-corrected primers"})
    # GPC vs L Ct discordance as a target-site-variation signal
    pairs = [(abs(_f(r["ct_gpc"]) - _f(r["ct_l"])), r["sample_id"]) for r in pos.values()
             if _f(r.get("ct_gpc")) is not None and _f(r.get("ct_l")) is not None]
    if pairs and assay_summary:
        wmap: dict = {}
        for a in assay_summary:
            wmap[a["genome"].split("|")[0]] = wmap.get(a["genome"].split("|")[0], 0.0) + (_f(a["weighted"]) or 0.0)
        xs = [wmap.get(s, 0.0) for _, s in pairs]
        sp = stats.spearman(xs, [p for p, _ in pairs])
        out.append({"assay": "ALL", "ct_column": "|ct_gpc - ct_l|", "n": sp["n"], "n_with_mismatch": sum(1 for x in xs if x > 0),
                    "median_ct_with_mismatch": "", "median_ct_without": "",
                    "spearman_rho_weighted_vs_ct": round(sp["rho"], 3) if sp["rho"] == sp["rho"] else "",
                    "spearman_p": round(sp["p"], 4) if sp["p"] == sp["p"] else "", "mann_whitney_p": "",
                    "interpretation": "Ct discordance between targets as a signal of target-site variation"})
    return out


def codetection(pathogen_rows: list, rows: list) -> list:
    """Detected non-LASV taxa by PCR result and (among LASV-positives) by outcome."""
    meta = {r["sample_id"]: r for r in rows if r.get("sample_id")}
    n_pos = sum(1 for r in meta.values() if r.get("result") == "POSITIVE")
    n_neg = sum(1 for r in meta.values() if r.get("result") == "NEGATIVE")
    taxa = sorted({p["taxon"] for p in pathogen_rows if str(p.get("detected")) == "1"})
    out = []
    for t in taxa:
        det = {p["sample"] for p in pathogen_rows if p["taxon"] == t and str(p.get("detected")) == "1"}
        dp = sum(1 for s in det if meta.get(s, {}).get("result") == "POSITIVE")
        dn = sum(1 for s in det if meta.get(s, {}).get("result") == "NEGATIVE")
        fe = stats.fisher_exact(dp, n_pos - dp, dn, n_neg - dn) if n_pos and n_neg else {"p": "", "odds_ratio": ""}
        pos_known = [s for s in det if meta.get(s, {}).get("result") == "POSITIVE" and meta[s].get("outcome") in ("Dead", "Alive")]
        dead = sum(1 for s in pos_known if meta[s]["outcome"] == "Dead")
        out.append({"taxon": t, "detected_in_lasv_positive": dp, "n_lasv_positive": n_pos,
                    "detected_in_lasv_negative": dn, "n_lasv_negative": n_neg,
                    "fisher_p_pos_vs_neg": round(fe["p"], 4) if fe["p"] != "" else "",
                    "positives_with_known_outcome": len(pos_known), "dead_among_them": dead,
                    "caveat": "detection is not causation; interpret with clinical data and confirmatory testing"})
    return out
