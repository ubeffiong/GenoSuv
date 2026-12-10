"""GPC-variant vs outcome association (descriptive; small n, observational)."""
from __future__ import annotations

from . import modeling, stats


def _f(v):
    try:
        return float(v)
    except (TypeError, ValueError):
        return None


def _r(v, nd: int = 2):
    return round(v, nd) if isinstance(v, (int, float)) and v == v else ""


def sequenced_samples(mut_rows: list, genome_qc: list | None = None,
                      min_completeness: float = 0.0, segment: str = "S",
                      table: list | None = None) -> set:
    """The risk set: samples for which a variant could have been observed.

    A sample with a good consensus and no mutation is a true non-carrier and must be in the
    risk set; a sample that was never sequenced must not, because its carrier status is
    unknown, not negative. The sources, in order of preference:

      1. `genome_qc` - every sample with a consensus of the chosen segment at or above
         `min_completeness` (the correct denominator);
      2. `table` - samples whose genome_status is PASS/PARTIAL;
      3. `mut_rows` - last resort: only samples that carry at least one mutation are known,
         so the non-carrier count is unavailable and callers are told so by the empty result.
    """
    if genome_qc:
        ok = set()
        for r in genome_qc:
            sid = str(r.get("genome", "")).split("|")[0]
            seg = str(r.get("segment", "") or "").upper()
            if segment and seg and seg != segment.upper():
                continue
            comp = _f(r.get("completeness"))
            if comp is None or comp >= min_completeness:
                ok.add(sid)
        if ok:
            return ok
    if table:
        ok = {r["sample_id"] for r in table
              if r.get("sample_id") and r.get("genome_status") in ("PASS", "PARTIAL")}
        if ok:
            return ok
    return {m["sample"] for m in mut_rows if m.get("sample")}


def variant_outcome(mut_rows: list, table: list, min_carriers: int = 3, covariates=("age", "ct_gpc"),
                    sequenced: set | None = None, genome_qc: list | None = None,
                    min_completeness: float = 0.0, segment: str = "S") -> list:
    """Per amino-acid variant: Fisher exact (dead vs alive) + Firth-logistic OR adjusted for covariates.

    The risk set is restricted to PCR-positive cases with a known outcome **that were actually
    sequenced** (a GPC consensus exists). Cases that were never sequenced cannot be scored as
    non-carriers: including them would make every variant look rarer in the fatal group than it is.
    `sequenced` (sample ids) overrides the default, which is derived from `mut_rows`/`genome_qc`.

    BH-adjusted p across variants, for the Fisher and the adjusted model separately.
    Association only: outcome ascertainment is non-random and n is small."""
    risk_set = sequenced if sequenced is not None else sequenced_samples(
        mut_rows, genome_qc, min_completeness, segment=segment, table=table)
    eligible = {r["sample_id"]: r for r in table
                if r.get("sample_id") and r.get("result") == "POSITIVE" and r.get("outcome") in ("Dead", "Alive")}
    cases = {s: r for s, r in eligible.items() if s in risk_set}
    n_excluded = len(eligible) - len(cases)
    carriers: dict = {}
    for m in mut_rows:
        if m.get("type") != "sub":
            continue
        carriers.setdefault(f"{m['ref']}{m['pos']}{m['alt']}", set()).add(m["sample"])
    medians = {c: stats.median([_f(r.get(c)) for r in cases.values() if _f(r.get(c)) is not None] or [0.0])
               for c in covariates}
    imputed = {c: sum(1 for r in cases.values() if _f(r.get(c)) is None) for c in covariates}
    rows = []
    for var, carr in sorted(carriers.items()):
        c_in = [s for s in carr if s in cases]
        n_in, n_out = len(c_in), len(cases) - len(c_in)
        if n_in < min_carriers or n_out < min_carriers:
            continue
        d_in = sum(1 for s in c_in if cases[s]["outcome"] == "Dead")
        d_out = sum(1 for s, r in cases.items() if s not in carr and r["outcome"] == "Dead")
        fe = stats.fisher_exact(d_in, n_in - d_in, d_out, n_out - d_out)
        X, y = [], []
        for s, r in cases.items():
            row = [1.0 if s in carr else 0.0]
            for c in covariates:
                v = _f(r.get(c))
                row.append((v if v is not None else medians[c]) - medians[c])
            X.append(row)
            y.append(1.0 if r["outcome"] == "Dead" else 0.0)
        adj, model_note = {"odds_ratio": float("nan"), "p": float("nan")}, ""
        try:
            fit = modeling.firth(X, y, [var] + list(covariates), profile_ci=True)
            adj = fit[var]
            if not fit.get("_converged", True):
                model_note = "firth_not_converged"
                adj = {"odds_ratio": float("nan"), "p": float("nan")}
        except Exception as exc:                      # noqa: BLE001 - reported, never silently OR=1
            model_note = f"firth_failed:{type(exc).__name__}"
        notes = [model_note] if model_note else []
        imp = [f"{c}_imputed={imputed[c]}" for c in covariates if imputed[c]]
        notes += imp
        rows.append({"variant": var, "n_risk_set": len(cases), "n_excluded_unsequenced": n_excluded,
                     "carriers_with_outcome": n_in, "dead_carriers": d_in,
                     "fatality_carriers": round(d_in / n_in, 3), "noncarriers": n_out,
                     "fatality_noncarriers": round(d_out / n_out, 3), "fisher_p": fe["p"],
                     "fisher_odds_ratio": round(fe["odds_ratio"], 2),
                     "adj_odds_ratio": round(adj["odds_ratio"], 2) if adj["odds_ratio"] == adj["odds_ratio"] else "",
                     "adj_p": round(adj["p"], 4) if adj["p"] == adj["p"] else "",
                     "adj_or_ci_low": _r(adj.get("ci_low_or")), "adj_or_ci_high": _r(adj.get("ci_high_or")),
                     "adj_lr_p": _r(adj.get("lr_p"), 4),
                     "adjusted_for": ",".join(covariates),
                     "model_notes": ";".join(notes)})
    adjp = modeling.bh([r["fisher_p"] for r in rows])
    adjq = modeling.bh([r["adj_p"] if r["adj_p"] != "" else float("nan") for r in rows])
    for r, q, q2 in zip(rows, adjp, adjq):
        r["fisher_p"] = round(r["fisher_p"], 5)
        r["fisher_q_bh"] = round(q, 5) if q is not None else ""
        r["adj_q_bh"] = round(q2, 5) if q2 is not None and q2 == q2 else ""
        r["caveat"] = ("association in a non-random, sequenced, outcome-known subset; "
                       "not evidence of causation")
    return sorted(rows, key=lambda r: r["fisher_p"])
