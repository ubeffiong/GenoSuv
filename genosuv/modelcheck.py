"""Simulate-and-recover checks with planted truth for the case-count Rt model and the transmission-tree wrappers.

What this proves and what it does not. A model is "validated on simulation" when, on epidemics this module simulates from a known
effective reproduction number (renewal process, known generation-time distribution, seeded), the model's 95% intervals cover the planted
value about 95% of the time and its point estimate is not biased. That shows the code implements the estimator it claims to, when the
estimator's own assumptions hold. It says NOTHING about real surveillance data, where reporting delay, changing ascertainment, imported cases
and a wrong serial interval all break those assumptions. The sensitivity scenarios below show how much: a wrong generation time or very
few cases make the intervals miss, which is the point of running them. The label that results is always
"exploratory: validated on simulation only, not on real data"; no status in the record removes the real-data caveat.

Parts.
  1. simulate_renewal / simulate_reported: a seeded renewal epidemic with piecewise-constant R(t), optional under-ascertainment
     (binomial thinning) and a reporting delay (multinomial over a delay distribution).
  2. check_rt: runs epimodels.rt_cori over many seeds and measures bias, 95% interval coverage, interval width and the number of
     replicates with no estimate. run_checks() runs the baseline (pass/fail criteria) and the sensitivity scenarios (reported, not gated).
  3. Transmission trees (outbreaker2 / TransPhylo as wrapped in genosuv.transmission): the R tools themselves are NOT run here (no
     Rscript packages are assumed). What is here and unit-tested: simulate_outbreak (a planted transmission tree with sequences and dates),
     write_outbreaker_inputs (files the wrapper takes), read_links (parse the wrapper's output table) and score_links (accuracy and
     calibration of inferred infectors against the planted truth). tools/validate_transmission.py drives them for a human with R.
  4. The validation record genosuv/data/model_validation.json and label(): the text every output uses for a model's status.

Statuses: validated_on_simulation, not_run, failed. A model is recorded validated_on_simulation only if run_checks() meets CRITERIA
when the harness is actually run (`genosuv model-check --write`).
"""
from __future__ import annotations

import csv
import datetime as dt
import json
import math
from pathlib import Path

import numpy as np

from . import epimodels

RECORD_PATH = Path(__file__).resolve().parent / "data" / "model_validation.json"
STATUSES = ("validated_on_simulation", "not_run", "failed")
REAL_DATA_CAVEAT = "not validated on real data"

# --------------------------------------------------------------------------- criteria and scenarios
NOMINAL = 0.95
BIAS_TOL = 0.05                 # |mean relative bias of the posterior mean| must be at most this in the baseline
SE_MULT = 3.0                   # coverage must be within SE_MULT binomial standard errors of nominal, plus COVER_SLACK
COVER_SLACK = 0.01
MIN_TRIALS = 100                # fewer evaluated windows than this cannot pass (too noisy to state a coverage)

GEN_MEAN, GEN_SD = 8.0, 4.0
BASELINE = dict(pieces=[(0, 1.6), (55, 0.9)], days=110, i0=15, window=14)
SCENARIOS = {
    "baseline": dict(BASELINE, what="renewal epidemic, R 1.6 then 0.9, Poisson counts, generation time known and used (gamma mean 8, sd 4)", gated=True),
    "few_cases": dict(pieces=[(0, 1.1)], days=60, i0=1, window=14, gated=False,
                      what="same model but a tiny epidemic (1 seed case per day, R 1.1): intervals from windows with few cases"),
    "generation_time_too_short": dict(BASELINE, analysis_gen=(4.0, 2.0), gated=False,
                                      what="data from gamma(8, 4) analysed with gamma(4, 2): wrong generation time"),
    "generation_time_too_long": dict(BASELINE, analysis_gen=(14.0, 7.0), gated=False,
                                     what="data from gamma(8, 4) analysed with gamma(14, 7): wrong generation time"),
    "under_ascertainment_30pct": dict(BASELINE, report_prob=0.3, gated=False,
                                      what="30% of cases are reported (constant), generation time known"),
    "reporting_delay": dict(BASELINE, delay=(3.0, 2.0), guard=10, gated=False,
                            what="reports arrive after a gamma(3, 2) day delay, not corrected; windows start >= 10 days after a change"),
}


def tolerance(n: int, nominal: float = NOMINAL) -> float:
    """Allowed absolute distance of observed coverage from nominal: SE_MULT binomial standard errors plus a small slack."""
    return SE_MULT * math.sqrt(nominal * (1 - nominal) / max(1, n)) + COVER_SLACK


CRITERIA = {"nominal_coverage": NOMINAL, "coverage_rule": f"|coverage - 0.95| <= {SE_MULT} * sqrt(0.95*0.05/n_trials) + {COVER_SLACK}",
            "max_abs_relative_bias": BIAS_TOL, "min_trials": MIN_TRIALS, "gated_scenario": "baseline"}


# --------------------------------------------------------------------------- 1. simulation
def rt_by_day(pieces: list, days: int) -> np.ndarray:
    """pieces = [(start_day, R), ...] sorted by start; returns R for each day."""
    r = np.zeros(days)
    for i, (s, v) in enumerate(pieces):
        e = pieces[i + 1][0] if i + 1 < len(pieces) else days
        r[s:e] = v
    return r


def simulate_renewal(pieces: list, w: np.ndarray, days: int, i0: float = 15, seed: int = 1, seed_days: int = 10) -> np.ndarray:
    """Incident infections I_t ~ Poisson(R_t * sum_k I_{t-k} w_k), seeded with Poisson(i0) per day for the first `seed_days` days."""
    rng = np.random.default_rng(seed)
    r = rt_by_day(pieces, days)
    big_i = np.zeros(days)
    big_i[:seed_days] = rng.poisson(i0, seed_days)
    k = len(w) - 1
    for t in range(seed_days, days):
        seg = big_i[max(0, t - k):t][::-1]
        big_i[t] = rng.poisson(r[t] * float(np.dot(seg, w[1:len(seg) + 1])))
    return big_i


def simulate_reported(infections: np.ndarray, report_prob: float = 1.0, delay_pmf: np.ndarray | None = None, seed: int = 1) -> np.ndarray:
    """Reports from infections: binomial thinning with `report_prob`, then each reported case is delayed by a draw from `delay_pmf`
    (index = days, sums to 1). Reports that would fall after the last day are dropped (right-truncation, as in real data)."""
    rng = np.random.default_rng(seed + 7919)
    n = infections.size
    if report_prob >= 1.0 and delay_pmf is None:
        return infections.copy()
    kept = rng.binomial(infections.astype(int), report_prob) if report_prob < 1.0 else infections.astype(int)
    if delay_pmf is None:
        return kept.astype(float)
    out = np.zeros(n)
    for s in range(n):
        if kept[s] <= 0:
            continue
        d = rng.multinomial(int(kept[s]), delay_pmf)
        m = min(n - s, d.size)
        out[s:s + m] += d[:m]
    return out


# --------------------------------------------------------------------------- 2. Rt check
def _eval_windows(est: list, pieces: list, days: int, window: int, guard: int):
    """For each constant-R piece, the newest estimate whose whole window lies inside it (and `guard` days after its start)."""
    picks = []
    for i, (s, truth) in enumerate(pieces):
        e = (pieces[i + 1][0] if i + 1 < len(pieces) else days) - 1
        cand = [x for x in est if x["t"] <= e and x["t"] - window + 1 >= s + guard]
        if cand:
            picks.append((max(cand, key=lambda x: x["t"]), truth))
    return picks


def check_rt(scenario: dict, reps: int = 200, seed: int = 0, draws: int = 2000) -> dict:
    """Run rt_cori on `reps` simulated epidemics and score its 95% interval against the planted R."""
    pieces, days, window = scenario["pieces"], scenario["days"], scenario.get("window", 14)
    w_true = epimodels.serial_interval_pmf(GEN_MEAN, GEN_SD)
    w_used = epimodels.serial_interval_pmf(*scenario["analysis_gen"]) if "analysis_gen" in scenario else w_true
    delay = None
    if "delay" in scenario:
        delay = epimodels.delay_pmf_gamma(scenario["delay"][0], scenario["delay"][1], 20)
    guard = int(scenario.get("guard", 0))
    hits, rel_bias, widths, wcases, small = [], [], [], [], []
    none = 0
    for rep in range(reps):
        s = seed + rep
        inf = simulate_renewal(pieces, w_true, days, scenario.get("i0", 15), seed=s)
        obs = simulate_reported(inf, scenario.get("report_prob", 1.0), delay, seed=s)
        est = epimodels.rt_cori(obs, w_used, window=window, step=7, draws=draws, seed=s)
        picks = _eval_windows(est, pieces, days, window, guard)
        if not picks:
            none += 1
        for x, truth in picks:
            hit = x["lo"] <= truth <= x["hi"]
            hits.append(hit)
            rel_bias.append((x["mean"] - truth) / truth)
            widths.append(x["hi"] - x["lo"])
            wcases.append(x["window_cases"])
            small.append(x["window_cases"] < 20)
    n = len(hits)
    arr_h, arr_s = np.array(hits, dtype=bool), np.array(small, dtype=bool)
    cov = float(arr_h.mean()) if n else None
    se = math.sqrt(NOMINAL * (1 - NOMINAL) / n) if n else None
    return {"replicates": reps, "trials": n, "replicates_without_estimate": none, "coverage": cov,
            "coverage_se_at_nominal": se, "tolerance": tolerance(n) if n else None,
            "mean_relative_bias": float(np.mean(rel_bias)) if n else None, "mean_interval_width": float(np.mean(widths)) if n else None,
            "median_window_cases": float(np.median(wcases)) if n else None,
            "coverage_windows_under_20_cases": float(arr_h[arr_s].mean()) if arr_s.any() else None,
            "n_windows_under_20_cases": int(arr_s.sum()),
            "coverage_windows_20_or_more_cases": float(arr_h[~arr_s].mean()) if (~arr_s).any() else None}


def passes(res: dict) -> tuple[bool, list]:
    """Apply CRITERIA to a check_rt result. Returns (ok, reasons for failing)."""
    why = []
    n = res.get("trials") or 0
    if n < MIN_TRIALS:
        why.append(f"only {n} evaluated windows (at least {MIN_TRIALS} needed to state a coverage)")
        return False, why
    if abs(res["coverage"] - NOMINAL) > res["tolerance"]:
        why.append(f"coverage {res['coverage']:.3f} is outside 0.95 +/- {res['tolerance']:.3f}")
    if abs(res["mean_relative_bias"]) > BIAS_TOL:
        why.append(f"mean relative bias {res['mean_relative_bias']:+.3f} exceeds +/-{BIAS_TOL}")
    return not why, why


def run_checks(reps: int = 300, sens_reps: int | None = None, seed: int = 1000, draws: int = 2000, scenarios=None) -> dict:
    """Run the baseline (gated) and the sensitivity scenarios. Returns {scenario: result + 'gated', 'passed', 'why'}."""
    sens_reps = sens_reps or max(50, reps // 3)
    out = {}
    for name, sc in SCENARIOS.items():
        if scenarios and name not in scenarios:
            continue
        r = check_rt(sc, reps if sc["gated"] else sens_reps, seed + (0 if sc["gated"] else 5000), draws)
        r["what"], r["gated"] = sc["what"], sc["gated"]
        if sc["gated"]:
            r["passed"], r["why_failed"] = passes(r)
        out[name] = r
    return out


# --------------------------------------------------------------------------- 3. transmission trees
def simulate_outbreak(n_cases: int = 25, r: float = 1.6, gen_mean: float = 10.0, gen_sd: float = 5.0, mut_per_day: float = 0.02,
                      seq_len: int = 600, samp_mean: float = 6.0, samp_sd: float = 3.0, seed: int = 1, max_tries: int = 200) -> dict:
    """A planted person-to-person outbreak: a branching process with Poisson(r) offspring and gamma generation times, stopped at
    `n_cases`; each infection copies its infector's genome with Poisson(mut_per_day * gen_time * seq_len) point mutations; every case is
    sampled a gamma delay after infection. All cases are sampled (the unsampled-host problem is NOT tested). Returns
    {cases: [{id, infector, t_inf, t_sample, seq}], r, ...}; infector is None for the index case. Retries (new sub-seed) until the
    outbreak reaches `n_cases`, so r should be above 1."""
    for attempt in range(max_tries):
        rng = np.random.default_rng(seed * 1000 + attempt)
        gk, gt = (gen_mean / gen_sd) ** 2, gen_sd ** 2 / gen_mean
        sk, st = (samp_mean / samp_sd) ** 2, samp_sd ** 2 / samp_mean
        base = "".join(rng.choice(list("ACGT"), seq_len))
        cases = [{"infector": None, "t_inf": 0.0, "seq": base}]
        i = 0
        while i < len(cases) and len(cases) < n_cases:
            for _ in range(int(rng.poisson(r))):
                if len(cases) >= n_cases:
                    break
                g = float(rng.gamma(gk, gt))
                s = list(cases[i]["seq"])
                for pos in rng.integers(0, seq_len, int(rng.poisson(mut_per_day * g * seq_len))):
                    s[pos] = str(rng.choice([b for b in "ACGT" if b != s[pos]]))
                cases.append({"infector": i, "t_inf": cases[i]["t_inf"] + g, "seq": "".join(s)})
            i += 1
        if len(cases) >= n_cases:
            break
    else:
        raise RuntimeError("outbreak never reached the requested size; raise r or lower n_cases")
    for k, c in enumerate(cases):
        c["id"] = f"C{k + 1:03d}"
        c["t_sample"] = c["t_inf"] + float(rng.gamma(sk, st))
    for c in cases:
        c["infector"] = None if c["infector"] is None else cases[c["infector"]]["id"]
    return {"cases": cases, "r": r, "gen_mean": gen_mean, "gen_sd": gen_sd, "samp_mean": samp_mean, "samp_sd": samp_sd, "seed": seed,
            "mut_per_day": mut_per_day, "seq_len": seq_len}


def write_outbreaker_inputs(sim: dict, outdir, start: dt.date = dt.date(2025, 1, 1)) -> dict:
    """Write samples.tsv (sample_id, collection_date), alignment.fasta and truth_links.tsv (infectee, infector) for a simulated
    outbreak. The first two are exactly what `genosuv transmission-run --method outbreaker2` reads."""
    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    cases = sim["cases"]
    with open(out / "samples.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["sample_id", "collection_date"])
        for c in cases:
            w.writerow([c["id"], (start + dt.timedelta(days=int(round(c["t_sample"])))).isoformat()])
    with open(out / "alignment.fasta", "w", encoding="utf-8") as fh:
        for c in cases:
            fh.write(f">{c['id']}\n{c['seq']}\n")
    with open(out / "truth_links.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["infectee", "infector"])
        for c in cases:
            w.writerow([c["id"], c["infector"] or ""])
    return {"samples": str(out / "samples.tsv"), "alignment": str(out / "alignment.fasta"), "truth": str(out / "truth_links.tsv")}


def read_truth(path) -> dict:
    """truth_links.tsv -> {infectee: infector or None}."""
    with open(path, newline="", encoding="utf-8") as fh:
        return {r["infectee"]: (r.get("infector") or None) for r in csv.DictReader(fh, delimiter="\t")}


def read_links(path) -> list:
    """The wrapper's transmission_links.tsv (or an R script's <prefix>_links.tsv): rows of infectee, infector, probability. Rows with a
    missing or non-numeric probability are skipped; 'unsampled' infectors are kept (they are a legitimate answer)."""
    rows = []
    with open(path, newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            try:
                p = float(r["probability"])
            except (KeyError, TypeError, ValueError):
                continue
            if r.get("infectee") and r.get("infector") is not None:
                rows.append({"infectee": r["infectee"], "infector": r["infector"], "probability": p})
    return rows


def score_links(truth: dict, links: list, bins=(0.0, 0.25, 0.5, 0.75, 1.0001)) -> dict:
    """Compare inferred infectors with the planted ones.

    Scored infectees are those with a planted sampled infector (the index case has none). For each, the inferred best infector is the
    highest-probability sampled candidate (an 'unsampled' answer counts as wrong when the truth was sampled, since the simulation samples
    everyone). Reports top-1 accuracy, the mean probability given to the true infector, and a calibration table: among (infectee, candidate)
    rows whose probability falls in a bin, the fraction that are the planted link; a calibrated method has fraction ~ bin midpoint."""
    by_inf: dict = {}
    for r in links:
        by_inf.setdefault(r["infectee"], []).append(r)
    scored = [i for i, f in truth.items() if f]
    correct, true_p, missing = 0, [], 0
    for i in scored:
        cands = by_inf.get(i)
        if not cands:
            missing += 1
            true_p.append(0.0)
            continue
        best = max(cands, key=lambda r: r["probability"])
        correct += best["infector"] == truth[i]
        true_p.append(sum(r["probability"] for r in cands if r["infector"] == truth[i]))
    calib = []
    for lo, hi in zip(bins[:-1], bins[1:]):
        sel = [r for r in links if r["infectee"] in truth and lo <= r["probability"] < hi]
        hit = sum(1 for r in sel if truth.get(r["infectee"]) == r["infector"])
        calib.append({"bin": f"{lo:.2f}-{min(hi, 1.0):.2f}", "n": len(sel), "fraction_true": (hit / len(sel)) if sel else None,
                      "mean_probability": float(np.mean([r["probability"] for r in sel])) if sel else None})
    n = len(scored)
    return {"n_scored": n, "n_without_output": missing, "top1_accuracy": (correct / n) if n else None,
            "mean_probability_on_true_infector": float(np.mean(true_p)) if true_p else None, "calibration": calib}


# --------------------------------------------------------------------------- 4. the validation record
TRANSMISSION_PARAMS = dict(n_cases=25, r=1.6, gen_mean=10.0, gen_sd=5.0, mut_per_day=0.02, seq_len=600, samp_mean=6.0, samp_sd=3.0)


def _not_run_transmission(model: str) -> dict:
    return {"status": "not_run", "date": None, "simulated": "nothing: no R-tool run has been made",
            "replicates": 0, "coverage": None,
            "parameters": dict(TRANSMISSION_PARAMS, tool=model, planted="transmission tree with sequences and dates (simulate_outbreak)"),
            "criteria": "none stated until a run exists; score_links reports top-1 accuracy and a calibration table",
            "how_to_run": "tools/validate_transmission.py (outbreaker2, via the wrapper) and tools/validate_transmission.R (TransPhylo), "
                          "then record the result by hand; this harness does not run R",
            "claim": "Outputs stay 'hypothesis only'."}


def default_record() -> dict:
    return {"schema": 1,
            "note": "Written by `genosuv model-check --write`. 'validated_on_simulation' means the model recovered a planted truth on "
                    "simulated data under its own assumptions; it never means validated on real data.",
            "models": {"rt_cori": {"status": "not_run", "date": None, "simulated": "nothing: model-check has not been run",
                                   "replicates": 0, "coverage": None, "claim": "Exploratory."},
                       "outbreaker2": _not_run_transmission("outbreaker2"), "transphylo": _not_run_transmission("transphylo")}}


def load_record(path=None) -> dict:
    p = Path(path) if path else RECORD_PATH
    try:
        rec = json.loads(p.read_text(encoding="utf-8"))
        if isinstance(rec, dict) and isinstance(rec.get("models"), dict):
            return rec
    except (OSError, ValueError):
        pass
    return default_record()


def build_rt_entry(results: dict, reps: int, seed: int, today: dt.date | None = None) -> dict:
    base = results["baseline"]
    ok = bool(base["passed"])
    return {"status": "validated_on_simulation" if ok else "failed",
            "date": (today or dt.date.today()).isoformat(),
            "simulated": SCENARIOS["baseline"]["what"],
            "replicates": base["replicates"], "trials": base["trials"], "coverage": base["coverage"],
            "mean_relative_bias": base["mean_relative_bias"],
            "failure_reasons": base["why_failed"],
            "parameters": {"generation_time_mean": GEN_MEAN, "generation_time_sd": GEN_SD, "pieces": SCENARIOS["baseline"]["pieces"],
                           "days": SCENARIOS["baseline"]["days"], "seed_cases_per_day": SCENARIOS["baseline"]["i0"],
                           "window_days": SCENARIOS["baseline"]["window"], "base_seed": seed, "baseline_replicates": reps,
                           "posterior_draws": 2000},
            "criteria": CRITERIA,
            "sensitivity": {k: {kk: vv for kk, vv in v.items() if kk not in ("gated",)} for k, v in results.items() if k != "baseline"},
            "claim": "rt_cori recovers a planted piecewise-constant R with about nominal 95% interval coverage when its assumptions hold "
                     "(Poisson counts, known generation time, complete reporting). Coverage collapses when the generation time is wrong "
                     "(see sensitivity), and with very few cases per window the intervals are wide and the estimate is pulled toward the prior (bias). Not validated on real surveillance data."}


def write_record(rt_entry: dict, path=None) -> dict:
    p = Path(path) if path else RECORD_PATH
    rec = load_record(p)
    rec["models"]["rt_cori"] = rt_entry
    for m in ("outbreaker2", "transphylo"):
        rec["models"].setdefault(m, _not_run_transmission(m))
    p.write_text(json.dumps(rec, indent=1, sort_keys=False) + "\n", encoding="utf-8")
    return rec


def label(model: str, record: dict | None = None) -> str:
    """The one-sentence status every output uses for `model`. It always carries the real-data caveat."""
    ent = (record or load_record()).get("models", {}).get(model) or {}
    st = ent.get("status", "not_run")
    if st == "validated_on_simulation":
        cov = ent.get("coverage")
        det = f" (planted-truth check: {100 * cov:.0f}% interval coverage over {ent.get('trials', '?')} windows, {ent.get('date', 'undated')})" if cov is not None else ""
        return f"Exploratory: validated on simulation only, not on real data{det}."
    if st == "failed":
        return "Exploratory: FAILED its simulation check (see model_validation.json); do not rely on these numbers. Not validated on real data."
    return "Exploratory: not validated, not even on simulation (no planted-truth run is recorded). Not validated on real data."
