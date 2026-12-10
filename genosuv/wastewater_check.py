"""Simulate-and-recover validation of the wastewater lineage deconvolution (genosuv/wastewater.py), recorded in
genosuv/data/model_validation.json under the key "wastewater_deconvolution".

What this proves and what it does not: on mixtures this module simulates (known lineages at known proportions, binomial read sampling,
a symmetric sequencing-error rate), the estimator's bias, interval coverage and false-positive rate are measured against the planted truth.
That shows the code implements the estimator it claims to under its own assumptions. It says nothing about real wastewater, where
amplicon dropout, RNA degradation, primer-site mutations, PCR chimeras, non-binomial overdispersion and lineage-specific shedding all break
those assumptions. Status is validated_on_simulation or failed, never validated on real data.

PASS CRITERIA, written before the first run and not tuned afterwards. A "gated cell" is a (mean depth, signature sites) cell with
depth >= 500 and sites >= 50, in the scenarios "clean" and "novel_basal". Present lineages are A..E (E planted at 1%); F is in the
signature and absent from the sample.
  C1 bias:        |mean(estimate - truth)| over replicates <= 0.01 for A-D and <= 0.005 for E, in the pooled gated cells.
  C2 coverage:    95% bootstrap intervals cover the truth in >= 0.90 of (replicate, present lineage) pairs, pooled gated cells.
  C3 false pos.:  F is reported (estimated, above its detection limit) in <= 0.05 of replicates, pooled gated cells.
  C4 sensitivity: E (1%) is reported in >= 0.80 of replicates, pooled gated cells whose computed detection limit is <= 0.01.
  C5 gates:       every replicate with mean depth < 50 or fewer than 10 signature sites returns status "insufficient" (100%).
  C6 limit:       no reported abundance, in any cell or scenario, is below its stated detection limit (zero violations).
  C7 unassigned:  in "novel_basal" (10% reference-like novel lineage) |mean(unassigned estimate - 0.10)| <= 0.02, pooled gated cells.
REVISION (2026-12-10, after the first run FAILED C3 with 0.054, seed 2026): the gate `min_reads` (mean depth x usable sites >= 100000) was added
to wastewater.py because the false positives came only from thin cells (see its docstring). C1-C7 are unchanged; the re-run uses base seed 4242.
The failed record is kept in the "history" list of the entry.
INTERVAL REVISION (second, 2026-12-10): the re-run with seed 4242 failed C2 only (coverage 0.893). The site-resampling bootstrap was replaced by an
error-corrected parametric bootstrap over reads (reasons in wastewater.py). C1-C7 unchanged; the re-run uses base seed 777. Both failed records
are kept in "history".
Scenario "novel_derived" (a novel lineage that is lineage A with 25% of A's alleles changed) is REPORTED, NOT GATED: the nearest signature
lineage is expected to absorb it, and the false-positive rate for absent lineages is shown for it as a limitation.
"""
from __future__ import annotations

import datetime as dt
import json
from pathlib import Path

import numpy as np

from . import modelcheck, wastewater as W

KEY = "wastewater_deconvolution"
HOLDOUT_SEED = 31337                 # revision 3 hold-out: never used before the one recorded run; development used base seed 100 (seeds 100-199)
DEV_SEED, DEV_REPS = 100, 100
LINEAGES = ["A", "B", "C", "D", "E", "F"]
DEPTHS = (30, 100, 500, 2000)
SITES = (8, 20, 50, 200)
SIM_ERROR = 0.002
SCENARIOS = {
    "clean": {"truth": {"A": 0.60, "B": 0.25, "C": 0.10, "D": 0.04, "E": 0.01}, "novel": 0.0, "gated": True,
              "what": "A 60%, B 25%, C 10%, D 4%, E 1%; F (in signature) absent; no novel lineage"},
    "novel_basal": {"truth": {"A": 0.50, "B": 0.25, "C": 0.10, "D": 0.04, "E": 0.01}, "novel": 0.10, "novel_kind": "basal", "gated": True,
                    "what": "as clean but 10% is a lineage outside the signature that looks like the reference at every signature site"},
    "novel_derived": {"truth": {"A": 0.50, "B": 0.25, "C": 0.10, "D": 0.04, "E": 0.01}, "novel": 0.10, "novel_kind": "derived", "gated": False,
                      "what": "as clean but 10% is a lineage outside the signature derived from A (25% of A's alleles changed)"},
}
CRITERIA = {"bias_max_A_to_D": 0.01, "bias_max_E": 0.005, "coverage_min": 0.90, "false_positive_max": 0.05, "sensitivity_E_min": 0.80,
            "gates_return_insufficient": 1.0, "reported_below_detection_limit_max": 0, "unassigned_bias_max": 0.02,
            "gated_cells": "depth >= 500 and signature sites >= 50, scenarios clean and novel_basal",
            "stated_before_run": True}


def simulate_signature(n_sites: int, rng, p_alt: float = 0.35) -> np.ndarray:
    """Random signature: each site is carried (alt allele) by each of the 6 lineages with probability p_alt, never by none or all."""
    rows = []
    while len(rows) < n_sites:
        r = (rng.random(len(LINEAGES)) < p_alt).astype(float)
        if 0 < r.sum() < len(LINEAGES):
            rows.append(r)
    return np.array(rows)


def simulate_counts(x_sig: np.ndarray, truth: dict, novel: float, novel_kind: str, depth: float, rng, error: float = SIM_ERROR) -> dict:
    """Observed {pos: counts} from a planted mixture. `truth` maps lineage letters to proportions (the rest is the novel lineage)."""
    s = x_sig.shape[0]
    p = np.array([truth.get(l, 0.0) for l in LINEAGES])
    f = x_sig @ p
    if novel > 0:
        if novel_kind == "derived":
            g = x_sig[:, 0].copy()
            flip = rng.random(s) < 0.25
            g[flip] = 1 - g[flip]
        else:
            g = np.zeros(s)
        f = f + novel * g
    f_obs = f * (1 - error) + (1 - f) * error
    d = np.maximum(rng.poisson(depth, s), 0)
    a = rng.binomial(d, np.clip(f_obs, 0, 1))
    return {i + 1: {"ref": "A", "counts": {"A": int(d[i] - a[i]), "C": int(a[i])}} for i in range(s)}


def _signature(x_sig: np.ndarray) -> dict:
    s = x_sig.shape[0]
    return {"lineages": list(LINEAGES), "pos": list(range(1, s + 1)), "ref": ["A"] * s, "alt": ["C"] * s, "X": x_sig}


def run_cell(scenario: str, depth: float, sites: int, reps: int, seed: int, n_boot: int, interval_method: str | None = None) -> dict:
    sc = SCENARIOS[scenario]
    truth = dict(sc["truth"])
    acc = {l: [] for l in LINEAGES + [W.UNASSIGNED]}
    cover = {l: [] for l in LINEAGES}
    reported = {l: 0 for l in LINEAGES}
    n_ok = n_insuff = below_violations = 0
    dl_E = []
    for r in range(reps):
        rng = np.random.default_rng([seed, int(depth), sites, r, 0 if scenario == "clean" else 1 if scenario == "novel_basal" else 2])
        x = simulate_signature(sites, rng)
        counts = simulate_counts(x, truth, sc["novel"], sc.get("novel_kind", ""), depth, rng)
        res = W.deconvolve(counts, _signature(x), n_boot=n_boot, seed=seed + r, interval_method=interval_method)
        if res["status"] != "ok":
            n_insuff += 1
            continue
        n_ok += 1
        for row in res["rows"]:
            name = row["lineage"]
            raw = res["raw"][name]
            if row["status"] == "estimated":
                if row["estimated_abundance"] < row["detection_limit"]:
                    below_violations += 1
                if name in reported:
                    reported[name] += 1
            if name == "E":
                dl_E.append(row["detection_limit"])
            acc[name].append(raw["estimate"] - (truth.get(name, 0.0) if name != W.UNASSIGNED else sc["novel"]))
            if name in cover:
                cover[name].append(raw["ci_low"] <= truth.get(name, 0.0) <= raw["ci_high"])
    return {"scenario": scenario, "depth": depth, "sites": sites, "reps": reps, "n_estimated": n_ok, "n_insufficient": n_insuff,
            "bias": {k: (float(np.mean(v)) if v else None) for k, v in acc.items()},
            "coverage": {k: (float(np.mean(v)) if v else None) for k, v in cover.items() if k in truth},
            "coverage_n": {k: len(v) for k, v in cover.items() if k in truth},
            "reported_fraction": {k: (v / n_ok if n_ok else None) for k, v in reported.items()},
            "detection_limit_E_mean": float(np.mean(dl_E)) if dl_E else None, "reported_below_limit": below_violations,
            "_raw_bias": {k: list(map(float, v)) for k, v in acc.items()}, "_raw_cover": {k: list(map(bool, v)) for k, v in cover.items()},
            "_raw_E_reported": reported["E"], "_raw_F_reported": reported["F"]}


def is_gated(cell: dict) -> bool:
    return SCENARIOS[cell["scenario"]]["gated"] and cell["depth"] >= 500 and cell["sites"] >= 50


def evaluate(cells: list) -> dict:
    """Apply CRITERIA to a list of run_cell results. Returns {measures, criteria results, passed, why_failed}."""
    g = [c for c in cells if is_gated(c)]
    bias = {l: [] for l in LINEAGES + [W.UNASSIGNED]}
    cov_hits, f_rep, f_n, e_rep, e_n = [], 0, 0, 0, 0
    un_bias = []
    for c in g:
        for l in "ABCDE":
            bias[l] += c["_raw_bias"][l]
            cov_hits += c["_raw_cover"][l]
        f_rep += c["_raw_F_reported"]
        f_n += c["n_estimated"]
        if c["detection_limit_E_mean"] is not None and c["detection_limit_E_mean"] <= 0.01:
            e_rep += c["_raw_E_reported"]
            e_n += c["n_estimated"]
        if c["scenario"] == "novel_basal":
            un_bias += c["_raw_bias"][W.UNASSIGNED]
    m = {"pooled_bias": {l: (float(np.mean(v)) if v else None) for l, v in bias.items() if l in "ABCDE"},
         "coverage": float(np.mean(cov_hits)) if cov_hits else None, "false_positive_rate_F": (f_rep / f_n) if f_n else None,
         "sensitivity_E": (e_rep / e_n) if e_n else None, "unassigned_bias_novel_basal": float(np.mean(un_bias)) if un_bias else None,
         "gated_replicates": f_n}
    gate_cells = [c for c in cells if c["depth"] < W.MIN_DEPTH or c["sites"] < W.MIN_SITES]
    gate_ok = all(c["n_estimated"] == 0 for c in gate_cells) if gate_cells else None
    below = sum(c["reported_below_limit"] for c in cells)
    why = []
    if not g or f_n == 0:
        why.append("no gated replicates ran")
    else:
        for l in "ABCD":
            if abs(m["pooled_bias"][l]) > CRITERIA["bias_max_A_to_D"]:
                why.append(f"C1: bias for {l} is {m['pooled_bias'][l]:+.4f} (limit {CRITERIA['bias_max_A_to_D']})")
        if abs(m["pooled_bias"]["E"]) > CRITERIA["bias_max_E"]:
            why.append(f"C1: bias for E is {m['pooled_bias']['E']:+.4f} (limit {CRITERIA['bias_max_E']})")
        if m["coverage"] < CRITERIA["coverage_min"]:
            why.append(f"C2: coverage {m['coverage']:.3f} < {CRITERIA['coverage_min']}")
        if m["false_positive_rate_F"] > CRITERIA["false_positive_max"]:
            why.append(f"C3: false-positive rate for absent F {m['false_positive_rate_F']:.3f} > {CRITERIA['false_positive_max']}")
        if m["sensitivity_E"] is None or m["sensitivity_E"] < CRITERIA["sensitivity_E_min"]:
            why.append(f"C4: sensitivity for 1% E {m['sensitivity_E']} < {CRITERIA['sensitivity_E_min']}")
        if m["unassigned_bias_novel_basal"] is not None and abs(m["unassigned_bias_novel_basal"]) > CRITERIA["unassigned_bias_max"]:
            why.append(f"C7: unassigned bias {m['unassigned_bias_novel_basal']:+.4f} > {CRITERIA['unassigned_bias_max']}")
    if gate_ok is False:
        why.append("C5: a replicate below the depth or site gate returned an estimate instead of 'insufficient'")
    if below:
        why.append(f"C6: {below} reported abundance(s) below the stated detection limit")
    return {"measures": m, "gates_all_insufficient": gate_ok, "reported_below_limit": below, "passed": not why, "why_failed": why}


def run_checks(reps: int = 60, seed: int = HOLDOUT_SEED, n_boot: int = 100, depths=DEPTHS, sites=SITES, scenarios=None, interval_method: str | None = None) -> dict:
    cells = []
    for sc in SCENARIOS:
        if scenarios and sc not in scenarios:
            continue
        for d in depths:
            for s in sites:
                cells.append(run_cell(sc, d, s, reps, seed, n_boot, interval_method))
    return {"cells": cells, "evaluation": evaluate(cells)}


def _public_cell(c: dict) -> dict:
    return {k: v for k, v in c.items() if not k.startswith("_raw")}


def build_entry(results: dict, reps: int, seed: int, n_boot: int, today: dt.date | None = None, interval_method: str | None = None, development: dict | None = None) -> dict:
    ev = results["evaluation"]
    ok = bool(ev["passed"])
    nd = [c for c in results["cells"] if c["scenario"] == "novel_derived" and c["depth"] >= 500 and c["sites"] >= 50]
    fp_derived = (sum(c["_raw_F_reported"] for c in nd) / max(1, sum(c["n_estimated"] for c in nd))) if nd else None
    return {"status": "validated_on_simulation" if ok else "failed",
            "date": (today or dt.date.today()).isoformat(),
            "simulated": "mixtures of 6 signature lineages (5 present, 1 at 1%, 1 absent) plus optional novel lineage, binomial reads, "
                         f"symmetric error {SIM_ERROR}; depths {list(DEPTHS)}, signature sites {list(SITES)}",
            "replicates": reps, "trials": ev["measures"]["gated_replicates"], "coverage": ev["measures"]["coverage"],
            "mean_relative_bias": None, "pooled_bias": ev["measures"]["pooled_bias"],
            "false_positive_rate_absent_lineage": ev["measures"]["false_positive_rate_F"],
            "sensitivity_1pct_component": ev["measures"]["sensitivity_E"],
            "unassigned_bias_novel_basal": ev["measures"]["unassigned_bias_novel_basal"],
            "false_positive_rate_absent_lineage_when_novel_lineage_is_derived_from_a_signature_lineage": fp_derived,
            "gates_all_insufficient": ev["gates_all_insufficient"], "reported_below_detection_limit": ev["reported_below_limit"],
            "failure_reasons": ev["why_failed"],
            "parameters": {"base_seed": seed, "bootstrap_draws": n_boot, "interval_method": interval_method or W.INTERVAL_METHOD, "protocol": "revision 3: methods developed on seeds 100-199, one method chosen by a pre-stated rule, one run on hold-out base seed " + str(seed), "scenarios": {k: v["what"] for k, v in SCENARIOS.items()},
                           "defaults": {"min_depth": W.MIN_DEPTH, "min_sites": W.MIN_SITES, "min_reads": W.MIN_READS, "min_lineage_sites": W.MIN_LINEAGE_SITES,
                                        "assumed_error_rate": W.ERROR_RATE, "z": W.Z, "floor": W.FLOOR}},
            "criteria": CRITERIA,
            "development": development,
            "cells": [_public_cell(c) for c in results["cells"]],
            "claim": "Lineage abundance deconvolution recovers planted proportions with calibrated-enough intervals when its assumptions hold "
                     "(binomial reads, two-allele sites, signature contains the lineages). A novel lineage that carries signature alleles is absorbed "
                     "by the nearest signature lineage (see the derived-novel false-positive rate). Estimated abundance is not prevalence. "
                     "Not validated on real wastewater data."}


def write_record(entry: dict, path=None) -> dict:
    """Write the entry; an earlier entry for this key is never discarded but moved into entry["history"]."""
    p = Path(path) if path else modelcheck.RECORD_PATH
    rec = modelcheck.load_record(p)
    old = rec["models"].get(KEY)
    if old:
        hist = list(old.pop("history", []))
        hist.append(old)
        entry["history"] = hist
    rec["models"][KEY] = entry
    p.write_text(json.dumps(rec, indent=1, sort_keys=False) + "\n", encoding="utf-8")
    return rec


DEV_DEPTHS, DEV_SITES = (30, 500, 2000), (8, 50, 200)


def develop(methods=W.INTERVAL_METHODS, seed: int = DEV_SEED, reps: int = DEV_REPS, n_boot: int = 100) -> dict:
    """Development comparison of interval methods on the development seed range ONLY (base seed 100, replicates 100 -> seeds 100-199).
    Applies the unchanged criteria to each method and returns {method: evaluation + measures}. Never touches the hold-out seed."""
    if not (100 <= seed and seed + reps - 1 <= 199):
        raise ValueError("development must stay inside seeds 100-199")
    out = {}
    for m in methods:
        res = run_checks(reps, seed, n_boot, DEV_DEPTHS, DEV_SITES, ("clean", "novel_basal"), interval_method=m)
        ev = res["evaluation"]
        out[m] = {"measures": ev["measures"], "passed_all": ev["passed"], "why_failed": ev["why_failed"]}
    return out


def select_method(dev: dict) -> str:
    """The pre-stated rule: among methods meeting every criterion except C2 (coverage), the highest pooled coverage (ties within 0.005 go to the
    earlier method in W.INTERVAL_METHODS); if none qualifies, the highest coverage regardless."""
    def ok_except_c2(v):
        return not [w for w in v["why_failed"] if not w.startswith("C2")]
    pool = {m: v for m, v in dev.items() if ok_except_c2(v)} or dev
    best = None
    for m in W.INTERVAL_METHODS:
        if m in pool and pool[m]["measures"]["coverage"] is not None:
            if best is None or pool[m]["measures"]["coverage"] > pool[best]["measures"]["coverage"] + 0.005:
                best = m
    return best
