#!/usr/bin/env python
"""Simulate-and-recover check for the outbreaker2 wrapper. A HUMAN with R and the outbreaker2 package runs this; it has NOT been run.

    python tools/validate_transmission.py simulate --out work/tv --reps 20 --cases 25
    python tools/validate_transmission.py run      --out work/tv            # calls genosuv.transmission.run -> Rscript (needs outbreaker2)
    python tools/validate_transmission.py score    --out work/tv            # accuracy and calibration vs the planted trees

Each replicate rep_NN/ holds samples.tsv, alignment.fasta, truth_links.tsv (planted), and after `run` transmission_links.tsv.
`score` pools every replicate into out/validation_summary.json: top-1 infector accuracy, mean probability on the true infector, and a
calibration table. Nothing here marks a model validated: read the summary, decide on criteria you can defend, then edit the
"outbreaker2" entry of genosuv/data/model_validation.json yourself (status, what was simulated, replicates, date). The simulation samples every
case and has no rodent spillover, so even a good result says nothing about unsampled hosts or Lassa-like data. The generation-time and
sampling-delay values passed to the wrapper below equal the simulation's, which is the BEST case; also try wrong values.
TransPhylo: see tools/validate_transmission.R.
"""
from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from genosuv import modelcheck as M, transmission as T  # noqa: E402


def _reps(out: Path):
    return sorted(p for p in out.glob("rep_*") if p.is_dir())


def cmd_simulate(a):
    out = Path(a.out)
    for i in range(a.reps):
        sim = M.simulate_outbreak(n_cases=a.cases, seed=a.seed + i, **{k: v for k, v in M.TRANSMISSION_PARAMS.items() if k != "n_cases"})
        M.write_outbreaker_inputs(sim, out / f"rep_{i:02d}")
    (out / "parameters.json").write_text(json.dumps(dict(M.TRANSMISSION_PARAMS, n_cases=a.cases, reps=a.reps, base_seed=a.seed), indent=1))
    print(f"wrote {a.reps} simulated outbreaks to {out}")


def cmd_run(a):
    for d in _reps(Path(a.out)):
        rows = list(csv.DictReader(open(d / "samples.tsv"), delimiter="\t"))
        o = {k: M.TRANSMISSION_PARAMS[k] for k in ("gen_mean", "gen_sd")}
        r = T.run(rows, d / "tool", "outbreaker2", alignment=str(d / "alignment.fasta"), iterations=a.iterations,
                  gen_mean_days=a.gen_mean or o["gen_mean"], gen_sd_days=a.gen_sd or o["gen_sd"],
                  samp_mean_days=M.TRANSMISSION_PARAMS["samp_mean"], samp_sd_days=M.TRANSMISSION_PARAMS["samp_sd"])
        print(d.name, {k: r.get(k) for k in ("status", "reason") if k in r})


def cmd_score(a):
    out = Path(a.out)
    truth, links = {}, []
    done = 0
    for d in _reps(out):
        f = d / "tool" / "transmission_links.tsv"
        if not f.exists():
            continue
        done += 1
        truth.update({f"{d.name}:{k}": v and f"{d.name}:{v}" for k, v in M.read_truth(d / "truth_links.tsv").items()})
        links += [dict(r, infectee=f"{d.name}:{r['infectee']}", infector=r["infector"] if r["infector"] == "unsampled" else f"{d.name}:{r['infector']}")
                  for r in M.read_links(f)]
    if not done:
        print("no results found: run the `run` step first", file=sys.stderr)
        return 2
    s = M.score_links(truth, links)
    s["replicates_with_output"] = done
    (out / "validation_summary.json").write_text(json.dumps(s, indent=1))
    print(json.dumps(s, indent=1))
    return 0


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = p.add_subparsers(dest="cmd", required=True)
    for n, f in (("simulate", cmd_simulate), ("run", cmd_run), ("score", cmd_score)):
        s = sub.add_parser(n)
        s.set_defaults(f=f)
        s.add_argument("--out", required=True)
        if n == "simulate":
            s.add_argument("--reps", type=int, default=20)
            s.add_argument("--cases", type=int, default=25)
            s.add_argument("--seed", type=int, default=100)
        if n == "run":
            s.add_argument("--iterations", type=int, default=20000)
            s.add_argument("--gen-mean", dest="gen_mean", type=float, default=None, help="override the generation-time mean given to the tool (sensitivity)")
            s.add_argument("--gen-sd", dest="gen_sd", type=float, default=None)
    a = p.parse_args(argv)
    return a.f(a) or 0


if __name__ == "__main__":
    sys.exit(main())
