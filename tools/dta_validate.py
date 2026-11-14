"""Planted-truth validation of the BEAST discrete-trait analysis (needs BEAST 1.10 and numpy; run in WSL/Linux).

    python tools/dta_validate.py planted|null OUTDIR [--n 40] [--chain 400000] [--seed 11]

planted: places A, B, C evolve down the simulated tree with rates A->B and B->C only (no reverse routes); sequences evolve down the same
tree. null: places are assigned at random to the tips (no structure). Prints the recovered routes next to the planted truth and the TMRCA of
the biggest clades next to the simulated TMRCA. Nothing here is a claim about real data."""
from __future__ import annotations

import argparse
import sys
import time
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO))
sys.path.insert(0, str(REPO / "tests"))
import numpy as np  # noqa: E402

from genosuv import beast, beast_dta  # noqa: E402
from phylodyn_sim import simulate, true_mrca_time  # noqa: E402


def leaves_of(sim, nm):
    nodes = sim["nodes"]
    return [nm] if nm not in nodes else [x for c in nodes[nm][1] for x in leaves_of(sim, c)]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("kind", choices=["planted", "null"])
    ap.add_argument("outdir")
    ap.add_argument("--n", type=int, default=40)
    ap.add_argument("--length", type=int, default=800)
    ap.add_argument("--chain", type=int, default=400000)
    ap.add_argument("--seed", type=int, default=11)
    ap.add_argument("--reuse", action="store_true", help="re-summarise the BEAST files already in OUTDIR instead of running BEAST again")
    a = ap.parse_args()
    out = Path(a.outdir)
    out.mkdir(parents=True, exist_ok=True)
    trait = dict(states=["A", "B", "C"], rates={("A", "B"): 0.25, ("B", "C"): 0.2}, root="A") if a.kind == "planted" else None
    for k in range(60):                                  # draw trees until all three places have enough tips to analyse
        sim = simulate(n=a.n, length=a.length, seed=a.seed + k, trait=trait, ne=3.0)
        counts = [list(sim["places"].values()).count(s) for s in "ABC"] if trait else [9, 9, 9]
        if min(counts) >= 6 and sim["true_jumps"].keys() >= ({("A", "B"), ("B", "C")} if trait else set()):
            break
    places = sim["places"]
    if a.kind == "null":
        rng = np.random.default_rng(a.seed)
        ids = [i for i, _ in sim["tips"]]
        places = {i: str(rng.choice(["A", "B", "C"])) for i in ids}
    from genosuv.seqio import write_fasta
    write_fasta(sim["aln"], out / "S.aln.fasta")
    rows = [{"sample_id": i, "collection_date": sim["dates"][i], "state": places[i]} for i in sim["dates"]]
    # clusters: the 3 biggest internal nodes with 4..12 tips
    cand = []
    for nm in sim["nodes"]:
        lv = leaves_of(sim, nm)
        if 4 <= len(lv) <= 14:
            cand.append((len(lv), nm, lv))
    cand.sort(reverse=True)
    chosen, used = [], set()
    for n, nm, lv in cand:
        if not used & set(lv):
            chosen.append((nm, lv))
            used |= set(lv)
        if len(chosen) == 3:
            break
    clusters = {f"S_{k + 1}": [f"{i}|S" for i in lv] for k, (nm, lv) in enumerate(chosen)}
    t0 = time.time()
    if a.reuse:
        import csv
        tips = [{"taxon": r["taxon"], "date": float(r["date"])} for r in csv.DictReader(open(out / "beast_S_tips.tsv"), delimiter="	")]
        tr = beast_dta.dta_trait(tips, rows, "state", 5)
        d = beast_dta.summarise_dta(out / "beast_S.log", out / "beast_S.trees", out / "beast_S.history", tips, tr, 0.1, 3.0, 0.5, clusters, a.chain)
        beast_dta.write_dta(d, out, "S")
        res = {"status": d["status"]}
    else:
      res = beast.analyse_segment(out / "S.aln.fasta", rows, out, "S", None, None, run=True, treeannotate=False, chain=a.chain, sample_every=a.chain // 2000,
                                min_dated=10, trait="state", trait_min_tips=5, clusters=clusters, cutoff=40.0)
    print("status:", res["status"], f"({time.time() - t0:.0f}s)", res.get("reason", ""))
    print("true jumps:", {f"{k[0]}>{k[1]}": v for k, v in sim["true_jumps"].items()}, "| true places:", {s: list(places.values()).count(s) for s in "ABC"})
    for f in ("S_dta_summary.tsv", "S_dta_routes.tsv", "S_dta_clusters.tsv", "S_dta_nodes.tsv"):
        p = out / f
        print("\n==", f)
        print(p.read_text(encoding="utf-8") if p.exists() else "(missing)")
    print("simulated root:", round(sim["root_time"], 3), "| true clade TMRCAs:", {k: round(true_mrca_time(sim, [m.split("|")[0] for m in v]), 3) for k, v in clusters.items()})
    print("clade tips by place:", {k: sorted({places[m.split('|')[0]] for m in v}) for k, v in clusters.items()})


if __name__ == "__main__":
    main()
