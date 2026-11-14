"""TEST FIXTURE for the 'evolution' dashboard pack: dashrun's synthetic results plus a planted within-host layer.

NOT the pipeline's own output: the iSNV calls, per-segment mean depths, one recombination hit and a validation record are written here with known truth
(see PLANTED) so the tests can check that the pack recovers it. Everything else (trees, reassortment screen, sample table) comes from dashrun.
"""
import csv
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
import dashrun                                                                       # noqa: E402

REF = {"S": "REF_II_a|II|S", "L": "REF_II_a|II|L"}
PLANTED = {"min_depth": 100, "shallow_every": 6}


def _lcg(x):
    return (1103515245 * x + 12345) % 2 ** 31


def make_results(tmp: Path, **kw) -> dict:
    fx = dashrun.make_results(tmp, **kw)
    res, run = fx["results"], fx["run"]
    rows = list(csv.DictReader(open(fx["table"], encoding="utf-8"), delimiter="\t"))
    ids = sorted(r["sample_id"] for r in rows)
    x = 4242
    depth, burden, calls = {}, {}, []
    for i, sid in enumerate(ids):
        x = _lcg(x)
        base = 40 + (x % 1800)
        dS, dL = base * 1.0, base * (0.6 + (_lcg(x) % 80) / 100)
        if i % PLANTED["shallow_every"] == 0:
            dL = 30.0                                                    # planted: fails the gate on L only
        depth[sid] = (round(dS, 1), round(dL, 1))
        n = 0
        for seg, d in (("S", dS), ("L", dL)):
            n_seg = int(d // 250)                                          # planted: burden rises with depth
            for j in range(n_seg):
                x = _lcg(x)
                freq = round(0.03 + (x % 400) / 1000, 4)
                calls.append({"sample": sid, "chrom": REF[seg], "pos": 100 + 37 * j, "ref": "A", "alt": "G", "depth": int(d), "alt_reads": int(d * freq), "alt_freq": freq,
                              "status": "PASS", "reason": "", "caller": "bcftools call -mv -A"})
            n += n_seg if d >= PLANTED["min_depth"] else 0
            calls.append({"sample": sid, "chrom": REF[seg], "pos": 5, "ref": "A", "alt": "C", "depth": int(d), "alt_reads": 2, "alt_freq": 0.01, "status": "FILTERED",
                          "reason": "low_frequency", "caller": "bcftools call -mv -A"})
            calls.append({"sample": sid, "chrom": REF[seg], "pos": 9, "ref": "A", "alt": "T", "depth": 20, "alt_reads": 9, "alt_freq": 0.2, "status": "FILTERED",
                          "reason": "low_depth", "caller": "bcftools call -mv -A"})
        burden[sid] = sum(1 for c in calls if c["sample"] == sid and c["status"] == "PASS")
    isnv = res / "16_isnv"
    isnv.mkdir(exist_ok=True)
    cols = ["sample", "chrom", "pos", "ref", "alt", "depth", "alt_reads", "alt_freq", "status", "reason", "caller"]
    (isnv / "isnv_calls.tsv").write_text("\t".join(cols) + "\n" + "".join("\t".join(str(c[k]) for k in cols) + "\n" for c in calls), encoding="utf-8")
    scols = ["sample", "n_isnv", "mean_minor_freq", "minor_allele_entropy", "n_filtered", "outcome", "ct_gpc", "ribavirin_exposed", "caller_recall_caveat", "note"]
    (isnv / "isnv_summary.tsv").write_text("\t".join(scols) + "\n" + "".join(
        f"{s}\t{burden[s]}\t0.1\t0.2\t2\t\t\tunknown\tcaveat\t\n" for s in ids), encoding="utf-8")
    # per-segment mean depth, in the pipeline's own column naming
    ms = res / "11_summary" / "mapstats_all.tsv"
    head = "sample\ttotal_reads\tmapped_reads\tmean_depth_" + REF["S"] + "\tmean_depth_" + REF["L"] + "\tbreadth_100X_" + REF["S"] + "\tbreadth_100X_" + REF["L"]
    ms.write_text(head + "\n" + "".join(f"{s}\t1000\t900\t{depth[s][0]}\t{depth[s][1]}\t0.9\t0.8\n" for s in ids), encoding="utf-8")
    # one planted recombination hit (the simulator plants none) and one planted validation record
    ev = res / "15_evolution"
    rec = ev / "recomb_S.tsv"
    lines = rec.read_text(encoding="utf-8").splitlines()
    hit = ids[3]
    lines.append(f"{hit}|S\t2\tcandidate_recombinant\twindow@151->{ids[1]}|S; window@1951->{ids[9]}|S\t{ids[1]}|S,{ids[9]}|S\t0.01\t14\t99\t0.05\tscreen only")
    rec.write_text("\n".join(lines) + "\n", encoding="utf-8")
    (ev / "read_validation.tsv").write_text(f"sample_id\tevent\tverdict\tmethod\tnote\n{hit}\trecombination\tnot_supported\tread pairs across breakpoint\tfree text must never show\n", encoding="utf-8")
    import json
    p = json.loads((run / "params_used.json").read_text())
    p.update({"isnv_min_depth": PLANTED["min_depth"], "isnv_min_af": 0.03, "isnv_min_baseq": 20})
    (run / "params_used.json").write_text(json.dumps(p))
    fx.update(ids=ids, depth=depth, burden=burden, hit=hit)
    return fx
