"""Synthetic results folders for the assay-evaluation dashboard pack, with a KNOWN planted truth.

Nothing here is a real assay: the oligos are random sequences, the genomes are random backgrounds with those binding sites inserted, and the Ct values are
generated from a known model so the tests can check that the analysis recovers it:

    viral load  vl ~ N(25, 3)
    Ct_S (GPC)  = vl + B_S * (3' primer mismatches in the S assay) + N(0, 0.8)
    Ct_L        = vl + B_L * (3' primer mismatches in the L assay) + N(0, 0.8)

The real assays code (genosuv.assays) places the oligos, so the 3' counts the dashboard sees are the ones it would see in a pipeline run.
"""
import csv
import json
import random
from pathlib import Path

from genosuv import assays as A
from genosuv.seqio import revcomp

B_S, B_L = 2.5, 1.2
TABLE_HEADER = ["assay", "oligo", "role", "segment", "sequence", "design_lineage"]


def _dna(rng, n):
    return "".join(rng.choice("ACGT") for _ in range(n))


def _other(rng, base):
    return rng.choice([b for b in "ACGT" if b != base])


def oligo_sets(seed=11):
    rng = random.Random(seed)
    S = {"F": _dna(rng, 22), "P": _dna(rng, 24), "R": _dna(rng, 22)}
    L = {"F": _dna(rng, 20), "P": _dna(rng, 26), "R": _dna(rng, 21)}
    return {"TEST_S": ("S", S), "TEST_L": ("L", L)}


# site positions on the (0-based) background of each segment
POS = {"S": {"F": 200, "P": 260, "R": 340}, "L": {"F": 300, "P": 380, "R": 470}}
LEN = {"S": 800, "L": 1000}


def genome(rng, seg, oligos, n3_f=0, n3_r=0, internal=0, probe_internal=0, all_n=False):
    """A background with the three binding sites; plant n3_f/n3_r mismatches at the primers' 3' terminal nucleotide, `internal` mismatches mid-primer."""
    g = list(_dna(rng, LEN[seg]))
    p = POS[seg]
    f, r, pr = oligos["F"], oligos["R"], oligos["P"]
    g[p["F"]:p["F"] + len(f)] = f
    g[p["P"]:p["P"] + len(pr)] = pr
    site_r = revcomp(r)
    g[p["R"]:p["R"] + len(site_r)] = site_r
    if n3_f:
        i = p["F"] + len(f) - 1                     # the forward primer's 3' end is the right end of its site
        g[i] = _other(rng, g[i])
    if n3_r:
        i = p["R"]                                    # the reverse primer's 3' end is the LEFT end of its site on the sense strand
        g[i] = _other(rng, g[i])
    for _ in range(internal):
        i = p["F"] + rng.randrange(3, len(f) - 8)
        g[i] = _other(rng, g[i])
    for _ in range(probe_internal):
        i = p["P"] + rng.randrange(4, len(pr) - 4)
        g[i] = _other(rng, g[i])
    if all_n:
        g = ["N"] * len(g)
    return "".join(g)


def _write_tsv(path, rows, cols=None):
    path.parent.mkdir(parents=True, exist_ok=True)
    cols = cols or list(rows[0].keys())
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


NEG_PLAN = ["mismatch"] * 3 + ["unexplained"] * 2 + ["lowload"] * 2 + ["undet"] * 2 + ["none"] * 3


def make_results(tmp: Path, n=100, seed=7, p_carry_s=0.35, p_carry_l=0.25, neg_plan=NEG_PLAN, with_table=True, ntc="none", rare_lineage=3) -> dict:
    """tmp/run/{params_used.json, results/...}. Returns paths and the planted truth."""
    rng = random.Random(seed)
    sets = oligo_sets()
    run, res = tmp / "run", tmp / "run" / "results"
    table_rows = []
    for assay, (seg, o) in sets.items():
        for role in ("F", "R", "P"):
            table_rows.append({"assay": assay, "oligo": role + "1", "role": role, "segment": seg, "sequence": o[role], "design_lineage": "II" if assay == "TEST_S" else ""})
    table_path = run / "my_assays.tsv"
    run.mkdir(parents=True, exist_ok=True)
    _write_tsv(table_path, table_rows, TABLE_HEADER)

    samples, genomes, truth = [], {}, {}
    lineages = ["II", "III", "IV"]
    ids = [str(100 + i) for i in range(n)]
    for i, sid in enumerate(ids):
        pos = rng.random() < 0.85
        vl = rng.gauss(25, 3)
        n3s = 1 if rng.random() < p_carry_s else 0
        n3s += 1 if (n3s and rng.random() < 0.3) else 0                 # some samples carry two (forward and reverse)
        n3l = 1 if rng.random() < p_carry_l else 0
        lin = lineages[i % 3] if i >= rare_lineage else "VI"
        genomes[f"{sid}|S"] = genome(rng, "S", sets["TEST_S"][1], n3_f=int(n3s >= 1), n3_r=int(n3s >= 2), internal=rng.choice([0, 0, 1, 2]), probe_internal=rng.choice([0, 0, 1]))
        genomes[f"{sid}|L"] = genome(rng, "L", sets["TEST_L"][1], n3_f=int(n3l >= 1), n3_r=0, internal=rng.choice([0, 0, 1]))
        ct_s, ct_l = vl + B_S * n3s + rng.gauss(0, .8), vl + B_L * n3l + rng.gauss(0, .8)
        samples.append({"sample_id": sid, "lab_id": f"SYN/LF/24/{sid}", "result": "POSITIVE" if pos else "NEGATIVE", "ct_gpc": round(ct_s, 2) if pos else "",
                        "ct_l": round(ct_l, 2) if pos else "", "ct_gpc_censoring": "", "ct_l_censoring": "", "lineage": lin, "ref_group": lin, "state": "Bauchi"})
        truth[sid] = {"pos": pos, "n3s": n3s, "n3l": n3l, "ct_s": ct_s if pos else None, "ct_l": ct_l if pos else None, "lineage": lin}
    negs, neg_ids = [], []
    for j, kind in enumerate(neg_plan):
        sid = str(9000 + j)
        neg_ids.append(sid)
        if kind == "mismatch":
            gs = genome(rng, "S", sets["TEST_S"][1], n3_f=1)
            gl = genome(rng, "L", sets["TEST_L"][1], n3_f=1)
        elif kind == "undet":
            gs, gl = genome(rng, "S", sets["TEST_S"][1], all_n=True), genome(rng, "L", sets["TEST_L"][1], all_n=True)
        else:
            gs, gl = genome(rng, "S", sets["TEST_S"][1]), genome(rng, "L", sets["TEST_L"][1])
        genomes[f"{sid}|S"], genomes[f"{sid}|L"] = gs, gl
        samples.append({"sample_id": sid, "lab_id": f"SYN/LF/24/{sid}", "result": "NEGATIVE", "ct_gpc": "", "ct_l": "", "ct_gpc_censoring": "", "ct_l_censoring": "",
                        "lineage": "II", "ref_group": "II", "state": "Bauchi"})
        call = {"mismatch": "LIKELY_MISSED_LASV", "unexplained": "LIKELY_MISSED_LASV", "undet": "LIKELY_MISSED_LASV", "lowload": "POSSIBLE_LOW_LEVEL_LASV"}.get(kind, "NO_LASV_EVIDENCE")
        note = {"none": "no_negative_control_available:calls_not_control_adjusted", "clean": "negative_control_clean(zero_mapped):no_contamination_floor"}.get(ntc, "")
        if ntc == "none":
            note = "no_negative_control_available:calls_not_control_adjusted"
        negs.append({"sample_id": sid, "lab_id": f"SYN/LF/24/{sid}", "mapped_fraction": 0.01, "fold_over_ntc": "", "breadth_1X": 0.6 if call != "NO_LASV_EVIDENCE" else 0.0,
                     "breadth_10X": 0.7 if call == "LIKELY_MISSED_LASV" else 0.2 if call == "POSSIBLE_LOW_LEVEL_LASV" else 0.0, "days_onset_to_collection": 9, "outcome": "",
                     "call": call, "notes": note + (";late_sample(9d_after_onset)" if note else "late_sample(9d_after_onset)")})
    rows = A.evaluate(genomes, A.load_assays(table_path))
    summ = A.assay_summary(rows)
    _write_tsv(res / "09_assays" / "assay_oligo_mismatches.tsv", rows)
    _write_tsv(res / "09_assays" / "assay_summary.tsv", summ)
    qc = [{"genome": g, "segment": g.split("|")[1], "length": len(seq), "expected_length": 3400 if g.endswith("S") else 7200, "completeness": 1.0, "status": "PASS"} for g, seq in genomes.items()]
    _write_tsv(res / "05_genome_qc" / "consensus_qc.tsv", qc)
    _write_tsv(res / "11_summary" / "sample_table.tsv", samples)
    if negs:
        _write_tsv(res / "14_negatives_audit" / "negatives_audit.tsv", negs)
    (run / "params_used.json").write_text(json.dumps({"assays": str(table_path) if with_table else "", "k_anonymity": 5, "pathogen": "lassa", "assay_dct_threshold": 3.0}))
    if with_table:
        (res / "09_assays" / "assays_used.tsv").write_text(table_path.read_text(encoding="utf-8"), encoding="utf-8")
    return {"run": run, "res": res, "table": table_path, "truth": truth, "neg_ids": neg_ids, "neg_plan": list(neg_plan), "ids": ids, "samples": samples}
