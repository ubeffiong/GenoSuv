"""TEST FIXTURE (synthetic, not real data): a results folder for the 'outcomes' dashboard pack with PLANTED effects.

Truth planted into the death outcome of PCR-positive cases (logistic model):
    logit P(death) = -1.4 + CT_BETA*(ct_l - 22) + AGE_BETA*(age/10 - 3.5) + VAR_BETA*[carries A76T]
A76T is carried by about 30% of cases; V300I by about 12% and has NO effect (a null variant). ct_l is drawn independently of the variant.
Also: 14% of outcomes are unknown, lineage II/III (no effect), states in two zones, 10 PCR-negatives (excluded), genome status PASS for all.
"""
import json
import math
import random
from pathlib import Path

from genosuv import metadata

CT_BETA = 0.20          # per Ct cycle => OR 1.22
AGE_BETA = 0.15         # per 10 years
VAR_BETA = math.log(3.0)
STATES = ["Bauchi", "Bauchi", "Bauchi", "Taraba", "Taraba", "Gombe", "Plateau"]


def make_outcomes_run(tmp, n_pos=260, seed=7, unknown_share=0.14, with_mutations=True, with_ct=True, pilot=False, k=5):
    rng = random.Random(seed)
    run = Path(tmp) / "run"
    res = run / "results"
    (res / "11_summary").mkdir(parents=True)
    (res / "10_gpc").mkdir(parents=True)
    rows, muts = [], []
    carriers = set()
    for i in range(n_pos):
        sid = f"OQ{1000 + i}"
        age = max(1, min(85, rng.gauss(33, 15)))
        ct = max(14, min(36, rng.gauss(24, 4)))
        a76 = rng.random() < 0.30
        v300 = rng.random() < 0.12
        lp = -1.4 + CT_BETA * (ct - 22) + AGE_BETA * (age / 10 - 3.5) + (VAR_BETA if a76 else 0)
        dead = rng.random() < 1 / (1 + math.exp(-lp))
        out = ("Dead" if dead else "Alive") if rng.random() > unknown_share else "Unknown"
        r = {c: "" for c in ["sample_id", "lab_id", "age", "sex", "state", "ct_gpc", "ct_l", "result", "outcome", "genome_status", "lineage", "ref_group", "onset_date", "collection_date"]}
        r.update(sample_id=sid, lab_id=f"LAB/SECRET/{i}", age=f"{age:.0f}", sex=rng.choice("MF"), state=rng.choice(STATES), result="POSITIVE", outcome=out, genome_status="PASS",
                 lineage=rng.choice(["II", "III", "III"]), onset_date=f"2023-0{1 + i % 8}-0{1 + i % 8}", collection_date=f"2023-0{1 + i % 8}-1{i % 5}")
        if with_ct:
            r.update(ct_l=f"{ct:.1f}", ct_gpc=f"{ct + rng.gauss(1, 1.5):.1f}")
        rows.append(r)
        if a76:
            carriers.add(sid)
            muts.append({"sample": sid, "type": "sub", "ref": "A", "pos": "76", "alt": "T"})
        if v300:
            muts.append({"sample": sid, "type": "sub", "ref": "V", "pos": "300", "alt": "I"})
    for j in range(10):
        r = {c: "" for c in rows[0]}
        r.update(sample_id=f"OQN{j}", lab_id=f"LAB/SECRET/N{j}", result="NEGATIVE", outcome="Alive" if j % 2 else "Dead", age="30", sex="M", state="Bauchi", genome_status="FAIL")
        rows.append(r)
    metadata.write_tsv(rows, res / "11_summary" / "sample_table.tsv")
    if with_mutations:
        metadata.write_tsv(muts or [{"sample": "x", "type": "sub", "ref": "A", "pos": "1", "alt": "T"}], res / "10_gpc" / "gpc_mutations.tsv")
    (run / "params_used.json").write_text(json.dumps({"k_anonymity": k, "pathogen": "lassa", "geo_level": "state"}))
    return {"results": res, "run": run, "rows": rows, "carriers": carriers}
