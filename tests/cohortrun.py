"""TEST FIXTURE (synthetic, not real data): a results folder for the 'cohort' dashboard pack with PLANTED truth.

Planted into the sample table:
    onset -> collection delay   : DELAY_COLLECT days plus a fixed small spread (median is DELAY_COLLECT)
    onset -> admission delay    : DELAY_ADMIT days, same construction
    Ct agreement                : ct_l = ct_gpc + CT_BIAS + small noise (so the mean L-GPC difference is CT_BIAS and the Deming slope is ~1)
    positivity                  : POSITIVITY of the tested records are POSITIVE in every month
    fully empty field           : 'lga' is blank in every row
    date-entry issues           : N_NEGATIVE_DELAY rows have a collection date before onset
    privacy traps               : one state with fewer than k cases, a lab_id on every row, and N_DUP extra non-primary libraries
"""
import json
import random
from datetime import date, timedelta
from pathlib import Path

from genosuv import metadata

DELAY_COLLECT = 6          # days, planted median
DELAY_ADMIT = 3            # days, planted median
CT_BIAS = 1.5              # ct_l - ct_gpc
POSITIVITY = 0.70          # share of tested records that are POSITIVE
N_DUP = 10                 # extra non-primary libraries (must not be counted twice)
N_NEGATIVE_DELAY = 4       # collection before onset: counted as entry issues, never as a delay
STATES = ["Bauchi"] * 10 + ["Taraba"] * 5 + ["Gombe"] * 3 + ["Plateau"] * 2        # drawn by weight; 'Ekiti' is added below for a sub-k state
SUB_K_STATE = "Ekiti"
COLUMNS = ["sample_id", "lab_id", "is_primary_library", "age", "sex", "state", "lga", "onset_date", "hosp_date", "collection_date",
           "ct_gpc", "ct_l", "conc", "result", "outcome", "genome_status", "lineage"]


def make_cohort_run(tmp, n=240, seed=5, k=5, sub_k=3, with_dates=True, with_ct=True):
    """Write run/results/11_summary/sample_table.tsv and params_used.json. Returns the paths and the planted rows."""
    rng = random.Random(seed)
    run = Path(tmp) / "run"
    res = run / "results"
    (res / "11_summary").mkdir(parents=True, exist_ok=True)
    rows = []
    start = date(2023, 1, 10)
    for i in range(n):
        onset = start + timedelta(days=(i * 5) % 540)                       # spread over about 18 months
        spread = (i % 5) - 2                                                # -2..2, so the median delay is exactly the planted value
        sid = f"CH{2000 + i}"
        ct_gpc = round(rng.uniform(18, 34), 1)
        r = {c: "" for c in COLUMNS}
        tested_positive = (i % 10) < int(POSITIVITY * 10)
        r.update(sample_id=sid, lab_id=f"LAB/SECRET/{i}", is_primary_library="1",
                 age=f"{max(1, min(88, int(rng.gauss(34, 16))))}", sex=rng.choice("MF"),
                 state=SUB_K_STATE if i < sub_k else rng.choice(STATES), lga="",
                 conc=f"{rng.uniform(2, 60):.1f}", result="POSITIVE" if tested_positive else "NEGATIVE",
                 outcome=rng.choice(["Dead", "Alive", "Unknown"]), genome_status="FAIL", lineage="")
        if with_dates:
            negative_entry = i < N_NEGATIVE_DELAY
            collect = onset - timedelta(days=3) if negative_entry else onset + timedelta(days=DELAY_COLLECT + spread)
            r.update(onset_date=onset.isoformat(), collection_date=collect.isoformat(),
                     hosp_date=(onset + timedelta(days=DELAY_ADMIT + spread)).isoformat())
        if with_ct and tested_positive:
            r.update(ct_gpc=f"{ct_gpc:.1f}", ct_l=f"{ct_gpc + CT_BIAS + rng.gauss(0, 0.4):.1f}")
        rows.append(r)
    extra = []
    for j in range(N_DUP):                                                   # a second library of a sample already counted
        dup = dict(rows[j])
        dup.update(lab_id=f"LAB/SECRET/dup{j}", is_primary_library="0")
        extra.append(dup)
    metadata.write_tsv(rows + extra, res / "11_summary" / "sample_table.tsv")
    (run / "params_used.json").write_text(json.dumps({"k_anonymity": k, "pathogen": "lassa", "geo_level": "state", "min_depth": 10}))
    return {"run": run, "results": res, "rows": rows, "k": k}
