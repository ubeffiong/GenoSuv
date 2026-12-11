"""Build MOCK run packages for DAVT: several synthetic runs in 2026 for each isolate profile that DAVT has a disease name for.

EVERYTHING HERE IS INVENTED. The samples, places (real SORMAS state, LGA and ward names, invented counts), dates, lineages and outcomes are random with a seeded
generator, so DAVT can build and check its genomic dashboard without real data. Each package is marked as mock in its run id, its submitter and its caveats.

    python tools/make_mock_runs.py OUTDIR [--runs 6] [--profiles lassa,mpox] [--seed 2026]

Writes OUTDIR/<profile>/<run id>/results/... (a minimal results folder: the sample table and the settings) and OUTDIR/packages/<payload id>/ (the DAVT payloads), and
OUTDIR/MOCK_RUNS.tsv listing every payload. Nothing is sent: use `genosuv davt-push OUTDIR/packages --send` or tools/push_mock_runs.py.
"""
from __future__ import annotations

import argparse
import csv
import datetime as dt
import json
import random
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from genosuv import geoval, metadata, pathogens  # noqa: E402
from genosuv.davt import diseases, export  # noqa: E402

# labels that fit each profile's lineage scheme; a profile without a scheme gets nearest-reference groups
LABELS = {"lassa": ["II", "III", "IV"], "dengue": ["DENV-1", "DENV-2", "DENV-3"], "measles": ["B3", "D8", "H1"], "mpox": ["IIb", "Ia", "B.1"],
          "rubella": ["1E", "1G", "2B"], "sars-cov-2": ["BA.5", "XBB.1", "JN.1"]}
# where each disease is more often reported in this mock world (state names as SORMAS writes them); an invented weighting, not surveillance data
FOCUS = {"lassa": ["Edo", "Ondo", "Bauchi", "Ebonyi", "Taraba", "Plateau"], "ebola": ["Lagos", "Rivers", "Kano"], "sudan-ebolavirus": ["Lagos", "Kano", "Fct"],
         "bundibugyo-ebolavirus": ["Rivers", "Lagos", "Borno"], "chikungunya": ["Lagos", "Oyo", "Ogun", "Edo"], "dengue": ["Lagos", "Kano", "Oyo", "Rivers"],
         "influenza-a": ["Lagos", "Kano", "Fct", "Oyo"], "influenza-b": ["Lagos", "Kano", "Fct", "Oyo"], "measles": ["Kano", "Katsina", "Borno", "Bauchi", "Jigawa"],
         "mpox": ["Bayelsa", "Rivers", "Cross River", "Lagos", "Delta"], "poliovirus": ["Borno", "Kano", "Yobe", "Sokoto"], "rabies": ["Kano", "Plateau", "Oyo", "Enugu"],
         "rubella": ["Kano", "Katsina", "Lagos"], "sars-cov-2": ["Lagos", "Fct", "Rivers", "Kano", "Oyo"], "yellow-fever": ["Kogi", "Bauchi", "Edo", "Enugu"]}
LABS = ["Irrua Specialist Teaching Hospital Lab", "Abuja Reference Laboratory", "Bauchi Regional Laboratory", "Lagos Genomics Centre"]


def profiles_with_a_davt_disease() -> list:
    out = []
    for pid in pathogens.ids():
        d = dict(pathogens.load(pid).data, id=pid)
        if diseases.match_profile(d)["status"] != "none":
            out.append(pid)
    return out


def typo(s: str, rnd: random.Random) -> str:
    """A believable data-entry slip: a doubled, dropped or swapped letter."""
    if len(s) < 5:
        return s
    i = rnd.randrange(1, len(s) - 2)
    k = rnd.choice(("dup", "drop", "swap"))
    return s[:i] + s[i] + s[i:] if k == "dup" else s[:i] + s[i + 1:] if k == "drop" else s[:i] + s[i + 1] + s[i] + s[i + 2:]


def make_rows(pid: str, run_no: int, n_runs: int, rnd: random.Random, n: int) -> list:
    prof = pathogens.load(pid)
    ref = geoval.reference()
    focus = [s for s in FOCUS.get(pid, ["Lagos", "Kano"]) if s in ref] or list(ref)[:5]
    labels = LABELS.get(pid)
    seg = prof.segment_ids
    # the runs walk through 2026: run r covers a window of about four months, overlapping its neighbours
    first = max(0, min(10 - 3, int(run_no * (11 - 3) / max(1, n_runs - 1))))
    months = list(range(first, first + 4))
    rows = []
    for i in range(n):
        m = rnd.choice(months)
        d = dt.date(2026, m + 1, rnd.randint(1, 27))
        st = rnd.choices(focus + list(ref), weights=[8] * len(focus) + [1] * len(ref))[0]
        lgas = sorted(ref[st]) or [""]
        lg = rnd.choice(lgas)
        wards = sorted(ref[st].get(lg, [])) or [""]
        wd = rnd.choice(wards)
        r = {"sample_id": f"{pid[:3].upper()}{run_no:02d}-{i:04d}", "lab_id": f"{pid[:3].upper()}/26/{run_no:02d}/{i:04d}", "country": "Nigeria", "state": st, "lga": lg, "ward": wd,
             "collection_date": d.isoformat(), "onset_date": (d - dt.timedelta(days=rnd.randint(1, 8))).isoformat(),
             "sequencing_date": (d + dt.timedelta(days=rnd.randint(5, 40))).isoformat(),
             "sex": rnd.choice(["Male", "Female"]), "age": str(max(1, int(rnd.gauss(32, 18)))), "outcome": rnd.choices(["Alive", "Dead", ""], weights=[80, 8, 12])[0],
             "genome_status": rnd.choices(["PASS", "PARTIAL", "FAIL"], weights=[72, 18, 10])[0], "epid_number": f"NIG-{st[:3].upper()}-{lg[:3].upper()}-26-{i:03d}",
             "lab_number": f"LAB-{run_no:02d}-{i:04d}", "sequencing_lab": rnd.choice(LABS), "batch": f"EXB-{run_no}-{i % 4}", "sequencing_run": f"RUN-{run_no}"}
        if labels:
            r["lineage"] = rnd.choices(labels, weights=[5, 3, 2][:len(labels)])[0]
        else:
            r["ref_group"] = rnd.choice(["G1", "G2", "G3"])
        for sg in seg:
            r["completeness_" + sg] = f"{rnd.uniform(0.92, 1.0) if r['genome_status'] == 'PASS' else rnd.uniform(0.5, 0.9) if r['genome_status'] == 'PARTIAL' else rnd.uniform(0, 0.4):.3f}"
        if pid == "lassa":
            r["ct_gpc"], r["ct_l"] = str(round(rnd.uniform(16, 33), 1)), str(round(rnd.uniform(18, 34), 1))
        # the sheet's own slips, as the reader would have left them: a few typos accepted at 80 percent (kept as <field>_given), a few blanks, a very few unknown values
        x = rnd.random()
        if x < 0.04:
            r["state_given"], r["state"] = typo(st, rnd), st
        elif x < 0.06:
            if len(lg) > 4:
                r["lga_given"] = typo(lg, rnd)
        if rnd.random() < 0.05:
            r["ward"] = ""
        if rnd.random() < 0.02:
            r["lga"] = ""
        if rnd.random() < 0.01:
            r["ward"] = "Unnamed settlement"
        rows.append(r)
    return rows


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("out")
    ap.add_argument("--runs", type=int, default=6, help="runs per profile (5 to 10)")
    ap.add_argument("--profiles", help="comma list; default every profile DAVT has a disease name for")
    ap.add_argument("--seed", type=int, default=2026)
    a = ap.parse_args(argv)
    if not 5 <= a.runs <= 10:
        ap.error("--runs must be between 5 and 10")
    out = Path(a.out)
    pkgs = out / "packages"
    plist = a.profiles.split(",") if a.profiles else profiles_with_a_davt_disease()
    listing = []
    submitter = {"name": "Mock Sender", "email": "mock.sender@example.org", "organisation": "GenoSuv synthetic test data", "role": "mock package", "consent": True}
    for pid in plist:
        for run_no in range(1, a.runs + 1):
            rnd = random.Random(f"{a.seed}-{pid}-{run_no}")
            n = rnd.randint(90, 170)
            rid = f"MOCK-{pid.upper()}-2026-R{run_no:02d}"
            run = out / pid / rid
            res = run / "results"
            (res / "11_summary").mkdir(parents=True, exist_ok=True)
            rows = make_rows(pid, run_no, a.runs, rnd, n)
            metadata.write_tsv(rows, res / "11_summary" / "sample_table.tsv")
            (run / "params_used.json").write_text(json.dumps({"run_id": rid, "pathogen": pid, "k_anonymity": 5, "geo_level": "lga" if run_no % 3 == 0 else "state"}), encoding="utf-8")
            r = export.export(res, pkgs, submitter=submitter, interface="command line")
            listing.append([pid, rid, r["payload_id"], len(rows), len(r["tables"]), min(x["collection_date"] for x in rows), max(x["collection_date"] for x in rows)])
            print(f"{rid}: {len(rows)} samples, {len(r['tables'])} tables, payload {r['payload_id']}")
    with open(out / "MOCK_RUNS.tsv", "w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["profile", "run_id", "payload_id", "n_samples", "n_tables", "first_collection", "last_collection"])
        w.writerows(listing)
    print(f"{len(listing)} mock packages in {pkgs}")


if __name__ == "__main__":
    main()
