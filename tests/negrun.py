"""TEST FIXTURE: a synthetic results folder for the 'negatives' dashboard pack, with PLANTED TRUTH.

Everything is made by the toolkit's own code run on invented data (random oligo and genome sequences; no real primer, patient or lab value):
the negatives audit by genosuv.audit.negatives_audit, the organism calls by genosuv.pathogen.call on written Kraken2-format reports, the assay rows by
genosuv.assays.evaluate on synthetic genomes. The planted facts are returned in `truth` so a test can check that the pack recovers them.

Cohort: 40 PCR-negative samples (ids ZQ101..ZQ140) + 8 PCR-positive samples (excluded from the pack) + one negative control (NTC1, in the mapping
statistics only).
  LASV read evidence : ZQ101 ZQ102 (strong, clean oligo sites) ZQ103 (strong, 3'-terminal mismatch in the first S primer)
                       ZQ104 (low level, internal mismatch) ZQ105 (low level, 3' + internal mismatch) ZQ106 (low level, clean)
                       ZQ107 signal at the contamination floor (only a floor when the control is present)
  other organisms    : Plasmodium falciparum ZQ101 ZQ108..ZQ112 (ZQ113 is below 10x the control, so only a candidate when uncontrolled)
                       Salmonella enterica ZQ114 ZQ115 ; Rickettsia africae ZQ108 ZQ114 ZQ116 ; Dengue virus ZQ117 (below the read minimum)
  co-detections      : ZQ101 (LASV + Plasmodium), ZQ108 (Plasmodium + Rickettsia), ZQ114 (Salmonella + Rickettsia)
  outcomes           : 14 died, 20 survived, 6 unknown (planted referral pattern: the sicker-looking samples are more often dead)
"""
import json
import random
from pathlib import Path

from genosuv import assays, audit, metadata, pathogen
from genosuv.seqio import revcomp

N_NEG = 40
IDS = [f"ZQ{101 + i}" for i in range(N_NEG)]
POS_IDS = [f"ZQ{201 + i}" for i in range(8)]
LASV_STRONG = ["ZQ101", "ZQ102", "ZQ103"]
LASV_LOW = ["ZQ104", "ZQ105", "ZQ106"]
LASV_CANDIDATES = LASV_STRONG + LASV_LOW
DIVERGENT = ["ZQ103", "ZQ104", "ZQ105"]
CLEAN = ["ZQ101", "ZQ102", "ZQ106"]
FLOOR = "ZQ107"
TAXA = ["Plasmodium falciparum", "Salmonella enterica", "Rickettsia africae", "Dengue virus"]
DETECTED = {"Plasmodium falciparum": ["ZQ101", "ZQ108", "ZQ109", "ZQ110", "ZQ111", "ZQ112"], "Salmonella enterica": ["ZQ114", "ZQ115"],
            "Rickettsia africae": ["ZQ108", "ZQ114", "ZQ116"], "Dengue virus": []}
ORGANISM_SAMPLES = sorted(set(LASV_CANDIDATES) | {s for v in DETECTED.values() for s in v})
UNRESOLVED = sorted(set(IDS) - set(ORGANISM_SAMPLES))
CODETECTED = ["ZQ101", "ZQ108", "ZQ114"]
SECRET_LAB = "LAB/SECRET/"


def _rand(rng, n):
    return "".join(rng.choice("ACGT") for _ in range(n))


def _assay_table(rng):
    return [{"assay": "S_assay", "oligo": "S_F", "role": "F", "segment": "S", "sequence": _rand(rng, 22)},
            {"assay": "S_assay", "oligo": "S_R", "role": "R", "segment": "S", "sequence": _rand(rng, 22)},
            {"assay": "S_assay", "oligo": "S_P", "role": "P", "segment": "S", "sequence": _rand(rng, 24)},
            {"assay": "L_assay", "oligo": "L_F", "role": "F", "segment": "L", "sequence": _rand(rng, 20)},
            {"assay": "L_assay", "oligo": "L_R", "role": "R", "segment": "L", "sequence": _rand(rng, 20)}]


def _genomes(rng, table, sid, mutate):
    """Synthetic S and L 'genomes' that carry every oligo's site; `mutate` = {oligo: [indexes from the 5' end of the oligo as written]}."""
    out = {}
    for seg, plan in (("S", [("S_F", 50, False), ("S_P", 120, False), ("S_R", 250, True)]), ("L", [("L_F", 60, False), ("L_R", 220, True)])):
        g = list(_rand(rng, 400))
        for name, at, rc in plan:
            o = next(a for a in table if a["oligo"] == name)["sequence"]
            site = revcomp(o) if rc else o
            site = list(site)
            for i in mutate.get(name, []):
                j = (len(site) - 1 - i) if rc else i
                site[j] = {"A": "C", "C": "G", "G": "T", "T": "A"}[site[j]]
            g[at:at + len(site)] = site
        out[f"{sid}|{seg}"] = "".join(g)
    return out


def _report(path: Path, total: int, taxa: dict):
    unc = int(total * 0.9)
    lines = [f"90.00\t{unc}\t{unc}\tU\t0\tunclassified", f"10.00\t{total - unc}\t0\tR\t1\troot"]
    for t, n in taxa.items():
        lines.append(f"0.01\t{n}\t{n}\tS\t9\t  {t}")
    path.write_text("\n".join(lines) + "\n")


def make_negatives_run(tmp, k: int = 2, control: bool = True, with_assays: bool = True, with_taxonomy: bool = True, with_qc: bool = True, seed: int = 5) -> dict:
    tmp = Path(tmp)
    rng = random.Random(seed)
    run = tmp / "run"
    res = run / "results"
    res.mkdir(parents=True, exist_ok=True)
    truth = {"ids": IDS, "lasv_candidates": LASV_CANDIDATES, "divergent": DIVERGENT, "clean": CLEAN, "floor": FLOOR, "detected": DETECTED,
             "organism_samples": ORGANISM_SAMPLES, "unresolved": UNRESOLVED, "codetected": CODETECTED, "died": 0, "survived": 0, "unknown": 0}

    # ---- sample table: metadata the lab recorded, with planted outcome / quality patterns
    rows = []
    for n, sid in enumerate(IDS):
        dead = n % 3 == 0 and n < 42            # 14 of the first 40 are every third one
        outcome = "Dead" if n % 3 == 0 else ("Unknown" if n % 7 == 1 else "Alive")
        truth["died" if outcome == "Dead" else "unknown" if outcome == "Unknown" else "survived"] += 1
        stype = "dbs" if n >= 34 else ("plasma" if n >= 24 else "whole blood")
        rin = 3.0 if n >= 34 else (4.0 if n % 9 == 0 else 7.5 + (n % 5) / 10)
        vol = 3.0 if n % 11 == 5 else 20.0 + n
        row = {"sample_id": sid, "lab_id": f"{SECRET_LAB}{sid}", "result": "NEGATIVE", "outcome": outcome, "sex": "M" if n % 9 < 5 else "F", "age": 3 + (n * 7) % 70,
               "state": "Bauchi" if n % 2 else "Taraba", "specimen_type": stype, "collection_date": f"2024-03-{1 + n % 27:02d}",
               "sequencing_date": f"2024-04-{1 + (n * 3) % 27:02d}", "lineage": "", "ref_group": "G3", "genome_status": "PARTIAL"}
        if with_qc:
            row.update({"rin": rin, "residual_volume_ul": vol, "library_complexity": round(0.2 + (n % 7) / 10, 2), "batch": "A" if n < 20 else "B"})
        rows.append(row)
    for n, sid in enumerate(POS_IDS):
        rows.append({"sample_id": sid, "lab_id": f"{SECRET_LAB}{sid}", "result": "POSITIVE", "outcome": "Alive", "sex": "F", "age": 30, "state": "Bauchi", "specimen_type": "plasma",
                     "collection_date": "2024-03-02", "sequencing_date": "2024-04-02", "lineage": "", "ref_group": "G1", "genome_status": "PASS"})
    # ---- mapping statistics
    plant = {"ZQ101": (4000, 0.9, 0.7), "ZQ102": (1500, 0.8, 0.55), "ZQ103": (3000, 0.85, 0.6), "ZQ104": (200, 0.3, 0.1), "ZQ105": (150, 0.2, 0.05), "ZQ106": (120, 0.15, 0.02),
             FLOOR: (30, 0.25, 0.0)}
    ms = []
    for sid in IDS + POS_IDS:
        mapped, b1, b10 = plant.get(sid, (rng.randint(0, 5), 0.0, 0.0))
        ms.append({"sample": sid, "total_reads": 2_000_000, "mapped_reads": mapped, "breadth_1X_S": b1, "breadth_10X_S": b10, "breadth_1X_L": b1 / 2, "breadth_10X_L": b10 / 2})
    ntc_ids = ["NTC1"] if control else []
    if control:
        ms.append({"sample": "NTC1", "total_reads": 1_000_000, "mapped_reads": 2, "breadth_1X_S": 0.0, "breadth_10X_S": 0.0, "breadth_1X_L": 0.0, "breadth_10X_L": 0.0})
    for r in rows:
        r["completeness_S"] = 0.5
    metadata.write_tsv(rows, res / "11_summary" / "sample_table.tsv")
    metadata.write_tsv(ms, res / "11_summary" / "mapstats_all.tsv")
    # ---- the pipeline's own audit verdicts
    aud = audit.negatives_audit(rows, ms, ntc_ids)
    metadata.write_tsv(aud, res / "14_negatives_audit" / "negatives_audit.tsv")
    truth["audit_calls"] = {r["sample_id"]: r["call"] for r in aud}
    # ---- assays on synthetic genomes
    params = {"k_anonymity": k, "geo_level": "state", "ntc_ids": ",".join(ntc_ids), "min_reads": 10, "min_rpm": 1.0, "ntc_fold": 10.0, "salt": "must-never-appear"}
    if with_assays:
        table = _assay_table(rng)
        plan = {"ZQ103": {"S_F": [21]}, "ZQ104": {"S_F": [4]}, "ZQ105": {"S_F": [21, 6]}}
        gen = {}
        for sid in LASV_CANDIDATES + [FLOOR]:
            gen.update(_genomes(rng, table, sid, plan.get(sid, {})))
        arows = assays.evaluate(gen, table)
        metadata.write_tsv(arows, res / "09_assays" / "assay_oligo_mismatches.tsv")
        metadata.write_tsv(assays.assay_summary(arows), res / "09_assays" / "assay_summary.tsv")
        at = tmp / "assays.tsv"
        at.write_text("assay\toligo\trole\tsegment\tsequence\n" + "".join(f"{a['assay']}\t{a['oligo']}\t{a['role']}\t{a['segment']}\t{a['sequence']}\n" for a in table))
        params["assays"] = str(at)
        truth["assay_table"] = table
    # ---- other organisms: Kraken2-style reports -> the pipeline's own rule
    if with_taxonomy:
        rep = tmp / "kraken"
        rep.mkdir()
        reads = {"Plasmodium falciparum": 600, "Salmonella enterica": 60, "Rickettsia africae": 45, "Dengue virus": 5}
        per = {}
        for sid in IDS:
            t = {}
            for taxon, ids in DETECTED.items():
                if sid in ids:
                    t[taxon] = reads[taxon] + (sid == "ZQ101") * -500
            if sid == "ZQ113":
                t["Plasmodium falciparum"] = 30
            if sid == "ZQ117":
                t["Dengue virus"] = 5
            per[sid] = t
        reports = {}
        for sid, t in per.items():
            _report(rep / f"{sid}.kraken.report", 1_000_000, t)
            reports[sid] = pathogen.parse_kraken_report(rep / f"{sid}.kraken.report")
        if control:
            _report(rep / "NTC1.kraken.report", 1_000_000, {"Plasmodium falciparum": 5, "Dengue virus": 1})
            reports["NTC1"] = pathogen.parse_kraken_report(rep / "NTC1.kraken.report")
        (res / "03_taxonomy").mkdir(parents=True, exist_ok=True)
        calls = pathogen.call(reports, TAXA, ntc_ids=ntc_ids)
        pathogen.write_rows(calls, res / "03_taxonomy" / "pathogen_calls.tsv")
        truth["pathogen_calls"] = calls
    (run / "params_used.json").write_text(json.dumps(params))
    (res / "pipeline_info").mkdir(exist_ok=True)
    (res / "pipeline_info" / "VERSIONS.txt").write_text("# packages\ngenosuv_rev=test\n")
    return {"run": run, "results": res, "truth": truth, "params": params}
