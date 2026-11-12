"""A confounded, read-level simulated run: FASTQ, metadata, truth and pre-registered criteria.

The audit's objection to the old benchmark was that it was circular and too easy: the
simulator and the analyses shared assumptions, so passing told us the code was
self-consistent. Two things fix that, and both are implemented here.

**Reads, not evidence files.** `readsim` writes FASTQ. Everything downstream - demultiplexing,
trimming, reference choice, mapping, pileup, masking, consensus, QC, lineage, clustering - has
to actually run, with no help from the simulator.

**Confounding on purpose.** A benchmark on clean, unconfounded data rewards naive analyses. In
this cohort:

  * viral load (Ct) drives library depth, which drives genome completeness, so sequencing
    success is not random with respect to the cases;
  * outcome depends on Ct and age, and NOT on any genome feature. A variant-vs-outcome
    analysis that ignores the confounder will find "significant" variants; the criteria below
    therefore require the pipeline NOT to report them;
  * the lineage/group a sample belongs to is correlated with its state, and with Ct through
    referral patterns, so lineage-stratified comparisons are confounded by geography;
  * one geographic cluster has genuinely linked cases (low SNP distance), so there IS a real
    signal to find - a benchmark where the honest answer is "nothing" can be passed by code
    that reports nothing.

The thresholds are written to `criteria.json` BEFORE the analyses run, so they cannot be
tuned to the result afterwards.
"""
from __future__ import annotations

import json
import math
import random
from pathlib import Path

from . import readsim
from .seqio import write_fasta

STATES = [("Bauchi", ["Bauchi", "Toro", "Ganjuwa"]), ("Ondo", ["Owo", "Akure South"]),
          ("Ebonyi", ["Abakaliki", "Izzi"])]
GROUPS = ["II", "III"]                      # curated-style labels so a lineage call is checkable


def _rand_seq(rnd, n):
    return "".join(rnd.choice("ACGT") for _ in range(n))


def _mutate(rnd, s, rate):
    out = list(s)
    for i in range(len(out)):
        if rnd.random() < rate:
            out[i] = rnd.choice([b for b in "ACGT" if b != out[i]])
    return "".join(out)


def build_population(rnd, s_len=3400, l_len=7200, divergence=0.12, within=0.004):
    """Two divergent backbones (S and L per group) that a lineage screen should separate."""
    s0, l0 = _rand_seq(rnd, s_len), _rand_seq(rnd, l_len)
    pop = {}
    for g in GROUPS:
        pop[g] = {"S": s0 if g == GROUPS[0] else _mutate(rnd, s0, divergence),
                  "L": l0 if g == GROUPS[0] else _mutate(rnd, l0, divergence)}
    return pop, within


def simulate_run(out, n_samples: int = 16, seed: int = 20, depth_scale: float = 1.0,
                 read_len: int = 150, host_fraction: float = 0.25, offtarget_fraction: float = 0.03,
                 hop_rate: float = 0.002, with_ntc: bool = True) -> dict:
    """Write a complete simulated run and its truth. Returns the truth summary (also on disk).

    Output: fastq/<sample>_R1/R2.fastq.gz, metadata.xlsx-equivalent TSV, refs.fasta,
    truth_genomes.fasta, truth_samples.tsv, truth_variants.tsv, criteria.json.
    """
    out = Path(out)
    (out / "fastq").mkdir(parents=True, exist_ok=True)
    rnd = random.Random(seed)
    pop, within = build_population(rnd)
    host = readsim._host_genome(rnd, 80000)
    offtarget = {"YFV_like": _rand_seq(rnd, 11000), "DENV_like": _rand_seq(rnd, 10700)}

    # --- a linked cluster: several cases that share an almost identical genome
    cluster_group = GROUPS[0]
    cluster_state, cluster_lgas = STATES[0]
    cluster_seed = {seg: _mutate(rnd, pop[cluster_group][seg], within / 2) for seg in ("S", "L")}

    samples, variants = [], []
    for i in range(n_samples):
        sid = f"SIM{i:03d}"
        in_cluster = i < max(3, n_samples // 4)
        group = cluster_group if in_cluster else rnd.choice(GROUPS)
        # geography is tied to the group: lineage comparisons are confounded by place
        if in_cluster:
            state, lga = cluster_state, rnd.choice(cluster_lgas)
        else:
            state, lgas = STATES[GROUPS.index(group) % len(STATES)] if rnd.random() < 0.75 else rnd.choice(STATES)
            lga = rnd.choice(lgas)
        # Ct: cluster cases are detected earlier (lower Ct) - another route from place to depth
        ct = round(max(14.0, min(38.0, rnd.gauss(24.0 if in_cluster else 29.0, 3.2))), 1)
        age = int(max(1, min(85, rnd.gauss(34, 16))))
        # OUTCOME depends on Ct and age only. No genome feature influences it.
        logit = -3.4 + 0.11 * (ct < 22) * 6 + 0.035 * age + 0.16 * max(0.0, 26 - ct)
        dead = rnd.random() < 1 / (1 + math.exp(-logit))
        genome = {}
        for seg in ("S", "L"):
            base = cluster_seed[seg] if in_cluster else pop[group][seg]
            g = _mutate(rnd, base, within / 4 if in_cluster else within)
            genome[seg] = g
            for p, (a, b) in enumerate(zip(base, g)):
                if a != b:
                    variants.append({"sample": sid, "segment": seg, "pos": p + 1, "ref": a, "alt": b})
        depth = readsim.depth_for_ct(ct) * depth_scale
        samples.append({"sample_id": sid, "group": group, "state": state, "lga": lga, "ct_gpc": ct,
                        "age": age, "outcome": "Dead" if dead else "Alive", "in_cluster": int(in_cluster),
                        "target_depth": round(depth, 1), "genome": genome})

    if with_ntc:
        samples.append({"sample_id": "NTC1", "group": "", "state": "", "lga": "", "ct_gpc": "",
                        "age": "", "outcome": "", "in_cluster": 0, "target_depth": 0.0, "genome": {}})

    # --- index hopping: a fraction of each library's reads land in the next library
    model = readsim.ErrorModel(read_len=read_len)
    hopped_plan = {s["sample_id"]: [] for s in samples}
    stats = {}
    for n, s in enumerate(samples):
        sid = s["sample_id"]
        gen = {f"{sid}|{seg}": seq for seg, seq in s["genome"].items()}
        r1 = out / "fastq" / f"{sid}_R1.fastq.gz"
        r2 = out / "fastq" / f"{sid}_R2.fastq.gz"
        st = readsim.simulate_sample(
            gen, s["target_depth"], r1, r2, rnd, read_len=read_len,
            host_fraction=host_fraction if gen else 0.0, host_seq=host,
            offtarget=offtarget if gen else None,
            offtarget_fraction=offtarget_fraction if gen else 0.0,
            model=model, sample_index=f"IDX{n:04d}+IDY{n:04d}",
            foreign=hopped_plan[sid])
        # plan the hop into the NEXT sample's file (written when that sample is produced)
        nxt = samples[(n + 1) % len(samples)]["sample_id"]
        n_hop = int(st["total_pairs"] * hop_rate)
        if n_hop and gen:
            seg, seq = next(iter(gen.items()))
            for k in range(n_hop):
                frag = seq[(k * 97) % max(1, len(seq) - 400):][:400]
                a, qa, _, _ = model.apply(frag[:read_len], rnd)
                b, qb, _, _ = model.apply(readsim._rc(frag)[:read_len], rnd)
                hopped_plan[nxt].append((f"HOP:{sid}:{k}", a, qa, b, qb))
        s["hopped_out_pairs"] = n_hop
        stats[sid] = st

    # --- reference panel: the true backbones are NOT included; references are relatives
    refs = {}
    for g in GROUPS:
        for seg in ("S", "L"):
            refs[f"REF{g}{seg}|{g}|{seg}"] = _mutate(rnd, pop[g][seg], 0.02)
    write_fasta(refs, out / "refs.fasta")

    truth_genomes = {}
    for s in samples:
        for seg, seq in s["genome"].items():
            truth_genomes[f"{s['sample_id']}|{seg}"] = seq
    write_fasta(truth_genomes, out / "truth_genomes.fasta")

    rows = []
    for s in samples:
        st = stats[s["sample_id"]]
        rows.append({k: v for k, v in s.items() if k != "genome"} | {
            "total_pairs": st["total_pairs"], "target_pairs": st["target_pairs"],
            "host_pairs": st["host_pairs"], "offtarget_pairs": st["offtarget_pairs"],
            "duplicate_pairs": st["duplicate_pairs"], "hopped_in_pairs": st["hopped_in_pairs"],
            "on_target_fraction": st["on_target_fraction"],
            "simulated_substitutions": st["substitutions"], "simulated_indels": st["indels"]})
    _write_tsv(rows, out / "truth_samples.tsv")
    _write_tsv(variants, out / "truth_variants.tsv")
    _write_metadata(rows, out / "metadata.tsv")

    criteria = pre_registered_criteria(rows)
    (out / "criteria.json").write_text(json.dumps(criteria, indent=1), encoding="utf-8")
    summary = {"seed": seed, "samples": len(samples), "groups": GROUPS,
               "cluster_members": [r["sample_id"] for r in rows if r["in_cluster"] == 1],
               "host_fraction": host_fraction, "hop_rate": hop_rate,
               "read_len": read_len, "criteria": criteria,
               "note": "outcome depends on Ct and age only; no genome feature affects it"}
    (out / "truth_meta.json").write_text(json.dumps(summary, indent=1), encoding="utf-8")
    return summary


def pre_registered_criteria(rows: list) -> dict:
    """Thresholds fixed before any analysis runs.

    They are deliberately modest: this is a floor the pipeline must clear, not a target to
    tune against. The negative criteria matter most - they say what the pipeline must NOT
    claim on data where the honest answer is 'nothing'."""
    min_depth_x = 60
    deep = [r for r in rows if float(r.get("target_depth") or 0) >= min_depth_x]
    return {
        "recovered_genomes": {
            "rule": f"samples with simulated depth >= {min_depth_x}x produce a consensus at >= 90% completeness",
            "min_fraction": 0.80, "min_depth_x": min_depth_x, "applies_to": len(deep),
            "note": ("no library in this run reaches that depth, so the criterion is vacuous: "
                     "raise --depth-scale for a run that tests genome recovery"
                     if not deep else "")},
        "consensus_accuracy": {
            "rule": "called consensus bases match the true genome",
            "min_identity": 0.999,
            "note": "N-masked positions are not counted as errors; they count against completeness"},
        "no_reference_bases_at_unresolved_sites": {
            "rule": "positions with no usable depth are N, not the reference base",
            "max_reference_filled_fraction": 0.02},
        "lineage_assignment": {
            "rule": "curated panel labels are recovered for genomes above the completeness gate",
            "min_accuracy": 0.95},
        "cluster_detection": {
            "rule": "the planted epidemiological cluster is recovered",
            "min_recall": 0.80, "max_false_positive_pairs": 2},
        "host_depletion": {
            "rule": "host reads are removed or left unmapped, so on-target percentage is reported",
            "min_reported": 1},
        "index_hopping_not_a_detection": {
            "rule": "the negative control is NOT called LIKELY_MISSED_LASV from hopped reads",
            "must_not_equal": "LIKELY_MISSED_LASV"},
        "no_spurious_variant_outcome_association": {
            "rule": "outcome was generated from Ct and age only, so after BH correction no GPC "
                    "variant may be reported as significantly associated with death",
            "max_significant_variants": 0, "alpha": 0.05},
        "sequencing_selection_is_reported": {
            "rule": "the sequenced subset differs from the full case series by Ct; the surveillance "
                    "output must report that selection rather than presenting a CFR",
            "must_report": "sequencing_selection"},
    }


def _write_tsv(rows: list, path: Path):
    if not rows:
        path.write_text("", encoding="utf-8")
        return
    import csv
    cols = list(dict.fromkeys(k for r in rows for k in r))
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def _write_metadata(rows: list, path: Path):
    """The metadata a laboratory would supply: no truth columns, deliberately imperfect."""
    import csv
    out = []
    for n, r in enumerate(rows):
        sid = r["sample_id"]
        out.append({"S/N": n + 1,
                    "Laboratory Assigned Specimen ID": f"SIM/LF/24/{sid[-3:]}",
                    "Age Years": r.get("age", ""), "Gender": "Male" if n % 2 else "Female",
                    "STATE": r.get("state", ""), "LGA": r.get("lga", ""),
                    "Date of Symptom Onset": "2024-01-%02d" % (1 + n % 27),
                    "Date of Sample Collection": "2024-01-%02d" % (3 + n % 27),
                    # Ct is recorded the way laboratories record it, including censoring
                    "Ct GPC": (">40" if r.get("ct_gpc") == "" else r["ct_gpc"]),
                    "PCR Result": "Negative" if sid.startswith("NTC") else "Positive",
                    "Outcome": r.get("outcome", "") or "Unknown"})
    cols = list(out[0])
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t")
        w.writeheader()
        w.writerows(out)
