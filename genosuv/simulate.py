"""Outbreak simulator with KNOWN TRUTH, for learning, testing and benchmarking.

Everything is synthetic. Planted, recoverable truths:
  * 3 lineages (II, III, I) with clustered outbreaks (same LGA/time), SNP-level within-cluster diversity
  * reassortants (L segment from another lineage) and one S-segment recombinant
  * 3' primer mismatches that raise Ct (positives) or hide infection (PCR-negative but LASV present)
  * a GPC variant (aa 200) that raises fatality
  * PCR-negatives with a co-circulating pathogen (YFV reads) and a negative control with contamination-level reads
  * a conserved genomic region shared by all lineages (candidate assay target)
  * minor-variant (iSNV) VCFs with real signals and artefacts (strand bias, low depth)
"""
from __future__ import annotations

import datetime as dt
import json
import random
from pathlib import Path

from .demo import AA2CODON, AAS, _rand_nt, write_xlsx
from .seqio import CODON, revcomp, write_fasta

STOPS = {"TAA", "TAG", "TGA"}
ORF_OFF = 90
PROTECTED_REGION = (1000, 1100)          # conserved across all lineages (0-based, half-open)
F_POS, P_POS, R_POS = 1500, 1600, 1700   # assay oligo start positions on S (0-based)
VARIANT_AA = 200                          # 1-based GPC residue carrying the planted variant


def mutate_safe(rnd, s: str, rate: float, protected: set, orf: tuple) -> str:
    """Substitute bases at `rate`, never touching protected sites and never creating in-frame stops in the ORF."""
    out = list(s)
    for i in range(len(out)):
        if i in protected:
            continue
        if rnd.random() < rate:
            out[i] = rnd.choice([b for b in "ACGT" if b != out[i]])
    a, b = orf
    for c in range(a, b, 3):
        new = "".join(out[c:c + 3])
        if new in STOPS and s[c:c + 3] not in STOPS:
            out[c:c + 3] = list(s[c:c + 3])
    return "".join(out)


def _one_nt_alt(codon: str):
    for i in range(3):
        for b in "ACGT":
            if b != codon[i]:
                c2 = codon[:i] + b + codon[i + 1:]
                if CODON[c2] != "*" and CODON[c2] != CODON[codon]:
                    return c2
    raise ValueError("no single-nt non-synonymous alternative")


def _kraken(path: Path, total: int, taxa: dict):
    classified = sum(taxa.values())
    lines = [f"0\t{total - classified}\t{total - classified}\tU\t0\tunclassified",
             f"0\t{classified}\t0\tR\t1\troot"]
    for i, (name, n) in enumerate(taxa.items()):
        lines.append(f"0\t{n}\t{n}\tS\t{1000 + i}\t  {name}")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def _vcf(path: Path, chrom: str, recs: list):
    lines = ["##fileformat=VCFv4.2", "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1"]
    for pos, ref, alt, ad, adf, adr in recs:
        lines.append(f"{chrom}\t{pos}\t.\t{ref}\t{alt}\t100\tPASS\tDP={sum(ad)}\tGT:DP:AD:ADF:ADR\t0:{sum(ad)}:"
                     f"{','.join(map(str, ad))}:{','.join(map(str, adf))}:{','.join(map(str, adr))}")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def simulate(out, n_pos=70, n_neg=26, seed=11) -> dict:
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    rnd = random.Random(seed)

    prot = "M" + "".join(rnd.choice(AAS) for _ in range(450))
    orf = "".join(AA2CODON[a] for a in prot) + "TAA"
    S0 = _rand_nt(rnd, ORF_OFF) + orf + _rand_nt(rnd, 3400 - ORF_OFF - len(orf))
    L0 = _rand_nt(rnd, 7200)
    orf_span = (ORF_OFF, ORF_OFF + len(orf))
    ASSAY_REGIONS = [(F_POS, F_POS + 22), (P_POS, P_POS + 24), (R_POS, R_POS + 22)]
    prot_S = set(range(*PROTECTED_REGION))
    for a, b in ASSAY_REGIONS:
        prot_S |= set(range(a, b))
    vcodon0 = ORF_OFF + (VARIANT_AA - 1) * 3
    prot_S |= set(range(vcodon0, vcodon0 + 3))        # keep the variant codon fixed in the backbone
    prot_L: set = set()

    lineages = {"II": (S0, L0),
                "III": (mutate_safe(rnd, S0, .12, prot_S, orf_span), mutate_safe(rnd, L0, .12, prot_L, (0, 0))),
                "I": (mutate_safe(rnd, S0, .18, prot_S, orf_span), mutate_safe(rnd, L0, .18, prot_L, (0, 0)))}
    refs = {}
    for lin, (s, l) in lineages.items():
        for tag in ("a", "b"):
            refs[f"REF_{lin}_{tag}|{lin}|S"] = mutate_safe(rnd, s, .01, prot_S, orf_span)
            refs[f"REF_{lin}_{tag}|{lin}|L"] = mutate_safe(rnd, l, .01, prot_L, (0, 0))
    write_fasta(refs, out / "refs.fasta")
    (out / "ref_gpc.faa").write_text(prot + "\n", encoding="utf-8")

    # clusters: (lineage, state, lga, base_date)
    cluster_defs = [("II", "Bauchi", "Toro", dt.date(2024, 1, 20)), ("II", "Bauchi", "Ganjuwa", dt.date(2024, 3, 10)),
                    ("II", "Taraba", "Jalingo", dt.date(2024, 5, 5)), ("II", "Gombe", "Akko", dt.date(2024, 7, 15)),
                    ("III", "Bauchi", "Bauchi", dt.date(2024, 2, 2)), ("III", "Bauchi", "Kirfi", dt.date(2024, 6, 1)),
                    ("III", "Plateau", "Jos South", dt.date(2024, 9, 9)), ("I", "Plateau", "Jos North", dt.date(2024, 10, 1))]
    founders = []
    for lin, st, lga, d0 in cluster_defs:
        s, l = lineages[lin]
        founders.append({"lin": lin, "state": st, "lga": lga, "date": d0,
                         "S": mutate_safe(rnd, s, .03, prot_S, orf_span), "L": mutate_safe(rnd, l, .03, prot_L, (0, 0))})

    # base values of the planted variant
    ref_codon = S0[vcodon0:vcodon0 + 3]
    alt_codon = _one_nt_alt(ref_codon)
    alt_aa = CODON[alt_codon]

    n_total = n_pos + n_neg
    sid_counter = 100
    samples, genomes = [], {}

    def new_id():
        nonlocal sid_counter
        sid_counter += 1
        return str(sid_counter)

    # ---- positives
    pos_idx = list(range(n_pos))
    reassort_ids = set(rnd.sample(pos_idx[:40], 3))                       # early indices fall in lineage II/III clusters
    recomb_ids = {rnd.choice([i for i in pos_idx[:40] if i not in reassort_ids])}
    mismatch_pos = set(rnd.sample(pos_idx, max(6, n_pos // 8)))
    for i in pos_idx:
        f = founders[i % len(founders)] if i >= 8 else founders[i % 4]   # make sure first samples cover II clusters
        s = mutate_safe(rnd, f["S"], .0004, prot_S, orf_span)
        l = mutate_safe(rnd, f["L"], .0004, prot_L, (0, 0))
        truth = {"lineage": f["lin"], "cluster": f"{f['lin']}_{f['state']}_{f['lga']}", "reassortant": 0, "recombinant": 0}
        if i in reassort_ids:
            other = lineages["III" if f["lin"] != "III" else "II"][1]
            l = mutate_safe(rnd, other, .02, prot_L, (0, 0))
            truth["reassortant"] = 1
        if i in recomb_ids:
            other = lineages["III" if f["lin"] != "III" else "II"][0]
            s = s[:1700] + mutate_safe(rnd, other, .02, prot_S, orf_span)[1700:]
            truth["recombinant"] = 1
        carrier = rnd.random() < 0.4
        if carrier:
            s = s[:vcodon0] + alt_codon + s[vcodon0 + 3:]
        mm = i in mismatch_pos
        if mm:     # 3'-terminal mismatch in the forward primer
            p3 = F_POS + 21
            s = s[:p3] + rnd.choice([b for b in "ACGT" if b != s[p3]]) + s[p3 + 1:]
        ct = rnd.uniform(18, 29) + (5.5 if mm else 0)
        pdead = 0.85 if carrier else 0.25
        known = rnd.random() < 0.7
        outcome = ("Dead" if rnd.random() < pdead else "Alive") if known else "Unknown"
        samples.append({"id": new_id(), "result": "POSITIVE", "true_lasv": 1, "ct": round(ct, 2), "founder": f,
                        "mismatch": int(mm), "variant": int(carrier), "outcome": outcome, "S": s, "L": l, **truth})

    # ---- negatives
    missed_ids = set(rnd.sample(range(n_neg), 4))
    yfv_ids = set(rnd.sample([i for i in range(n_neg) if i not in missed_ids], 6))
    for i in range(n_neg):
        f = rnd.choice(founders)
        rec = {"id": new_id(), "result": "NEGATIVE", "true_lasv": int(i in missed_ids), "ct": "", "founder": f,
               "mismatch": 0, "variant": 0, "outcome": rnd.choice(["Dead", "Alive", "Alive", "Unknown"]),
               "lineage": "", "cluster": "", "reassortant": 0, "recombinant": 0, "yfv": int(i in yfv_ids)}
        if i in missed_ids:
            s = mutate_safe(rnd, f["S"], .0004, prot_S, orf_span)
            p3 = F_POS + 21
            s = s[:p3] + rnd.choice([b for b in "ACGT" if b != s[p3]]) + s[p3 + 1:]
            rec.update({"S": s, "L": mutate_safe(rnd, f["L"], .0004, prot_L, (0, 0)), "mismatch": 1, "lineage": f["lin"],
                        "cluster": f"{f['lin']}_{f['state']}_{f['lga']}"})
        samples.append(rec)

    # ---- outputs
    meta_rows, truth_rows = [], []
    for n, r in enumerate(samples, 1):
        f = r["founder"]
        d0 = f["date"] + dt.timedelta(days=rnd.randint(-20, 20))
        onset = d0 - dt.timedelta(days=rnd.randint(2, 6))
        if r["result"] == "NEGATIVE" and not r["true_lasv"]:
            f = rnd.choice(founders)
        ser = lambda d: (d - dt.date(1899, 12, 30)).days
        lab = f"SIM/ATBU/LF/24/{r['id']}"
        ctl = r["ct"] if r["ct"] == "" else round(r["ct"] + rnd.uniform(-1.5, 1.5), 2)
        meta_rows.append([n, lab, rnd.randint(1, 70), rnd.choice(["Male", "Female"]), f["state"], f["lga"], ser(onset),
                          ser(d0 - dt.timedelta(days=1)), ser(d0), r["ct"], ctl, round(rnd.uniform(10, 90), 2), r["result"],
                          r["outcome"]])
        if "S" in r:
            genomes[f"{r['id']}|S"], genomes[f"{r['id']}|L"] = r["S"], r["L"]
        truth_rows.append({"sample_id": r["id"], "lab_id": lab, "result": r["result"], "true_lasv": r["true_lasv"],
                           "lineage": r["lineage"], "cluster": r["cluster"], "reassortant": r["reassortant"],
                           "recombinant": r["recombinant"], "mismatch_3prime": r["mismatch"], "gpc_variant": r["variant"],
                           "yfv": r.get("yfv", 0), "outcome": r["outcome"]})
    write_fasta(genomes, out / "consensus.fasta")
    hdr = ["S/N", "Laboratory Assigned Specimen ID", "Age Years", "Gender", "STATE", "LGA", "Date of Symptom Onset",
           "Date of Hospitalization", "Date of Specimen Collection", "CT Value qRT-PCR GPC Target",
           "CT Value qRT-PCR L Target", "CONC.", "Result Intepretation (Positive, Negative, or Rejected)", "Fatal Outcome"]
    write_xlsx(out / "metadata.xlsx", [hdr] + meta_rows)

    # assays (synthetic oligos from the lineage-II backbone) and epitope table
    (out / "assays.tsv").write_text(
        "assay\toligo\trole\tsegment\tsequence\n"
        f"SYN_GPC\tF1\tF\tS\t{S0[F_POS:F_POS + 22]}\nSYN_GPC\tR1\tR\tS\t{revcomp(S0[R_POS:R_POS + 22])}\n"
        f"SYN_GPC\tP1\tP\tS\t{S0[P_POS:P_POS + 24]}\n", encoding="utf-8")
    (out / "epitopes.tsv").write_text("name\tclass\tpositions\tsource\nsim_epitope\tsimulated\t195-205\tsimulation\n", encoding="utf-8")

    # sample sheet + RunInfo (151-vs-145 mismatch on purpose) incl. a negative control
    idx, lines = set(), ["[Header],,,,", "FileFormatVersion,2,,,", "", "[Reads],,,,", "Read1Cycles,151,,,",
                         "Read2Cycles,151,,,", "Index1Cycles,10,,,", "Index2Cycles,10,,,", "", "[BCLConvert_Settings],,,,",
                         "SoftwareVersion,4.0.3,,,", "OverrideCycles,Y151;I10;I10;Y151,,,", "", "[BCLConvert_Data],,,,",
                         "Sample_ID,Index,Index2,,"]
    for sid in [r["id"] for r in samples] + ["NTC1"]:
        while True:
            a, b = _rand_nt(rnd, 10), _rand_nt(rnd, 10)
            if (a, b) not in idx:
                idx.add((a, b))
                break
        lines.append(f"{sid},{a},{b},,")
    (out / "SampleSheet.csv").write_text("\n".join(lines) + "\n", encoding="utf-8")
    (out / "RunInfo.xml").write_text(
        '<?xml version="1.0"?><RunInfo Version="6"><Run Id="SIM_RUN" Number="1"><Flowcell>SIM</Flowcell>'
        '<Instrument>NSSIM</Instrument><Reads><Read Number="1" NumCycles="145" IsIndexedRead="N"/>'
        '<Read Number="2" NumCycles="10" IsIndexedRead="Y"/><Read Number="3" NumCycles="10" IsIndexedRead="Y"/>'
        '<Read Number="4" NumCycles="145" IsIndexedRead="N"/></Reads></Run></RunInfo>', encoding="utf-8")

    # mapping statistics (what the pipeline's MAP_CONSENSUS/SAMPLE_STATS would emit)
    ms = ["sample\ttotal_reads\tmapped_reads\tbreadth_1X_REF_II_a|II|S\tbreadth_10X_REF_II_a|II|S"]
    for r in samples:
        if r["true_lasv"]:
            mapped = int(rnd.uniform(1e5, 7e5)) if r["result"] == "POSITIVE" else int(rnd.uniform(8e4, 2e5))
            b1, b10 = 0.99, 0.93
        else:
            mapped, b1, b10 = rnd.randint(10, 60), round(rnd.uniform(0.002, 0.01), 4), 0.0
        ms.append(f"{r['id']}\t1000000\t{mapped}\t{b1}\t{b10}")
    ms.append("NTC1\t1000000\t12\t0.004\t0.0")
    (out / "mapstats.tsv").write_text("\n".join(ms) + "\n", encoding="utf-8")

    # kraken reports for differential diagnosis (+ NTC contaminant-level YFV)
    kd = out / "kraken"
    kd.mkdir(exist_ok=True)
    for r in samples:
        taxa = {"Homo sapiens": 900000}
        if r.get("yfv"):
            taxa["Yellow fever virus"] = rnd.randint(300, 900)
        elif rnd.random() < 0.15:
            taxa["Yellow fever virus"] = rnd.randint(1, 4)
        _kraken(kd / f"{r['id']}.kraken.report", 1000000, taxa)
    _kraken(kd / "NTC1.kraken.report", 1000000, {"Yellow fever virus": 15})
    (out / "pathogen_targets.txt").write_text("Yellow fever virus\nDengue virus\n", encoding="utf-8")

    # iSNV VCFs: 3 samples with real minor variants, 2 with artefacts, 1 low-depth
    vd = out / "vcf"
    vd.mkdir(exist_ok=True)
    pos_ids = [r["id"] for r in samples if r["result"] == "POSITIVE"]
    isnv_truth = []
    for k, sid in enumerate(pos_ids[:6]):
        recs = []
        if k < 3:
            recs.append((500 + 37 * k, "A", "G", [540, 60], [270, 30], [270, 30]))
            isnv_truth.append({"sample": sid, "pos": 500 + 37 * k, "type": "real"})
        elif k < 5:
            recs.append((900, "C", "T", [550, 50], [275, 48], [275, 2]))          # strand-biased artefact
            isnv_truth.append({"sample": sid, "pos": 900, "type": "artefact_strand_bias"})
        else:
            recs.append((1200, "G", "A", [54, 6], [27, 3], [27, 3]))              # low depth
            isnv_truth.append({"sample": sid, "pos": 1200, "type": "artefact_low_depth"})
        _vcf(vd / f"{sid}.vcf", "REF_II_a|II|S", recs)
    import csv
    for name, rows in (("truth.tsv", truth_rows), ("truth_isnv.tsv", isnv_truth)):
        with open(out / name, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t")
            w.writeheader()
            w.writerows(rows)
    truth_meta = {"protected_region_0based": list(PROTECTED_REGION),
                  "assay_regions_0based": ASSAY_REGIONS, "variant": f"{prot[VARIANT_AA - 1]}{VARIANT_AA}{alt_aa}",
                  "ntc_ids": ["NTC1"], "seed": seed, "n_pos": n_pos, "n_neg": n_neg}
    (out / "truth_meta.json").write_text(json.dumps(truth_meta, indent=1), encoding="utf-8")
    return truth_meta
