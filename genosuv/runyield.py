"""Did this run give enough data to expect whole genomes at all?

A run where every sample has a few thousand reads, almost none of them from the virus, cannot give whole-genome consensus; the genome-QC FAILs
that follow are then a property of the data, not of the pipeline. This reads the mapping statistics (11_summary/mapstats_all.tsv) and says
so in plain words, with counts only (no sample ids). It states what it saw; it does not guess why (a short run, a low-titre collection,
a capture failure and a demultiplexing loss all look the same here).

The two thresholds are DEFAULTS, a rule of thumb, not validated cut-offs: change them with the arguments.
"""
from __future__ import annotations

import json
from pathlib import Path
from statistics import median

from .core.tsv import read_rows

MIN_READS = 100_000          # reads per sample below which a whole genome is unlikely unless most reads are viral (default)
MIN_MAPPED_FRACTION = 0.01   # share of reads mapping to the panel below which a sample is called "little virus" (default)
MAP = "11_summary/mapstats_all.tsv"


def _f(x) -> float:
    try:
        return float(x)
    except (TypeError, ValueError):
        return 0.0


def assess(rows: list, min_reads: int = MIN_READS, min_mapped_fraction: float = MIN_MAPPED_FRACTION) -> dict:
    """The yield summary from mapstats rows (needs columns sample, total_reads, mapped_reads, breadth_10X_*)."""
    if not rows:
        return {"status": "not_assessed", "message": "no mapping statistics found: this needs the mapping step's 11_summary/mapstats_all.tsv"}
    tot = [_f(r.get("total_reads")) for r in rows]
    mp = [_f(r.get("mapped_reads")) for r in rows]
    frac = [(m / t) if t else 0.0 for m, t in zip(mp, tot)]
    b10 = [k for k in rows[0] if k.startswith("breadth_10X_")]
    best = [max([_f(r.get(k)) for k in b10] or [0.0]) for r in rows]
    n = len(rows)
    low = sum(t < min_reads for t in tot)
    little = sum(f < min_mapped_fraction for f in frac)
    ok_virus = sum(f >= min_mapped_fraction for f in frac)
    near = sum(b >= 0.9 for b in best)
    verdict = "ok"
    if low / n > 0.5 and little / n > 0.5:
        verdict = "low_yield_and_little_virus"
    elif low / n > 0.5:
        verdict = "low_yield"
    elif little / n > 0.5:
        verdict = "little_virus"
    sent = [f"{n} samples; {int(sum(tot)):,} reads in total (median {int(median(tot)):,} per sample).",
            f"{low} sample(s) ({low / n:.0%}) have fewer than {min_reads:,} reads.",
            f"The median share of reads mapping to the panel is {median(frac):.2%}; {ok_virus} sample(s) reach {min_mapped_fraction:.0%} or more.",
            f"{near} sample(s) have at least one segment with 90% or more of positions at 10x depth."]
    if verdict != "ok":
        sent.append("With this much data, whole genomes are not expected from most samples, so a high share of FAIL calls in genome QC reflects the data, not the "
                    "pipeline. Check the sequencing yield and the virus content before changing any setting.")
    return {"status": "ok", "verdict": verdict, "n_samples": n, "total_reads": int(sum(tot)), "median_reads": int(median(tot)),
            "samples_below_min_reads": low, "min_reads": min_reads, "median_mapped_fraction": round(median(frac), 6),
            "samples_with_virus": ok_virus, "min_mapped_fraction": min_mapped_fraction, "samples_near_whole_genome": near,
            "defaults_note": "the two thresholds are defaults (a rule of thumb), not validated cut-offs", "sentences": sent}


def run(results_dir, min_reads: int = MIN_READS, min_mapped_fraction: float = MIN_MAPPED_FRACTION, write: bool = True) -> dict:
    res = Path(results_dir)
    out = assess(read_rows(res / MAP), min_reads, min_mapped_fraction)
    if write and out.get("status") == "ok":
        (res / "11_summary").mkdir(parents=True, exist_ok=True)
        (res / "11_summary" / "run_yield.json").write_text(json.dumps(out, indent=1), encoding="utf-8")
    return out
