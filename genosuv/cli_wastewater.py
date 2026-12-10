"""`genosuv wastewater-deconvolve` and `genosuv wastewater-check`.

wastewater-deconvolve reads per-site allele counts (VCF with AD, mpileup, or a counts table) and a lineage signature (a TSV, or built from a
lineage-labelled alignment) and writes wastewater_abundance.tsv and wastewater_status.json. Output is aggregate: no per-site table is
written unless --per-site is given, and then alternative-allele counts under k are masked by the one small-count rule
(genosuv/disclosure.py). Values are estimated abundance in the sample, not prevalence. See docs/WASTEWATER.md.

wastewater-check runs the simulate-and-recover validation (genosuv/wastewater_check.py); --write records the result.
"""
from __future__ import annotations

import json
from pathlib import Path

from . import disclosure, modelcheck, wastewater as W

DEV_PATH = Path(__file__).resolve().parent / "data" / "wastewater_development.json"
HOLDOUT_DEFAULT = 31337             # = wastewater_check.HOLDOUT_SEED (a test keeps them equal)
MIN_POPULATION_DEFAULT = 10000     # a placeholder for a policy value: catchments below it are withheld


def _status_json(res: dict, a, extra: dict) -> dict:
    d = res["diagnostics"]
    rows = res["rows"]
    pop = getattr(a, "population_served", None)
    release = {"aggregate_only": True, "per_site_counts_written": bool(getattr(a, "per_site", False)), "k": disclosure.effective_k(a.k)}
    if pop is None:
        release.update(ok_to_publish_site_level=False,
                       reason="population served is unknown; a small catchment can identify individuals, so do not publish site-level results")
    elif pop < a.min_population:
        release.update(ok_to_publish_site_level=False, reason=f"population served ({pop}) is below the stated minimum ({a.min_population}); pool or withhold")
    else:
        release.update(ok_to_publish_site_level=True, reason=f"population served ({pop}) meets the stated minimum ({a.min_population})")
    return {"tool": "genosuv wastewater-deconvolve", "sample_id": a.sample_id, "status": res["status"], "what_to_add": res["what_to_add"],
            "n_lineages_estimated": sum(1 for r in rows if r["status"] == "estimated" and r["lineage"] != W.UNASSIGNED),
            "diagnostics": d, "parameters": res["params"], "detection_limit_table": W.global_detection_limit_table(
                error_rate=res["params"]["error_rate"], z=res["params"]["z"], floor=res["params"]["floor"]),
            "disclosure": release, "validation": modelcheck.label(wastewater_key()), "interpretation": W.LANGUAGE_NOTE,
            "limitations": ["A lineage outside the signature that carries signature alleles is absorbed by the nearest signature lineage and can make "
                            "absent lineages appear; in simulation this gave false positives for absent lineages in about 60% of replicates. "
                            "Only the poor_fit flag hints at it.",
                            "Validated on simulation only, never on real wastewater data."],
            "not_used": ["flow normalisation", "PMMoV or other faecal-indicator normalisation", "population served (except the release check)",
                         "collection-date metadata", "shedding differences between lineages"], **extra}


def wastewater_key() -> str:
    from .wastewater_check import KEY
    return KEY


def _deconvolve(a) -> int:
    from .seqio import read_fasta
    out = Path(a.outdir)
    out.mkdir(parents=True, exist_ok=True)
    if a.signature:
        sig = W.read_signature(a.signature)
    elif a.alignment and a.labels:
        from . import metadata
        labels = {}
        for r in metadata.read_rows(a.labels):
            sid = r.get("sample_id") or r.get("id") or r.get("name")
            lin = r.get("lineage")
            if sid and lin:
                labels[sid] = lin
        sig = W.build_signature(read_fasta(a.alignment), labels, ref_id=a.ref_id)
        W.write_signature(sig, out / "wastewater_signature.tsv")
    else:
        print("give --signature, or --alignment with --labels")
        return 2
    counts = W.read_counts(a.counts, a.format)
    res = W.deconvolve(counts, sig, min_depth=a.min_depth, min_sites=a.min_sites, min_reads=a.min_reads, n_boot=a.boot, seed=a.seed, error_rate=a.error_rate)
    extra = {"signature_lineages": sig["lineages"], "signature_sites": len(sig["pos"])}
    W.write_abundance(res, out / "wastewater_abundance.tsv")
    if a.per_site:
        k = disclosure.effective_k(a.k)
        by_pos = {p: i for i, p in enumerate(sig["pos"])}
        with open(out / "wastewater_sites.tsv", "w", encoding="utf-8", newline="") as fh:
            fh.write("position\tdepth\talt_count\n")
            for p, i in sorted(by_pos.items()):
                c = counts.get(p)
                if not c:
                    continue
                r_n, a_n = c["counts"].get(sig["ref"][i], 0), c["counts"].get(sig["alt"][i], 0)
                fh.write(f"{p}\t{r_n + a_n}\t{disclosure.mask(a_n, k)}\n")
    (out / "wastewater_status.json").write_text(json.dumps(_status_json(res, a, extra), indent=1) + "\n", encoding="utf-8")
    print(f"wastewater-deconvolve: {res['status']} ({res['diagnostics']['usable_sites']} usable of {len(sig['pos'])} signature sites)")
    if res["what_to_add"]:
        print(res["what_to_add"])
    for r in res["rows"]:
        v = "-" if r["estimated_abundance"] is None else f"{100 * r['estimated_abundance']:.2f}% [{100 * r['ci_low']:.2f}, {100 * r['ci_high']:.2f}]"
        print(f"  {r['lineage']:16s} {r['status']:22s} {v}  (limit {100 * r['detection_limit']:.2f}%)")
    print(W.LANGUAGE_NOTE)
    return 0


def _check(a) -> int:
    from . import wastewater_check as C
    if a.develop:
        dev = C.develop()
        for m, v in dev.items():
            print(f"{m:22s} coverage {v['measures']['coverage']:.3f}  fp {v['measures']['false_positive_rate_F']:.3f}  "
                  f"sens {v['measures']['sensitivity_E']}  {'meets all' if v['passed_all'] else '; '.join(v['why_failed'])}")
        sel = C.select_method(dev)
        print("selected by the pre-stated rule:", sel)
        DEV_PATH.write_text(json.dumps({"seeds": "100-199 (base seed 100, 100 replicates)", "selected": sel, "methods": dev}, indent=1) + chr(10), encoding="utf-8")
        return 0
    res = C.run_checks(a.reps, a.seed, a.boot)
    ev = res["evaluation"]
    m = ev["measures"]
    print(f"gated replicates {m['gated_replicates']}; bias {m['pooled_bias']}; coverage {m['coverage']}; "
          f"false-positive rate {m['false_positive_rate_F']}; 1% sensitivity {m['sensitivity_E']}; unassigned bias {m['unassigned_bias_novel_basal']}")
    print("PASS" if ev["passed"] else "FAIL: " + "; ".join(ev["why_failed"]))
    if a.write:
        dev = json.loads(DEV_PATH.read_text(encoding="utf-8")) if DEV_PATH.exists() else None
        entry = C.build_entry(res, a.reps, a.seed, a.boot, development=dev)
        C.write_record(entry, a.record)
        print(f"recorded {C.KEY} as {entry['status']} in {a.record or modelcheck.RECORD_PATH}")
    print("Validated on simulation is not validated on real wastewater data.")
    return 0 if ev["passed"] else 1


def register(sp):
    s = sp.add_parser("wastewater-deconvolve", help="estimate lineage abundances in a mixed sample from allele counts and a signature (aggregate output)")
    s.set_defaults(f=_deconvolve)
    s.add_argument("--counts", required=True, help="per-site allele counts: VCF (AD), mpileup, or TSV (position, ref, alt, ref_count/depth, alt_count)")
    s.add_argument("--format", choices=["auto", "vcf", "mpileup", "tsv"], default="auto")
    s.add_argument("--signature", help="signature TSV: position, ref, alt, then one 0/1 column per lineage")
    s.add_argument("--alignment", help="lineage-labelled aligned FASTA to build the signature from (with --labels)")
    s.add_argument("--labels", help="TSV with columns sample_id and lineage for the alignment")
    s.add_argument("--ref-id", dest="ref_id", default=None, help="aligned sequence whose coordinates and alleles define the signature positions")
    s.add_argument("--outdir", required=True)
    s.add_argument("--sample-id", dest="sample_id", default="sample")
    s.add_argument("--min-depth", dest="min_depth", type=int, default=W.MIN_DEPTH)
    s.add_argument("--min-sites", dest="min_sites", type=int, default=W.MIN_SITES)
    s.add_argument("--min-reads", dest="min_reads", type=int, default=W.MIN_READS, help="mean depth x usable sites floor")
    s.add_argument("--boot", type=int, default=W.N_BOOT, help="parametric bootstrap draws over reads")
    s.add_argument("--seed", type=int, default=1)
    s.add_argument("--error-rate", dest="error_rate", type=float, default=W.ERROR_RATE, help="assumed sequencing error rate (detection limit only)")
    s.add_argument("--population-served", dest="population_served", type=int, default=None, help="catchment population, for the release check only")
    s.add_argument("--min-population", dest="min_population", type=int, default=MIN_POPULATION_DEFAULT)
    s.add_argument("--per-site", dest="per_site", action="store_true", help="also write wastewater_sites.tsv (small alt counts masked)")
    s.add_argument("-k", "--k", type=int, default=None, help="small-count floor (default: the project setting)")
    c = sp.add_parser("wastewater-check", help="simulate-and-recover validation of the wastewater deconvolution; --write records the result")
    c.set_defaults(f=_check)
    c.add_argument("--reps", type=int, default=60)
    c.add_argument("--boot", type=int, default=100)
    c.add_argument("--seed", type=int, default=HOLDOUT_DEFAULT)
    c.add_argument("--write", action="store_true")
    c.add_argument("--develop", action="store_true", help="compare interval methods on the development seeds 100-199 only (writes nothing)")
    c.add_argument("--record", default=None)
    return sp
