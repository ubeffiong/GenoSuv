"""Benchmark: run the toolkit on simulated data and score each analysis against planted truth."""
from __future__ import annotations

import json
import time
from itertools import combinations
from pathlib import Path

from . import evolution, metadata, report, stats
from .cli import main
from .seqio import read_fasta, write_fasta


def _rd(p):
    return metadata.read_tsv(p)


def _pair_scores(truth: dict, pred: dict, ids: list):
    tp = fp = fn = 0
    for a, b in combinations(ids, 2):
        same_t = truth[a] == truth[b]
        same_p = pred.get(a) == pred.get(b) and pred.get(a) not in (None, "singleton")
        tp += same_t and same_p
        fp += (not same_t) and same_p
        fn += same_t and not same_p
    prec = tp / (tp + fp) if tp + fp else 1.0
    rec = tp / (tp + fn) if tp + fn else 1.0
    return prec, rec


def run(sim: Path, out: Path) -> list:
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    truth = {r["sample_id"]: r for r in _rd(sim / "truth.tsv")}
    tmeta = json.loads((sim / "truth_meta.json").read_text(encoding="utf-8", errors="replace"))
    res: list = []

    def check(name, value, thr, ok, note=""):
        res.append({"analysis": name, "value": value if isinstance(value, str) else round(value, 4),
                    "criterion": thr, "pass": bool(ok), "note": note})

    # --- preparation
    main(["prepare", "--run-dir", str(sim), "--samplesheet", str(sim / "SampleSheet.csv"),
          "--metadata", str(sim / "metadata.xlsx"), "--outdir", str(out / "prepare")])
    issues = (out / "prepare" / "samplesheet_issues.txt").read_text(encoding="utf-8", errors="replace")
    check("samplesheet_cycle_mismatch_found", int("CYCLE_MISMATCH" in issues), "== 1", "CYCLE_MISMATCH" in issues)
    cw = _rd(out / "prepare" / "crosswalk.tsv")
    unmatched = [r["sample_id"] for r in cw if r["match"] == "none"]
    check("crosswalk_flags_only_control", ",".join(unmatched), "== NTC1", unmatched == ["NTC1"])

    # --- genomes / lineage / clusters
    cons = str(sim / "consensus.fasta")
    main(["consensus-qc", cons, "--out", str(out / "cqc.tsv")])
    main(["lineage", cons, "--refs", str(sim / "refs.fasta"), "--out", str(out / "lin.tsv")])
    lin = {r["genome"].split("|")[0]: r["lineage"] for r in _rd(out / "lin.tsv") if r["segment"] == "S"}
    pos = [s for s, r in truth.items() if r["lineage"]]
    acc = sum(lin.get(s) == truth[s]["lineage"] for s in pos) / len(pos)
    check("lineage_assignment_accuracy", acc, ">= 0.98", acc >= 0.98)

    g = read_fasta(cons)
    S = {k: v for k, v in g.items() if k.endswith("|S")}
    L = {k: v for k, v in g.items() if k.endswith("|L")}
    write_fasta(S, out / "S.aln.fasta")
    write_fasta(L, out / "L.aln.fasta")
    main(["cluster", str(out / "S.aln.fasta"), "--snps", "8", "--metadata", str(out / "prepare" / "metadata.clean.tsv"),
          "--outdir", str(out / "cluster")])
    pred = {r["genome"].split("|")[0]: r["cluster"] for r in _rd(out / "cluster" / "clusters.tsv")}
    tclu = {s: truth[s]["cluster"] for s in pos}
    prec, rec = _pair_scores(tclu, pred, pos)
    check("cluster_pair_precision", prec, ">= 0.95", prec >= 0.95)
    check("cluster_pair_recall", rec, ">= 0.90", rec >= 0.90, "recombinant/divergent samples can split off")

    # --- assays
    main(["assays", cons, "--assays", str(sim / "assays.tsv"), "--outdir", str(out / "assays")])
    summ = {r["genome"].split("|")[0]: r["risk"] for r in _rd(out / "assays" / "assay_summary.tsv")}
    tp = sum(1 for s in summ if truth[s]["mismatch_3prime"] == "1" and summ[s] == "HIGH")
    fn = sum(1 for s in summ if truth[s]["mismatch_3prime"] == "1" and summ[s] != "HIGH")
    fp = sum(1 for s in summ if truth[s]["mismatch_3prime"] == "0" and summ[s] == "HIGH")
    check("assay_3prime_mismatch_recall", tp / (tp + fn) if tp + fn else 1.0, "== 1.0", fn == 0)
    check("assay_false_high_calls", fp, "== 0", fp == 0)

    # --- GPC
    main(["gpc", cons, "--ref-protein", str(sim / "ref_gpc.faa"), "--epitopes", str(sim / "epitopes.tsv"),
          "--outdir", str(out / "gpc")])
    muts = _rd(out / "gpc" / "gpc_mutations.tsv")

    # --- join table
    main(["summarize", "--metadata", str(out / "prepare" / "metadata.clean.tsv"), "--crosswalk", str(out / "prepare" / "crosswalk.tsv"),
          "--consensus-qc", str(out / "cqc.tsv"), "--lineage", str(out / "lin.tsv"),
          "--assay-summary", str(out / "assays" / "assay_summary.tsv"), "--clusters", str(out / "cluster" / "clusters.tsv"),
          "--mapstats", str(sim / "mapstats.tsv"), "--run-id", "SIM", "--out", str(out / "table.tsv")])
    table = _rd(out / "table.tsv")

    # --- Ct vs mismatch
    main(["ct-mismatch", str(out / "table.tsv"), str(out / "assays" / "assay_summary.tsv"), "--out", str(out / "ct_mismatch.tsv")])
    ctm = [r for r in _rd(out / "ct_mismatch.tsv") if r["assay"] == "SYN_GPC"][0]
    check("ct_higher_with_mismatch", float(ctm["median_ct_with_mismatch"]) - float(ctm["median_ct_without"]),
          "> 3 Ct", float(ctm["median_ct_with_mismatch"]) - float(ctm["median_ct_without"]) > 3)

    # --- negatives audit
    main(["negatives-audit", str(out / "table.tsv"), "--mapstats", str(sim / "mapstats.tsv"), "--ntc", "NTC1",
          "--out", str(out / "neg_audit.tsv")])
    aud = {r["sample_id"]: r["call"] for r in _rd(out / "neg_audit.tsv")}
    missed = [s for s in aud if truth[s]["true_lasv"] == "1"]
    found = sum(aud[s] == "LIKELY_MISSED_LASV" for s in missed)
    spurious = sum(aud[s] != "NO_LASV_EVIDENCE" for s in aud if truth[s]["true_lasv"] == "0")
    check("missed_lasv_recall", found / len(missed) if missed else 1.0, "== 1.0", found == len(missed))
    check("negatives_false_alarms", spurious, "== 0", spurious == 0)

    # --- pathogen calls with NTC
    reports = [str(p) for p in sorted((sim / "kraken").glob("*.kraken.report"))]
    main(["pathogen", *reports, "--targets", str(sim / "pathogen_targets.txt"), "--ntc", "NTC1", "--out", str(out / "pathogen.tsv")])
    det = {r["sample"] for r in _rd(out / "pathogen.tsv") if r["taxon"] == "Yellow fever virus" and r["detected"] == "1"}
    true_y = {s for s, r in truth.items() if r["yfv"] == "1"}
    check("pathogen_detection_exact", f"{len(det & true_y)}/{len(true_y)} tp, {len(det - true_y)} fp", "tp==all, fp==0",
          det == true_y)
    main(["codetect", str(out / "pathogen.tsv"), str(out / "table.tsv"), "--out", str(out / "codetect.tsv")])
    check("codetection_table_written", len(_rd(out / "codetect.tsv")), ">= 1", len(_rd(out / "codetect.tsv")) >= 1)

    # --- variant-outcome
    main(["variant-outcome", str(out / "gpc" / "gpc_mutations.tsv"), str(out / "table.tsv"), "--out", str(out / "variant_outcome.tsv")])
    vo = _rd(out / "variant_outcome.tsv")
    top = vo[0] if vo else {}
    planted = tmeta["variant"]
    check("planted_variant_top_hit", top.get("variant", ""), f"== {planted}", top.get("variant") == planted)
    check("planted_variant_significant", float(top.get("fisher_q_bh", 1)), "< 0.05", float(top.get("fisher_q_bh", 1)) < 0.05)
    check("planted_variant_adj_or_gt1", float(top.get("adj_odds_ratio") or 0), "> 1", float(top.get("adj_odds_ratio") or 0) > 1)

    # --- diversity
    main(["diversity", str(out / "S.aln.fasta"), "--table", str(out / "table.tsv"), "--group", "lineage", "--outdir", str(out / "div")])
    bw = _rd(out / "div" / "diversity_between_within.tsv")
    within = [float(r["mean_pdist"]) for r in bw if r["type"] == "within" and r["mean_pdist"]]
    between = [float(r["mean_pdist"]) for r in bw if r["type"] == "between" and r["mean_pdist"]]
    check("between_lineage_gt_within", min(between) / max(within) if within and between else 0, "> 2x", bool(within and between) and min(between) > 2 * max(within),
          "criterion: between-lineage distance exceeds within-lineage distance (simulated: 12-30% vs <= ~6%)")

    # --- reassortment / recombination
    main(["discordance", str(out / "S.aln.fasta"), str(out / "L.aln.fasta"), "--outdir", str(out / "evo")])
    flagged = {r["sample"] for r in _rd(out / "evo" / "reassortment_screen.tsv") if r["flag"] == "candidate_reassortant"}
    t_re = {s for s, r in truth.items() if r["reassortant"] == "1"}
    check("reassortant_recall", len(flagged & t_re) / len(t_re), ">= 0.99", t_re <= flagged)
    check("reassortant_false_positives", len(flagged - t_re), "<= 2", len(flagged - t_re) <= 2)
    main(["recomb", str(out / "S.aln.fasta"), "--out", str(out / "evo" / "recomb.tsv")])
    rflag = {r["sample"].split("|")[0] for r in _rd(out / "evo" / "recomb.tsv") if r["flag"] == "candidate_recombinant"}
    t_rc = {s for s, r in truth.items() if r["recombinant"] == "1"}
    check("recombinant_recall", len(rflag & t_rc) / len(t_rc), "== 1.0", t_rc <= rflag)
    check("recombinant_false_positives", len(rflag - t_rc), "<= 2", len(rflag - t_rc) <= 2)

    # --- iSNV
    vcfs = [str(p) for p in sorted((sim / "vcf").glob("*.vcf"))]
    main(["isnv", *vcfs, "--table", str(out / "table.tsv"), "--outdir", str(out / "isnv")])
    calls = _rd(out / "isnv" / "isnv_calls.tsv")
    tr = _rd(sim / "truth_isnv.tsv")
    real = {(t["sample"], t["pos"]) for t in tr if t["type"] == "real"}
    passed = {(c["sample"], c["pos"]) for c in calls if c["status"] == "PASS"}
    check("isnv_real_recovered", len(real & passed) / len(real), "== 1.0", real <= passed)
    check("isnv_artefacts_filtered", len(passed - real), "== 0", passed <= real)

    # --- conservation
    main(["conservation", str(out / "S.aln.fasta"), "--top", "30", "--outdir", str(out / "cons")])
    cands = _rd(out / "cons" / "candidate_targets.tsv")
    cols = _rd(out / "cons" / "column_conservation.tsv")
    p0, p1 = tmeta["protected_region_0based"]
    region_cons = min(float(c["major_freq"]) for c in cols[p0:p1])
    in_region = [c for c in cands if p0 <= int(c["start"]) - 1 and int(c["end"]) <= p1]
    check("planted_conserved_region_invariant", region_cons, ">= 0.999", region_cons >= 0.999)
    check("planted_conserved_region_proposed", len(in_region), ">= 1 candidate window", len(in_region) >= 1,
          "other invariant windows may also appear by chance in a small sample")
    f_site = tmeta["assay_regions_0based"][0][1] - 1       # 3'-terminal base of the forward-primer site (mismatch planted)
    col = cols[f_site]
    check("mismatch_site_not_invariant", float(col["major_freq"]), "< 1.0", float(col["major_freq"]) < 1.0)

    # --- forecasting / auspice / structure / codon alignment
    main(["forecast", str(out / "table.tsv"), "--outdir", str(out / "forecast")])
    fb = _rd(out / "forecast" / "forecast_backtest.tsv")
    check("forecast_runs_with_baseline", len(fb), ">= 1 row", len(fb) >= 1, "exploratory; no accuracy claim")
    main(["auspice", str(out / "S.aln.fasta"), str(out / "table.tsv"), "--out", str(out / "auspice.json")])
    doc = json.loads((out / "auspice.json").read_text(encoding="utf-8", errors="replace"))
    nleaf = json.dumps(doc["tree"]).count('"node_attrs"')
    check("auspice_json_valid", doc["version"], "v2 with tree", doc["version"] == "v2" and nleaf > len(S))
    main(["structure", str(out / "gpc" / "gpc_site_frequencies.tsv"), "--epitopes", str(sim / "epitopes.tsv"), "--outdir", str(out / "structure")])
    check("structure_scripts_written", int((out / "structure" / "gpc_variation.cxc").exists()), "== 1",
          (out / "structure" / "gpc_variation.cxc").exists())
    prots = read_fasta(out / "gpc" / "gpc_proteins.faa")
    cds = read_fasta(out / "gpc" / "gpc_cds.fasta")
    from .gpc import backtranslate
    ca = backtranslate(prots, cds)
    check("codon_alignment_roundtrip", len(ca), f"== {len(prots)}", len(ca) == len(prots))

    # --- tree distance sanity: NJ trees of S and L differ because of planted reassortants
    td = evolution.tree_discordance(S, L)
    check("tree_discordance_detectable", td["normalised_rf"] or 0, "> 0", (td["normalised_rf"] or 0) > 0)

    check("runtime_seconds", time.time() - t0, "< 600", time.time() - t0 < 600)
    metadata.write_tsv(res, out / "benchmark.tsv")
    rows = "".join(f"<tr><td>{r['analysis']}</td><td>{r['value']}</td><td>{r['criterion']}</td>"
                   f"<td>{'PASS' if r['pass'] else 'FAIL'}</td><td>{r['note']}</td></tr>" for r in res)
    (out / "benchmark.html").write_text(report.page("GenoSuv benchmark on simulated truth", [(
        "Results", f"<table><tr><th>analysis</th><th>value</th><th>criterion</th><th>result</th><th>note</th></tr>{rows}</table>"
        f"<p class='small'>Simulated data only: passing shows the code recovers planted signals, not that real data behave the same.</p>")],
        {"seed": tmeta["seed"]}), encoding="utf-8")
    return res
