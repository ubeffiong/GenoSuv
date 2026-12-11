"""genosuv command line interface."""
from __future__ import annotations

import argparse
import csv
import json
import os
import re
import sys
from collections import defaultdict
from pathlib import Path

from . import (__version__, assays, crosswalk, epi, export, genomes, gpc, mapstats, metadata, pathogen, pathogens, report,
               samplesheet, stats)
from .seqio import read_fasta, write_fasta

DATA = Path(__file__).parent / "data"


def _w(rows, path, delim="\t"):
    metadata.write_tsv(rows, path) if delim == "\t" else export.write_csv(rows, path, delim)


def _out(args) -> Path:
    p = Path(args.outdir)
    p.mkdir(parents=True, exist_ok=True)
    return p


def _find(run_dir: Path, name: str):
    p = run_dir / name
    return p if p.exists() else None


# ------------------------------------------------------------------ prepare
def cmd_prepare(a):
    out = _out(a)
    run_dir = Path(a.run_dir) if a.run_dir else None
    ss_path = Path(a.samplesheet) if a.samplesheet else (_find(run_dir, "Lassa_SampleSheet.csv") if run_dir else None)
    md_path = Path(a.metadata)
    ri = None
    if run_dir and _find(run_dir, "RunInfo.xml"):
        ri = samplesheet.read_run_info(run_dir / "RunInfo.xml")
    ss = samplesheet.SampleSheet.read(ss_path)
    issues = samplesheet.validate(ss, ri)
    fixed_ss = None
    if ri:
        fixed_ss = samplesheet.repair(ss, ri)
        # a finding the repaired copy no longer has was repaired: say so, instead of leaving an ERROR the run no longer suffers from
        still = {i.code for i in samplesheet.validate(fixed_ss, ri)}
        issues = [samplesheet.Issue("REPAIRED", i.code, i.message + " - fixed in SampleSheet.fixed.csv (your original file is unchanged)")
                  if i.level == "ERROR" and i.code in samplesheet.REPAIRABLE and i.code not in still else i for i in issues]
    # Always UTF-8: on Windows the default was cp1252 while every reader opens UTF-8,
    # so an accented sample name made the issues file unreadable (or silently mojibake).
    (out / "samplesheet_issues.txt").write_text("\n".join(map(str, issues)) + "\n", encoding="utf-8")
    if fixed_ss is not None:
        (out / "SampleSheet.fixed.csv").write_text(fixed_ss.to_text(), encoding="utf-8")
    meta, warns = metadata.load(md_path)
    metadata.write_tsv(meta, out / "metadata.clean.tsv")
    mqc = metadata.qc(meta)
    metadata.write_tsv(mqc, out / "metadata_qc.tsv")
    ids = [d["Sample_ID"] for d in ss.data_rows()]
    run_year = (ri.get("run_id", "")[:2] if ri else "")
    run_year = ("20" + run_year) if run_year.isdigit() else ""
    cw = crosswalk.build(ids, meta, allow_fuzzy=getattr(a, "allow_fuzzy", False), year=run_year)
    metadata.write_tsv(cw["rows"], out / "crosswalk.tsv")
    comp = metadata.completeness(meta)
    lk = metadata.link_id_report(meta, cw["rows"])
    metadata.write_tsv(lk["rows"], out / "link_ids_check.tsv")

    sec = []
    errs = [i for i in issues if i.level == "ERROR"]
    sec.append(("SampleSheet checks",
                "".join(report.callout("err" if i.level == "ERROR" else "warn" if i.level == "WARN" else "ok", str(i))
                        for i in issues)))
    sec.append(("Sample-ID reconciliation",
                report.callout("warn" if cw["unmatched_sheet"] or cw["unmatched_meta"] else "ok",
                               f"{len(ids)} sheet IDs; {len(cw['unmatched_sheet'])} unmatched in metadata; "
                               f"{len(cw['unmatched_meta'])} metadata IDs not sequenced; "
                               f"{len(cw['ambiguous'])} ambiguous; {len(cw['multi_sample_per_lab'])} lab IDs with >1 library")
                + "<h3>Sheet IDs with no metadata</h3>" + report.table([{"sample_id": s} for s in cw["unmatched_sheet"]])
                + "<h3>Metadata IDs without a sequencing library</h3>"
                + report.table([{"lab_id": s} for s in cw["unmatched_meta"]])
                + "<h3>Unconfirmed candidate matches (NOT applied)</h3>"
                + report.callout("warn", "These sheet IDs match a metadata row only on the numeric core. "
                                         "They are left unmatched on purpose: confirm them in the laboratory "
                                         "record and re-run with --allow-fuzzy, or correct the sample sheet.")
                + report.table(cw["fuzzy_candidates"])
                + "<h3>Matches to review (canonical or fuzzy)</h3>"
                + report.table([r for r in cw["rows"] if r["match"] in ("fuzzy", "canonical")])
                + ("<h3>Several libraries of one case</h3>"
                   + report.callout("warn", "One case sequenced more than once: only the primary library is "
                                            "counted as a case in the surveillance tables.")
                   + report.table([{"lab_id": k, "sample_ids": ", ".join(v)} for k, v in cw["multi_sample_per_lab"].items()])
                   if cw["multi_sample_per_lab"] else "")))
    sec.append(("Link identifiers (EPID number and lab number)",
                report.callout("ok" if lk["n"] and lk["n_epid_ok"] == lk["n"] and lk["n_lab_ok"] == lk["n"] else "warn",
                               (f"{lk['n_epid_ok']} of {lk['n']} sequenced cases have a usable EPID number and {lk['n_lab_ok']} have a lab number. "
                                if lk["sheet_has_columns"] else
                                "The metadata sheet has no EPID number or lab number column. The laboratory should add them (see docs/davt/10_epid_lab_number_linking.md). ")
                               + metadata.LINK_IDS_WHY)
                + report.table([x for x in lk["rows"] if x["epid_status"] != "ok" or x["lab_number_status"] != "ok"][:200])))
    sec.append(("Metadata completeness",
                report.table([{"field": c, "filled": f, "total": n, "pct": round(100 * f / n, 1)} for c, f, n in comp])))
    sec.append(("Metadata consistency problems", report.callout("warn", "; ".join(warns) or "no duplicate IDs")
                + report.table(mqc)))
    (out / "prepare_report.html").write_text(report.page("GenoSuv - run preparation", sec,
                                                         {"run": ri["run_id"] if ri else "n/a"}), encoding="utf-8")
    n_rep = sum(1 for i in issues if i.level == "REPAIRED")
    print(f"samplesheet: {len(errs)} errors{f' ({n_rep} repaired automatically)' if n_rep else ''}, {len(issues)} findings; metadata {len(meta)} rows; "
          f"crosswalk unmatched sheet={len(cw['unmatched_sheet'])} meta={len(cw['unmatched_meta'])}")
    if not lk["n"] or lk["n_epid_ok"] < lk["n"] or lk["n_lab_ok"] < lk["n"]:
        print((f"ALERT (analysis continues): {lk['n_epid_ok']}/{lk['n']} sequenced cases have a usable EPID number, {lk['n_lab_ok']}/{lk['n']} a lab number. "
               if lk["sheet_has_columns"] else "ALERT (analysis continues): the metadata sheet has no EPID number / lab number column. ") + metadata.LINK_IDS_WHY)
    else:
        print(f"link ids: all {lk['n']} sequenced cases have an EPID number and a lab number")
    print(f"wrote {out}")
    return 1 if errs and a.strict else 0


# ------------------------------------------------------------------ genome-level commands
def _load_all_fasta(paths) -> dict:
    g = {}
    for p in paths:
        g.update(read_fasta(p))
    return g


def cmd_consensus_qc(a):
    g = _load_all_fasta(a.fasta)
    for nm in ("pass_frac", "partial_frac"):
        v = getattr(a, nm, None)
        if v is not None and not 0.0 < v <= 1.0:
            raise SystemExit(f"--{nm.replace('_', '-')} must be above 0 and at most 1 (got {v:g})")
    try:
        rows = genomes.consensus_qc(g, pass_frac=getattr(a, "pass_frac", None), partial_frac=getattr(a, "partial_frac", None))
    except ValueError as e:
        raise SystemExit(str(e))
    _w(rows, Path(a.out))
    if getattr(a, "passed", None):
        keep = {r["genome"] for r in rows if r["status"] in ("PASS", "PARTIAL")}
        write_fasta({k: v for k, v in g.items() if k in keep}, a.passed)
    if getattr(a, "region_out", None):
        # the called window of each REGION_ONLY sample (with a little margin), for the organism's region-level Nextclade dataset
        part = {}
        for r in rows:
            if r["status"] == "REGION_ONLY":
                lo, hi = max(0, int(r["region_start"]) - 1 - 25), int(r["region_end"]) + 25
                part[r["genome"]] = g[r["genome"]][lo:hi]
        write_fasta(part, a.region_out)
    if getattr(a, "segments_out", None):
        _w(genomes.segment_presence(rows), Path(a.segments_out))
    print(f"{len(rows)} genomes; " + ", ".join(f"{s}={sum(1 for r in rows if r['status'] == s)}"
                                              for s in ("PASS", "PARTIAL", "REGION_ONLY", "FAIL") if s != "REGION_ONLY" or any(r["status"] == s for r in rows)))


def cmd_lineage(a):
    g = _load_all_fasta(a.fasta)
    comp = {r["genome"]: (r.get("region_completeness") or r["completeness"]) if r.get("status") == "REGION_ONLY" else r["completeness"]
            for r in _read(getattr(a, "consensus_qc", None))}                       # a region-only sample is judged on its region
    rows = genomes.lineage_screen(g, read_fasta(a.refs), k=a.k, completeness=comp or None,
                                  min_completeness=a.min_completeness)
    _w(rows, Path(a.out))
    curated = rows and rows[0]["label_source"].startswith("curated")
    skipped = sum(1 for r in rows if str(r["flag"]).startswith("not_called"))
    print(f"nearest-reference screen of {len(rows)} genomes "
          f"({'curated lineage labels' if curated else 'panel GROUP labels: not lineage calls'}"
          + (f"; {skipped} not called below completeness {a.min_completeness:g}" if skipped else "") + ")")


def cmd_split_segments(a):
    """Write per-segment FASTA files (used by the pipeline instead of inline Python)."""
    g = _load_all_fasta(a.fasta)
    out = _out(a)
    n = {}
    for seg in pathogens.active().segment_ids:
        d = {k: v for k, v in g.items() if genomes.detect_segment(k, v) == seg}
        n[seg] = len(d)
        if d:
            write_fasta(d, out / f"{seg}.fasta")
    print("segments: " + ", ".join(f"{k}={v}" for k, v in n.items()))


def cmd_tree_input(a):
    """Build per-segment tree input, refusing reference-only trees.

    A tree built from reference sequences only contains none of the run's samples; publishing
    it as 'the phylogeny of this run' is the single most dangerous false result this pipeline
    can produce, so it is refused rather than produced."""
    g = _load_all_fasta(a.genomes)
    refs = read_fasta(a.refs) if a.refs and Path(a.refs).name != "NO_FILE" else {}
    ctx = read_fasta(a.context) if getattr(a, "context", None) and Path(a.context).name != "NO_FILE" and Path(a.context).stat().st_size else {}
    out = _out(a)
    status = []
    for seg in pathogens.active().segment_ids:
        samples = {k: v for k, v in g.items()
                   if genomes.detect_segment(k, v) == seg and not genomes.is_reference_id(k)}
        if len(samples) < a.min_samples:
            status.append({"segment": seg, "built": 0, "samples": len(samples), "references": 0,
                           "reason": f"only {len(samples)} sample genome(s) passed QC; "
                                     f"{a.min_samples} required - no tree is built for this segment"})
            continue
        d = dict(samples)
        n_ref = 0
        if a.include_refs:
            ctx = {k: v for k, v in refs.items() if str(k).upper().endswith("|" + seg)}
            if a.max_refs and len(ctx) > a.max_refs:
                ctx = dict(sorted(ctx.items())[:a.max_refs])
            d.update(ctx)
            n_ref = len(ctx)
        n_ctx = 0
        if ctx:
            c_seg = {k: v for k, v in ctx.items() if str(k).upper().endswith("|" + seg)}
            d.update(c_seg)
            n_ctx = len(c_seg)
        write_fasta(d, out / f"{seg}.fasta")
        why = "context references included (tips marked by a 3-field id)" if n_ref else "samples only"
        if n_ctx:
            why = (why if n_ref else "samples") + f" + {n_ctx} public context genome(s) (never counted as samples)"
        status.append({"segment": seg, "built": 1, "samples": len(samples), "references": n_ref + n_ctx, "reason": why})
    _w(status, out / "tree_input_status.tsv")
    for r in status:
        print(f"{r['segment']}: samples={r['samples']} refs={r['references']} built={r['built']} - {r['reason']}")
    return 0 if any(r["built"] for r in status) else (1 if a.require_tree else 0)


def cmd_assays(a):
    g = _load_all_fasta(a.fasta)
    table = assays.load_assays(a.assays)
    rows = assays.evaluate(g, table)
    summ = assays.assay_summary(rows)
    out = Path(a.outdir)
    out.mkdir(parents=True, exist_ok=True)
    _w(rows, out / "assay_oligo_mismatches.tsv")
    _w(summ, out / "assay_summary.tsv")
    print(f"{len(rows)} oligo placements, {len(summ)} genome x assay summaries")


def cmd_cluster(a):
    aln = read_fasta(a.alignment)
    pairs = genomes.distance_matrix(aln, min_overlap_fraction=a.min_overlap)
    ids = list(aln)
    refs = {i for i in ids if genomes.is_reference_id(i)} if not a.include_refs else set()
    label = genomes.cluster(ids, pairs, a.snps, exclude=refs)
    if refs:
        print(f"{len(refs)} reference tips excluded from clustering (use --include-refs to keep them)")
    ids = [i for i in ids if i not in refs]
    out = Path(a.outdir)
    out.mkdir(parents=True, exist_ok=True)
    _w(pairs, out / "pairwise_snps.tsv")
    _w([{"genome": i, "cluster": label[i]} for i in ids], out / "clusters.tsv")
    if a.metadata:
        meta = {r["key"]: r for r in metadata.read_tsv(a.metadata)}
        by_id = {i: meta.get(i.split("|")[0], {}) for i in ids}
        _w(genomes.epi_linked_pairs(pairs, by_id, a.snps, a.days), out / "epi_linked_pairs.tsv")
    print(f"{len(set(v for v in label.values() if v != 'singleton'))} clusters at <= {a.snps} SNPs")


def cmd_gpc(a):
    prof = pathogens.active()
    if a.ref_protein:
        raw = Path(a.ref_protein).read_text(encoding="utf-8", errors="replace").strip()
        ref = "".join(l.strip() for l in raw.splitlines() if not l.startswith(">")).upper()
    elif prof.antigen:
        ref = prof.antigen["protein"].upper()              # the RefSeq protein stored in the profile
    else:
        raise SystemExit(f"no reference protein: give --ref-protein, or use a pathogen profile that has a gene of interest ({prof.name} has none)")
    seg = (prof.antigen or {}).get("segment") or ("S" if "S" in prof.segment_ids else prof.primary)
    prots, cds = {}, {}
    for gid, seq in _load_all_fasta(a.fasta).items():
        if genomes.detect_segment(gid, seq) != seg:
            continue
        r = gpc.extract_gpc(seq, ref)
        if r:
            prots[gid.split("|")[0]] = r["protein"]
            cds[gid.split("|")[0]] = r["cds"]
    eps = gpc.load_epitopes(a.epitopes) if a.epitopes else None
    m, s, sites = gpc.analyse(prots, ref, eps)
    out = Path(a.outdir)
    out.mkdir(parents=True, exist_ok=True)
    _w(m, out / "gpc_mutations.tsv")
    _w(s, out / "gpc_summary.tsv")
    _w(sites, out / "gpc_site_frequencies.tsv")
    write_fasta(prots, out / "gpc_proteins.faa")
    write_fasta(cds, out / "gpc_cds.fasta")
    print(f"GPC extracted for {len(prots)} samples")


def cmd_pathogen(a):
    reps = {Path(p).name.split(".")[0]: pathogen.parse_kraken_report(p) for p in a.reports}
    targets = pathogen.load_targets(a.targets)
    rule = {"min_reads": a.min_reads, "min_rpm": a.min_rpm, "ntc_fold": a.ntc_fold}
    rows = pathogen.call(reps, targets, a.ntc or [], rule)
    pathogen.write_rows(rows, a.out)
    print(f"{sum(r['detected'] for r in rows)} detections / {len(rows)} candidate calls")


def cmd_sample_stats(a):
    row = {"sample": a.sample}
    if a.flagstat:
        row.update(mapstats.parse_flagstat(a.flagstat))
    if a.mosdepth_summary:
        for seg, d in mapstats.parse_mosdepth_summary(a.mosdepth_summary).items():
            row[f"mean_depth_{seg}"] = d["mean_depth"]
    if a.thresholds:
        for seg, d in mapstats.parse_thresholds(a.thresholds).items():
            for k, v in d.items():
                if k.endswith("X"):
                    row[f"breadth_{k}_{seg}"] = round(v, 4)
    if a.fastp_reads:
        row["reads_after_qc"] = a.fastp_reads
    _w([row], Path(a.out))


# ------------------------------------------------------------------ joining + reports
_read = metadata.read_rows


RISK_ORDER = ("HIGH", "SITE_NOT_LOCATED", "UNCERTAIN", "UNCALLABLE", "LOW-MODERATE", "NONE")


def _worst_risk(rk: list) -> str:
    """Worst assay risk wins; an uncertain assay must never be hidden behind a clean one."""
    for level in RISK_ORDER:
        if level in rk:
            return level
    return rk[0] if rk else ""


def cmd_summarize(a):
    meta = {r["lab_id"]: r for r in _read(a.metadata)}
    cw_rows = _read(a.crosswalk)
    cw = {r["sample_id"]: r["lab_id"] for r in cw_rows}
    cw_meta = {r["sample_id"]: r for r in cw_rows}
    cq = defaultdict(dict)
    for r in _read(a.consensus_qc):
        sid, seg = r["genome"].split("|")[0], r["segment"]
        cq[sid][seg] = r
    lin = {}
    for r in _read(a.lineage):
        if r["segment"] == pathogens.active().primary or r["genome"].split("|")[0] not in lin:
            lin[r["genome"].split("|")[0]] = r
    risk = defaultdict(list)
    for r in _read(a.assay_summary):
        risk[r["genome"].split("|")[0]].append(r["risk"])
    clus = {r["genome"].split("|")[0]: r["cluster"] for r in _read(a.clusters)}
    ms = {r["sample"]: r for r in _read(a.mapstats)}
    nc = {r["seqName"].split("|")[0]: r for r in _read(a.nextclade)} if a.nextclade else {}
    rows = []
    for sid, lab in cw.items():
        m = dict(meta.get(lab, {})) if lab else {}
        cwr = cw_meta.get(sid, {})
        row = {"sample_id": sid, "lab_id": lab or "", "sequencing_run": a.run_id,
               "id_match": cwr.get("match", ""),
               "id_match_review_required": cwr.get("review_required", ""),
               "is_primary_library": cwr.get("is_primary_library", ""), **{k: v for k, v in m.items()
                                                                                        if k not in ("sn", "key")}}
        seg_ids = pathogens.active().segment_ids
        for seg in seg_ids:
            c = cq.get(sid, {}).get(seg)
            row[f"completeness_{seg}"] = c["completeness"] if c else ""
        pc = cq.get(sid, {}).get(pathogens.active().primary)
        row["completeness_primary"] = pc["completeness"] if pc else ""
        sts = [cq.get(sid, {}).get(s, {}).get("status") for s in seg_ids]
        row["genome_status"] = ("PASS" if "PASS" in sts else "PARTIAL" if "PARTIAL" in sts else "REGION_ONLY" if "REGION_ONLY" in sts
                                else "FAIL" if "FAIL" in sts else "NO_GENOME")
        reg = next((cq[sid][s] for s in seg_ids if sid in cq and s in cq[sid] and cq[sid][s].get("status") == "REGION_ONLY"), None)
        row["target_region"] = reg.get("target_region", "") if reg else ""
        row["region_completeness"] = reg.get("region_completeness", "") if reg else ""
        have = [s for s in seg_ids if s in cq.get(sid, {})]
        row["segments_present"] = ",".join(have)
        row["segments_missing"] = ",".join(s for s in seg_ids if s not in have)
        l = lin.get(sid, {})
        # ref_group = nearest-reference panel label (may be a clustering artefact).
        # lineage = a curated lineage designation only; Nextclade/CLASV override the screen.
        row["ref_group"] = l.get("ref_group", l.get("lineage", ""))
        row["lineage_screen_flag"] = l.get("flag", "")
        row["lineage_label_source"] = l.get("label_source", "")
        screened = l.get("lineage", "") if l.get("label_source", "").startswith("curated") else ""
        row["cluster"] = clus.get(sid, "")
        rk = risk.get(sid, [])
        row["assay_risk"] = _worst_risk(rk)
        ncr = nc.get(sid, {})
        row["nextclade_clade"] = ncr.get("clade", "")
        row["nextclade_qc"] = ncr.get("qc.overallStatus", ncr.get("qc_overallStatus", ""))
        for col, val in ncr.items():                  # one column per Nextclade QC rule: nextclade_qc_missingdata, nextclade_qc_mixedsites, ...
            m = re.fullmatch(r"qc\.(\w+)\.status", col)
            if m and m.group(1) != "overall":
                row["nextclade_qc_" + m.group(1).lower()] = val
        if row["nextclade_clade"]:
            row["lineage"] = row["nextclade_clade"]
            row["lineage_source"] = "nextclade"
        elif screened:
            row["lineage"] = screened
            row["lineage_source"] = "kmer_screen_curated_panel"
        else:
            row["lineage"] = ""
            row["lineage_source"] = "not_assigned"
        for k, v in ms.get(sid, {}).items():
            if k != "sample" and "|" not in k:  # per-reference columns stay in the mapstats file (panels can be hundreds of refs)
                row[k] = v
        rows.append(row)
    for lab, m in meta.items():
        if lab not in {r["lab_id"] for r in rows}:
            rows.append({"sample_id": "", "lab_id": lab, "sequencing_run": a.run_id, "genome_status": "NOT_SEQUENCED",
                         **{k: v for k, v in m.items() if k not in ("sn", "key")}})
    _w(rows, Path(a.out))
    print(f"sample table: {len(rows)} rows")


def cmd_surveillance(a):
    rows = _read(a.table)
    out = Path(a.outdir)
    out.mkdir(parents=True, exist_ok=True)
    # One case can have several sequencing libraries; counting them all would inflate the
    # case counts, so secondary libraries are excluded from the surveillance tables.
    seq = [r for r in rows if r.get("sample_id") and str(r.get("is_primary_library", "1")) in ("1", "")]
    dup = sum(1 for r in rows if r.get("sample_id") and str(r.get("is_primary_library", "1")) == "0")
    if dup:
        print(f"{dup} repeat librar(ies) of already-counted cases excluded from the surveillance tables")
    for key in ("state", "lga", "sex", "lineage", "ref_group", "genome_status"):
        _w(epi.counts(seq, key), out / f"counts_{key}.tsv")
    for r in seq:
        r["age_band"] = epi.age_band(r.get("age"))
    _w(epi.counts_by(seq, "age_band", "result"), out / "age_by_result.tsv")
    _w(epi.counts_by(seq, "lga", "result"), out / "lga_by_result.tsv")
    _w(epi.epi_curve(seq), out / "epi_curve_month.tsv")
    _w(epi.delays(seq), out / "delays.tsv")
    _w(epi.outcome_by_result(seq), out / "outcome_by_result.tsv")
    _w(epi.ct_vs_outcome(rows), out / "ct_vs_outcome.tsv")
    _w(epi.sequencing_selection(rows), out / "sequencing_selection.tsv")
    _w(epi.turnaround(rows), out / "turnaround.tsv")
    _w(epi.ct_vs_genome(seq), out / "ct_vs_genome_completeness.tsv")
    for key in ("state", "age_band", "sex", "lineage", "ref_group"):
        _w(epi.categorical_vs_outcome(seq, key), out / f"fatality_by_{key}.tsv")
    print(f"surveillance tables for {len(seq)} sequenced samples -> {out}")


def _num(v):
    try:
        return float(v)
    except (TypeError, ValueError):
        return None


def cmd_report(a):
    rows = _read(a.table)
    seq = [r for r in rows if r.get("sample_id")]
    pos = [r for r in seq if r.get("result") == "POSITIVE"]
    neg = [r for r in seq if r.get("result") == "NEGATIVE"]
    sec = []
    n_pass = sum(1 for r in seq if r.get("genome_status") == "PASS")
    sec.append(("Summary", report.table([{"sequenced": len(seq), "PCR positive": len(pos), "PCR negative": len(neg),
                                          "genome PASS": n_pass, "genome PARTIAL": sum(1 for r in seq if r.get("genome_status") == "PARTIAL"),
                                          "genome FAIL/none": sum(1 for r in seq if r.get("genome_status") in ("FAIL", "NO_GENOME")),
                                          "not sequenced": sum(1 for r in rows if r.get("genome_status") == "NOT_SEQUENCED")}])))
    sec.append(("Samples by state and result", report.bar_svg(
        [(f"{s}", n) for s, n in sorted(__import__("collections").Counter(r.get("state") or "Unknown" for r in seq).items(),
                                         key=lambda t: -t[1])], title="Sequenced samples by state")))
    has_lineage = any(r.get("lineage") for r in pos)
    key = "lineage" if has_lineage else "ref_group"
    lin = __import__("collections").Counter(r.get(key) or "unassigned" for r in pos)
    title = ("Lineage (Nextclade / curated panel)" if has_lineage else
             "Nearest-reference GROUP (not a lineage assignment)")
    note = ("" if has_lineage else report.callout(
        "warn", "No curated lineage assignment is available for this run. The groups below are "
                "nearest-reference labels from the supplied panel (single-linkage groups), not LASV "
                "lineages I-VII. Do not report them as lineages; run Nextclade or CLASV against a "
                "curated dataset for a lineage call."))
    sec.append((title, note + report.bar_svg(sorted(lin.items(), key=lambda t: -t[1]),
                                             title=f"PCR-positive samples by {key}")))
    pts = [(_num(r.get("ct_gpc")), _num(r.get("completeness_primary", r.get("completeness_S"))),
            "#2a6fdb" if r.get("genome_status") == "PASS" else "#e07b00") for r in pos]
    sec.append(("Viral load vs sequencing success",
                report.scatter_svg(pts, "GPC Ct", "S-segment completeness", title="Ct vs completeness")
                + report.table(epi.ct_vs_genome(seq))))
    sec.append(("Outcome (descriptive only)",
                report.callout("warn", "Outcome is known for a non-random subset; fatality here is not a CFR.")
                + report.table(epi.outcome_by_result(rows)) + report.table(epi.ct_vs_outcome(rows))))
    sec.append(("Who was sequenced (selection into the genomic tables)",
                report.callout("warn", "Tables built from sequenced samples carry this selection on top of "
                                       "outcome ascertainment. Read the two rows below before quoting any "
                                       "sequenced-only figure as a case-series result.")
                + report.table(epi.sequencing_selection(rows))))
    tat = epi.turnaround(rows)
    if any(r["n"] for r in tat):
        sec.append(("Turnaround (onset to collection to sequencing)", report.table(tat)))
    sec.append(("Diagnostic risk (in-silico assay mismatch)",
                report.table(epi.counts([r for r in seq if r.get("assay_risk")], "assay_risk"))))
    sec.append(("Per-sample table", report.table(seq, ["sample_id", "lab_id", "result", "state", "lga", "ct_gpc",
                                                      "genome_status", *[f"completeness_{s_}" for s_ in pathogens.active().segment_ids],
                                                      "segments_missing", "lineage", "lineage_source", "ref_group",
                                                      "cluster", "assay_risk"], limit=500)))
    Path(a.out).write_text(report.page(a.title, sec, {"run": a.run_id}), encoding="utf-8")
    print(f"wrote {a.out}")


def cmd_export(a):
    rows = _read(a.table)
    out = Path(a.outdir)
    out.mkdir(parents=True, exist_ok=True)
    export.write_csv(export.surveillance_linelist(rows), out / "surveillance_linelist.csv")
    salt = export.resolve_salt(a.salt, getattr(a, 'salt_file', None))
    if salt:
        try:
            export.check_release_params(salt, 5)
        except ValueError as e:
            raise SystemExit(f"public release metadata NOT written: {e}")
        export.write_csv(export.public_release(rows, salt, a.geo), out / "public_release_metadata.csv")
        print("public release metadata written (dates->month, age->band, IDs hashed)")
    else:
        print("no --salt given: public release metadata NOT written")
    print(f"wrote {out}")


# ------------------------------------------------------------------ demo
def cmd_demo(a):
    from .demo import make_demo
    make_demo(Path(a.outdir), n=a.n, seed=a.seed, fastq=a.fastq)
    print(f"demo dataset written to {a.outdir}")


def _take_pathogen(argv: list) -> tuple:
    """Remove `--pathogen X` (anywhere on the line) and return (the rest, X or None).

    Every command accepts it after its own name, which is where the workflow puts it, so it is read here rather than
    declared on each of the sub-commands."""
    rest, chosen, i = [], None, 0
    while i < len(argv):
        t = argv[i]
        if t == "--pathogen" and i + 1 < len(argv):
            chosen = argv[i + 1]
            i += 2
            continue
        if t.startswith("--pathogen="):
            chosen = t.split("=", 1)[1]
            i += 1
            continue
        rest.append(t)
        i += 1
    return rest, chosen


def main(argv=None):
    argv, chosen_pathogen = _take_pathogen(list(sys.argv[1:] if argv is None else argv))
    try:
        pathogens.set_active(chosen_pathogen)
    except pathogens.ProfileError as e:
        print(f"genosuv: {e}", file=sys.stderr)
        return 2
    p = argparse.ArgumentParser(prog="genosuv", description="GenoSuv genomic-surveillance toolkit",
                                epilog="Every command also accepts --pathogen <id> (" + ", ".join(pathogens.ids()) + "; default lassa), "
                                       "or the GENOSUV_PATHOGEN environment variable: it sets the segments, expected lengths and lineage scheme.")
    p.add_argument("--version", action="version", version=__version__)
    sp = p.add_subparsers(dest="cmd", required=True)

    s = sp.add_parser("prepare", help="validate/repair SampleSheet, clean metadata, build ID crosswalk")
    s.add_argument("--run-dir"); s.add_argument("--samplesheet"); s.add_argument("--metadata", required=True)
    s.add_argument("--outdir", required=True); s.add_argument("--strict", action="store_true")
    s.add_argument("--allow-fuzzy", dest="allow_fuzzy", action="store_true",
                   help="apply numeric-core ID matches (off by default: they are guesses and are "
                        "reported for confirmation instead)")
    s.set_defaults(f=cmd_prepare, allow_fuzzy=False)

    s = sp.add_parser("consensus-qc", help="per-genome quality control of consensus FASTA files (length, ambiguity, segment completeness)"); s.add_argument("fasta", nargs="+"); s.add_argument("--out", required=True)
    s.add_argument("--passed", help="also write the PASS/PARTIAL genomes to this FASTA")
    s.add_argument("--segments-out", help="also write a per-sample segment-presence table")
    s.add_argument("--region-out", dest="region_out", help="also write the called window of each REGION_ONLY sample (target-region surveillance)")
    s.add_argument("--pass-frac", dest="pass_frac", type=float, help="completeness for PASS (default: the pathogen profile's value)")
    s.add_argument("--partial-frac", dest="partial_frac", type=float, help="completeness for PARTIAL; below it FAIL (default: the pathogen profile's value)")
    s.set_defaults(f=cmd_consensus_qc)

    s = sp.add_parser("lineage", help="nearest-reference screen vs panel (accession|label|segment); "
                                      "labels are only lineages when the panel is curated (I-VII)")
    s.add_argument("fasta", nargs="+"); s.add_argument("--refs", required=True); s.add_argument("--out", required=True)
    s.add_argument("--k", type=int, default=13)
    s.add_argument("--consensus-qc", dest="consensus_qc", help="consensus_qc.tsv, for the completeness gate")
    s.add_argument("--min-completeness", dest="min_completeness", type=float,
                   default=genomes.LINEAGE_MIN_COMPLETENESS)
    s.set_defaults(f=cmd_lineage)

    s = sp.add_parser("split-segments", help="split genomes into S.fasta / L.fasta")
    s.add_argument("fasta", nargs="+"); s.add_argument("--outdir", required=True)
    s.set_defaults(f=cmd_split_segments)

    s = sp.add_parser("tree-input", help="per-segment alignment input; refuses reference-only trees")
    s.add_argument("--genomes", nargs="+", required=True); s.add_argument("--refs")
    s.add_argument("--outdir", required=True); s.add_argument("--min-samples", type=int, default=4)
    s.add_argument("--max-refs", type=int, default=0, help="cap the number of context references (0 = no cap)")
    s.add_argument("--include-refs", dest="include_refs", action="store_true")
    s.add_argument("--no-include-refs", dest="include_refs", action="store_false")
    s.add_argument("--require-tree", action="store_true", help="exit non-zero if no segment could be built")
    s.add_argument("--context", help="FASTA of context genomes (ids ACCESSION|context|SEG, from `genosuv context`): always added to the tree, never counted as samples")
    s.set_defaults(f=cmd_tree_input, include_refs=False)

    s = sp.add_parser("assays", help="primer/probe mismatch vs genomes")
    s.add_argument("fasta", nargs="+"); s.add_argument("--assays", required=True); s.add_argument("--outdir", required=True)
    s.set_defaults(f=cmd_assays)

    s = sp.add_parser("cluster", help="SNP distances + clusters from an alignment")
    s.add_argument("alignment"); s.add_argument("--snps", type=int, default=5); s.add_argument("--days", type=int, default=60)
    s.add_argument("--metadata"); s.add_argument("--outdir", required=True)
    s.add_argument("--min-overlap", type=float, default=genomes.MIN_OVERLAP_FRACTION,
                   help="minimum share of the alignment two genomes must both call to be comparable")
    s.add_argument("--include-refs", dest="include_refs", action="store_true",
                   help="keep reference tips in clusters (off by default: references are not cases)")
    s.set_defaults(f=cmd_cluster, include_refs=False)

    s = sp.add_parser("gpc", help="GPC mutations/glycosites/epitope hits")
    s.add_argument("fasta", nargs="+"); s.add_argument("--ref-protein", help="reference protein FASTA; omitted: the pathogen profile's own gene of interest")
    s.add_argument("--epitopes"); s.add_argument("--outdir", required=True); s.set_defaults(f=cmd_gpc)

    s = sp.add_parser("pathogen", help="apply pre-set detection rule to Kraken2 reports")
    s.add_argument("reports", nargs="+"); s.add_argument("--targets", required=True)
    s.add_argument("--ntc", nargs="*"); s.add_argument("--min-reads", type=int, default=10)
    s.add_argument("--min-rpm", type=float, default=1.0); s.add_argument("--ntc-fold", type=float, default=10.0)
    s.add_argument("--out", required=True); s.set_defaults(f=cmd_pathogen)

    s = sp.add_parser("sample-stats", help="per-sample mapping stats row"); s.add_argument("--sample", required=True)
    s.add_argument("--flagstat"); s.add_argument("--mosdepth-summary"); s.add_argument("--thresholds")
    s.add_argument("--fastp-reads", type=int); s.add_argument("--out", required=True); s.set_defaults(f=cmd_sample_stats)

    s = sp.add_parser("summarize", help="join metadata + genome QC + lineage + assay risk + clusters")
    s.add_argument("--metadata", required=True); s.add_argument("--crosswalk", required=True)
    s.add_argument("--consensus-qc"); s.add_argument("--lineage"); s.add_argument("--assay-summary")
    s.add_argument("--clusters"); s.add_argument("--mapstats"); s.add_argument("--nextclade")
    s.add_argument("--run-id", default="run"); s.add_argument("--out", required=True); s.set_defaults(f=cmd_summarize)

    s = sp.add_parser("surveillance", help="epidemiological tables from the sample table")
    s.add_argument("table"); s.add_argument("--outdir", required=True); s.set_defaults(f=cmd_surveillance)

    s = sp.add_parser("report", help="HTML run report"); s.add_argument("table")
    s.add_argument("--out", required=True); s.add_argument("--title", default="GenoSuv run report")
    s.add_argument("--run-id", default="run"); s.set_defaults(f=cmd_report)

    s = sp.add_parser("export", help="SORMAS/DHIS2 line list + privacy-minimised public metadata")
    s.add_argument("table"); s.add_argument("--outdir", required=True)
    s.add_argument("--salt", help="private salt for ID hashing; omit to skip public release file")
    s.add_argument("--salt-file", dest="salt_file", help="file whose first line is the salt (keeps it out of the process list and shell history)")
    s.add_argument("--geo", choices=["state", "lga"], default="state"); s.set_defaults(f=cmd_export)

    s = sp.add_parser("demo", help="write a synthetic dataset (for tests / dry runs)")
    s.add_argument("--outdir", required=True); s.add_argument("--n", type=int, default=24)
    s.add_argument("--seed", type=int, default=7); s.add_argument("--fastq", action="store_true")
    s.set_defaults(f=cmd_demo)

    def cmd_demux(a):
        from . import demux
        r = demux.demux(a.run_dir, a.samplesheet, a.outdir, lanes=a.lanes, mismatches=a.mismatches,
                        max_tiles=a.max_tiles, i2_orientation=a.i2, workers=a.workers,
                        progress_file=a.progress_file, fresh=a.fresh, strict_sheet=not a.lenient_sheet,
                        write_undetermined=not a.no_undetermined, allow_online_only=a.allow_online_only)
        n = sum(x["reads"] for x in r["samples"])
        print(f"PF clusters {r['pf']}; assigned {n}; undetermined {r['undetermined']}; i5 revcomp={r['i2_revcomp']}")
        print(f"wrote {a.outdir}/<Sample_ID>_R1/R2.fastq.gz"
              + ("" if a.no_undetermined else ", Undetermined_R1/R2.fastq.gz") + ", demux_stats.tsv, demux_summary.txt")

    s = sp.add_parser("demux", help="open-source BCL demultiplexer (stand-in for BCL Convert; see module docstring)")
    s.add_argument("--run-dir", required=True); s.add_argument("--samplesheet", required=True)
    s.add_argument("--outdir", required=True); s.add_argument("--lanes", type=int, nargs="*")
    s.add_argument("--mismatches", type=int, default=1, help="per index read (default 1)")
    s.add_argument("--max-tiles", type=int, default=0, help="pilot: only the first N tiles per lane (0 = all)")
    s.add_argument("--i2", choices=["auto", "forward", "revcomp"], default="auto")
    s.add_argument("--workers", type=int, default=None, help="default: CPUs - 1")
    s.add_argument("--progress-file", help="JSON progress (used by the web UI)")
    s.add_argument("--fresh", action="store_true", help="ignore checkpoints and start over (default: resume if interrupted)")
    s.add_argument("--lenient-sheet", dest="lenient_sheet", action="store_true",
                   help="warn instead of stopping on duplicate/unsafe Sample_IDs or mixed index lengths")
    s.add_argument("--no-undetermined", dest="no_undetermined", action="store_true",
                   help="do not write Undetermined_R1/R2.fastq.gz (default: write them, as BCL Convert does)")
    s.add_argument("--allow-online-only", dest="allow_online_only", action="store_true",
                   help="read OneDrive 'online-only' files anyway (they download on demand; slow and unreliable on a long run)")
    s.set_defaults(f=cmd_demux, lenient_sheet=False, no_undetermined=False, allow_online_only=False)

    s = sp.add_parser("basespace", help="Illumina BaseSpace: upload run, demultiplex with BCL Convert in the cloud, download (resumable)")
    s.add_argument("--run-dir"); s.add_argument("--samplesheet-name", default="SampleSheet.csv", help="sheet file name inside the run folder")
    s.add_argument("--corrected-sheet", help="repaired sheet (e.g. prepare/SampleSheet.fixed.csv) uploaded for BCL Convert")
    s.add_argument("--use-run-sheet", action="store_true", help="use the sheet uploaded with the run instead of the corrected one")
    s.add_argument("--outdir"); s.add_argument("--name", help="BaseSpace experiment/run name")
    s.add_argument("--bs", help="path to the BaseSpace CLI (default: auto-detect)")
    s.add_argument("--stages", help="comma list of: upload,sheet,launch,wait,download,normalise (default: all)")
    s.add_argument("--confirm-cloud", action="store_true", help="REQUIRED: you accept that the run folder is uploaded to Illumina's cloud")
    s.add_argument("--replace-partial", action="store_true", help="move a partial/failed run of the same name to the BaseSpace trash and re-upload")
    s.add_argument("--poll-seconds", type=int, default=60); s.add_argument("--tiles"); s.add_argument("--instrument", default="NextSeq")
    s.add_argument("--skip-preflight", action="store_true", help="do not run the health check before launching (not recommended)")
    s.add_argument("--download", choices=["all", "reports", "subset"], default="all",
                   help="all FASTQs, only the report files, or reports + the reads of a few samples (for the read-by-read comparison)")
    s.add_argument("--subset-n", type=int, default=4); s.add_argument("--subset-from", help="folder with our demux_stats.tsv (picks the busiest samples)")
    s.add_argument("--progress-file"); s.add_argument("--status", action="store_true", help="print the saved workflow state and exit")
    s.add_argument("--login", action="store_true", help="sign in (opens the browser)")
    s.set_defaults(f=lambda a: __import__("genosuv.basespace", fromlist=["x"]).cmd_basespace(a))

    def cmd_demux_compare(a):
        from . import demuxcompare
        r = demuxcompare.run(a.local, a.illumina, a.out, deep=a.deep, tol_pct=a.tol)
        print((Path(a.out) / "demux_comparison.md").read_text(encoding="utf-8"))
        return 0

    s = sp.add_parser("demux-compare", help="compare local demultiplexing with Illumina BCL Convert output (counts, optional read identity)")
    s.add_argument("--local", required=True, help="folder with demux_stats.tsv and FASTQs from `genosuv demux`")
    s.add_argument("--illumina", required=True, help="folder from `genosuv basespace` (Demultiplex_Stats.csv + normalised FASTQs)")
    s.add_argument("--out", required=True); s.add_argument("--deep", type=int, default=0, help="also compare the first N reads per sample")
    s.add_argument("--tol", type=float, default=1.0, help="percent difference flagged per sample")
    s.set_defaults(f=cmd_demux_compare)

    def _kv_map(items):
        out = {}
        for it in items or []:
            k, _, v = it.partition("=")
            out[k] = v
        return out

    def cmd_detect(a):
        import json as _json
        from . import inputs
        refs = read_fasta(a.refs) if a.refs else None
        man = inputs.detect_input(a.path, kind=a.type, peek=not a.no_peek, fasta_mode=a.fasta_mode, refs=refs)
        if a.json:
            print(_json.dumps(inputs.public(man), default=str))
            return 0
        print(f"{man['kind'].upper()} ({man['layout']}): {len(man['samples'])} sample(s)")
        for s_ in man["samples"][:20]:
            print("  ", s_["id"], "paired" if s_.get("paired") else ("genome" if "records" in s_ else "single-end"))
        for w in man["warnings"][:15]:
            print("  warning:", w)
        return 0

    def cmd_ingest(a):
        import json as _json
        from . import inputs
        refs = read_fasta(a.refs) if a.refs else None
        man = inputs.detect_input(a.input, kind=a.type, peek=not a.no_peek, fasta_mode=a.fasta_mode, refs=refs)
        if man["kind"] not in ("fastq", "fasta") or not man["samples"]:
            print("ERROR: " + ("; ".join(man["warnings"]) or "nothing to ingest"), file=sys.stderr)
            return 1
        out = Path(a.outdir)
        out.mkdir(parents=True, exist_ok=True)
        res = inputs.prepare(man, out, a.metadata, _kv_map(a.map))
        if not a.dry_run:
            res["staged"] = (inputs.stage_reads(man, out, a.link, log=lambda *_: None) if man["kind"] == "fastq" else inputs.stage_genomes(man, out))
        if a.json:
            print(_json.dumps({"kind": man["kind"], "layout": man["layout"], "samples": len(man["samples"]), "warnings": man["warnings"], **res}, default=str))
        else:
            print(f"{man['kind'].upper()} input: {len(man['samples'])} samples ({man['layout']}); metadata rows {res['metadata_rows']}; wrote {out}")
            for w in (man["warnings"] + res.get("warnings", []))[:15]:
                print("  warning:", w)
        return 0

    s = sp.add_parser("detect", help="what is at this path? BCL run, FASTQ (paired/single-end, any naming) or FASTA genomes; lists samples and problems")
    s.add_argument("path"); s.add_argument("--type", choices=["auto", "fastq", "fasta", "bcl"], default="auto")
    s.add_argument("--fasta-mode", choices=["auto", "per-file", "per-record"], default="auto"); s.add_argument("--refs")
    s.add_argument("--no-peek", action="store_true", help="do not read the first reads of each FASTQ"); s.add_argument("--json", action="store_true")
    s.set_defaults(f=cmd_detect)

    s = sp.add_parser("ingest", help="check and stage FASTQ or FASTA input for the pipeline (links/merges reads, writes prepare/ files); no sample sheet needed")
    s.add_argument("--input", required=True); s.add_argument("--outdir", required=True)
    s.add_argument("--type", choices=["auto", "fastq", "fasta"], default="auto"); s.add_argument("--fasta-mode", choices=["auto", "per-file", "per-record"], default="auto")
    s.add_argument("--metadata", help="optional table (.xlsx/.csv/.tsv); any column names"); s.add_argument("--map", action="append", help="Header=canonical_field (blank to ignore); repeatable")
    s.add_argument("--refs"); s.add_argument("--link", choices=["auto", "hardlink", "symlink", "copy"], default="auto")
    s.add_argument("--no-peek", action="store_true"); s.add_argument("--dry-run", action="store_true", help="write only the checks (prepare/), not the staged reads")
    s.add_argument("--json", action="store_true"); s.set_defaults(f=cmd_ingest)

    def cmd_install_bs(a):
        from . import installer
        installer.download_bs()
        return 0

    s = sp.add_parser("install-bs", help="download Illumina's BaseSpace CLI into ~/.genosuv/bin")
    s.set_defaults(f=cmd_install_bs)

    def cmd_doctor(a):
        from . import envinfo
        info = envinfo.detect(fast=False)
        if a.json:
            print(json.dumps({"info": info, "recommendation": envinfo.recommend(info)}, indent=2, default=str))
        else:
            print(envinfo.report(info))
        return 0

    s = sp.add_parser("doctor", help="what is this computer (Windows / WSL / Linux / macOS, Docker, conda) and how should GenoSuv run here?")
    s.add_argument("--json", action="store_true"); s.set_defaults(f=cmd_doctor)

    s = sp.add_parser("serve", help="local web UI (127.0.0.1 only by default)")
    s.add_argument("--host", default="127.0.0.1"); s.add_argument("--port", type=int, default=8765)
    s.add_argument("--root", default=".", help="folder whose runs/ subfolder holds run data")
    s.add_argument("--no-window", action="store_true", help="do not open the app-style window (use your own browser)")
    s.add_argument("--new-instance", action="store_true", help="start another window even if GenoSuv is already running (normally a second start brings the first back)")
    s.add_argument("--workdir", help="working folder for run data (any disk/drive); default: the one saved in ~/.genosuv, else <root>/runs")
    s.set_defaults(f=lambda a: __import__("genosuv.web", fromlist=["serve"]).serve(a.host, a.port, a.root, not a.no_window, a.workdir, a.new_instance))

    from . import cli_extra
    cli_extra.register(sp)
    from . import bsapps
    bsapps.register(sp)
    import importlib
    for _m in ("cli_phylodyn", "cli_denovo", "cli_publish", "cli_epi", "cli_dashboard", "cli_study", "cli_davt", "cli_app", "cli_host", "cli_amr", "cli_posmap", "cli_amrfinder", "cli_curation", "cli_setup", "cli_ops", "cli_sharing", "cli_repro", "cli_baseline", "cli_validation", "cli_drill", "cli_nanopore", "cli_benchmark", "cli_modelcheck", "cli_submit_more", "cli_primer", "cli_place", "cli_consensus", "cli_lineage_tools", "cli_wastewater", "cli_haplotype", "cli_runyield", "cli_partial", "cli_repair", "cli_coverage", "cli_geo"):        # optional-module commands, one file each
        try:
            importlib.import_module(f"{__package__}.{_m}").register(sp)
        except ModuleNotFoundError as _e:
            if _e.name != f"{__package__}.{_m}":
                raise

    a = p.parse_args(argv)
    return _guarded(a)


def _explain(e: BaseException) -> str:
    """One plain line for the failures a user can fix (a missing, unreadable or malformed file); None for anything else (a bug keeps its traceback)."""
    import json as _json
    if isinstance(e, FileNotFoundError):
        return f"file or folder not found: {e.filename or e}. Check the path, and that the earlier step that writes it has run."
    if isinstance(e, PermissionError):
        return f"no permission to use {e.filename or e}. Close any program that has it open, or choose a folder you can write to."
    if isinstance(e, IsADirectoryError):
        return f"{e.filename or e} is a folder, but a file was expected."
    if isinstance(e, NotADirectoryError):
        return f"{e.filename or e} is a file, but a folder was expected."
    if isinstance(e, UnicodeDecodeError):
        return f"a file is not plain UTF-8 text ({e.reason} at byte {e.start}). It may be a binary or compressed file, or saved in another encoding; `genosuv repair FILE` writes a corrected copy."
    if isinstance(e, _json.JSONDecodeError):
        return f"a JSON file is malformed (line {e.lineno}, column {e.colno}: {e.msg}). Restore it from a copy or re-run the step that wrote it (`genosuv repair FILE` fixes trailing commas)."
    if isinstance(e, OSError) and getattr(e, "errno", None) == 28:
        return "the disk is full. Free space or choose another output folder."
    return None


def _tidy_args(a) -> None:
    """Auto-repair of pasted paths: spaces or quotes around a value (a path pasted with its quotes) are removed, and said so. The middle of a value is never touched."""
    from .repair import clean_path
    for k, v in list(vars(a).items()):
        if isinstance(v, str) and v and (v != v.strip() or (len(v) > 1 and v[0] == v[-1] and v[0] in "\"'")):
            c = clean_path(v)
            if c != v and c:
                setattr(a, k, c)
                print(f"note: --{k.replace('_', '-')} had stray spaces or quotes around it; using {c}", file=sys.stderr)


def _guarded(a):
    """Run the chosen command; turn user-fixable file errors into one clear line and exit code 1. Set GENOSUV_DEBUG=1 for the full traceback."""
    _tidy_args(a)
    try:
        return a.f(a) or 0
    except KeyboardInterrupt:
        print("interrupted", file=sys.stderr)
        return 130
    except Exception as e:                 # noqa: BLE001 - re-raised below unless it is a known, user-fixable file problem
        from .core.errors import UserError
        if isinstance(e, UserError) and not os.environ.get("GENOSUV_DEBUG"):
            print(f"genosuv {getattr(a, 'cmd', '') or ''}: {e}".replace("genosuv : ", "genosuv: "), file=sys.stderr)
            return 1
        msg = None if os.environ.get("GENOSUV_DEBUG") else _explain(e)
        if msg is None:
            raise
        print(f"genosuv {getattr(a, 'cmd', '') or ''}: {msg}".replace("genosuv : ", "genosuv: "), file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())
