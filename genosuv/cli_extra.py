"""Additional subcommands (analysis modules added after the first release)."""
from __future__ import annotations

import json
import re
from pathlib import Path

from . import (concordance, assoc, audit, auspice, conservation, diversity, dnds, evolution, forecast,
               export, genomes, gpc, isnv,
               fhir, integration, lineagecall, metadata, phylo, readbench, readcohort,
               readiness, refs, selection, structure, treetime, vaccinematch, workflowreq)
from .seqio import read_fasta, write_fasta


def _out(a) -> Path:
    p = Path(a.outdir)
    p.mkdir(parents=True, exist_ok=True)
    return p


def _load_fasta_many(paths) -> dict:
    """Merge several FASTA files, keeping the first record of a repeated id."""
    out: dict = {}
    for p in (paths or []):
        for k, v in read_fasta(p).items():
            out.setdefault(k, v)
    return out


def _w(rows, path):
    metadata.write_tsv(rows, path)


_read = metadata.read_rows


def cmd_hyphy_summary(a):
    sites, summary = selection.summarise(a.outdir, a.fel, a.meme, a.p)
    _w(sites, a.out)
    _w(summary, Path(a.out).with_name("selection_summary.tsv"))
    for r in summary:
        print(r["analysis"], "sites=", r.get("sites"), r.get("gene_dn_ds", ""), r.get("caveat", ""))


def cmd_hyphy_tests(a):
    rows = selection.summarise_tests(a.outdir, a.p)
    _w(rows, a.out)
    for r in rows:
        print(r["test"], r.get("name", ""), r.get("status"), r.get("verdict"), r.get("recombination_gate", ""))


def cmd_negatives_audit(a):
    hop = None
    if getattr(a, "hopping", None):
        hop = {r.get("sample_id") or r.get("sample"): r.get("hopped_read_fraction") or r.get("fraction")
               for r in _read(a.hopping)}
    rows = audit.negatives_audit(_read(a.table), _read(a.mapstats), a.ntc or [], a.min_breadth10, a.min_breadth1,
                                 a.min_fold, hopping=hop)
    _w(rows, a.out)
    from collections import Counter
    print(dict(Counter(r["call"] for r in rows)))


def cmd_ct_mismatch(a):
    amap = dict(x.split("=") for x in (a.assay_ct or []))
    rows = audit.ct_vs_mismatch(_read(a.table), _read(a.assay_summary), amap)
    _w(rows, a.out)
    for r in rows:
        print(r["assay"], "n=", r["n"], "rho=", r["spearman_rho_weighted_vs_ct"], "p=", r["spearman_p"])


def cmd_codetect(a):
    rows = audit.codetection(_read(a.pathogen_calls), _read(a.table))
    _w(rows, a.out)
    print(f"{len(rows)} taxa")


def cmd_diversity(a):
    aln = read_fasta(a.alignment)
    if not a.include_refs:
        dropped = [i for i in aln if genomes.is_reference_id(i)]
        aln = {k: v for k, v in aln.items() if k not in dropped}
        if dropped:
            print(f"{len(dropped)} reference sequences excluded from diversity statistics "
                  f"(pi/Tajima over references measures GenBank, not this outbreak; --include-refs to keep)")
    if len(aln) < 2:
        print("fewer than 2 sample sequences: no diversity statistics computed")
        Path(a.outdir).mkdir(parents=True, exist_ok=True)
        _w([{"group": "ALL", "n": len(aln), "note": "too few sample sequences after excluding references"}],
           Path(a.outdir) / "diversity_groups.tsv")
        return 0
    table = {r["sample_id"]: r for r in _read(a.table) if r.get("sample_id")} if a.table else {}
    out = Path(a.outdir)
    out.mkdir(parents=True, exist_ok=True)
    groups = {i: (table.get(i.split("|")[0], {}).get(a.group) or "NA") for i in aln} if a.group and table else {}
    rows = [diversity.summarize_group(aln, list(aln), "ALL")]
    for g in sorted(set(groups.values())):
        ids = [i for i in aln if groups[i] == g]
        if len(ids) >= 2:
            rows.append(diversity.summarize_group(aln, ids, f"{a.group}={g}"))
    _w(rows, out / "diversity_groups.tsv")
    _w(diversity.windowed(aln, None, a.window, a.step), out / "diversity_windows.tsv")
    if groups:
        _w(diversity.between_within(aln, groups), out / "diversity_between_within.tsv")
    if a.regions:
        regs = [(r["region"], int(r["start"]), int(r["end"])) for r in _read(a.regions)]
        _w(diversity.regions(aln, None, regs), out / "diversity_regions.tsv")
    print(f"{rows[0]}")


def cmd_variant_outcome(a):
    muts = _read(a.mutations)
    qc = _read(a.consensus_qc) if getattr(a, "consensus_qc", None) else []
    from . import pathogens
    seg = pathogens.active().primary               # S for Lassa; the one segment of a single-segment pathogen
    rows = assoc.variant_outcome(muts, _read(a.table), a.min_carriers, genome_qc=qc or None,
                                 min_completeness=a.min_completeness, segment=seg)
    _w(rows, a.out)
    risk = len(assoc.sequenced_samples(muts, qc or None, a.min_completeness, segment=seg, table=_read(a.table)))
    print(f"{len(rows)} variants tested; risk set = {risk} sequenced samples "
          f"(unsequenced cases are NOT counted as non-carriers)")
    for r in rows[:3]:
        print(r["variant"], "fisher_p", r["fisher_p"], "adjOR", r["adj_odds_ratio"])


def cmd_discordance(a):
    S, L = read_fasta(a.aln_s), read_fasta(a.aln_l)
    Path(a.outdir).mkdir(parents=True, exist_ok=True)
    rows = evolution.nn_discordance(S, L, a.factor)
    _w(rows, Path(a.outdir) / "reassortment_screen.tsv")
    td = evolution.tree_discordance(S, L)
    Path(a.outdir, "tree_discordance.json").write_text(json.dumps(td), encoding="utf-8")
    print(td, sum(1 for r in rows if r["flag"] != "concordant"), "flagged")


def cmd_recomb(a):
    rows = evolution.recomb_scan(read_fasta(a.alignment), a.window, a.step,
                                 permutations=a.permutations, seed=a.seed)
    _w(rows, a.out)
    print(sum(1 for r in rows if r["flag"] != "no_evidence"), "flagged")


def cmd_isnv(a):
    by = {}
    allrows = []
    sites = isnv.load_primer_bed(a.primer_bed) if a.primer_bed else None
    for p in a.vcf:
        sid = Path(p).name.split(".")[0]
        by[sid] = isnv.call_vcf(p, sid, a.min_depth, a.min_af, a.min_alt, primer_sites=sites)
    out = Path(a.outdir)
    out.mkdir(parents=True, exist_ok=True)
    if getattr(a, "replicates", None):
        rep = isnv.apply_replicates(by, isnv.read_replicates(a.replicates), a.min_replicates, a.replicate_tolerance)
        _w(rep, out / "isnv_replicates.tsv")
        print(f"replicate check: {sum(1 for r in rep if r['libraries'] > 1)} group(s) of repeat libraries, "
              f"{sum(int(r['not_replicated'] or 0) for r in rep)} call(s) not confirmed in the repeat")
    for rows in by.values():
        allrows += rows
    _w(allrows, out / "isnv_calls.tsv")
    if not allrows:
        # No minority allele in any sample (real, deep SARS-CoV-2 runs gave this): write the header only. metadata.write_tsv writes nothing for
        # an empty list, and the haplotype-link step stages isnv_calls.tsv by name and failed on the missing file.
        (out / "isnv_calls.tsv").write_text("\t".join(isnv.CALL_COLUMNS) + "\n", encoding="utf-8", newline="\n")
    table = _read(a.table)
    _w(isnv.summarize(by, table), out / "isnv_summary.tsv")
    # Compartment and longitudinal comparisons, when the metadata supports them. They are
    # written only if a case has more than one sample: otherwise there is nothing to compare,
    # and an empty file would suggest the question had been asked and answered.
    comp, traj = isnv.compartment_tracking(by, table, min_af=a.min_af)
    if comp:
        _w(comp, out / "isnv_compartments.tsv")
        _w(traj, out / "isnv_trajectories.tsv")
        kinds = {r["comparison"] for r in comp}
        print(f"{len(comp)} within-case comparison(s) across {', '.join(sorted(kinds))}")
        if any("neither compartment nor timepoint" in k for k in kinds):
            print("  repeat samples exist but specimen_type/timepoint are not recorded: record them "
                  "to make compartment and longitudinal analysis possible")
    print(f"{sum(1 for r in allrows if r['status'] == 'PASS')} PASS / {len(allrows)} candidate")


def cmd_build_refs(a):
    seqs = read_fasta(a.fasta)
    panel, rep = refs.build(seqs, refs.load_annotations(a.annot))
    write_fasta(panel, a.out)
    _w(rep, str(a.out) + ".report.tsv")
    print(f"kept {len(panel)} / {len(seqs)}")


def cmd_fetch_refs(a):
    acc = [l.strip() for l in open(a.accessions) if l.strip() and not l.startswith("#")]
    write_fasta(refs.fetch_genbank(acc, a.email), a.out)


def cmd_pathogens(a):
    """list the pathogen profiles, show one, or check profiles against NCBI and the Nextclade index."""
    from . import pathogens, profile_verify
    if a.action == "list":
        for pid in pathogens.ids():
            p = pathogens.load(pid)
            print(f"{pid:24s} {('*' if p.africa_priority else ' ')} {p.category:28s} {','.join(p.segment_ids):14s} {p.name}")
        print("* = priority in Africa")
        return 0
    if not a.id:
        raise SystemExit("name a pathogen id (see `genosuv pathogens list`)")
    p = pathogens.load(a.id)
    if a.action == "show":
        print(json.dumps(p.public(), indent=1, ensure_ascii=False))
        return 0
    ids = [p.id]                                                  # check
    bad = 0
    datasets = None
    try:
        datasets = profile_verify.nextclade_datasets()
    except OSError as e:
        print(f"warning: the Nextclade index could not be reached ({e})")
    for pid in ids:
        for sev, text in profile_verify.check_profile(pathogens.load(pid).data, datasets=datasets):
            print(f"{pid}: {sev}: {text}")
            bad += sev == "error"
    print("matches its sources" if not bad else f"{bad} problem(s)")
    return 1 if bad else 0


def cmd_fetch_panel(a):
    """Write the pathogen profile's own reference genome(s) as a panel: ids accession|reference|segment.

    It is a starting point, not a lineage panel: its label is 'reference', which is never a lineage designation."""
    from . import pathogens
    prof = pathogens.active()
    # one panel entry per (label, segment): the chosen variant, or every variant with --variant all (each sample then maps to its nearest)
    wanted = []
    if not a.variant and (prof["reference"].get("default_panel") == "all") and prof.variants:
        a.variant = "all"                                  # an organism with no single good reference (HIV-1): the whole subtype panel by default
    if a.variant == "all":
        for v in prof.variants:
            for seg, ac in (v.get("accessions") or {}).items():
                wanted.append((v["id"], seg, ac))
    else:
        for seg, ac in prof.reference_accessions(a.variant or None).items():
            wanted.append((a.variant or "reference", seg, ac))
    if not wanted:
        raise SystemExit(f"the {prof.name} profile lists no reference accession{' for that variant' if a.variant else ''}: provide your own panel "
                         f"(accession|label|{prof.primary})")
    got = refs.fetch_genbank(sorted({ac for _, _, ac in wanted}), a.email)
    out = _out(a)
    panel = {}
    verified = {r["segment"]: r for r in (prof["reference"].get("verified") or {}).get("records", [])}
    for label, seg, ac in wanted:
        key = next((k for k in got if k == ac or k.split(".")[0] == ac.split(".")[0]), None)
        if key is None:
            raise SystemExit(f"NCBI did not return {ac}")
        lo, hi = prof.length_bounds().get(seg, (0, 10 ** 9))
        if not lo <= len(got[key]) <= hi:
            raise SystemExit(f"{ac} is {len(got[key]):,} bases, outside the {prof.name} {seg} bounds ({lo:,}-{hi:,}): not a genome of this profile, refusing to write it")
        panel[f"{ac}|{label}|{seg}"] = got[key]
    write_fasta(panel, out / "lasv_refs.fasta")          # the file name the workflow and page have always used
    _w([{"id": k, "length": len(v)} for k, v in panel.items()], out / "panel_report.tsv")
    print(f"wrote {len(panel)} reference(s) for {prof.name}: {', '.join(panel)}")


def cmd_nextclade_merge(a):
    """One calls table from several Nextclade outputs: seqName, clade, qc.overallStatus (the columns the sample table reads).

    Which result wins for a sequence: the whole-genome dataset's, except for a sequence that covers only a target region
    (listed in --region-fasta), where the region dataset's wins, because a whole-genome dataset can only call it badly. Where
    the preferred file has no row for the sequence the other is used. Files that are missing or empty are skipped; with no
    input at all a header-only table is written."""
    import csv
    region_ids: set = set()
    if getattr(a, "region_fasta", None) and Path(a.region_fasta).is_file():
        region_ids = {k.split()[0] for k in read_fasta(a.region_fasta)}
    rows: dict = {}                                    # seqName -> {"genome": row, "region": row}
    for path in a.inputs:
        pth = Path(path)
        if not pth.is_file() or pth.stat().st_size == 0 or pth.name == Path(a.out).name:
            continue
        kind = "region" if "_region_" in pth.name else "genome"
        with open(pth, newline="", encoding="utf-8", errors="replace") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                name = r.get("seqName") or r.get("seqname") or ""
                if name and kind not in rows.setdefault(name, {}):
                    row = {"seqName": name, "clade": r.get("clade", ""), "qc.overallStatus": r.get("qc.overallStatus", ""), "source": pth.stem}
                    for col, val in r.items():                 # the per-rule QC results the file holds (missing data, mixed sites, private mutations ...): only columns that exist
                        if col and re.fullmatch(r"qc\.\w+\.status|qc\.overallScore", col):
                            row[col] = val
                    rows[name][kind] = row
    seen = {}
    for name, d in rows.items():
        order = ("region", "genome") if name in region_ids else ("genome", "region")
        seen[name] = next(d[k] for k in order if k in d)
    if seen:
        _w(list(seen.values()), a.out)
    else:
        Path(a.out).write_text("seqName\tclade\tqc.overallStatus\tsource\n", encoding="utf-8")
    print(f"{len(seen)} Nextclade calls from {len(a.inputs)} file(s)")


def cmd_auspice(a):
    doc = auspice.build(read_fasta(a.alignment), _read(a.table), a.title)
    auspice.write(a.out, doc)
    print(f"wrote {a.out}")


def cmd_conservation(a):
    aln = read_fasta(a.alignment)
    cols = conservation.column_stats(aln)
    rows = conservation.annotate_coverage(conservation.candidates(aln, cols, top=a.top), aln)
    if a.offtarget:
        rows = conservation.specificity(rows, read_fasta(a.offtarget))
    out = Path(a.outdir)
    out.mkdir(parents=True, exist_ok=True)
    _w(rows, out / "candidate_targets.tsv")
    _w([{k: (round(v, 4) if isinstance(v, float) else v) for k, v in c.items()} for c in cols], out / "column_conservation.tsv")
    print(f"{len(rows)} candidate windows")


def cmd_forecast(a):
    ev, fc = forecast.forecast(_read(a.table), a.horizon, by=a.by, result=a.result)
    out = Path(a.outdir)
    out.mkdir(parents=True, exist_ok=True)
    _w(ev, out / "forecast_backtest.tsv")
    _w(fc, out / "forecast.tsv")
    scores = forecast.forecast_scores(_read(a.table), a.horizon, by=a.by, result=a.result)
    _w(scores, out / "forecast_scores.tsv")
    print(f"{len(ev)} backtest rows, {len(fc)} forecast rows, {len(scores)} score rows (exploratory)")


def cmd_serial_interval(a):
    from . import distances, serialint
    aln = read_fasta(a.alignment)
    rows = _read(a.table)
    ids = [r.get("sample_id") or r.get("key") or r.get("lab_id") for r in rows]
    have = [i for i in ids if i in aln]
    dist = {(r["a"], r["b"]): r["snps"] for r in distances.snp_pairs(aln, have) if r["usable"]}
    res = serialint.run({"rows": rows, "distances": dist},
                        {"snp_threshold": a.snps, "pairing": a.pairing, "seed": a.seed})
    serialint.write(res, a.outdir)
    if res["status"] == "ok":
        e = res["estimates"]
        print(f"serial-interval proxy: mean {e['mean_days']} d, SD {e['sd_days']} d from {res['n']} close pairs (exploratory, not a serial interval)")
    else:
        print(f"serial-interval proxy {res['status']}: {res.get('need', '')}")
    return 0


def cmd_bdsky_prepare(a):
    from . import bdsky
    rows = _read(a.table)
    dates = {(r.get("sample_id") or r.get("key") or ""): (r.get("collection_date") or "") for r in rows}
    prep = bdsky.prepare(read_fasta(a.alignment), dates)
    got = bdsky.write_prepared(prep, a.outdir)
    print(f"bdsky: {got['status']}" + (f" ({got['tips']} dated tips)" if got["status"] == "ready" else f": {got['reason']}"))
    return 0


def cmd_bdsky_summarise(a):
    import json
    from . import bdsky
    res = bdsky.summarise(a.log, a.burnin)
    out = Path(a.outdir)
    out.mkdir(parents=True, exist_ok=True)
    if res["status"] == "ok":
        _w(res["rows"], out / "bdsky_summary.tsv")
    (out / "bdsky_status.json").write_text(json.dumps({k: v for k, v in res.items() if k != "rows"}, indent=1), encoding="utf-8")
    print(f"bdsky: {res['status']}" + (f", {res['reading']}" if res["status"] == "ok" else f": {res.get('need', '')}"))
    return 0


def cmd_bdsky_run(a):
    from . import bdsky
    res = bdsky.analyse(a.alignment, _read(a.table), a.outdir, run=not a.xml_only, intervals=a.intervals, chain=a.chain,
                        seed=a.seed, infectious_days=a.infectious_days, prior_only=a.prior_only)
    msg = res.get("reason") or res.get("error") or ""
    print(f"bdsky: {res['status']}" + (f": {msg}" if msg else ""))
    return 0 if res["status"] in ("ok", "xml_written", "refused") else 1


def cmd_structure(a):
    sites = _read(a.sites)
    out = Path(a.outdir)
    out.mkdir(parents=True, exist_ok=True)
    ep = None
    if a.epitopes:
        ep = set()
        for e in gpc.load_epitopes(a.epitopes):
            ep |= e["pos_set"]
    (out / "gpc_variation.cxc").write_text(structure.chimerax(sites, a.model, a.chain, a.offset, ep), encoding="utf-8")
    (out / "gpc_variation.pml").write_text(structure.pymol(sites, a.pymol_object, a.chain, a.offset), encoding="utf-8")
    print(f"wrote ChimeraX and PyMOL scripts for {len(sites)} sites")
    if not getattr(a, "pdb", None):
        return 0
    # With a structure file in hand, also write the backbone trace the dashboard can draw offline: one point
    # per residue, joined to the site frequencies, with counts below k withheld.
    import json

    from . import pdbio
    try:
        got = pdbio.read(a.pdb, chain=a.chain)
    except pdbio.StructureError as e:
        print("ERROR:", e)
        return 1
    by_pos = {}
    for r in sites:
        try:
            by_pos[int(r["pos"])] = r
        except (KeyError, TypeError, ValueError):
            continue
    def _count(v):
        try:
            return int(float(str(v)))
        except (TypeError, ValueError):
            return 0
    total = max((_count(r.get("n_samples")) for r in sites), default=0)
    tr = pdbio.trace(got["residues"], by_pos, offset=int(a.offset), k=int(a.k), total=total or None)
    cols = ["pos", "res", "name", "x", "y", "z", "n", "f"]
    with (out / "gpc_structure_trace.tsv").open("w", encoding="utf-8", newline="") as fh:
        fh.write("\t".join(cols) + "\n")
        for pt in tr["points"]:
            fh.write("\t".join("" if pt.get(c) is None else str(pt.get(c)) for c in cols) + "\n")
    status = {"version": 1, "chain": got["chain"], "chains": got["chains"], "residues": tr["n"],
              "sites_matched": tr["matched"], "sites_unmatched": tr["unmatched"][:50],
              "skipped_insertions": got["skipped_insertions"][:50], "offset": int(a.offset),
              "k": int(a.k), "samples": total, "source": Path(a.pdb).name}
    (out / "gpc_structure_status.json").write_text(json.dumps(status, indent=1, sort_keys=True, default=str), encoding="utf-8")
    print(f"wrote a backbone trace for chain {got['chain']}: {tr['n']} residues, {tr['matched']} with a site frequency"
          + (f"; {len(tr['unmatched'])} site(s) have no residue in this chain" if tr["unmatched"] else ""))
    if got["skipped_insertions"]:
        print(f"NOTE: {len(got['skipped_insertions'])} residue(s) carry an insertion code and are left out rather than renumbered")
    return 0


def cmd_codon_align(a):
    aln = gpc.backtranslate(read_fasta(a.protein_alignment), read_fasta(a.cds))
    write_fasta(aln, a.out)


def cmd_lineage_concordance(a):
    from . import pathogens
    rep = concordance.compare(_read(a.screen), _read(a.external), a.id_col, a.label_col, a.segment or pathogens.active().primary)
    out = Path(a.outdir)
    out.mkdir(parents=True, exist_ok=True)
    _w(rep["rows"], out / "lineage_concordance.tsv")
    _w(rep["confusion"], out / "lineage_confusion.tsv")
    print(f"n={rep['n']} agreement={rep['accuracy']:.3f}; only_screen={len(rep['only_internal'])} only_external={len(rep['only_external'])}")


def cmd_compare_pipelines(a):
    from . import refcompare
    res = refcompare.compare(a.ours_consensus, a.theirs_consensus, a.ours_vcf, a.theirs_vcf, a.ours_lineage,
                             a.theirs_lineage, a.id_col, a.label_col, a.ours_seconds, a.theirs_seconds, a.theirs_name)
    got = refcompare.write(a.outdir, res)
    print(f"wrote {got['rows']} metric rows to {got['tsv']} (concordance with {a.theirs_name}; neither pipeline is truth)")


def cmd_training_table(a):
    labels = {r["accession"].split(".")[0]: r["lineage"] for r in _read(a.annot)}
    rows, dropped = concordance.training_table(read_fasta(a.fasta), labels)
    _w(rows, Path(a.outdir) / "training_labels.tsv")
    _w(dropped, Path(a.outdir) / "training_dropped.tsv")
    print(f"{len(rows)} labelled, {len(dropped)} dropped")


def cmd_simulate(a):
    from .simulate import simulate
    print(simulate(a.outdir, a.n_pos, a.n_neg, a.seed))


def cmd_benchmark(a):
    from .benchmark import run
    rows = run(Path(a.simdir), Path(a.outdir))
    ok = all(r["pass"] for r in rows)
    print("ALL PASS" if ok else "SOME FAILED")
    return 0 if ok else 1


# ---------------------------------------------------------------- phylogenetic signal, Mantel, BEAST input
def _tip_dates(table_path, date_col):
    """sample_id -> date from the sample table (collection date by default; onset with --date-column)."""
    out = {}
    for r in _read(table_path):
        sid, d = r.get("sample_id"), (r.get(date_col) or "").strip()
        if sid and d:
            out[sid] = d
    return out


def cmd_clock_signal(a):
    dates = _tip_dates(a.table, a.date_column)
    tree = Path(a.tree).read_text(encoding="utf-8")
    res = phylo.clock_signal(tree, dates, min_tips=a.min_tips, permutations=a.permutations, seed=a.seed,
                             exclude=(lambda n: genomes.is_reference_id(n)) if not a.include_refs else (lambda n: False))
    out = Path(a.outdir)
    out.mkdir(parents=True, exist_ok=True)
    tips = res.pop("tips", [])
    _w(tips, out / "clock_tips.tsv")
    (out / "clock_signal.json").write_text(json.dumps(res, indent=1, default=str), encoding="utf-8")
    keys = ("n_tips", "date_span_years", "r2", "rate_subs_per_site_per_year", "tmrca_year", "p_randomisation")
    print(f"{res['verdict']}: " + ", ".join(f"{k}={res[k]}" for k in keys if k in res))
    if res.get("note"):
        print(res["note"])
    return 0


def cmd_dn_ds(a):
    """Gene-wide and per-region dN/dS from a codon alignment (Nei-Gojobori counting).

    The alignment must be in frame: a frameshifted input silently measures nonsense, so the
    length is checked and a region whose length is not a multiple of 3 is refused."""
    aln = read_fasta(a.alignment)
    ids = [i for i in aln if a.include_refs or not genomes.is_reference_id(i)]
    if len(ids) < 2:
        print("fewer than 2 sample sequences: no dN/dS computed")
        return 0
    sub = {i: aln[i] for i in ids}
    out = Path(a.outdir)
    out.mkdir(parents=True, exist_ok=True)
    try:
        gene = dnds.gene_dnds(sub, max_pairs=a.max_pairs, jc_correction=not a.no_jc)
    except ValueError as e:
        # a failing optional statistic must not discard the HyPhy results that ran before it
        _w([{"region": a.name, "dn_ds": "", "note": f"not computed: {e}"}], out / "dnds.tsv")
        print(f"dN/dS not computed: {e}")
        return 0
    rows = [{"region": a.name, "start": 1, "end": len(next(iter(sub.values()))), **gene}]
    if a.regions:
        regs = [(r["region"], int(r["start"]), int(r["end"])) for r in _read(a.regions)]
        rows += dnds.by_region(sub, regs, ids)
    _w(rows, out / "dnds.tsv")
    for r in rows:
        print(f"{r['region']}: dN/dS={r.get('dn_ds', '')} (ratio of mean dN to mean dS) over "
              f"{r.get('pairs_used', 0)} pairs"
              + (f" - {r['note']}" if r.get("note") else ""))
    if rows[0].get("caveat"):
        print(rows[0]["caveat"])
    print("NOTE: genomes from one outbreak are a sample of polymorphism, not divergence between lineages. "
          "Nei-Gojobori counting is biased there and many pairs have dS = 0, so a gene-wide ratio near or "
          "above 1 is expected and does not by itself indicate positive selection.")
    return 0


def _append_union(path, rows):
    """Add rows to a TSV whose columns may differ from theirs: the header is the union, in first-seen
    order, written once. `cat`-ing per-segment files left a second header row in the middle of the
    table and no way to tell S from L."""
    existing = _read(path)
    allrows = existing + [dict(r) for r in rows]
    cols = list(dict.fromkeys(k for r in allrows for k in r))
    _w([{c: r.get(c, "") for c in cols} for r in allrows], path)


def cmd_treetime_summary(a):
    """Read a TreeTime output directory and check it against `clock-signal`."""
    clock = None
    if a.clock and Path(a.clock).exists():
        clock = json.loads(Path(a.clock).read_text(encoding="utf-8"))
    tips = set(read_fasta(a.aln)) if getattr(a, "aln", None) and Path(a.aln).exists() else None
    summary, dates = treetime.summarise(a.dir, clock, tips=tips, segment=getattr(a, "segment", "") or "")
    out = Path(a.outdir)
    out.mkdir(parents=True, exist_ok=True)
    _w(summary, out / "treetime_summary.tsv")
    if getattr(a, "append_to", None):
        _append_union(a.append_to, summary)
    if dates:
        _w(dates, out / "treetime_dates.tsv")
    for r in summary:
        print(f"{r['analysis']}: {r.get('status')}" + (f" - {r['note']}" if r.get("note") else ""))
    return 0


def cmd_integration_export(a):
    """Repository (GenBank, Pathoplexus) and surveillance-system (SORMAS, DHIS2) exports.

    Repository exports are built from the anonymised release and need --confirm-release.
    Surveillance exports are identifiable by design and stay inside the system that already
    holds the case; they are refused unless --confirm-internal states that."""
    rows = _read(a.table)
    out = Path(a.outdir)
    out.mkdir(parents=True, exist_ok=True)
    sysname = a.system
    if sysname in ("genbank", "pathoplexus"):
        a.salt = export.resolve_salt(a.salt, getattr(a, 'salt_file', None))
        if not a.salt:
            raise SystemExit("a salt is required: repository exports use the anonymised release "
                             "(set GENOSUV_SALT, or pass --salt)")
        fn = (integration.genbank_source_modifiers if sysname == "genbank"
              else integration.pathoplexus_metadata)
        try:
            recs, issues = fn(rows, a.salt, consent_confirmed=a.confirm_release, k=a.k)
        except ValueError as e:
            raise SystemExit(f"REFUSED: {e}")
        name = "genbank_source_modifiers.tsv" if sysname == "genbank" else "pathoplexus_metadata.tsv"
    elif sysname == "sormas":
        if not a.confirm_internal:
            raise SystemExit("the SORMAS export is identifiable: confirm with --confirm-internal that it "
                             "stays inside the surveillance system")
        if not a.lab:
            raise SystemExit("--lab is required (the laboratory recorded on each pathogen test)")
        recs, issues = integration.sormas_pathogen_tests(rows, a.lab, disease=a.disease,
                                                         id_column=a.id_column)
        name = "sormas_pathogen_tests.csv"
    elif sysname == "dhis2-mapping":
        recs, issues = integration.dhis2_mapping_template(), [
            "fill in the dataElement and programStage UIDs from your own DHIS2 instance, then run "
            "--system dhis2 with --mapping pointing at this file"]
        name = "dhis2_mapping_template.tsv"
    elif sysname == "dhis2":
        if not a.confirm_internal:
            raise SystemExit("the DHIS2 export is identifiable: confirm with --confirm-internal that it "
                             "stays inside the surveillance system")
        if not a.mapping:
            raise SystemExit("--mapping is required: generate it with --system dhis2-mapping and fill in "
                             "your instance's UIDs")
        org = {r["place"]: r["uid"] for r in _read(a.org_units)} if a.org_units else {}
        events, issues = integration.dhis2_events(rows, _read(a.mapping), org_unit_column=a.org_unit_column,
                                                  org_units=org, program=a.program, id_column=a.id_column)
        (out / "dhis2_events.json").write_text(json.dumps({"events": events}, indent=1), encoding="utf-8")
        (out / "dhis2_events.issues.txt").write_text("\n".join(issues) + "\n", encoding="utf-8")
        print(f"{len(events)} DHIS2 events -> {out / 'dhis2_events.json'}")
        for i in issues:
            print("  !", i)
        return 0
    else:                                            # pragma: no cover - argparse restricts this
        raise SystemExit("unknown system")
    if name.endswith(".csv"):
        from . import export as _export
        _export.write_csv(recs, out / name)
    else:
        _w(recs, out / name)
    (out / (name + ".issues.txt")).write_text("\n".join(issues) + "\n", encoding="utf-8")
    print(f"{len(recs)} row(s) -> {out / name}")
    for i in issues:
        print("  !", i)
    return 0


def cmd_read_sim(a):
    """Write a read-level, confounded simulated run (FASTQ + metadata + truth + criteria)."""
    summary = readcohort.simulate_run(Path(a.outdir), n_samples=a.samples, seed=a.seed,
                                      depth_scale=a.depth_scale, read_len=a.read_len,
                                      host_fraction=a.host_fraction,
                                      offtarget_fraction=a.offtarget_fraction,
                                      hop_rate=a.hop_rate, with_ntc=not a.no_ntc)
    print(f"{summary['samples']} libraries written to {Path(a.outdir) / 'fastq'}")
    print(f"planted cluster: {', '.join(summary['cluster_members'])}")
    print("criteria fixed before any analysis: " + str(Path(a.outdir) / "criteria.json"))
    print(summary["note"])
    return 0


def cmd_read_benchmark(a):
    """Run a real pipeline on simulated reads and score it against the pre-registered criteria."""
    sim, out = Path(a.simdir), Path(a.outdir)
    out.mkdir(parents=True, exist_ok=True)
    if a.mode == "nextflow":
        run = readbench.run_nextflow(sim, out / "results", profile=a.profile)
    elif a.mode == "tools":
        run = readbench.run_tools_pipeline(sim, out / "tools", min_depth=a.min_depth)
    else:
        run = readbench.run_nextflow(sim, out / "results", profile=a.profile)
        if run["status"] == "SKIPPED":
            run = readbench.run_tools_pipeline(sim, out / "tools", min_depth=a.min_depth)
    (out / "run_status.json").write_text(json.dumps(run, indent=1), encoding="utf-8")
    if run["status"] == "SKIPPED":
        # A benchmark that could not run is never a pass: say so and exit non-zero.
        print("SKIPPED: " + run.get("reason", "no pipeline could be run here"))
        print("install the tools (or run inside the container) and try again")
        return 2
    if run["status"] == "FAILED":
        # Scoring a failed run reports "0 of 3 criteria" as though the pipeline had answered
        # and been wrong, when in fact it never produced an answer. Those are different
        # findings and must not look alike.
        print("THE PIPELINE RUN FAILED - nothing was scored.")
        print("  " + (run.get("reason") or f"exit {run.get('exit')}"))
        for line in (run.get("detail") or "").strip().splitlines()[-12:]:
            print("  | " + line)
        print(f"full log: {out / 'nextflow_readbench.log'}")
        return 3
    rows = readbench.score(sim, run["consensus_dir"])
    # the whole published tree: its files live in numbered subdirectories
    results = Path(a.results) if a.results else (out / "results")
    if results.exists():
        rows += readbench.score_downstream(sim, results)
    else:
        print(f"note: no downstream results at {results}: only the genome-level criteria were scored")
    _w(rows, out / "read_benchmark.tsv")
    failed = [r for r in rows if not r["pass"]]
    for r in rows:
        print(f"[{'PASS' if r['pass'] else 'FAIL'}] {r['criterion']}: {r['value']} (required {r['required']})"
              + (f" - {r['note']}" if r.get("note") else ""))
    untested = [r for r in rows if not r.get("evaluated", True)]
    tested = len(rows) - len(untested)
    print(f"{len(rows) - len(failed) - len(untested)}/{tested} tested criteria met; "
          f"{len(untested)} NOT tested: {', '.join(r['criterion'] for r in untested) or 'none'}")
    if untested and not failed:
        print("a green result covers only the tested criteria: do not describe the pipeline as validated "
              "for the others")
    return 0 if not failed else 1


# What the Nextflow workflow calls. A container built before these existed fails deep inside a
# task with "unrecognized arguments", after the run has spent minutes mapping - and -resume
# cannot see that the image changed, so the same stale image is used again.
_STATIC_REQUIREMENTS = [
    ("prepare", ["--strict"]),
    ("consensus-qc", ["--passed", "--segments-out", "--region-out"]),
    ("lineage", ["--consensus-qc", "--min-completeness"]),
    ("split-segments", []),
    ("tree-input", ["--include-refs", "--min-samples", "--max-refs"]),
    ("cluster", ["--min-overlap", "--include-refs"]),
    ("summarize", ["--nextclade"]),
    ("diversity", ["--include-refs"]),
    ("sample-stats", []),
    ("hyphy-summary", []),
    ("hyphy-tests", []),
    ("dn-ds", []),
    ("clock-signal", []),
    ("mantel", []),
    ("phylogeo", ["--prefix", "--min-tips", "--permutations"]),
    ("nextclade-merge", ["--out"]),
    ("onset-intervals", []),
    ("treetime-summary", ["--segment", "--aln", "--append-to"]),
    ("integration-export", ["--confirm-release", "--confirm-internal"]),
    ("negatives-audit", []),
    ("assays", []),
    ("gpc", []),
    ("codon-align", []),
    ("structure", []),
    ("discordance", []),
    ("pathogen", []),
    ("ingest", []),
    ("isnv", []),
    ("recomb", []),
    ("conservation", []),
    ("auspice", []),
    ("forecast", []),
    ("surveillance", []),
    ("report", []),
    ("export", []),
]


def _merged_requirements() -> list:
    """The hand-written entries plus every flag the workflow's process scripts actually pass
    (genosuv/data/workflow_requirements.json, generated by tools/gen_workflow_requirements.py)."""
    merged = {c: set(o) for c, o in _STATIC_REQUIREMENTS}
    for cmd, flags in workflowreq.load().items():
        merged.setdefault(cmd, set()).update(flags)
    return [(c, sorted(f)) for c, f in merged.items()]


WORKFLOW_REQUIREMENTS = _merged_requirements()


def cmd_selftest(a):
    """Check that this installation provides everything the workflow calls.

    Run inside the container, this answers the question that matters before a run starts:
    is the image as new as the workflow? It is cheap, and it turns a cryptic argparse error
    in the middle of a long run into one clear message at the start."""
    import io as _io
    import contextlib
    from . import cli as _cli
    missing = []
    for name, options in WORKFLOW_REQUIREMENTS:
        buf = _io.StringIO()
        try:
            with contextlib.redirect_stdout(buf), contextlib.redirect_stderr(buf):
                try:
                    _cli.main([name, "--help"])
                except SystemExit as e:
                    if e.code not in (0, None):
                        raise
        except SystemExit:
            missing.append({"command": name, "missing": "the whole subcommand"})
            continue
        help_text = buf.getvalue()
        import re as _re
        # a whole-word match: '--include-refs' must not be satisfied by '--include-refs-x'
        absent = [o for o in options
                  if not _re.search(r"(?<![\w-])" + _re.escape(o) + r"(?![\w-])", help_text)]
        if absent:
            missing.append({"command": name, "missing": ", ".join(absent)})
    rows = [{"command": c, "status": "OK"} for c, _ in WORKFLOW_REQUIREMENTS
            if c not in {m["command"] for m in missing}]
    rows += [{"command": m["command"], "status": "MISSING", "detail": m["missing"]} for m in missing]
    if a.out:
        _w(rows, a.out)
    print(f"genosuv {__import__('genosuv').__version__}: "
          f"{len(rows) - len(missing)}/{len(rows)} workflow requirements present")
    for m in missing:
        print(f"  MISSING {m['command']}: {m['missing']}")
    if missing:
        print("\nThis installation is older than the workflow it is being run with.")
        print("If this is the container image, rebuild it:")
        print("  docker build -f containers/Dockerfile -t genosuv:0.1.0 .")
        print("Nextflow's -resume cannot detect that an image changed, so also start that run "
              "without -resume.")
        return 1
    return 0


def cmd_curate_panel(a):
    """Turn a Nextclade run over the reference panel into a lineage annotation table.

    The shipped panel is labelled with single-linkage groups (SG1-SG9/LG1-LG7), which are this
    project's own clustering, not lineages. Until the panel carries curated designations, no
    analysis here may report a lineage - so this is the step that unblocks the rest."""
    panel = read_fasta(a.panel)
    nc = lineagecall.read_nextclade(a.nextclade)
    rows, report = lineagecall.annotation_from_nextclade(panel, nc)
    out = _out(a)
    _w(rows, out / "panel_annotation.tsv")
    _w(lineagecall.annotation_report(rows, report), out / "panel_annotation_summary.tsv")
    (out / "panel_annotation_report.json").write_text(json.dumps(report, indent=1), encoding="utf-8")
    print(f"{report['annotated']}/{report['panel_size']} references annotated "
          f"({report['coverage']:.0%}); {report['curated_labels']} carry a curated lineage designation")
    print(report["note"])
    if report["unannotated"]:
        print(f"{report['unannotated']} reference(s) left unannotated on purpose: a guessed lineage "
              "would poison every comparison. See panel_annotation_report.json")
    print(f"next: genosuv build-refs --annot {out / 'panel_annotation.tsv'} ...")
    return 0


def cmd_lineage_regions(a):
    """Region-wise lineage calling: survives recombination and says what is clinically usable."""
    genomes_ = _load_fasta_many(a.fasta)
    refs = read_fasta(a.refs)
    out = _out(a)
    curated = genomes.panel_is_curated(refs)
    rows = []
    if a.regions:
        rows += lineagecall.gene_calls(genomes_, refs, lineagecall.read_regions(a.regions), k=a.k)
    win = lineagecall.window_profile(genomes_, refs, window=a.window, step=a.step, k=a.k)
    _w(win, out / "lineage_windows.tsv")
    if rows:
        _w(rows, out / "lineage_regions.tsv")
    disc = lineagecall.discordance(rows or win, curated=curated)
    _w(disc, out / "lineage_discordance.tsv")
    if rows:
        act = lineagecall.actionable_call(rows, curated, a.clinical_region)
        _w(act, out / "lineage_clinical_calls.tsv")
        for r in act[:5]:
            print(f"{r['sample_id']}: {r['clinical_call']} [{r['discordance']}] -> {r['action']}")
    flagged = [d for d in disc if d["verdict"].startswith("putative")]
    print(f"{len(win)} windows over {len(genomes_)} genomes; {len(flagged)} sample(s) with discordant regions")
    if not curated:
        print("the panel is NOT curated: these are reference-group calls and must not be reported "
              "as lineages (run `genosuv curate-panel` first)")
    return 0


def cmd_vaccine_match(a):
    """GPC divergence from each vaccine immunogen, and the status of antibody contact residues."""
    prots = {}
    for k, v in _load_fasta_many(a.gpc_proteins).items():
        prots[k.split("|")[0]] = v
    imm = vaccinematch.read_immunogens(a.immunogens)
    if not imm:
        raise SystemExit("no immunogen sequences were read: supply a FASTA of GPC proteins, or a TSV "
                         "with name/protein_sequence/source")
    contacts = vaccinematch.read_contacts(a.contacts) if a.contacts else []
    rows = vaccinematch.match_report(prots, imm, contacts, numbering=a.numbering)
    table = _read(a.table) if a.table else []
    idx = vaccinematch.mismatch_index(rows, table, by=a.by) if table else []
    al = vaccinematch.alerts(rows, idx, min_share=a.min_share, min_genomes=a.min_genomes)
    out = _out(a)
    _w(rows, out / "vaccine_match.tsv")
    if idx:
        _w(idx, out / "vaccine_mismatch_index.tsv")
    _w(al, out / "vaccine_match_alerts.tsv")
    print(f"{len(rows)} sample x immunogen comparisons; {len(contacts)} contact residue(s) supplied")
    if not contacts:
        print("NO antibody contact residues were supplied: escape was not assessed. An empty escape "
              "table is not evidence that no escape exists.")
    for r in al:
        print(f"  [{r['level']}] {r['message']}")
    return 0


def cmd_fhir_export(a):
    """FHIR R4 bundle so genomic results can return to the patient record and the HMIS."""
    rows = _read(a.table)
    pid = {r["lab_id"]: r["patient_id"] for r in _read(a.patient_ids)} if a.patient_ids else {}
    seqs = _load_fasta_many(a.consensus) if a.consensus else {}
    if not a.confirm_internal:
        raise SystemExit("the FHIR export is identifiable (lab ids, exact collection dates, patient references): "
                         "it is for the treating facility's own record system, never for release. Confirm with "
                         "--confirm-internal that it goes to an access-controlled system")
    if a.include_sequences and not a.confirm_sequences:
        raise SystemExit("--include-sequences puts consensus genomes into the patient record: confirm "
                         "with --confirm-sequences that your data-governance agreement covers it")
    doc = fhir.bundle(rows, patient_ids=pid, sequences=seqs,
                      include_sequences=a.include_sequences, organisation=a.organisation)
    out = _out(a)
    info = fhir.write(out / "fhir_bundle.json", doc)
    issues = fhir.validate_bundle(doc)
    _w(issues, out / "fhir_bundle_issues.tsv")
    print(f"{info['resources']} resources for {info['samples']} samples -> {out / 'fhir_bundle.json'}")
    for i in issues:
        print(f"  [{i['level']}] {i['issue']} -> {i['fix']}")
    return 1 if any(i["level"] == "error" for i in issues) else 0


def cmd_readiness(a):
    """Which analyses this dataset supports, and what each blocked one is waiting for."""
    rows = _read(a.table)
    rep = readiness.report(rows)
    out = _out(a)
    _w(rep, out / "analysis_readiness.tsv")
    summ = readiness.summary(rows)
    (out / "analysis_readiness.json").write_text(json.dumps(summ, indent=1), encoding="utf-8")
    print(f"{summ['rows']} rows: " + ", ".join(f"{k}={v}" for k, v in summ.items()
                                               if k in ("READY", "PARTIAL", "BLOCKED")))
    for r in rep:
        if r["status"] != "READY":
            print(f"  [{r['status']}] {r['analysis']}: needs {r['missing_entirely'] or r['required_fields']}")
            if r["what_to_do"]:
                print(f"      -> {r['what_to_do']}")
    print(summ["note"])
    return 0


def cmd_federated_summary(a):
    """Counts only, for a federated node: aggregates may leave where records may not."""
    from . import export as _export
    rows = _read(a.table)
    try:
        agg, issues = _export.federated_summary(rows, by=a.by, k=a.k)
    except ValueError as e:
        raise SystemExit(f"REFUSED: {e}")
    out = _out(a)
    _w(agg, out / "federated_summary.tsv")
    _w(issues, out / "federated_summary_issues.tsv")
    print(f"{len(agg)} releasable cell(s) -> {out / 'federated_summary.tsv'}")
    for i in issues:
        print(f"  [{i['level']}] {i['issue']}: {i['detail']}")
    return 0


def cmd_phylogeo(a):
    from . import phylogeo
    table = {r["sample_id"]: r for r in _read(a.table) if r.get("sample_id")}
    traits = {s_: r.get(a.trait, "") for s_, r in table.items()}
    out = _out(a)
    pre = (a.prefix + "_") if a.prefix else ""
    res = phylogeo.analyse(Path(a.tree).read_text(encoding="utf-8"), traits, min_tips=int(a.min_tips),
                           permutations=int(a.permutations), seed=int(a.seed), min_posterior=float(a.min_posterior))
    _w([{"tree": Path(a.tree).name, "trait": a.trait, "status": res["status"],
         "caveat": " | ".join(phylogeo.CAVEATS) if res["status"] == "ok" else ""}], out / f"{pre}phylogeo_status.tsv")
    if res["status"] != "ok":
        print(f"phylogeo: {res['status']}")
        return 0                                   # a tree with too little information is a result, not a failure
    _w([res["summary"]], out / f"{pre}phylogeo_summary.tsv")
    _w(res["transitions"], out / f"{pre}phylogeo_transitions.tsv")
    _w(res["nodes"], out / f"{pre}phylogeo_nodes.tsv")
    s_ = res["summary"]
    print(f"phylogeo: {s_['tips_with_value']} tips, states {s_['states']}; changes {s_['observed_changes']} vs {s_['null_mean']} by chance "
          f"(p={s_['p_clustering']}); {s_['interpretation']}")
    return 0


def cmd_mantel(a):
    aln = read_fasta(a.alignment)
    ids = [i for i in aln if not genomes.is_reference_id(i)]
    from . import distances
    _, G, _ = distances.pdist(aln, ids, min_compared=int(a.min_compared))
    table = {r["sample_id"]: r for r in _read(a.table) if r.get("sample_id")}
    sid = [i.split("|")[0] for i in ids]
    if a.against == "date":
        M = phylo.date_matrix([(table.get(s_, {}).get(a.date_column) or "") for s_ in sid])
        kind = "absolute difference in sampling date (years)"
    else:
        places = [(table.get(s_, {}).get(a.place) or "") for s_ in sid]
        coords = None
        if a.coords:
            coords = {r["place"]: (float(r["lat"]), float(r["lon"])) for r in _read(a.coords)}
        M, kind = phylo.geo_matrix(places, coords)
    res = phylo.mantel(G, M, permutations=a.permutations, method=a.method, seed=a.seed)
    res.update(against=a.against, distance_kind=kind, samples=len(ids),
               caveat="Mantel r measures association between two distance matrices; it does not show a process. "
                      "Spatial sampling that follows cases, clusters of near-identical genomes and uneven "
                      "sampling across places can all produce or hide a correlation.")
    Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    Path(a.out).write_text(json.dumps(res, indent=1, default=str), encoding="utf-8")
    print(f"mantel ({kind}): r={res.get('r')} p(one-sided)={res.get('p_one_sided')} over {res.get('pairs', 0)} pairs")
    return 0


def cmd_onset_intervals(a):
    aln = read_fasta(a.alignment)
    ids = [i for i in aln if not genomes.is_reference_id(i)]
    pairs = genomes.distance_matrix({i: aln[i] for i in ids}, min_overlap_fraction=a.min_overlap)
    meta = {r["sample_id"]: r for r in _read(a.table) if r.get("sample_id")}
    pairs = [dict(p, a=p["a"].split("|")[0], b=p["b"].split("|")[0]) for p in pairs]
    res = phylo.onset_intervals(pairs, meta, a.snps)
    Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    Path(a.out).write_text(json.dumps(res, indent=1), encoding="utf-8")
    print(json.dumps({k: v for k, v in res.items() if k != "caveat"}))
    return 0


def cmd_beast_input(a):
    aln = read_fasta(a.alignment)
    aln = {k: v for k, v in aln.items() if not genomes.is_reference_id(k)}
    dates = _tip_dates(a.table, a.date_column)
    clock = json.loads(Path(a.clock).read_text(encoding="utf-8")) if a.clock and Path(a.clock).exists() else None
    res = phylo.beast_input(aln, dates, clock, min_tips=a.min_tips, require_signal=not a.no_signal_required)
    for w in res["warnings"]:
        print("WARNING:", w)
    if not res["ready"]:
        print("NOT READY: BEAST input was not written (fix the warnings, or --no-signal-required if you "
              "will use an informative rate prior and say so)")
        return 1
    out = Path(a.outdir)
    out.mkdir(parents=True, exist_ok=True)
    write_fasta(res["fasta"], out / "beast_tip_dated.fasta")
    _w(res["traits"], out / "beast_dates.tsv")
    print(f"wrote {len(res['fasta'])} tip-dated sequences to {out}/beast_tip_dated.fasta")
    return 0


def cmd_submission_table(a):
    from . import export
    rows = _read(a.table)
    try:
        out, issues = export.submission_table(rows, export.resolve_salt(a.salt, getattr(a, 'salt_file', None)), a.institution,
                                               consent_confirmed=a.confirm_release, k=a.k)
    except ValueError as e:
        print("REFUSED:", e)
        return 1
    Path(a.outdir).mkdir(parents=True, exist_ok=True)
    export.write_csv(out, Path(a.outdir) / "ena_sample_metadata.csv", "\t")
    _w(issues, Path(a.outdir) / "ena_submission_issues.tsv")
    print(f"{len(out)} samples written; {len(issues)} item(s) to resolve (see ena_submission_issues.tsv). "
          "Validate against the current ENA checklist before submitting.")
    return 0


def register(sp):
    def add(name, help, f):
        s = sp.add_parser(name, help=help)
        s.set_defaults(f=f)
        return s

    s = add("hyphy-tests", "parse HyPhy BUSTED/aBSREL/RELAX/GARD JSON into selection_tests.tsv (exploratory; GARD breakpoints withhold the other verdicts)",
            cmd_hyphy_tests)
    s.add_argument("--outdir", default="."); s.add_argument("--p", type=float, default=0.05)
    s.add_argument("--out", required=True)

    s = add("negatives-audit", "was LASV missed? control-adjusted read evidence + timing for PCR-negatives", cmd_negatives_audit)
    s.add_argument("table"); s.add_argument("--mapstats", required=True); s.add_argument("--ntc", nargs="*")
    s.add_argument("--min-breadth10", type=float, default=0.5); s.add_argument("--min-breadth1", type=float, default=0.10)
    s.add_argument("--min-fold", type=float, default=10.0); s.add_argument("--out", required=True)
    s.add_argument("--hopping", help="TSV sample_id<TAB>hopped_read_fraction from the demux reports")

    s = add("hyphy-summary", "parse HyPhy FEL/MEME JSON into per-site tables and a dN/dS summary",
            cmd_hyphy_summary)
    s.add_argument("--outdir", default="."); s.add_argument("--fel", default="selection_fel.json")
    s.add_argument("--meme", default="selection_meme.json"); s.add_argument("--p", type=float, default=0.05)
    s.add_argument("--out", required=True)

    s = add("ct-mismatch", "Ct vs primer/probe mismatch burden", cmd_ct_mismatch)
    s.add_argument("table"); s.add_argument("assay_summary"); s.add_argument("--assay-ct", nargs="*", help="assay=ct_column")
    s.add_argument("--out", required=True)

    s = add("codetect", "non-LASV detections by PCR result/outcome", cmd_codetect)
    s.add_argument("pathogen_calls"); s.add_argument("table"); s.add_argument("--out", required=True)

    s = add("diversity", "pi, Tajima's D, windows, regions, within/between groups", cmd_diversity)
    s.add_argument("alignment"); s.add_argument("--table"); s.add_argument("--group", default="lineage")
    s.add_argument("--window", type=int, default=300); s.add_argument("--step", type=int, default=150)
    s.add_argument("--regions", help="TSV: region,start,end"); s.add_argument("--outdir", required=True)
    s.add_argument("--include-refs", dest="include_refs", action="store_true",
                   help="keep reference sequences in the diversity statistics (off by default)")
    s.set_defaults(include_refs=False)

    s = add("variant-outcome", "GPC variant vs outcome (Fisher + adjusted logistic)", cmd_variant_outcome)
    s.add_argument("mutations"); s.add_argument("table"); s.add_argument("--min-carriers", type=int, default=3)
    s.add_argument("--consensus-qc", dest="consensus_qc",
                   help="consensus_qc.tsv: restrict the risk set to genomes above --min-completeness")
    s.add_argument("--min-completeness", dest="min_completeness", type=float, default=0.0)
    s.add_argument("--out", required=True)

    s = add("discordance", "S-vs-L neighbour/topology discordance (reassortment screen)", cmd_discordance)
    s.add_argument("aln_s"); s.add_argument("aln_l"); s.add_argument("--factor", type=float, default=10.0); s.add_argument("--outdir", required=True)

    s = add("recomb", "window-wise recombination screen", cmd_recomb)
    s.add_argument("--permutations", type=int, default=99,
                   help="column permutations used for the switch p-value (0 to skip)")
    s.add_argument("--seed", type=int, default=1)
    s.add_argument("alignment"); s.add_argument("--window", type=int, default=300); s.add_argument("--step", type=int, default=150)
    s.add_argument("--out", required=True)

    s = add("isnv", "intrahost SNVs from VCFs with AD/ADF/ADR", cmd_isnv)
    s.add_argument("vcf", nargs="+"); s.add_argument("--table"); s.add_argument("--min-depth", type=int, default=100)
    s.add_argument("--min-af", type=float, default=0.03); s.add_argument("--min-alt", type=int, default=5)
    s.add_argument("--primer-bed", help="amplicon primer sites to mask (required for amplicon data)")
    s.add_argument("--replicates", help="TSV/CSV with columns sample, group: samples sharing a group are repeat libraries of one specimen; a minor allele must be confirmed in the repeat")
    s.add_argument("--min-replicates", type=int, default=2, help="libraries (counting itself) that must show an allele (default 2)")
    s.add_argument("--replicate-tolerance", type=float, default=0.10, help="largest absolute frequency difference between repeat libraries (default 0.10)")
    s.add_argument("--outdir", required=True)

    s = add("build-refs", "format/filter a lineage-annotated reference panel", cmd_build_refs)
    s.add_argument("fasta"); s.add_argument("--annot", required=True); s.add_argument("--out", required=True)

    s = add("fetch-refs", "download accessions from NCBI (network)", cmd_fetch_refs)
    s.add_argument("accessions"); s.add_argument("--email"); s.add_argument("--out", required=True)

    s = add("pathogens", "list the pathogen profiles, show one, or check one against NCBI and the Nextclade index", cmd_pathogens)
    s.add_argument("action", choices=["list", "show", "check"]); s.add_argument("id", nargs="?")

    s = add("nextclade-merge", "merge Nextclade outputs (whole-genome and region datasets) into one calls table", cmd_nextclade_merge)
    s.add_argument("--out", required=True); s.add_argument("--region-fasta", dest="region_fasta", help="the REGION_ONLY windows: these sequences take the region dataset's call")
    s.add_argument("inputs", nargs="*")

    s = add("fetch-panel", "download the pathogen profile's reference genome(s) from NCBI as a starting reference panel", cmd_fetch_panel)
    s.add_argument("--outdir", required=True); s.add_argument("--email", help="contact address NCBI asks for (optional)")
    s.add_argument("--variant", default="", help="serotype, subtype or clade (see the pathogen profile), or 'all' for every one")

    s = add("auspice", "Auspice v2 JSON from an alignment + sample table", cmd_auspice)
    s.add_argument("alignment"); s.add_argument("table"); s.add_argument("--title", default="GenoSuv"); s.add_argument("--out", required=True)

    s = add("conservation", "conservation scan + candidate assay-target windows", cmd_conservation)
    s.add_argument("alignment"); s.add_argument("--offtarget"); s.add_argument("--top", type=int, default=10)
    s.add_argument("--outdir", required=True)

    s = add("forecast", "exploratory monthly forecasts with naive baselines", cmd_forecast)
    s.add_argument("table"); s.add_argument("--horizon", type=int, default=3); s.add_argument("--by")
    s.add_argument("--result", default="POSITIVE"); s.add_argument("--outdir", required=True)

    s = add("bdsky", "build a BEAST2 birth-death skyline XML from dated tips and run it if BEAST2 is installed (template not yet run against BEAST2)", cmd_bdsky_run)
    s.add_argument("alignment"); s.add_argument("table"); s.add_argument("--outdir", required=True)
    s.add_argument("--intervals", type=int, default=5); s.add_argument("--chain", type=int, default=20000000)
    s.add_argument("--seed", type=int, default=1); s.add_argument("--infectious-days", type=float, default=7.0)
    s.add_argument("--prior-only", action="store_true", help="sample from the prior, to compare with the posterior")
    s.add_argument("--xml-only", action="store_true", help="write the XML and stop")

    s = add("bdsky-prepare", "dated tips for a BEAST2 birth-death skyline (BEAST2 is not run by GenoSuv)", cmd_bdsky_prepare)
    s.add_argument("alignment"); s.add_argument("table"); s.add_argument("--outdir", required=True)

    s = add("bdsky-summarise", "median, 95%% HPD and ESS from a BEAST2 BDSKY log", cmd_bdsky_summarise)
    s.add_argument("log"); s.add_argument("--burnin", type=float, default=0.1); s.add_argument("--outdir", required=True)

    s = add("serial-interval", "exploratory serial-interval proxy from onset gaps of genetically close pairs", cmd_serial_interval)
    s.add_argument("alignment"); s.add_argument("table"); s.add_argument("--snps", type=int, default=2)
    s.add_argument("--pairing", choices=["nearest", "all"], default="nearest"); s.add_argument("--seed", type=int, default=1)
    s.add_argument("--outdir", required=True)

    s = add("structure", "ChimeraX/PyMOL scripts from GPC site frequencies", cmd_structure)
    s.add_argument("sites"); s.add_argument("--model", default="#1"); s.add_argument("--chain", default="A")
    s.add_argument("--offset", type=int, default=0); s.add_argument("--epitopes"); s.add_argument("--pymol-object", default="gpc")
    s.add_argument("--pdb", default=None, help="a PDB or mmCIF file: also writes the backbone trace the dashboard draws offline")
    s.add_argument("--k", type=int, default=5, help="smallest sample count that may be shown in the trace")
    s.add_argument("--outdir", required=True)

    s = add("codon-align", "protein alignment + CDS -> codon alignment", cmd_codon_align)
    s.add_argument("protein_alignment"); s.add_argument("cds"); s.add_argument("--out", required=True)

    s = add("lineage-concordance", "compare the lineage screen with Nextclade/CLASV output", cmd_lineage_concordance)
    s.add_argument("screen"); s.add_argument("external"); s.add_argument("--id-col", default="seqName")
    s.add_argument("--label-col", default="clade"); s.add_argument("--segment", default=None, help="segment to compare (default: the active pathogen's primary segment, S for Lassa)")
    s.add_argument("--outdir", required=True)

    s = add("compare-pipelines", "compare GenoSuv outputs with a reference pipeline's files (concordance, not accuracy)", cmd_compare_pipelines)
    for flag in ("ours-consensus", "theirs-consensus", "ours-vcf", "theirs-vcf", "ours-lineage", "theirs-lineage"):
        s.add_argument("--" + flag)
    s.add_argument("--id-col", default="sample"); s.add_argument("--label-col", default="lineage")
    s.add_argument("--ours-seconds", type=float); s.add_argument("--theirs-seconds", type=float)
    s.add_argument("--theirs-name", default="reference"); s.add_argument("--outdir", required=True)

    s = add("training-table","pair sequences with curated lineage labels for classifier (re)training", cmd_training_table)
    s.add_argument("fasta"); s.add_argument("--annot", required=True); s.add_argument("--outdir", required=True)

    s = add("simulate", "synthetic outbreak with known truth", cmd_simulate)
    s.add_argument("--outdir", required=True); s.add_argument("--n-pos", type=int, default=70)
    s.add_argument("--n-neg", type=int, default=26); s.add_argument("--seed", type=int, default=11)

    s = add("benchmark", "run the analyses on simulated data and score them against truth", cmd_benchmark)
    s.add_argument("--simdir", required=True); s.add_argument("--outdir", required=True)

    s = add("selftest", "check that this installation (or container image) provides everything "
                        "the workflow calls", cmd_selftest)
    s.add_argument("--out", help="write the per-command table here")

    s = add("readiness", "which analyses this dataset supports, and what each blocked one needs",
            cmd_readiness)
    s.add_argument("table"); s.add_argument("--outdir", required=True)

    s = add("federated-summary", "aggregate counts only, for cross-site analysis without moving records",
            cmd_federated_summary)
    s.add_argument("table"); s.add_argument("--outdir", required=True)
    s.add_argument("--by", default="state"); s.add_argument("--k", type=int, default=5)

    s = add("curate-panel", "lineage-annotate the reference panel from a Nextclade run over it",
            cmd_curate_panel)
    s.add_argument("panel"); s.add_argument("--nextclade", required=True,
                                            help="Nextclade TSV for the panel sequences")
    s.add_argument("--outdir", required=True)

    s = add("lineage-regions", "region-wise lineage calling: recombination-robust, with a clinically "
                               "usable GPC call", cmd_lineage_regions)
    s.add_argument("fasta", nargs="+"); s.add_argument("--refs", required=True)
    s.add_argument("--regions", help="TSV name,segment,start,end in the panel's coordinates")
    s.add_argument("--clinical-region", dest="clinical_region", default=lineagecall.CLINICAL_REGION)
    s.add_argument("--window", type=int, default=600); s.add_argument("--step", type=int, default=300)
    s.add_argument("--k", type=int, default=13); s.add_argument("--outdir", required=True)

    s = add("vaccine-match", "GPC divergence from vaccine immunogens and antibody contact residues",
            cmd_vaccine_match)
    s.add_argument("gpc_proteins", nargs="+", help="gpc_proteins.faa from `genosuv gpc`")
    s.add_argument("--immunogens", required=True, help="FASTA or TSV of immunogen GPC proteins (user-supplied)")
    s.add_argument("--contacts", help="TSV antibody,position,wildtype,note,source (user-supplied)")
    s.add_argument("--numbering", default="immunogen", help="what the contact positions are numbered against")
    s.add_argument("--table", help="sample_table.tsv, for the by-place/season index")
    s.add_argument("--by", default="state"); s.add_argument("--min-share", dest="min_share", type=float, default=0.25)
    s.add_argument("--min-genomes", dest="min_genomes", type=int, default=5)
    s.add_argument("--outdir", required=True)

    s = add("fhir-export", "FHIR R4 bundle (MolecularSequence + genetics Observations) for the HMIS",
            cmd_fhir_export)
    s.add_argument("table"); s.add_argument("--outdir", required=True)
    s.add_argument("--patient-ids", dest="patient_ids", help="TSV lab_id,patient_id from the receiving system")
    s.add_argument("--consensus", nargs="*", help="consensus FASTA, only needed with --include-sequences")
    s.add_argument("--include-sequences", dest="include_sequences", action="store_true")
    s.add_argument("--confirm-sequences", dest="confirm_sequences", action="store_true",
                   help="you confirm that storing genomes in the patient record is permitted")
    s.add_argument("--organisation", default="")
    s.add_argument("--confirm-internal", dest="confirm_internal", action="store_true",
                   help="you confirm the bundle goes to an access-controlled record system, not to a release")
    s.set_defaults(include_sequences=False, confirm_sequences=False, confirm_internal=False)

    s = add("read-sim", "simulate a confounded run at READ level (FASTQ + truth + fixed criteria)",
            cmd_read_sim)
    s.add_argument("--outdir", required=True); s.add_argument("--samples", type=int, default=16)
    s.add_argument("--seed", type=int, default=20)
    s.add_argument("--depth-scale", dest="depth_scale", type=float, default=1.0,
                   help="multiply every library's depth (0.05 for a quick run)")
    s.add_argument("--read-len", dest="read_len", type=int, default=150)
    s.add_argument("--host-fraction", dest="host_fraction", type=float, default=0.25)
    s.add_argument("--offtarget-fraction", dest="offtarget_fraction", type=float, default=0.03)
    s.add_argument("--hop-rate", dest="hop_rate", type=float, default=0.002,
                   help="fraction of each library's reads that land in the next library")
    s.add_argument("--no-ntc", dest="no_ntc", action="store_true"); s.set_defaults(no_ntc=False)

    s = add("read-benchmark", "run a real pipeline on simulated reads and score it against the "
                              "criteria fixed in advance", cmd_read_benchmark)
    s.add_argument("--simdir", required=True); s.add_argument("--outdir", required=True)
    s.add_argument("--mode", choices=["auto", "nextflow", "tools"], default="auto")
    s.add_argument("--profile", default="docker"); s.add_argument("--min-depth", type=int, default=10)
    s.add_argument("--results", help="pipeline summary directory to score downstream claims from")

    s = add("integration-export", "GenBank / Pathoplexus submission tables and SORMAS / DHIS2 payloads",
            cmd_integration_export)
    s.add_argument("table")
    s.add_argument("--system", required=True,
                   choices=["genbank", "pathoplexus", "sormas", "dhis2-mapping", "dhis2"])
    s.add_argument("--outdir", required=True)
    s.add_argument("--salt", help="private salt (repository exports use the anonymised release)")
    s.add_argument("--salt-file", dest="salt_file", help="file whose first line is the salt (preferred over --salt)")
    s.add_argument("--k", type=int, default=5, help="small-cell suppression threshold")
    s.add_argument("--confirm-release", dest="confirm_release", action="store_true",
                   help="you confirm consent/ethics and the data-sharing agreement cover public release")
    s.add_argument("--confirm-internal", dest="confirm_internal", action="store_true",
                   help="you confirm the identifiable export stays inside the surveillance system")
    s.add_argument("--lab", help="laboratory name recorded on each SORMAS pathogen test")
    s.add_argument("--disease", default=None, help="SORMAS disease code; default: the pathogen profile's (LASSA for Lassa virus)")
    s.add_argument("--id-column", dest="id_column", default="lab_id")
    s.add_argument("--mapping", help="filled-in DHIS2 mapping TSV")
    s.add_argument("--org-units", dest="org_units", help="TSV place,uid exported from DHIS2")
    s.add_argument("--org-unit-column", dest="org_unit_column", default="lga")
    s.add_argument("--program", default="", help="DHIS2 program UID")
    s.set_defaults(confirm_release=False, confirm_internal=False)

    s = add("dn-ds", "gene-wide and per-region dN/dS from a codon alignment (Nei-Gojobori)", cmd_dn_ds)
    s.add_argument("alignment"); s.add_argument("--outdir", required=True)
    s.add_argument("--name", default="whole_alignment", help="label for the whole-alignment row")
    s.add_argument("--regions", help="TSV region,start,end (1-based, in codon-alignment coordinates)")
    s.add_argument("--max-pairs", type=int, default=5000)
    s.add_argument("--no-jc", dest="no_jc", action="store_true", help="report uncorrected pN/pS")
    s.add_argument("--include-refs", dest="include_refs", action="store_true")
    s.set_defaults(no_jc=False, include_refs=False)

    s = add("treetime-summary", "read a TreeTime output directory and cross-check it with clock-signal",
            cmd_treetime_summary)
    s.add_argument("dir"); s.add_argument("--clock", help="clock_signal.json from `genosuv clock-signal`")
    s.add_argument("--outdir", required=True)
    s.add_argument("--segment", default="", help="S or L: written to every row, so merged tables can be told apart")
    s.add_argument("--aln", help="the alignment TreeTime ran on: its ids identify the tips")
    s.add_argument("--append-to", dest="append_to",
                   help="also add the summary rows to this table (header = union of columns, written once)")

    s = add("clock-signal", "temporal signal: root-to-tip regression with date-randomisation p-value", cmd_clock_signal)
    s.add_argument("tree"); s.add_argument("--table", required=True, help="sample_table.tsv (sample_id + date column)")
    s.add_argument("--date-column", default="collection_date")
    s.add_argument("--min-tips", type=int, default=10); s.add_argument("--permutations", type=int, default=200)
    s.add_argument("--seed", type=int, default=1); s.add_argument("--outdir", required=True)
    s.add_argument("--include-refs", dest="include_refs", action="store_true"); s.set_defaults(include_refs=False)

    s = add("phylogeo", "discrete-trait phylogeography: do places cluster on the tree, and between which places do lineages link",
            cmd_phylogeo)
    s.add_argument("tree"); s.add_argument("--table", required=True, help="sample table with a sample_id column")
    s.add_argument("--trait", default="state", help="column holding the place (state, region) or other category")
    s.add_argument("--min-tips", dest="min_tips", type=int, default=5, help="places with fewer tips are pooled as 'Other'")
    s.add_argument("--permutations", type=int, default=1000); s.add_argument("--seed", type=int, default=1)
    s.add_argument("--min-posterior", dest="min_posterior", type=float, default=0.8,
                   help="posterior both ends of a branch need for it to count as a well-supported transition")
    s.add_argument("--prefix", default=""); s.add_argument("--outdir", required=True)

    s = add("mantel", "Mantel test: genetic distance vs geographic (or sampling-date) distance", cmd_mantel)
    s.add_argument("alignment"); s.add_argument("--table", required=True)
    s.add_argument("--against", choices=["place", "date"], default="place")
    s.add_argument("--place", default="lga", help="sample-table column holding the place (lga or state)")
    s.add_argument("--coords", help="TSV place,lat,lon for great-circle km (default: same place / different place)")
    s.add_argument("--date-column", default="collection_date")
    s.add_argument("--method", choices=["pearson", "spearman"], default="spearman")
    s.add_argument("--min-compared", type=int, default=500, help="sites two genomes must both call to be compared")
    s.add_argument("--permutations", type=int, default=999); s.add_argument("--seed", type=int, default=1)
    s.add_argument("--out", required=True)

    s = add("onset-intervals", "days between onsets of genetically close pairs (descriptive, not a serial interval)",
            cmd_onset_intervals)
    s.add_argument("alignment"); s.add_argument("--table", required=True)
    s.add_argument("--snps", type=int, default=5); s.add_argument("--min-overlap", type=float, default=0.5)
    s.add_argument("--out", required=True)

    s = add("beast-input", "tip-dated FASTA for BEAST, refused unless dates and temporal signal support it", cmd_beast_input)
    s.add_argument("alignment"); s.add_argument("--table", required=True)
    s.add_argument("--clock", help="clock_signal.json from `genosuv clock-signal`")
    s.add_argument("--date-column", default="collection_date"); s.add_argument("--min-tips", type=int, default=10)
    s.add_argument("--no-signal-required", dest="no_signal_required", action="store_true")
    s.add_argument("--outdir", required=True); s.set_defaults(no_signal_required=False)

    s = add("submission-table", "ENA sample-metadata draft from the anonymised release (needs --confirm-release)",
            cmd_submission_table)
    s.add_argument("table"); s.add_argument("--salt"); s.add_argument("--salt-file", dest="salt_file"); s.add_argument("--institution", required=True)
    s.add_argument("--confirm-release", dest="confirm_release", action="store_true",
                   help="you confirm consent/ethics and the data-sharing agreement cover public release")
    s.add_argument("--k", type=int, default=5); s.add_argument("--outdir", required=True)
    s.set_defaults(confirm_release=False)
