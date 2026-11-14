"""TEST FIXTURE: a rich synthetic results folder in the pipeline's own layout, for the dashboard tests.

Everything here is made by the toolkit's simulator (planted truth: 3 lineages, clustered outbreaks, reassortants, a GPC variant) and by the real genosuv
commands run in-process. Two things are NOT the pipeline's own: the trees (a neighbour-joining tree stands in for IQ-TREE) and the alignments (the simulated
consensus genomes are already the same length, so they are used as the alignment). Nothing here is real data.
"""
import json
import shutil
from pathlib import Path

from genosuv import evolution, metadata
from genosuv.cli import main
from genosuv.seqio import read_fasta, write_fasta
from genosuv.simulate import simulate


def _newick(nd, scale=1.0) -> str:
    if not nd.children:
        return f"{nd.name}:{max(nd.length, 0.0):.6f}"
    return "(" + ",".join(_newick(c) for c in nd.children) + f"):{max(nd.length, 0.0):.6f}"


def _fixture_edits(table: Path):
    """FIXTURE ONLY: spread collection dates over two years with a lineage trend, add Nextclade calls (a few discordant), and degrade some samples,
    so that the panels that need variation have it. The simulator's dates cover under a year and every genome is complete."""
    rows = metadata.read_tsv(table)
    cols = list(rows[0])
    x = 12345
    for i, r in enumerate(sorted(rows, key=lambda r: r["sample_id"])):
        x = (1103515245 * x + 12345) % 2 ** 31
        u = (x % 1000) / 1000.0
        lin = r.get("lineage") or "II"
        # lineage II earlier, III later, I spread
        m = int(24 * (u ** 1.6 if lin == "II" else 1 - (1 - u) ** 1.6 if lin == "III" else u)) % 24
        r["collection_date"] = f"{2023 + m // 12}-{m % 12 + 1:02d}-{(i % 27) + 1:02d}"
        if r.get("lineage"):
            r["nextclade_clade"] = {"II": "II", "III": "III", "I": "I"}.get(lin, lin) if i % 19 else "IV"
            r["nextclade_qc"] = "good" if i % 11 else "mediocre"
        if i % 9 == 0:
            r["completeness_L"] = "0.41"
            r["genome_status"] = "PARTIAL"
        if i % 17 == 0:
            r["total_reads"] = "600"
            r["mapped_reads"] = "12"
            r["completeness_S"] = "0"
            r["completeness_L"] = "0"
            r["genome_status"] = "FAIL"
    metadata.write_tsv(rows, table)


def make_results(tmp: Path, n_pos: int = 70, n_neg: int = 26, seed: int = 11, k: int = 5) -> dict:
    tmp = Path(tmp)
    sim = tmp / "sim"
    simulate(sim, n_pos=n_pos, n_neg=n_neg, seed=seed)
    run = tmp / "run"
    res = run / "results"
    prep = res / "00_prepare"
    main(["prepare", "--run-dir", str(sim), "--samplesheet", str(sim / "SampleSheet.csv"), "--metadata", str(sim / "metadata.xlsx"), "--outdir", str(prep)])
    qc = res / "05_genome_qc"
    cons = str(sim / "consensus.fasta")
    main(["consensus-qc", cons, "--out", str(qc / "consensus_qc.tsv"), "--passed", str(qc / "passed.fasta"),
          "--segments-out", str(qc / "segment_presence.tsv"), "--region-out", str(qc / "region_only.fasta")])
    shutil.copy(cons, qc / "all_consensus.fasta")
    main(["lineage", cons, "--refs", str(sim / "refs.fasta"), "--out", str(qc / "lineage_screen.tsv"), "--consensus-qc", str(qc / "consensus_qc.tsv")])
    main(["assays", cons, "--assays", str(sim / "assays.tsv"), "--outdir", str(res / "09_assays")])
    main(["gpc", cons, "--ref-protein", str(sim / "ref_gpc.faa"), "--epitopes", str(sim / "epitopes.tsv"), "--outdir", str(res / "10_gpc")])
    # alignments + stand-in trees
    g = read_fasta(str(qc / "passed.fasta")) if (qc / "passed.fasta").stat().st_size else read_fasta(cons)
    phylo = res / "07_phylo"
    phylo.mkdir(parents=True, exist_ok=True)
    for seg in ("S", "L"):
        aln = {k_: v for k_, v in g.items() if k_.endswith("|" + seg)}
        write_fasta(aln, phylo / f"{seg}.aln.fasta")
        ids, D = evolution.jc_matrix(aln)
        (phylo / f"{seg}.treefile").write_text(_newick(evolution.neighbor_joining(ids, D)) + ";\n")
    (phylo / "tree_input_status.tsv").write_text("segment\tbuilt\tsamples\treferences\treason\nS\t1\t%d\t0\t\nL\t1\t%d\t0\t\n" % (
        sum(1 for k_ in g if k_.endswith("|S")), sum(1 for k_ in g if k_.endswith("|L"))))
    cl = res / "08_clusters"
    rows = []
    for seg in ("S", "L"):
        main(["cluster", str(phylo / f"{seg}.aln.fasta"), "--snps", "8", "--metadata", str(prep / "metadata.clean.tsv"), "--outdir", str(cl / f"cl_{seg}")])
        rows += [{"genome": r["genome"], "cluster": seg + "_" + r["cluster"]} for r in metadata.read_tsv(cl / f"cl_{seg}" / "clusters.tsv")]
    (cl / "clusters_all.tsv").write_text("genome\tcluster\n" + "".join(f"{r['genome']}\t{r['cluster']}\n" for r in rows))
    (res / "11_summary").mkdir(parents=True, exist_ok=True)
    (res / "11_summary" / "mapstats_all.tsv").write_bytes((sim / "mapstats.tsv").read_bytes())
    main(["summarize", "--metadata", str(prep / "metadata.clean.tsv"), "--crosswalk", str(prep / "crosswalk.tsv"), "--consensus-qc", str(qc / "consensus_qc.tsv"),
          "--lineage", str(qc / "lineage_screen.tsv"), "--assay-summary", str(res / "09_assays" / "assay_summary.tsv"), "--clusters", str(cl / "clusters_all.tsv"),
          "--mapstats", str(sim / "mapstats.tsv"), "--run-id", "SIM", "--out", str(res / "11_summary" / "sample_table.tsv")])
    table = res / "11_summary" / "sample_table.tsv"
    _fixture_edits(table)
    main(["surveillance", str(table), "--outdir", str(res / "12_surveillance")])
    ev = res / "15_evolution"
    for seg in ("S", "L"):
        main(["diversity", str(phylo / f"{seg}.aln.fasta"), "--table", str(table), "--group", "lineage", "--outdir", str(ev / f"diversity_{seg}")])
        main(["recomb", str(phylo / f"{seg}.aln.fasta"), "--out", str(ev / f"recomb_{seg}.tsv")])
    main(["discordance", str(phylo / "S.aln.fasta"), str(phylo / "L.aln.fasta"), "--outdir", str(ev / "reassortment")])
    sig = res / "22_phylo_signal"
    for seg in ("S", "L"):
        main(["clock-signal", str(phylo / f"{seg}.treefile"), "--table", str(table), "--outdir", str(sig / f"clock_{seg}"), "--permutations", "50"])
        main(["mantel", str(phylo / f"{seg}.aln.fasta"), "--table", str(table), "--against", "place", "--place", "state", "--permutations", "50", "--out", str(sig / f"mantel_{seg}.json")])
    geo = res / "22_phylogeo"
    for seg in ("S", "L"):
        main(["phylogeo", str(phylo / f"{seg}.treefile"), "--table", str(table), "--trait", "state", "--permutations", "50", "--prefix", seg, "--outdir", str(geo)])
    (res / "21_gpc_selection").mkdir(exist_ok=True)
    rows_dn = [("region", "start", "end", "dn_ds", "pairs_used", "note"), ("GPC", 1, 1359, 0.21, 300, ""), ("GP1", 1, 700, 0.18, 300, ""), ("GP2", 701, 1359, 0.27, 300, "")]
    (res / "21_gpc_selection" / "dnds.tsv").write_text("".join(chr(9).join(str(c) for c in r) + chr(10) for r in rows_dn))
    (res / "23_beast").mkdir(exist_ok=True)
    (res / "23_beast" / "beast_status.tsv").write_text(chr(10).join(["segment" + chr(9) + "status" + chr(9) + "reason", "S" + chr(9) + "refused" + chr(9) + "only 8 dated samples; at least 10 needed"]) + chr(10))
    (res / "23_beast" / "BEAST_CAVEATS.txt").write_text("BEAST was not run: too few dated samples. (test fixture text)" + chr(10))
    (run / "cases.csv").write_text("date,cases" + chr(10) + "".join(f"{2023 + m // 12}-{m % 12 + 1:02d}-15,{40 + (m * 7) % 23}" + chr(10) for m in range(24)))
    (res / "pipeline_info").mkdir(exist_ok=True)
    (res / "pipeline_info" / "VERSIONS.txt").write_text("# packages\nmafft 7.525 h1\niqtree 2.3.4 h3\ngenosuv_rev=abc1234\n")
    (run / "params_used.json").write_text(json.dumps({"k_anonymity": k, "geo_level": "state", "run_treetime": False, "salt": "must-never-appear", "min_depth": 10, "case_counts": str(run / "cases.csv")}))
    return {"run": run, "results": res, "table": table, "sim": sim}
