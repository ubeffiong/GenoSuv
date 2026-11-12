"""Generate docs/tutorial.ipynb (runs the simulated-outbreak tutorial; needs only the standard library + genosuv)."""
import json
from pathlib import Path

C = []


def md(t):
    C.append({"cell_type": "markdown", "metadata": {}, "source": t.strip("\n").splitlines(True)})


def code(t):
    C.append({"cell_type": "code", "metadata": {}, "execution_count": None, "outputs": [],
              "source": t.strip("\n").splitlines(True)})


md("""# GenoSuv tutorial: genomic surveillance on a simulated Lassa outbreak
All data are synthetic with a known truth (`truth.tsv`), so every result can be checked. Passing here shows the code
recovers planted signals, not that real data behave the same. Run from the repository root.""")
code('''import csv, subprocess, sys, tempfile
from pathlib import Path
W = Path(tempfile.mkdtemp(prefix="genosuv_tutorial_"))
def gs(*args):
    """Run a genosuv command and show its summary line(s)."""
    r = subprocess.run([sys.executable, "-m", "genosuv.cli", *map(str, args)], capture_output=True, text=True)
    print(r.stdout.strip()[-600:] or r.stderr.strip()[-600:])
    r.check_returncode()
def rows(p):
    return list(csv.DictReader(open(p), delimiter="\\t"))
sim, out = W / "sim", W / "out"
print("working in", W)''')
md("## 1. Simulate an outbreak and look at the planted truth")
code('''gs("simulate", "--outdir", sim)
truth = rows(sim / "truth.tsv")
from collections import Counter
print(Counter((r["result"], r["true_lasv"]) for r in truth))
print("reassortants:", [r["sample_id"] for r in truth if r["reassortant"] == "1"])''')
md("## 2. Prepare the run: SampleSheet check and ID reconciliation")
code('''gs("prepare", "--run-dir", sim, "--samplesheet", sim / "SampleSheet.csv", "--metadata", sim / "metadata.xlsx", "--outdir", out / "prepare")
print((out / "prepare" / "samplesheet_issues.txt").read_text())''')
md("## 3. Genomes, lineages, assays, GPC")
code('''gs("consensus-qc", sim / "consensus.fasta", "--out", out / "cqc.tsv")
gs("lineage", sim / "consensus.fasta", "--refs", sim / "refs.fasta", "--out", out / "lin.tsv")
gs("assays", sim / "consensus.fasta", "--assays", sim / "assays.tsv", "--outdir", out / "assays")
gs("gpc", sim / "consensus.fasta", "--ref-protein", sim / "ref_gpc.faa", "--epitopes", sim / "epitopes.tsv", "--outdir", out / "gpc")
gs("summarize", "--metadata", out / "prepare" / "metadata.clean.tsv", "--crosswalk", out / "prepare" / "crosswalk.tsv",
   "--consensus-qc", out / "cqc.tsv", "--lineage", out / "lin.tsv", "--assay-summary", out / "assays" / "assay_summary.tsv",
   "--mapstats", sim / "mapstats.tsv", "--run-id", "SIM", "--out", out / "table.tsv")''')
md("""## 4. Questions the data can answer
**Exercise:** before running each cell, write down what you expect.""")
code('''gs("ct-mismatch", out / "table.tsv", out / "assays" / "assay_summary.tsv", "--out", out / "ct_mismatch.tsv")
print([ (r["assay"], r["median_ct_with_mismatch"], r["median_ct_without"]) for r in rows(out / "ct_mismatch.tsv")][:1])''')
code('''gs("negatives-audit", out / "table.tsv", "--mapstats", sim / "mapstats.tsv", "--ntc", "NTC1", "--out", out / "neg.tsv")
aud = {r["sample_id"]: r["call"] for r in rows(out / "neg.tsv")}
t = {r["sample_id"]: r for r in truth}
print("flagged:", sorted(s for s, c in aud.items() if c != "NO_LASV_EVIDENCE"))
print("truth  :", sorted(s for s in aud if t[s]["true_lasv"] == "1"))''')
code('''gs("variant-outcome", out / "gpc" / "gpc_mutations.tsv", out / "table.tsv", "--out", out / "vo.tsv")
for r in rows(out / "vo.tsv")[:3]:
    print(r["variant"], "Fisher q =", r["fisher_q_bh"], "adjusted OR =", r["adj_odds_ratio"])''')
md("""## 5. Benchmark everything against truth
31 checks run on the same simulation and are scored in `benchmark.html`.""")
code('''gs("benchmark", "--simdir", sim, "--outdir", W / "bench")
res = rows(W / "bench" / "benchmark.tsv")
print(sum(r["pass"] == "True" for r in res), "/", len(res), "checks passed")''')
md("""## Cautions
Detection is not causation; a mismatch is a hypothesis; closeness is not transmission; outcome associations are
descriptive; reassortment/recombination tools are screens; forecasting is exploratory.""")

nb = {"cells": C, "metadata": {"kernelspec": {"display_name": "Python 3", "language": "python", "name": "python3"},
                               "language_info": {"name": "python"}}, "nbformat": 4, "nbformat_minor": 5}
out = Path(__file__).resolve().parents[1] / "docs" / "tutorial.ipynb"
out.write_text(json.dumps(nb, indent=1))
print("wrote", out)
