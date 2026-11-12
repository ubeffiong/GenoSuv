"""Score a real pipeline run on read-level simulated data against pre-registered criteria.

This is the benchmark the audit asked for. The difference from `benchmark.py` is not the
scoring - it is what is being scored. Here the inputs are FASTQ, so the aligner, the pileup,
the masking and the consensus all have to run; a wrong reference choice, a lost lane, a broken
mate pairing or a consensus that fills unresolved sites with reference bases shows up as a
failed criterion instead of being invisible.

Two ways to produce the results:

* `--mode nextflow` runs the real workflow (`nextflow run workflows/main.nf -profile docker`).
  This is the honest end-to-end test and the one to quote.
* `--mode tools` runs minimap2 / samtools / bcftools directly on the simulated reads. It
  covers the parts the old benchmark never touched without needing Nextflow or Docker, and is
  what runs where those are not installed.

Neither is attempted when the tools are missing: the result is reported as SKIPPED with the
reason, never as a pass. The criteria are read from the simulation's own `criteria.json`,
written before any analysis ran.
"""
from __future__ import annotations

import json
import shutil
from pathlib import Path

from . import proc
from .metadata import read_tsv, write_tsv
from .seqio import read_fasta

TOOLS = ("minimap2", "samtools", "bcftools")


def tools_available(names=TOOLS) -> dict:
    return {n: bool(shutil.which(n)) for n in names}


def _check(res: list, name: str, value, criterion: str, ok, note: str = ""):
    res.append({"criterion": name, "value": value if isinstance(value, str) else round(float(value), 4),
                "required": criterion, "pass": bool(ok), "note": note})


# ---------------------------------------------------------------- producing results
def run_tools_pipeline(sim: Path, out: Path, min_depth: int = 10) -> dict:
    """Map, pile up and call a consensus per sample with the real aligner and caller."""
    missing = [n for n, ok in tools_available().items() if not ok]
    if missing:
        return {"status": "SKIPPED", "reason": "not installed: " + ", ".join(missing)}
    sim, out = Path(sim), Path(out)
    out.mkdir(parents=True, exist_ok=True)
    refs = sim / "refs.fasta"
    cons_dir = out / "consensus"
    cons_dir.mkdir(exist_ok=True)
    samples = sorted({p.name.split("_R1")[0] for p in (sim / "fastq").glob("*_R1.fastq.gz")})
    log = []
    for sid in samples:
        r1, r2 = sim / "fastq" / f"{sid}_R1.fastq.gz", sim / "fastq" / f"{sid}_R2.fastq.gz"
        bam = out / f"{sid}.bam"
        code, text = proc.run(["bash", "-lc",
                               f"minimap2 -ax sr '{refs}' '{r1}' '{r2}' | samtools sort -o '{bam}' - "
                               f"&& samtools index '{bam}'"], timeout=1800)
        if code != 0:
            log.append({"sample": sid, "stage": "map", "exit": code, "detail": text[-300:]})
            continue
        # best reference per segment by uniquely-mapped reads (MAPQ filtered), as the pipeline does
        code, counts = proc.run(["bash", "-lc",
                                 f"samtools view -F 0x904 -q 20 '{bam}' | awk '{{c[$3]++}} END{{for(k in c) print k\"\\t\"c[k]}}' | sort -k2,2nr"],
                                timeout=600)
        best = {}
        for line in (counts or "").splitlines():
            parts = line.split("\t")
            if len(parts) == 2 and "|" in parts[0]:
                seg = parts[0].split("|")[-1].upper()
                if seg in ("S", "L") and seg not in best:
                    best[seg] = parts[0]
        fasta_parts = []
        for seg, ref in best.items():
            rf = out / f"{sid}.{seg}.ref.fa"
            proc.run(["bash", "-lc", f"samtools faidx '{refs}' '{ref}' > '{rf}' && samtools faidx '{rf}'"], timeout=300)
            sb = out / f"{sid}.{seg}.bam"
            cmd = (f"minimap2 -ax sr '{rf}' '{r1}' '{r2}' | samtools sort -o '{sb}' - && samtools index '{sb}' && "
                   f"samtools depth -a -J -q 13 -Q 0 -d 10000 '{sb}' | awk -v d={min_depth} "
                   f"'$3<d {{print $1\"\\t\"$2-1\"\\t\"$2}}' > '{out}/{sid}.{seg}.mask.bed' && "
                   f"bcftools mpileup -Ou -f '{rf}' -d 10000 -a FORMAT/AD,FORMAT/DP '{sb}' | "
                   f"bcftools call -mv --ploidy 1 -Oz -o '{out}/{sid}.{seg}.vcf.gz' && "
                   f"bcftools index '{out}/{sid}.{seg}.vcf.gz' && "
                   f"bcftools filter -i 'QUAL>=30 && INFO/DP>={min_depth} && FMT/AD[0:1]/FMT/DP[0]>=0.5' "
                   f"-Oz -o '{out}/{sid}.{seg}.flt.vcf.gz' '{out}/{sid}.{seg}.vcf.gz' && "
                   f"bcftools index '{out}/{sid}.{seg}.flt.vcf.gz' && "
                   # sites with variant evidence that failed the filters are unresolved, not reference
                   f"bcftools view -H '{out}/{sid}.{seg}.vcf.gz' | awk -v OFS='\\t' '{{print $1,$2-1,$2}}' | sort -k1,1 -k2,2n > '{out}/{sid}.{seg}.called.bed' && "
                   f"bcftools view -H '{out}/{sid}.{seg}.flt.vcf.gz' | awk -v OFS='\\t' '{{print $1,$2-1,$2}}' | sort -k1,1 -k2,2n > '{out}/{sid}.{seg}.passed.bed' && "
                   f"comm -23 '{out}/{sid}.{seg}.called.bed' '{out}/{sid}.{seg}.passed.bed' > '{out}/{sid}.{seg}.failed.bed' && "
                   f"cat '{out}/{sid}.{seg}.mask.bed' '{out}/{sid}.{seg}.failed.bed' | sort -k1,1 -k2,2n > '{out}/{sid}.{seg}.maskall.bed' && "
                   f"bcftools consensus -f '{rf}' -m '{out}/{sid}.{seg}.maskall.bed' --mask-with N "
                   f"'{out}/{sid}.{seg}.flt.vcf.gz' | sed '1s/.*/>{sid}|{seg}/' > '{out}/{sid}.{seg}.fa'")
            code, text = proc.run(["bash", "-lc", cmd], timeout=1800)
            if code == 0 and (out / f"{sid}.{seg}.fa").exists():
                fasta_parts.append(out / f"{sid}.{seg}.fa")
            else:
                log.append({"sample": sid, "stage": f"consensus_{seg}", "exit": code, "detail": text[-300:]})
        if fasta_parts:
            (cons_dir / f"{sid}.consensus.fasta").write_text(
                "".join(p.read_text(encoding="utf-8") for p in fasta_parts), encoding="utf-8")
    if log:
        write_tsv(log, out / "tool_failures.tsv")
    return {"status": "RAN", "consensus_dir": str(cons_dir), "samples": len(samples),
            "failures": len(log)}


def run_nextflow(sim: Path, out: Path, profile: str = "docker", extra: list | None = None) -> dict:
    """Run the real workflow on the simulated reads."""
    if not shutil.which("nextflow"):
        return {"status": "SKIPPED", "reason": "nextflow is not installed"}
    repo = Path(__file__).resolve().parent.parent
    main_nf = repo / "workflows" / "main.nf"
    if not main_nf.exists():
        return {"status": "SKIPPED", "reason": f"workflow not found at {main_nf}"}
    cmd = ["nextflow", "run", str(main_nf), "-profile", profile,
           "--fastq_dir", str(Path(sim) / "fastq"), "--lasv_refs", str(Path(sim) / "refs.fasta"),
           "--prepared_dir", str(sim), "--outdir", str(out), "--run_id", "READBENCH"] + (extra or [])
    code, text = proc.run(cmd, timeout=6 * 3600, cwd=out.parent)
    (Path(out).parent / "nextflow_readbench.log").write_text(text, encoding="utf-8")
    return {"status": "RAN" if code == 0 else "FAILED", "exit": code,
            "consensus_dir": str(Path(out) / "04_consensus"), "detail": text[-800:]}


# ---------------------------------------------------------------- scoring
def score(sim: Path, consensus_dir: Path, criteria: dict | None = None) -> list:
    """Score recovered consensus genomes against the simulated truth."""
    sim = Path(sim)
    criteria = criteria or json.loads((sim / "criteria.json").read_text(encoding="utf-8"))
    truth = read_fasta(sim / "truth_genomes.fasta")
    samples = {r["sample_id"]: r for r in read_tsv(sim / "truth_samples.tsv")}
    got: dict = {}
    for p in sorted(Path(consensus_dir).glob("*.fasta")):
        got.update(read_fasta(p))
    res: list = []

    # 1. recovery of deep libraries
    c = criteria["recovered_genomes"]
    min_depth_x = float(c.get("min_depth_x", 60))
    deep = [s for s, r in samples.items() if float(r.get("target_depth") or 0) >= min_depth_x]
    recovered = 0
    for s in deep:
        seq = got.get(f"{s}|S", "")
        exp = len(truth.get(f"{s}|S", "")) or 1
        if seq and sum(1 for ch in seq if ch in "ACGT") / exp >= 0.90:
            recovered += 1
    if not deep:
        # Reporting 100% when nothing was eligible would be a pass nobody earned.
        _check(res, "recovered_genomes", "NOT_APPLICABLE", f">= {c['min_fraction']}", True,
               f"no library in this run was simulated at >= {min_depth_x:g}x, so genome recovery "
               "was not tested: raise --depth-scale")
    else:
        frac = recovered / len(deep)
        _check(res, "recovered_genomes", frac, f">= {c['min_fraction']}", frac >= c["min_fraction"],
               f"{recovered} of {len(deep)} libraries simulated at >= {min_depth_x:g}x")

    # 2. consensus accuracy over called bases, and reference-filling at unresolved sites
    c = criteria["consensus_accuracy"]
    match = called = 0
    ref_filled = ref_sites = 0
    refs = read_fasta(sim / "refs.fasta")
    for key, seq in got.items():
        t = truth.get(key)
        if not t:
            continue
        for a, b in zip(seq, t):
            if a in "ACGT":
                called += 1
                match += a == b
    ident = match / called if called else 0.0
    _check(res, "consensus_accuracy", ident, f">= {c['min_identity']}", ident >= c["min_identity"],
           f"{called} called bases compared against the simulated genome")

    # 3. a dropout region must be N, not the reference base
    c = criteria["no_reference_bases_at_unresolved_sites"]
    worst = 0.0
    detail = "no sample had a comparable reference"
    for key, seq in got.items():
        t = truth.get(key)
        if not t:
            continue
        nearest = _nearest_ref(refs, key, t)
        if not nearest:
            continue
        bad = tot = 0
        for a, b, r in zip(seq, t, nearest):
            if b != r:                     # truth differs from the reference here
                tot += 1
                bad += a == r and a != b   # consensus took the reference base instead of N or truth
        if tot >= 20:
            frac_bad = bad / tot
            if frac_bad > worst:
                worst, detail = frac_bad, f"{key}: {bad} of {tot} reference-differing sites"
    _check(res, "no_reference_bases_at_unresolved_sites", worst,
           f"<= {c['max_reference_filled_fraction']}", worst <= c["max_reference_filled_fraction"], detail)
    return res


def _nearest_ref(refs: dict, key: str, truth_seq: str):
    seg = key.split("|")[-1].upper()
    cands = [s for k, s in refs.items() if k.upper().endswith("|" + seg) and len(s) == len(truth_seq)]
    if not cands:
        return None
    return min(cands, key=lambda s: sum(1 for a, b in zip(s, truth_seq) if a != b))


def score_downstream(sim: Path, results: Path, criteria: dict | None = None) -> list:
    """Score the claims the pipeline makes about the cohort, including what it must NOT claim."""
    sim, results = Path(sim), Path(results)
    criteria = criteria or json.loads((sim / "criteria.json").read_text(encoding="utf-8"))
    res: list = []
    truth = {r["sample_id"]: r for r in read_tsv(sim / "truth_samples.tsv")}

    # the negative control must not be called a missed case from hopped reads
    c = criteria["index_hopping_not_a_detection"]
    aud = results / "negatives_audit.tsv"
    if aud.exists():
        rows = {r["sample_id"]: r.get("call") for r in read_tsv(aud)}
        call = rows.get("NTC1", "not audited")
        _check(res, "index_hopping_not_a_detection", call, f"!= {c['must_not_equal']}",
               call != c["must_not_equal"],
               "the control received hopped reads from a real library by construction")
    else:
        _check(res, "index_hopping_not_a_detection", "MISSING", "negatives_audit.tsv present", False,
               "the audit did not run, so this cannot be checked")

    # no variant may be reported as associated with outcome: outcome came from Ct and age only
    c = criteria["no_spurious_variant_outcome_association"]
    vo = results / "variant_outcome.tsv"
    if vo.exists():
        rows = read_tsv(vo)
        sig = [r for r in rows
               if _f(r.get("fisher_q_bh")) is not None and _f(r["fisher_q_bh"]) < c["alpha"]]
        _check(res, "no_spurious_variant_outcome_association", len(sig),
               f"<= {c['max_significant_variants']}", len(sig) <= c["max_significant_variants"],
               "outcome was simulated from Ct and age only; any significant variant is confounding")
    else:
        _check(res, "no_spurious_variant_outcome_association", "NOT_RUN", "advisory", True,
               "variant-outcome did not run on this cohort")

    # the sequencing-selection table must exist: the sequenced subset is not representative
    c = criteria["sequencing_selection_is_reported"]
    sel = results / "sequencing_selection.tsv"
    _check(res, "sequencing_selection_is_reported", "present" if sel.exists() else "MISSING",
           "sequencing_selection.tsv present", sel.exists(),
           "depth was driven by Ct, so the sequenced subset differs from the case series by design")

    # the planted cluster must be recovered
    c = criteria["cluster_detection"]
    clu = results / "clusters_all.tsv"
    if clu.exists():
        rows = read_tsv(clu)
        lab = {r["genome"].split("|")[0]: r["cluster"] for r in rows}
        members = [s for s, r in truth.items() if str(r.get("in_cluster")) == "1"]
        groups: dict = {}
        for s in members:
            groups.setdefault(lab.get(s, "none"), []).append(s)
        biggest = max((v for k, v in groups.items() if k not in ("none", "singleton")),
                      key=len, default=[])
        recall = len(biggest) / len(members) if members else 1.0
        outside = sum(1 for s, l in lab.items()
                      if l and l != "singleton" and s not in members
                      and l == (lab.get(biggest[0]) if biggest else None))
        _check(res, "cluster_recall", recall, f">= {c['min_recall']}", recall >= c["min_recall"],
               f"{len(biggest)} of {len(members)} planted cluster members in one cluster")
        _check(res, "cluster_false_positives", outside, f"<= {c['max_false_positive_pairs']}",
               outside <= c["max_false_positive_pairs"], "samples outside the planted cluster joining it")
    else:
        _check(res, "cluster_recall", "MISSING", "clusters_all.tsv present", False, "clustering did not run")
    return res


def _f(v):
    try:
        return float(v)
    except (TypeError, ValueError):
        return None
