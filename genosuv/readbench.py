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
import os
import shutil
import sys
from pathlib import Path

from . import paths, proc
from .metadata import read_tsv, write_tsv
from .seqio import read_fasta

TOOLS = ("minimap2", "samtools", "bcftools")
IS_WIN = os.name == "nt"
# Where the project's own installer puts Nextflow and its JDK inside the distribution.
WSL_PATH_PREFIX = 'export JAVA_HOME="$HOME/tools/jdk"; export PATH="$JAVA_HOME/bin:$HOME/tools:$PATH"; '


def wsl_available() -> bool:
    if not IS_WIN or not shutil.which("wsl"):
        return False
    code, _ = proc.run(["wsl", "-e", "true"], timeout=60)
    return code == 0


def in_wsl(cmd: str, timeout: float = 120, cwd=None):
    """Run a shell command inside WSL with the project's tool paths exported."""
    prefix = WSL_PATH_PREFIX
    if cwd:
        wsl_cwd = paths.to_wsl(cwd)
        if wsl_cwd:
            prefix += f"cd '{wsl_cwd}' && "
    return proc.run(["wsl", "-e", "bash", "-lc", prefix + cmd], timeout=timeout)


def tools_available(names=TOOLS) -> dict:
    """Where each tool can be found: 'host', 'wsl', or '' when it is nowhere.

    On Windows the analysis tools are not on the Windows PATH by design - this project runs
    them inside WSL (and inside the container). Looking only at the host PATH reported
    "not installed" for tools that were installed all along, and turned a runnable benchmark
    into a skip."""
    out = {}
    have_wsl = wsl_available()
    for n in names:
        if shutil.which(n):
            out[n] = "host"
            continue
        if have_wsl:
            code, _ = in_wsl(f"command -v {n}", timeout=90)
            out[n] = "wsl" if code == 0 else ""
        else:
            out[n] = ""
    return out


def prepare_inputs(sim: Path, log=print) -> dict:
    """Make the simulated run usable as pipeline input (`genosuv ingest`).

    The workflow wants a prepared directory (metadata.clean.tsv + crosswalk.tsv) and a reads
    directory; the simulator writes raw FASTQ and a laboratory-style metadata table, which is
    the point - the preparation stage has to run too."""
    sim = Path(sim)
    prep = sim / "prepared"
    if (prep / "prepare" / "metadata.clean.tsv").exists():
        return {"status": "ALREADY_PREPARED", "prepared_dir": str(prep / "prepare"),
                "fastq_dir": str(prep / "reads")}
    code, text = proc.run([sys.executable, "-m", "genosuv", "ingest",
                           "--input", str(sim / "fastq"), "--metadata", str(sim / "metadata.tsv"),
                           "--outdir", str(prep), "--link", "symlink"], timeout=3600)
    if code != 0 or not (prep / "prepare" / "metadata.clean.tsv").exists():
        return {"status": "FAILED", "exit": code, "detail": text[-600:]}
    log(f"prepared inputs: {prep}")
    return {"status": "PREPARED", "prepared_dir": str(prep / "prepare"),
            "fastq_dir": str(prep / "reads")}


def _p(use_wsl: bool, path) -> str:
    """A path as the shell that will run the command sees it.

    Resolved to absolute first: a relative path means nothing once the command runs inside
    WSL from a different working directory, and translating one is refused by design."""
    path = Path(path).resolve()
    if not use_wsl:
        return str(path)
    w = paths.to_wsl(path)
    if w is None:
        raise ValueError(f"{path} cannot be reached from WSL (a network share?): "
                         "move the run to a local disk")
    return w


def _sh(use_wsl: bool, cmd: str, timeout: float = 600):
    """Run a shell pipeline, inside WSL when that is where the tools are."""
    if use_wsl:
        return in_wsl(cmd, timeout=timeout)
    return proc.run(["bash", "-lc", cmd], timeout=timeout)


def _check(res: list, name: str, value, criterion: str, ok, note: str = "", evaluated: bool = True):
    """`evaluated=False` marks a criterion that could not be tested (nothing eligible, the step did
    not run, the scorer has no implementation for it). It does not fail the run, but it is never
    counted as met: the summary reports how many criteria were actually tested."""
    res.append({"criterion": name, "value": value if isinstance(value, str) else round(float(value), 4),
                "required": criterion, "pass": bool(ok), "evaluated": bool(evaluated), "note": note})


# ---------------------------------------------------------------- producing results
def run_tools_pipeline(sim: Path, out: Path, min_depth: int = 10) -> dict:
    """Map, pile up and call a consensus per sample with the real aligner and caller."""
    where = tools_available()
    missing = [n for n, w in where.items() if not w]
    if missing:
        return {"status": "SKIPPED",
                "reason": "not installed (checked the Windows PATH and WSL): " + ", ".join(missing),
                "found": where}
    use_wsl = any(w == "wsl" for w in where.values())
    if use_wsl and any(w == "host" for w in where.values()):
        return {"status": "SKIPPED",
                "reason": "the tools are split between Windows and WSL (" +
                          ", ".join(f"{k}={v}" for k, v in where.items()) +
                          "): install them all in one place, or use --mode nextflow",
                "found": where}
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
        code, text = _sh(use_wsl,
                         f"minimap2 -ax sr '{_p(use_wsl, refs)}' '{_p(use_wsl, r1)}' '{_p(use_wsl, r2)}' "
                         f"| samtools sort -o '{_p(use_wsl, bam)}' - && samtools index '{_p(use_wsl, bam)}'",
                         timeout=1800)
        if code != 0:
            log.append({"sample": sid, "stage": "map", "exit": code, "detail": text[-300:]})
            continue
        # best reference per segment by uniquely-mapped reads (MAPQ filtered), as the pipeline does
        code, counts = _sh(use_wsl,
                           f"samtools view -F 0x904 -q 20 '{_p(use_wsl, bam)}' | "
                           f"awk '{{c[$3]++}} END{{for(k in c) print k\"\\t\"c[k]}}' | sort -k2,2nr",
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
            _sh(use_wsl, f"samtools faidx '{_p(use_wsl, refs)}' '{ref}' > '{_p(use_wsl, rf)}' "
                         f"&& samtools faidx '{_p(use_wsl, rf)}'", timeout=300)
            sb = out / f"{sid}.{seg}.bam"
            rfw, sbw, outw = _p(use_wsl, rf), _p(use_wsl, sb), _p(use_wsl, out)
            r1w, r2w = _p(use_wsl, r1), _p(use_wsl, r2)
            cmd = (f"minimap2 -ax sr '{rfw}' '{r1w}' '{r2w}' | samtools sort -o '{sbw}' - && samtools index '{sbw}' && "
                   f"samtools depth -a -J -q 13 -Q 0 -d 10000 '{sbw}' | awk -v d={min_depth} "
                   f"'$3<d {{print $1\"\\t\"$2-1\"\\t\"$2}}' > '{outw}/{sid}.{seg}.mask.bed' && "
                   f"bcftools mpileup -Ou -f '{rfw}' -d 10000 -a FORMAT/AD,FORMAT/DP '{sbw}' | "
                   f"bcftools call -mv --ploidy 1 -Oz -o '{outw}/{sid}.{seg}.vcf.gz' && "
                   f"bcftools index '{outw}/{sid}.{seg}.vcf.gz' && "
                   f"bcftools filter -i 'QUAL>=30 && INFO/DP>={min_depth} && FMT/AD[0:1]/FMT/DP[0]>=0.5' "
                   f"-Oz -o '{outw}/{sid}.{seg}.flt.vcf.gz' '{outw}/{sid}.{seg}.vcf.gz' && "
                   f"bcftools index '{outw}/{sid}.{seg}.flt.vcf.gz' && "
                   # sites with variant evidence that failed the filters are unresolved, not reference
                   f"bcftools view -H '{outw}/{sid}.{seg}.vcf.gz' | awk -v OFS='\\t' '{{print $1,$2-1,$2}}' | sort -k1,1 -k2,2n > '{outw}/{sid}.{seg}.called.bed' && "
                   f"bcftools view -H '{outw}/{sid}.{seg}.flt.vcf.gz' | awk -v OFS='\\t' '{{print $1,$2-1,$2}}' | sort -k1,1 -k2,2n > '{outw}/{sid}.{seg}.passed.bed' && "
                   f"comm -23 '{outw}/{sid}.{seg}.called.bed' '{outw}/{sid}.{seg}.passed.bed' > '{outw}/{sid}.{seg}.failed.bed' && "
                   f"cat '{outw}/{sid}.{seg}.mask.bed' '{outw}/{sid}.{seg}.failed.bed' | sort -k1,1 -k2,2n > '{outw}/{sid}.{seg}.maskall.bed' && "
                   f"bcftools consensus -f '{rfw}' -m '{outw}/{sid}.{seg}.maskall.bed' --mask-with N "
                   f"'{outw}/{sid}.{seg}.flt.vcf.gz' | sed '1s/.*/>{sid}|{seg}/' > '{outw}/{sid}.{seg}.fa'")
            code, text = _sh(use_wsl, cmd, timeout=1800)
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


def run_nextflow(sim: Path, out: Path, profile: str = "docker", extra: list | None = None,
                 log=print) -> dict:
    """Run the real workflow on the simulated reads.

    On Windows this goes through WSL, because that is where this project installs Nextflow,
    Java and Docker: checking the Windows PATH alone reported "nextflow is not installed" on a
    machine that had it."""
    sim, out = Path(sim), Path(out)
    where = tools_available(["nextflow"])["nextflow"]
    if not where:
        return {"status": "SKIPPED", "reason": "nextflow was not found on the Windows PATH or in WSL"}
    use_wsl = where == "wsl"
    repo = Path(__file__).resolve().parent.parent
    main_nf = repo / "workflows" / "main.nf"
    if not main_nf.exists():
        return {"status": "SKIPPED", "reason": f"workflow not found at {main_nf}"}

    prep = prepare_inputs(sim, log=log)
    if prep["status"] == "FAILED":
        return {"status": "FAILED", "reason": "could not prepare the simulated run as pipeline input",
                "detail": prep.get("detail", "")}
    out.mkdir(parents=True, exist_ok=True)
    # -ansi-log is an option of `nextflow run`, not of nextflow itself: before the
    # subcommand it is rejected outright.
    args = ["run", _p(use_wsl, main_nf), "-ansi-log", "false", "-profile", profile,
            "--fastq_dir", _p(use_wsl, prep["fastq_dir"]),
            "--lasv_refs", _p(use_wsl, sim / "refs.fasta"),
            "--prepared_dir", _p(use_wsl, prep["prepared_dir"]),
            "--outdir", _p(use_wsl, out), "--run_id", "READBENCH"] + (extra or [])
    if use_wsl:
        # The work directory must be on a native Linux path. Under /mnt/c, Docker Desktop
        # rewrites the bind mount and the task cannot find its own .command.run (exit 127);
        # file locking there has failed before too. tools/smoke_test.sh uses $HOME for the
        # same reason. Published outputs still go to the Windows side, where they are scored.
        work = "$HOME/.genosuv/nfwork/readbench"
        quoted = " ".join(f"'{a}'" if " " in str(a) else str(a) for a in args)
        code, text = in_wsl(f"mkdir -p {work} && cd $HOME && nextflow {quoted} -w {work}",
                            timeout=6 * 3600)
    else:
        code, text = proc.run(["nextflow", *args], timeout=6 * 3600, cwd=out.parent)
    (out.parent / "nextflow_readbench.log").write_text(text, encoding="utf-8")
    return {"status": "RAN" if code == 0 else "FAILED", "exit": code, "ran_in": "wsl" if use_wsl else "host",
            "consensus_dir": str(out / "04_consensus"), "summary_dir": str(out / "11_summary"),
            "detail": text[-1500:]}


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

    # 0. the consensus records must be the ones the truth describes. Every later check silently
    # skipped a record whose id was not in the truth, so a renamed record scored as 'nothing
    # called' (accuracy 0) or, worse, as 'nothing comparable' (a pass).
    matched = [k for k in got if k in truth]
    unmatched = [k for k in got if k not in truth]
    covered = len(matched) / len(truth) if truth else 0.0
    _check(res, "consensus_ids_match_truth", covered, ">= 0.5 of truth records have a consensus record",
           bool(matched) and covered >= 0.5,
           (f"{len(matched)} of {len(truth)} truth records found" if matched else
            "no consensus record matches a truth id (expected '<sample>|S' / '<sample>|L'); "
            f"first unmatched: {unmatched[:3]}" if got else "no consensus records were produced"))
    wrong_len = [k for k in matched if len(got[k]) != len(truth[k])]
    _check(res, "consensus_length_matches_truth", len(wrong_len), "== 0", not wrong_len,
           "the simulated genomes carry substitutions only, so a different length is a false indel: "
           + (", ".join(wrong_len[:3]) if wrong_len else "none"))

    # 1. recovery of deep libraries, on BOTH segments
    c = criteria["recovered_genomes"]
    min_depth_x = float(c.get("min_depth_x", 60))
    min_called = float(c.get("min_called_fraction", 0.90))
    deep = [s_ for s_, r in samples.items() if float(r.get("target_depth") or 0) >= min_depth_x]
    for seg, name in (("S", "recovered_genomes"), ("L", "recovered_genomes_L")):
        have = [s_ for s_ in deep if f"{s_}|{seg}" in truth]
        if not have:
            if seg == "S":
                _check(res, name, "NOT_APPLICABLE", f">= {c['min_fraction']}", True,
                       f"no library in this run was simulated at >= {min_depth_x:g}x, so genome recovery "
                       "was not tested: raise --depth-scale", evaluated=False)
            continue
        recovered = 0
        for s_ in have:
            seq = got.get(f"{s_}|{seg}", "")
            exp = len(truth.get(f"{s_}|{seg}", "")) or 1
            if seq and sum(1 for ch in seq if ch in "ACGT") / exp >= min_called:
                recovered += 1
        frac = recovered / len(have)
        _check(res, name, frac, f">= {c['min_fraction']}", frac >= c["min_fraction"],
               f"{recovered} of {len(have)} {seg}-segment libraries simulated at >= {min_depth_x:g}x "
               f"had >= {min_called:.0%} of bases called")

    # 2. consensus accuracy over called bases, and reference-filling at unresolved sites
    c = criteria["consensus_accuracy"]
    match = called = 0
    refs = read_fasta(sim / "refs.fasta")
    for key in matched:
        for a_, b_ in zip(got[key], truth[key]):
            if a_ in "ACGT":
                called += 1
                match += a_ == b_
    ident = match / called if called else 0.0
    _check(res, "consensus_accuracy", ident, f">= {c['min_identity']}", ident >= c["min_identity"],
           f"{called} called bases compared against the simulated genome" if called else
           "no called base could be compared: a consensus of all N (or no matching record) is not accurate")

    # 3. a dropout region must be N, not the reference base
    c = criteria["no_reference_bases_at_unresolved_sites"]
    worst, detail, evaluated = 0.0, "", 0
    for key in matched:
        seq, t = got[key], truth[key]
        nearest = _nearest_ref(refs, key, t)
        if not nearest:
            continue
        bad = tot = 0
        for a_, b_, r_ in zip(seq, t, nearest):
            if b_ != r_:                    # truth differs from the reference here
                tot += 1
                bad += a_ == r_ and a_ != b_    # consensus took the reference base instead of N or truth
        if tot >= 20:
            evaluated += 1
            frac_bad = bad / tot
            if frac_bad >= worst:
                worst, detail = frac_bad, f"{key}: {bad} of {tot} reference-differing sites"
    if evaluated:
        _check(res, "no_reference_bases_at_unresolved_sites", worst,
               f"<= {c['max_reference_filled_fraction']}", worst <= c["max_reference_filled_fraction"],
               f"worst of {evaluated} genome(s): {detail}")
    else:
        # The old code passed here ('no sample had a comparable reference'): a consensus with the
        # wrong ids, a false indel or too few differing sites looked identical to a perfect one.
        _check(res, "no_reference_bases_at_unresolved_sites", "NOT_EVALUATED", f"<= {c['max_reference_filled_fraction']}",
               False, "no genome had >= 20 sites where the truth differs from its nearest reference and a "
                      "consensus of the same length to compare: nothing was tested")
    return res


def _nearest_ref(refs: dict, key: str, truth_seq: str):
    seg = key.split("|")[-1].upper()
    cands = [s for k, s in refs.items() if k.upper().endswith("|" + seg) and len(s) == len(truth_seq)]
    if not cands:
        return None
    return min(cands, key=lambda s: sum(1 for a, b in zip(s, truth_seq) if a != b))


def _find(results: Path, name: str):
    """Locate a published output anywhere under the results tree.

    The pipeline publishes to numbered directories (08_clusters, 11_summary,
    12_surveillance, 14_negatives_audit, ...). Looking in one directory found none of them
    and scored every downstream criterion as missing."""
    results = Path(results)
    direct = results / name
    if direct.exists():
        return direct
    return next((p for p in sorted(results.rglob(name)) if p.is_file()), None)


def score_downstream(sim: Path, results: Path, criteria: dict | None = None) -> list:
    """Score the claims the pipeline makes about the cohort, including what it must NOT claim."""
    sim, results = Path(sim), Path(results)
    criteria = criteria or json.loads((sim / "criteria.json").read_text(encoding="utf-8"))
    res: list = []
    truth = {r["sample_id"]: r for r in read_tsv(sim / "truth_samples.tsv")}

    # the negative control must not be called a missed case from hopped reads
    c = criteria["index_hopping_not_a_detection"]
    aud = _find(results, "negatives_audit.tsv")
    if aud:
        rows = {r["sample_id"]: r.get("call") for r in read_tsv(aud)}
        call = rows.get("NTC1")
        # 'not audited' and 'no mapping data' are not the same as 'audited and not called': the
        # criterion is only met when the control was actually assessed
        assessed = call not in (None, "", "NO_MAPPING_DATA")
        _check(res, "index_hopping_not_a_detection", call or "NTC1 not in the audit", f"assessed and != {c['must_not_equal']}",
               assessed and call != c["must_not_equal"],
               "the control received hopped reads from a real library by construction"
               + ("" if assessed else "; the control was not assessed, which is not a pass"))
    else:
        _check(res, "index_hopping_not_a_detection", "MISSING", "negatives_audit.tsv present", False,
               "the audit did not run, so this cannot be checked")

    # no variant may be reported as associated with outcome: outcome came from Ct and age only
    c = criteria["no_spurious_variant_outcome_association"]
    vo = _find(results, "variant_outcome.tsv")
    if vo:
        rows = read_tsv(vo)
        sig = [r for r in rows
               if _f(r.get("fisher_q_bh")) is not None and _f(r["fisher_q_bh"]) < c["alpha"]]
        _check(res, "no_spurious_variant_outcome_association", len(sig),
               f"<= {c['max_significant_variants']}", len(sig) <= c["max_significant_variants"],
               "outcome was simulated from Ct and age only; any significant variant is confounding")
    else:
        _check(res, "no_spurious_variant_outcome_association", "NOT_RUN", "advisory", True,
               "variant-outcome did not run on this cohort (the simulated genomes are random sequence with no "
               "ORF, so GPC extraction fails): this criterion was NOT tested", evaluated=False)

    # the sequencing-selection table must exist: the sequenced subset is not representative
    c = criteria["sequencing_selection_is_reported"]
    sel = _find(results, "sequencing_selection.tsv")
    _check(res, "sequencing_selection_is_reported", "present" if sel else "MISSING",
           "sequencing_selection.tsv present", bool(sel),
           "depth was driven by Ct, so the sequenced subset differs from the case series by design")

    # the planted cluster must be recovered
    c = criteria["cluster_detection"]
    clu = _find(results, "clusters_all.tsv")
    if clu:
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
               outside <= c["max_false_positive_pairs"],
               "SAMPLES outside the planted cluster that joined the planted cluster's label")
    else:
        _check(res, "cluster_recall", "MISSING", "clusters_all.tsv present", False, "clustering did not run")
    # criteria that are written down but that this scorer does not implement must be visible, not absent
    for name in ("lineage_assignment", "host_depletion"):
        if name in criteria:
            _check(res, name, "NOT_SCORED", f"see criteria.json ({name})", True,
                   "defined in criteria.json but this scorer has no implementation for it: NOT tested",
                   evaluated=False)
    return res


def _f(v):
    try:
        return float(v)
    except (TypeError, ValueError):
        return None
