"""De novo assembly for samples the reference-based consensus handled badly (optional step, off by default).

The normal route maps reads to a reference and edits it: it cannot reconstruct sequence that is too different from every
reference in the panel (reads fail to map, and the consensus is mostly N). For those samples the reads can be assembled
without a reference and the contigs placed against the panel afterwards.

What this module does, in order:
  decide()    does this sample need it? (`when` = divergent | all | never; divergent = a segment's completeness is below a
              threshold, or too few reads mapped)
  assemble()  SPAdes (--rnaviral when the installed version has it) or MEGAHIT; SPAdes falls back to MEGAHIT if it fails
  annotate()  minimap2 the contigs against the reference panel, pick the best contig per segment, report its length against the
              profile's expected length, the identity to the nearest reference and how much of that reference it covers

What it deliberately does NOT do: it never replaces the reference-based consensus and never puts an assembly into the tree on its
own. De novo genomes are written to their own files (`denovo_genomes.fasta`, `denovo_summary.tsv`) with a status for each, so a
person decides whether to use them. An assembly of a low-depth, probe-capture library can be chimeric, truncated or contaminated
by a related virus; the status column says how much of the nearest reference a contig covers, not whether it is right.
"""
from __future__ import annotations

import csv
import shutil
import subprocess
import tempfile
from pathlib import Path

from . import genomes, mapstats, pathogens
from .seqio import read_fasta, revcomp, write_fasta

WHEN = ("divergent", "all", "never")
ASSEMBLERS = ("spades", "megahit")
DENOVO_COLUMNS = ["sample", "segment", "status", "assembler", "contig", "contig_length", "expected_length", "length_fraction",
                  "nearest_reference", "identity_to_reference", "reference_coverage", "n_bases", "contigs_total",
                  "contigs_in_segment", "unplaced_contigs", "refbased_completeness", "note"]
DECISION_COLUMNS = ["sample", "decision", "when", "reasons", "min_completeness", "min_mapped", "mapped_fraction", "total_reads",
                    "segment_completeness"]


# ------------------------------------------------------------------ 1. who needs it
def _fasta_or_empty(path) -> dict:
    p = Path(path) if path else None
    if not p or not p.exists() or p.stat().st_size == 0:
        return {}
    return read_fasta(p)


def segment_completeness(consensus: dict, prof=None) -> dict:
    """{segment: completeness 0..1} for every segment the profile expects (a segment with no genome scores 0)."""
    prof = prof or pathogens.active()
    expected = prof.expected_lengths()
    best = {s: 0.0 for s in prof.segment_ids}
    for row in genomes.consensus_qc(consensus, expected):
        seg = row["segment"]
        if seg in best:
            best[seg] = max(best[seg], float(row["completeness"]))
    return best


def decide(sample: str, consensus: dict, flagstat: dict | None = None, when: str = "divergent", min_completeness: float = 0.9,
           min_mapped: float = 0.2, has_reads: bool = True, prof=None) -> dict:
    """Does this sample get a de novo assembly? Returns a row for denovo_decisions.tsv with the reasons spelled out."""
    if when not in WHEN:
        raise ValueError(f"denovo_when must be one of {', '.join(WHEN)}")
    comp = segment_completeness(consensus, prof)
    total = (flagstat or {}).get("total_reads", 0)
    mapped = (flagstat or {}).get("mapped_reads", 0)
    frac = round(mapped / total, 4) if total else None
    reasons, decision = [], "no"
    if when == "never":
        reasons.append("denovo_when is 'never'")
    elif not has_reads:
        reasons.append("no reads for this sample")
    elif when == "all":
        decision = "yes"
        reasons.append("denovo_when is 'all'")
    else:
        low = [f"{s} {c:.0%}" for s, c in comp.items() if c < min_completeness]
        if low:
            reasons.append(f"completeness below {min_completeness:.0%}: " + ", ".join(low))
        if frac is not None and frac < min_mapped:
            reasons.append(f"only {frac:.0%} of reads mapped (below {min_mapped:.0%})")
        decision = "yes" if reasons else "no"
        if not reasons:
            reasons.append("reference-based genome is complete enough and reads map")
    return {"sample": sample, "decision": decision, "when": when, "reasons": "; ".join(reasons), "min_completeness": min_completeness,
            "min_mapped": min_mapped, "mapped_fraction": "" if frac is None else frac, "total_reads": total,
            "segment_completeness": ",".join(f"{s}={c:.3f}" for s, c in comp.items())}


# ------------------------------------------------------------------ 2. assemble
def spades_has_rnaviral(exe: str = "spades.py", runner=subprocess.run) -> bool:
    try:
        r = runner([exe, "--help"], capture_output=True, text=True, timeout=60)
    except (OSError, subprocess.TimeoutExpired):
        return False
    return "--rnaviral" in (r.stdout or "") + (r.stderr or "")


def assembler_command(assembler: str, r1: str, r2: str | None, outdir: str, threads: int = 4, mem_gb: int = 8, rnaviral: bool = True) -> list:
    """Argument list (never a shell string) for one assembler run. `r2` None/empty = single-end."""
    if assembler == "spades":
        cmd = ["spades.py"] + (["--rnaviral"] if rnaviral else []) + ["-t", str(threads), "-m", str(mem_gb), "-o", outdir]
        return cmd + (["-1", r1, "-2", r2] if r2 else ["-s", r1])
    if assembler == "megahit":
        cmd = ["megahit", "-t", str(threads), "-o", outdir]
        return cmd + (["-1", r1, "-2", r2] if r2 else ["-r", r1])
    raise ValueError(f"unknown assembler '{assembler}' (use one of {', '.join(ASSEMBLERS)})")


def _contigs_path(assembler: str, outdir: Path) -> Path:
    return outdir / ("contigs.fasta" if assembler == "spades" else "final.contigs.fa")


COPY_LIMIT_BYTES = 6_000_000_000      # reads larger than this are used where they are (copying them would need more local disk than is safe)


def run_with_timeout(cmd, timeout_s=None, **kw):
    """subprocess.run that also kills the assembler's CHILD processes when the time is up (SPAdes starts several programs; killing only
    the first would leave them running for hours). A timeout returns exit code 124 with a note in stderr instead of raising."""
    import os
    import signal
    if not timeout_s:
        return subprocess.run(cmd, **kw)
    p = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, start_new_session=(os.name != "nt"))
    try:
        out, err = p.communicate(timeout=timeout_s)
    except subprocess.TimeoutExpired:
        try:
            if os.name != "nt":
                os.killpg(p.pid, signal.SIGKILL)
            else:
                p.kill()
        except OSError:
            pass
        try:
            out, err = p.communicate(timeout=30)
        except subprocess.TimeoutExpired:           # a process stuck in uninterruptible I/O ignores SIGKILL: give up waiting rather than hang with it
            out, err = "", ""
        return subprocess.CompletedProcess(cmd, 124, out or "", (err or "") + chr(10) + f"TIMED OUT after {int(timeout_s)} s and was stopped")
    return subprocess.CompletedProcess(cmd, p.returncode, out, err)


def assemble(r1: str, r2: str | None, workdir, assembler: str = "spades", threads: int = 4, mem_gb: int = 8, min_contig: int = 500,
             runner=subprocess.run, log=print, timeout_min: float = 0) -> dict:
    """Assemble one sample. Returns {contigs: {name: seq} (only >= min_contig), assembler, fallback_reason, log}.
    SPAdes that fails or returns nothing falls back to MEGAHIT; a failure of both returns no contigs (a reason, not an exception)."""
    workdir = Path(workdir)
    workdir.mkdir(parents=True, exist_ok=True)
    order = [assembler] + [a for a in ASSEMBLERS if a != assembler and a == "megahit"]
    reason = ""
    # The reads are copied once to local disk first. SPAdes reads its input again and again while it runs; on a Windows drive seen from WSL a single lost file
    # request then stalls it for ever, in a state that cannot be stopped. One sequential copy is far less exposed than hours of repeated reads.
    local_in = None
    if runner is subprocess.run and Path(r1).is_file():
        ins = [x for x in (r1, r2) if x and Path(x).is_file()]
        if sum(Path(x).stat().st_size for x in ins) <= COPY_LIMIT_BYTES:
            local_in = Path(tempfile.mkdtemp(prefix="gs_in_"))
            copied = []
            for x in ins:
                dst = local_in / Path(x).name
                shutil.copyfile(x, dst)
                copied.append(str(dst))
            r1 = copied[0]
            r2 = copied[1] if r2 and len(copied) > 1 else None
            log(f"denovo: reads copied to local disk ({sum(Path(x).stat().st_size for x in copied) / 1e6:.0f} MB)")
    try:
        return _assemble_with(order, r1, r2, workdir, threads, mem_gb, min_contig, runner, log, timeout_min)
    finally:
        if local_in:
            shutil.rmtree(local_in, ignore_errors=True)


def _assemble_with(order, r1, r2, workdir, threads, mem_gb, min_contig, runner, log, timeout_min) -> dict:
    reason = ""
    for asm in order:
        if shutil.which("spades.py" if asm == "spades" else "megahit") is None:
            reason = f"{asm} is not installed" + (f"; {reason}" if reason else "")
            log(f"denovo: {asm} not installed")
            continue
        # The assembler works on LOCAL disk (a fresh temporary folder), never on the run folder: that folder is often a Windows drive mounted into
        # WSL/Docker, where SPAdes' heavy small-file I/O can hang in an uninterruptible state that no timeout can kill. Only the contigs and the log
        # are copied back. A fresh folder also satisfies MEGAHIT (it refuses an existing output directory) and stops SPAdes silently resuming.
        scratch = Path(tempfile.mkdtemp(prefix="gs_asm_"))
        out = scratch / asm
        try:
            rv = asm == "spades" and spades_has_rnaviral(runner=runner)
            cmd = assembler_command(asm, r1, r2, str(out), threads, mem_gb, rnaviral=rv)
            log("denovo: " + " ".join(cmd))
            p = (run_with_timeout(cmd, timeout_min * 60) if (timeout_min and runner is subprocess.run) else runner(cmd, capture_output=True, text=True))
            (workdir / f"{asm}.log").write_text((p.stdout or "") + (p.stderr or ""), encoding="utf-8")
            cp = _contigs_path(asm, out)
            if p.returncode == 0 and cp.exists() and cp.stat().st_size:
                keep = workdir / asm
                if keep.exists():
                    shutil.rmtree(keep, ignore_errors=True)
                keep.mkdir(parents=True, exist_ok=True)
                shutil.copy2(cp, keep / cp.name)
                ctg = {k: v for k, v in read_fasta(keep / cp.name).items() if len(v) >= min_contig}
                if ctg:
                    return {"contigs": ctg, "assembler": asm + (" --rnaviral" if rv else ""), "fallback_reason": reason}
                reason = f"{asm} made no contig of {min_contig} bp or more" + (f"; {reason}" if reason else "")
            else:
                reason = (f"{asm} timed out after {timeout_min:g} min and was stopped" if p.returncode == 124 else f"{asm} failed (exit {p.returncode}); see {asm}.log") + (f"; {reason}" if reason else "")
        finally:
            shutil.rmtree(scratch, ignore_errors=True)
    return {"contigs": {}, "assembler": order[0], "fallback_reason": reason or "no assembler produced contigs"}


# ------------------------------------------------------------------ 3. place contigs on the reference panel
def parse_paf(text: str) -> list:
    rows = []
    for line in text.splitlines():
        f = line.split("\t")
        if len(f) < 12:
            continue
        rows.append({"q": f[0], "qlen": int(f[1]), "qs": int(f[2]), "qe": int(f[3]), "strand": f[4], "t": f[5], "tlen": int(f[6]),
                     "ts": int(f[7]), "te": int(f[8]), "match": int(f[9]), "alnlen": int(f[10])})
    return rows


def run_minimap2(contigs_fa: str, refs_fa: str, threads: int = 2, runner=subprocess.run) -> list:
    """-x asm20 is the preset for assemblies up to ~10% divergent; the smaller k and w let more distant contigs seed an alignment.
    Beyond roughly 15% nucleotide divergence a nucleotide aligner finds little: such a contig stays 'unplaced' rather than guessed."""
    cmd = ["minimap2", "-x", "asm20", "-k", "11", "-w", "5", "-c", "-N", "30", "-t", str(threads), refs_fa, contigs_fa]
    p = runner(cmd, capture_output=True, text=True)
    if p.returncode:
        raise RuntimeError("minimap2 failed: " + (p.stderr or "")[-300:])
    return parse_paf(p.stdout)


def _union(iv: list) -> int:
    n, end = 0, -1
    for s, e in sorted(iv):
        if e <= end:
            continue
        n += e - max(s, end)
        end = e
    return n


def ref_segment(rid: str, seq: str, prof) -> str:
    parts = rid.split("|")
    if len(parts) >= 3 and parts[2].upper() in {s.upper() for s in prof.segment_ids}:
        return next(s for s in prof.segment_ids if s.upper() == parts[2].upper())
    return prof.detect_segment(rid, seq)


def annotate(sample: str, contigs: dict, refs: dict, hits: list, assembler: str = "", min_cover: float = 0.5, prof=None,
             refbased: dict | None = None) -> tuple:
    """(summary rows, {`sample|SEG`: sequence}) from contigs and minimap2 hits. One row per expected segment."""
    prof = prof or pathogens.active()
    expected = prof.expected_lengths()
    seg_of = {rid: ref_segment(rid, seq, prof) for rid, seq in refs.items()}
    by_contig: dict = {}
    for h in hits:
        by_contig.setdefault(h["q"], []).append(h)
    placed: dict = {}                  # segment -> list of candidate dicts
    for cid, hs in by_contig.items():
        per_ref: dict = {}
        for h in hs:
            per_ref.setdefault(h["t"], []).append(h)
        # the reference this contig matches best (most aligned bases), and from that its segment
        ref, rh = max(per_ref.items(), key=lambda kv: sum(h["match"] for h in kv[1]))
        seg = seg_of.get(ref)
        if seg is None:
            continue
        aligned = sum(h["alnlen"] for h in rh)
        plus = sum(h["alnlen"] for h in rh if h["strand"] == "+")
        placed.setdefault(seg, []).append({
            "contig": cid, "ref": ref, "strand": "+" if plus * 2 >= aligned else "-", "match": sum(h["match"] for h in rh),
            "identity": sum(h["match"] for h in rh) / max(1, aligned), "ref_cov": _union([(h["ts"], h["te"]) for h in rh]) / max(1, rh[0]["tlen"]),
            "len": len(contigs[cid])})
    unplaced = len(contigs) - len({c["contig"] for v in placed.values() for c in v})
    rows, fasta = [], {}
    for seg in prof.segment_ids:
        cands = sorted(placed.get(seg, []), key=lambda c: (c["match"], c["len"]), reverse=True)
        ex = expected.get(seg) or 0
        base = {"sample": sample, "segment": seg, "assembler": assembler, "expected_length": ex or "", "contigs_total": len(contigs),
                "contigs_in_segment": len(cands), "unplaced_contigs": unplaced,
                "refbased_completeness": "" if refbased is None else round(refbased.get(seg, 0.0), 4)}
        if not cands:
            rows.append({**base, "status": "not_assembled", "contig": "", "contig_length": "", "length_fraction": "", "nearest_reference": "",
                         "identity_to_reference": "", "reference_coverage": "", "n_bases": "",
                         "note": "no contig aligned to a reference of this segment" + ("; assembly gave no contigs" if not contigs else "")})
            continue
        c = cands[0]
        seq = contigs[c["contig"]]
        if c["strand"] == "-":
            seq = revcomp(seq)
        lf = round(len(seq) / ex, 4) if ex else ""
        if c["ref_cov"] >= 0.9 and (not ex or 0.9 <= len(seq) / ex <= 1.1):
            status = "complete"
        elif c["ref_cov"] >= min_cover:
            status = "partial"
        else:
            status = "fragment"
        notes = []
        if len(cands) > 1:
            notes.append(f"{len(cands) - 1} more contig(s) matched this segment: the assembly is fragmented, only the best is reported")
        if status != "complete":
            notes.append(f"best contig covers {c['ref_cov']:.0%} of {c['ref']}")
        rows.append({**base, "status": status, "contig": c["contig"], "contig_length": len(seq), "length_fraction": lf, "nearest_reference": c["ref"],
                     "identity_to_reference": round(c["identity"], 4), "reference_coverage": round(c["ref_cov"], 4),
                     "n_bases": sum(1 for ch in seq if ch not in "ACGT"), "note": "; ".join(notes)})
        if status in ("complete", "partial"):
            fasta[f"{sample}|{seg}"] = seq
    return rows, fasta


def write_tsv(rows: list, path, columns: list) -> None:
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=columns, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def read_tsv(path) -> list:
    p = Path(path)
    if not p.exists() or p.stat().st_size == 0:
        return []
    with open(p, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


# ------------------------------------------------------------------ 4. the whole thing for one sample
def run_sample(sample: str, r1: str, r2: str | None, consensus_fa: str, flagstat: str, refs_fa: str, outdir, when: str = "divergent",
               assembler: str = "spades", min_completeness: float = 0.9, min_mapped: float = 0.2, min_contig: int = 500,
               min_cover: float = 0.5, threads: int = 4, mem_gb: int = 8, runner=subprocess.run, log=print, timeout_min: float = 0) -> dict:
    """Decide, assemble and annotate one sample. Always writes <sample>.denovo_decision.tsv; the other files only when it assembled."""
    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    cons = _fasta_or_empty(consensus_fa)
    fs = mapstats.parse_flagstat(flagstat) if flagstat and Path(flagstat).exists() else None
    has_reads = bool(r1) and Path(r1).exists() and Path(r1).stat().st_size > 0
    dec = decide(sample, cons, fs, when, min_completeness, min_mapped, has_reads)
    write_tsv([dec], out / f"{sample}.denovo_decision.tsv", DECISION_COLUMNS)
    log(f"denovo {sample}: {dec['decision']} ({dec['reasons']})")
    if dec["decision"] != "yes":
        return {"decision": dec, "rows": [], "fasta": {}}
    res = assemble(r1, r2 or None, out / f"{sample}.assembly", assembler, threads, mem_gb, min_contig, runner=runner, log=log, timeout_min=timeout_min)
    prof = pathogens.active()
    refs = read_fasta(refs_fa)
    rows, fasta = [], {}
    if res["contigs"]:
        ctg = out / f"{sample}.contigs.fasta"
        write_fasta(res["contigs"], ctg)
        hits = run_minimap2(str(ctg), refs_fa, threads, runner=runner)
        rows, fasta = annotate(sample, res["contigs"], refs, hits, res["assembler"], min_cover, prof, segment_completeness(cons, prof))
        if res["fallback_reason"]:
            for r in rows:
                r["note"] = (r["note"] + "; " if r["note"] else "") + res["fallback_reason"]
    else:
        rows, _ = annotate(sample, {}, refs, [], res["assembler"], min_cover, prof, segment_completeness(cons, prof))
        for r in rows:
            r["note"] = (res["fallback_reason"] or "no contigs") + ("; " + r["note"] if r["note"] else "")
    write_tsv(rows, out / f"{sample}.denovo_summary.tsv", DENOVO_COLUMNS)
    if fasta:
        write_fasta(fasta, out / f"{sample}.denovo_genomes.fasta")
    shutil.rmtree(out / f"{sample}.assembly", ignore_errors=True)       # the assembler's scratch (graphs, k-mer sets) is large; keep the contigs
    return {"decision": dec, "rows": rows, "fasta": fasta}


def merge(directory, outdir) -> dict:
    """Combine every <sample>.denovo_* file in a folder into denovo_decisions.tsv, denovo_summary.tsv and denovo_genomes.fasta."""
    d, out = Path(directory), Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    dec, rows, fa = [], [], {}
    for p in sorted(d.glob("*.denovo_decision.tsv")):
        dec += read_tsv(p)
    for p in sorted(d.glob("*.denovo_summary.tsv")):
        rows += read_tsv(p)
    for p in sorted(d.glob("*.denovo_genomes.fasta")):
        fa.update(read_fasta(p))
    write_tsv(dec, out / "denovo_decisions.tsv", DECISION_COLUMNS)
    write_tsv(rows, out / "denovo_summary.tsv", DENOVO_COLUMNS)
    if fa:
        write_fasta(fa, out / "denovo_genomes.fasta")
    (out / "denovo_README.txt").write_text(
        "De novo genomes are made available, not used: they are not in the tree, the clusters or the summary table.\n"
        "status: complete = the best contig covers >=90% of its nearest reference and is within 10% of the expected length;\n"
        "partial = it covers at least the chosen share; fragment = less (not written to denovo_genomes.fasta).\n"
        "identity_to_reference is measured over the aligned part only. A low-depth probe-capture assembly can be chimeric or truncated;\n"
        "check a de novo genome against the reads (map them back) before using it for lineage or phylogeny.\n", encoding="utf-8")
    return {"decisions": len(dec), "assembled": sum(1 for r in dec if r.get("decision") == "yes"), "genomes": len(fa)}
