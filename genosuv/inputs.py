"""What can GenoSuv start from? Detect, check and stage the user's data, whatever form it is in.

  BCL run folder        -> the existing path (SampleSheet + demultiplex).
  FASTQ files / folder  -> paired or single-end, gzipped or plain, any common naming (sample_R1/_R2, Illumina sample_S1_L001_R1_001,
                           SRA-style sample_1/_2, sample.R1), several lanes per sample merged. No sample sheet needed.
  FASTA file(s)         -> assembled / consensus genomes: the read stages are skipped, the genome stages (QC, lineage screen,
                           alignment, tree, clusters, assay mismatch, GPC) run. LASV-style S / L segments: the references and the
                           lineage logic are LASV-specific, so records are classified into S and L (header, else length, else similarity
                           to the reference panel); anything else is reported, not silently dropped.
  metadata (optional)   -> xlsx, csv or tsv with ANY column names (a mapping is guessed and can be corrected); none at all is fine.

`detect_input(path)` -> a manifest (what was found, per-sample details, warnings).  `stage(manifest, outdir)` -> links/merges the reads (hard
link, else symlink, else copy; the original files are never modified) or writes per-sample consensus FASTA, plus the same prepare/ files
the BCL path produces (metadata.clean.tsv, crosswalk.tsv, prepare_report.html), so everything downstream is identical.
Sample names are made safe for file names and shell use (letters, digits, . _ -); every change is listed in sample_id_map.tsv.
"""
from __future__ import annotations

import gzip
import json
import os
import re
import shutil
from collections import defaultdict
from pathlib import Path

from . import crosswalk, genomes, metadata, report

FASTQ_EXT = (".fastq.gz", ".fq.gz", ".fastq", ".fq")
FASTA_EXT = (".fasta", ".fa", ".fna", ".fas", ".fasta.gz", ".fa.gz", ".fna.gz")
MAX_DEPTH = 4

# explicit mate naming first (Illumina and friends), then dot/dash R1, then SRA-style _1/_2 (only trusted when the other mate exists)
RX_ILLUMINA = re.compile(r"^(?P<id>.+?)(?:_S\d+)?(?:_L(?P<lane>\d{3}))?_R(?P<m>[12])(?:_\d{3})?$")
RX_DOT = re.compile(r"^(?P<id>.+?)[._-]R(?P<m>[12])$")
RX_SRA = re.compile(r"^(?P<id>.+?)[_.](?P<m>[12])$")
RX_INDEX = re.compile(r"(?:^|_)I[12](?:_\d{3})?$")
RX_SE_SUFFIX = re.compile(r"(?:_S\d+)?(?:_L\d{3})?(?:_\d{3})?$")


def sanitise_id(raw: str) -> str:
    s = re.sub(r"[^A-Za-z0-9_.-]+", "_", raw.strip()).strip("_.")
    return s or "sample"


def _ext(name: str, exts) -> str | None:
    low = name.lower()
    return next((e for e in exts if low.endswith(e)), None)


def _walk(root: Path, exts, depth: int = MAX_DEPTH):
    root = Path(root)
    if root.is_file():
        if _ext(root.name, exts):
            yield root
        return
    base = len(root.parts)
    for dp, dn, fs in os.walk(root):
        if len(Path(dp).parts) - base >= depth:
            dn[:] = []
        dn[:] = [d for d in dn if not d.startswith(".") and d not in ("Images", "Thumbnail_Images", "InterOp", "__pycache__")]
        for f in sorted(fs):
            if _ext(f, exts) and not f.startswith("."):
                yield Path(dp) / f


# ---------------------------------------------------------------- reads
def _open_text(p: Path):
    return gzip.open(p, "rt", errors="replace") if p.name.lower().endswith(".gz") else open(p, "rt", errors="replace")


def peek_fastq(p: Path, n: int = 400) -> dict:
    """First n reads: structure, length range, quality encoding, interleaving hints. Never raises (a bad file is described)."""
    out = {"reads": 0, "len_min": None, "len_max": None, "len_mean": None, "error": "", "phred": "", "first_name": ""}
    try:
        lens, minq, names = [], 255, []
        with _open_text(p) as f:
            while len(lens) < n:
                h = f.readline()
                if not h:
                    break
                seq, plus, qual = f.readline().rstrip("\n"), f.readline(), f.readline().rstrip("\n")
                if not h.startswith("@") or not plus.startswith("+") or len(seq) != len(qual):
                    out["error"] = "not a valid FASTQ record (check that it is not FASTA, truncated, or line-wrapped)"
                    break
                lens.append(len(seq))
                if qual:
                    minq = min(minq, min(map(ord, qual)))
                if len(names) < 6:
                    names.append(h[1:].split()[0])
        if lens:
            out.update(reads=len(lens), len_min=min(lens), len_max=max(lens), len_mean=round(sum(lens) / len(lens), 1), first_name=names[0] if names else "")
            out["phred"] = "Phred+33" if minq >= 33 else "Phred+64 or other (below ASCII 33)"
            if len(names) >= 4 and names[0].endswith("/1") and names[1].endswith("/2"):
                out["error"] = out["error"] or "looks interleaved (alternating /1 and /2): split it into R1/R2 files first"
        elif not out["error"]:
            out["error"] = "no reads (empty file)"
    except (OSError, EOFError, gzip.BadGzipFile) as e:
        out["error"] = f"cannot read: {e}"
    return out


def _group_fastq(files: list[Path]) -> tuple[list[dict], list[str], list[str]]:
    """-> samples, ignored file names, warnings."""
    by: dict = defaultdict(lambda: {"1": [], "2": [], "se": [], "kind": ""})
    ignored, warns = [], []
    names = {f.name: f for f in files}
    stems = {}
    for f in files:
        stem = f.name[: -len(_ext(f.name, FASTQ_EXT))]
        stems[f] = stem
    for f in files:
        stem = stems[f]
        if stem.startswith("Undetermined") or RX_INDEX.search(stem):
            ignored.append(f.name)
            continue
        m = RX_ILLUMINA.match(stem) or RX_DOT.match(stem)
        explicit = bool(m)
        if not m:
            m = RX_SRA.match(stem)
            if m:                                           # _1/_2 only counts as a mate if the other mate really exists
                other = stem[: m.start("m")] + ("2" if m["m"] == "1" else "1") + stem[m.end("m"):]
                if not any(stems[g] == other and g.parent == f.parent for g in files):
                    m = None
        if m:
            sid, mate = m["id"], m["m"]
            d = by[(str(f.parent), sid)]                     # same name in another folder = another sample, not an extra lane
            d[mate].append((m.groupdict().get("lane") or "", f))
            d["kind"] = d["kind"] or ("explicit" if explicit else "numeric")
        else:
            sid = RX_SE_SUFFIX.sub("", stem) or stem
            by[(str(f.parent), sid)]["se"].append(("", f))
    samples = []
    for (_parent, sid), d in by.items():
        r1, r2, se = sorted(d["1"], key=lambda t: (t[0], str(t[1]))), sorted(d["2"], key=lambda t: (t[0], str(t[1]))), sorted(d["se"], key=lambda t: str(t[1]))
        if se and (r1 or r2):
            warns.append(f"{sid}: has both paired-style and unpaired files; using the paired files")
        if r1 and r2:
            if len(r1) != len(r2):
                warns.append(f"{sid}: {len(r1)} R1 file(s) but {len(r2)} R2 file(s): lanes may be missing")
            samples.append({"orig": sid, "r1": [str(f) for _, f in r1], "r2": [str(f) for _, f in r2], "paired": True})
        elif r1 or r2:
            only = r1 or r2
            warns.append(f"{sid}: found {'R1' if r1 else 'R2'} but no mate: treated as single-end reads")
            samples.append({"orig": sid, "r1": [str(f) for _, f in only], "r2": [], "paired": False})
        else:
            samples.append({"orig": sid, "r1": [str(f) for _, f in se], "r2": [], "paired": False})
    return samples, ignored, warns


def _unique_ids(samples: list[dict]) -> tuple[list[tuple[str, str]], list[str]]:
    """Safe, unique ids. Returns [(original, final)] for the ones that changed, and warnings."""
    used, changed, warns = set(), [], []
    for s in samples:
        base = sanitise_id(s["orig"])
        sid, n = base, 2
        while sid in used:
            sid = f"{base}_{n}"
            n += 1
        if sid != base:
            warns.append(f"two samples are both called '{base}': the second became '{sid}'")
        used.add(sid)
        s["id"] = sid
        if sid != s["orig"]:
            changed.append((s["orig"], sid))
    return changed, warns


def _manifest_fastq(path: Path, peek: bool) -> dict:
    files = list(_walk(path, FASTQ_EXT))
    samples, ignored, warns = _group_fastq(files)
    changed, w2 = _unique_ids(samples)
    warns += w2
    for s in samples:
        s["bytes"] = sum(Path(f).stat().st_size for f in s["r1"] + s["r2"])
        s["gz"] = all(f.lower().endswith(".gz") for f in s["r1"] + s["r2"])
        s["lanes"] = max(len(s["r1"]), 1)
        if peek:
            p1 = peek_fastq(Path(s["r1"][0]))
            s["peek"] = {"r1": p1}
            if s["paired"]:
                p2 = peek_fastq(Path(s["r2"][0]))
                s["peek"]["r2"] = p2
                n1, n2 = re.sub(r"/[12]$", "", p1["first_name"]), re.sub(r"/[12]$", "", p2["first_name"])
                if p1["first_name"] and p2["first_name"] and n1 != n2:
                    warns.append(f"{s['id']}: the first reads of R1 and R2 have different names: the files may not be in the same order")
            for k, pk in s["peek"].items():
                if pk["error"]:
                    warns.append(f"{s['id']} {k.upper()}: {pk['error']}")
    kinds = {s["paired"] for s in samples}
    layout = "mixed" if len(kinds) > 1 else ("paired" if True in kinds else "single") if samples else "none"
    if layout == "mixed":
        warns.append("some samples are paired and some single-end: GenoSuv handles both in one run, but check that this is intended")
    if any(p.get("peek", {}).get("r1", {}).get("phred", "").startswith("Phred+64") for p in samples):
        warns.append("some reads do not look like Phred+33 quality: old Illumina 1.3-1.7 encodings need converting first")
    return {"kind": "fastq", "layout": layout, "samples": samples, "ignored": ignored, "warnings": warns, "id_changes": changed,
            "n_files": len(files), "bytes": sum(s["bytes"] for s in samples)}


# ---------------------------------------------------------------- FASTA
def _read_fasta(path: Path) -> list[tuple[str, str]]:
    op = gzip.open if path.name.lower().endswith(".gz") else open
    recs, name, buf = [], None, []
    with op(path, "rt", errors="replace") as f:
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                if name is not None:
                    recs.append((name, "".join(buf)))
                name, buf = line[1:].strip(), []
            elif line and name is not None:
                buf.append(re.sub(r"\s+", "", line))
    if name is not None:
        recs.append((name, "".join(buf)))
    return recs


SEG_TOKEN = re.compile(r"(?:^|[|_\-.\s/])(S|L)(?:$|[|_\-.\s/])")


def classify_segment(header: str, seq: str, refs: dict | None = None) -> str:
    """'S' | 'L' | '?'. Header token, then length, then (if a reference panel is given) the best-matching reference's segment."""
    from . import pathogens
    prof = pathogens.active()
    if prof.id == "lassa":                         # the original rules, unchanged
        m = SEG_TOKEN.search(header)
        if m:
            return m.group(1)
        n = len(seq)
        if 2800 <= n <= 4300:
            return "S"
        if 6200 <= n <= 8300:
            return "L"
    else:
        got = prof.classify_segment(header, seq)
        if got != "?":
            return got
    if refs and seq:
        try:
            row = genomes.lineage_screen({"x": seq}, refs)[0]
            if row.get("segment") in prof.segment_ids:
                return row["segment"]
        except Exception:  # noqa: BLE001
            pass
    return "?"


def _fasta_sample_id(header: str, fallback: str) -> str:
    """The sample part of a header: drop a trailing |S / _L / segment label and anything after the first space."""
    h = header.split()[0] if header.split() else header
    h = re.sub(r"[|_\-.](S|L)$", "", h)
    h = h.split("|")[0] if "|" in h else h
    return h or fallback


def _manifest_fasta(path: Path, mode: str, refs: dict | None) -> dict:
    files = list(_walk(path, FASTA_EXT))
    warns, samples = [], []
    for f in files:
        try:
            recs = _read_fasta(f)
        except (OSError, EOFError, gzip.BadGzipFile) as e:
            warns.append(f"{f.name}: cannot read ({e})")
            continue
        recs = [(h, s.upper()) for h, s in recs if s]
        if not recs:
            warns.append(f"{f.name}: no sequences")
            continue
        stem = f.name[: -len(_ext(f.name, FASTA_EXT))]
        seg = [classify_segment(h, s, refs) for h, s in recs]
        per_file = mode == "per-file" or (mode == "auto" and len(recs) <= 2 and len(set(x for x in seg if x != "?")) == len([x for x in seg if x != "?"]))
        if mode == "auto" and len(recs) > 2:
            ids = [_fasta_sample_id(h, stem) for h, _ in recs]
            per_file = len(set(ids)) < len(ids) and len(set(ids)) == 1                     # all records share one id: one sample
        if per_file:
            groups = {stem: list(zip(recs, seg))}
        else:
            groups = defaultdict(list)
            for (h, s), sg in zip(recs, seg):
                groups[_fasta_sample_id(h, stem)].append(((h, s), sg))
        for sid, items in groups.items():
            recs_out, used = [], set()
            for (h, s), sg in items:
                if sg == "?":
                    warns.append(f"{sid}: record '{h[:40]}' ({len(s)} nt) is neither an S nor an L segment: it will be ignored (the references and lineage logic are LASV-specific)")
                    continue
                if sg in used:
                    warns.append(f"{sid}: more than one {sg} segment: only the longest is used")
                    prev = next(r for r in recs_out if r["segment"] == sg)
                    if len(s) > prev["length"]:
                        prev.update(header=h, length=len(s), seq=s, ambiguous=sum(1 for c in s if c not in "ACGT"))
                    continue
                used.add(sg)
                recs_out.append({"header": h, "segment": sg, "length": len(s), "seq": s, "ambiguous": sum(1 for c in s if c not in "ACGT")})
            if not recs_out:
                warns.append(f"{sid}: no usable segment: skipped")
                continue
            samples.append({"orig": sid, "file": str(f), "records": recs_out})
    changed, w2 = _unique_ids(samples)
    warns += w2
    return {"kind": "fasta", "layout": "genomes", "samples": samples, "ignored": [], "warnings": warns, "id_changes": changed,
            "n_files": len(files), "bytes": sum(Path(f).stat().st_size for f in files)}


# ---------------------------------------------------------------- detection
def detect_input(path: str | Path, kind: str = "auto", peek: bool = True, fasta_mode: str = "auto", refs: dict | None = None) -> dict:
    """What is at `path`? kind: auto | fastq | fasta | bcl. Returns a manifest (never raises for bad data: problems are warnings)."""
    p = Path(str(path).strip().strip('"'))
    if not p.exists():
        raise ValueError("that path does not exist")
    if p.is_dir() and ((p / "Data" / "Intensities" / "BaseCalls").is_dir() or (p / "RunInfo.xml").exists()) and kind in ("auto", "bcl"):
        return {"kind": "bcl", "layout": "run folder", "path": str(p), "samples": [], "warnings": [], "ignored": [], "id_changes": [],
                "sheets": [str(x) for x in sorted(p.glob("*.csv")) if "sample" in x.name.lower()]}
    nq = sum(1 for _ in _walk(p, FASTQ_EXT)) if kind in ("auto", "fastq") else 0
    na = sum(1 for _ in _walk(p, FASTA_EXT)) if kind in ("auto", "fasta") else 0
    if kind == "auto":
        if nq and na:
            return {"kind": "mixed", "layout": "mixed", "path": str(p), "samples": [], "ignored": [], "id_changes": [], "n_fastq": nq, "n_fasta": na,
                    "warnings": [f"both FASTQ ({nq}) and FASTA ({na}) files were found: choose which one to use"]}
        kind = "fastq" if nq else "fasta" if na else "unknown"
    if kind == "bcl":
        raise ValueError("no BCL run found here (a run folder has RunInfo.xml and Data/Intensities/BaseCalls)")
    if kind == "unknown":
        return {"kind": "unknown", "layout": "none", "path": str(p), "samples": [], "ignored": [], "id_changes": [],
                "warnings": ["no BCL run, FASTQ or FASTA files were found here. Supported: a sequencing run folder, FASTQ (.fastq/.fq, optionally .gz), FASTA (.fasta/.fa/.fna)"]}
    man = _manifest_fastq(p, peek) if kind == "fastq" else _manifest_fasta(p, fasta_mode, refs)
    man["path"] = str(p)
    if not man["samples"]:
        man["warnings"].append("no usable samples were found")
    return man


def public(man: dict) -> dict:
    """The manifest without bulky sequences (for JSON responses and saved files)."""
    out = dict(man)
    out["samples"] = []
    for s in man.get("samples", []):
        s = dict(s)
        if "records" in s:
            s["records"] = [{k: v for k, v in r.items() if k != "seq"} for r in s["records"]]
        out["samples"].append(s)
    return out


# ---------------------------------------------------------------- staging
def _link(src: Path, dst: Path, mode: str) -> str:
    if dst.exists() or dst.is_symlink():
        dst.unlink()
    order = {"auto": ("hardlink", "symlink", "copy"), "hardlink": ("hardlink", "copy"), "symlink": ("symlink", "copy"), "copy": ("copy",)}[mode]
    last = None
    for how in order:
        try:
            if how == "hardlink":
                os.link(src, dst)
            elif how == "symlink":
                os.symlink(src, dst)
            else:
                shutil.copyfile(src, dst)
            return how
        except (OSError, NotImplementedError) as e:
            last = e
    raise OSError(f"could not stage {src}: {last}")


def _concat(files: list[str], dst: Path):
    if dst.exists():
        dst.unlink()
    with open(dst, "wb") as out:
        for f in files:
            with open(f, "rb") as src:
                shutil.copyfileobj(src, out, 8 << 20)                        # gzip members and plain text both concatenate correctly


def stage_reads(man: dict, outdir: Path, link: str = "auto", log=print) -> dict:
    """<outdir>/reads/<id>_R1.<ext> (and _R2): hard link / symlink / copy of the user's file, lanes merged. Originals are untouched."""
    out = Path(outdir) / "reads"
    out.mkdir(parents=True, exist_ok=True)
    how_used = defaultdict(int)
    for s in man["samples"]:
        for mate, key in (("1", "r1"), ("2", "r2")):
            files = s[key]
            if not files:
                continue
            ext = _ext(Path(files[0]).name, FASTQ_EXT) or ".fastq.gz"
            if len({_ext(Path(f).name, FASTQ_EXT) for f in files}) > 1:
                raise ValueError(f"{s['id']}: lanes mix gzipped and plain files: convert them to one form first")
            dst = out / f"{s['id']}_R{mate}{ext}"
            if len(files) == 1:
                how_used[_link(Path(files[0]), dst, link)] += 1
            else:
                _concat(files, dst)
                how_used["merged"] += 1
        log(f"staged {s['id']}")
    return {"dir": str(out), "methods": dict(how_used)}


def stage_genomes(man: dict, outdir: Path) -> dict:
    """<outdir>/consensus/<id>.consensus.fasta with headers '>id|S' and '>id|L' (what the pipeline's genome stages read)."""
    out = Path(outdir) / "consensus"
    out.mkdir(parents=True, exist_ok=True)
    for s in man["samples"]:
        with open(out / f"{s['id']}.consensus.fasta", "w", encoding="utf-8", newline="\n") as f:
            for r in sorted(s["records"], key=lambda r: r["segment"] != "S"):
                f.write(f">{s['id']}|{r['segment']}\n")
                seq = r["seq"]
                for i in range(0, len(seq), 70):
                    f.write(seq[i:i + 70] + "\n")
    return {"dir": str(out)}


# ---------------------------------------------------------------- metadata + the prepare/ files
def load_metadata(path: str | Path | None, mapping: dict | None = None, ids: list[str] | None = None) -> tuple[list[dict], list[str], dict]:
    """(records, warnings, info). No file: a minimal record per sample. info has the guessed/used column mapping and what is unmapped."""
    if not path:
        return [metadata.minimal_record(i) for i in (ids or [])], [], {"mapping": {}, "unmapped": [], "source": "none"}
    recs, warns, info = metadata.load_flexible(path, mapping)
    return recs, warns, info


def prepare(man: dict, outdir: Path, metadata_path=None, mapping: dict | None = None) -> dict:
    """Write prepare/{metadata.clean.tsv, metadata_qc.tsv, crosswalk.tsv, sample_id_map.tsv, input_manifest.json, prepare_report.html}."""
    prep = Path(outdir) / "prepare"
    prep.mkdir(parents=True, exist_ok=True)
    ids = [s["id"] for s in man["samples"]]
    recs, warns, info = load_metadata(metadata_path, mapping, ids)
    # when there is no metadata file, or it covers only some samples, every sequenced sample still needs a row
    cw = crosswalk.build(ids, recs)
    metadata.write_tsv(recs, prep / "metadata.clean.tsv")
    if metadata_path:                                           # consistency checks only make sense for real metadata
        metadata.write_tsv(metadata.qc(recs), prep / "metadata_qc.tsv")
    metadata.write_tsv(cw["rows"], prep / "crosswalk.tsv")
    with open(prep / "sample_id_map.tsv", "w", encoding="utf-8") as f:
        f.write("original\tsample_id\n")
        for s in man["samples"]:
            f.write(f"{s['orig']}\t{s['id']}\n")
    (prep / "input_manifest.json").write_text(json.dumps(public(man), indent=1), encoding="utf-8")
    comp = metadata.completeness(recs) if metadata_path else []
    sec = [("Input", report.callout("ok" if ids else "err", f"{man['kind'].upper()} input: {len(ids)} sample(s), layout {man['layout']}, {man.get('n_files', 0)} file(s)")
            + (report.callout("warn", "; ".join(man["warnings"][:12])) if man["warnings"] else "")),
           ("Sample names", report.callout("warn" if man["id_changes"] else "ok", f"{len(man['id_changes'])} name(s) changed to be file-safe")
            + report.table([{"original": a, "sample_id": b} for a, b in man["id_changes"]])),
           ("Metadata", report.callout("info" if not metadata_path else "ok", "no metadata file: every sample gets a minimal record" if not metadata_path else
                                       f"{len(recs)} metadata rows; {len(cw['unmatched_sheet'])} sequenced sample(s) without a metadata row; {len(cw['unmatched_meta'])} metadata row(s) without data")
            + report.table([{"field": c, "filled": f, "total": n, "pct": round(100 * f / n, 1)} for c, f, n in comp]))]
    (prep / "prepare_report.html").write_text(report.page("GenoSuv - input check", sec, {"input": man.get("path", "")}), encoding="utf-8")
    return {"samples": len(ids), "metadata_rows": len(recs), "unmatched_sequenced": cw["unmatched_sheet"], "unmatched_metadata": cw["unmatched_meta"],
            "mapping": info.get("mapping", {}), "unmapped": info.get("unmapped", []), "warnings": warns}
