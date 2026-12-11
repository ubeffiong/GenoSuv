"""Validation of a pipeline setup, before anything runs.

One implementation serves two callers, so neither can be used to get around the other:

* the setup window asks `POST /api/validate` after every change and shows the findings next to the step and
  field they belong to;
* `POST /api/start` runs the same check and refuses a setup that has errors (the findings go back with the
  refusal), so the API, a script or an old browser tab cannot start something the window would have blocked.

A finding is {level, step, field, code, message, fix}:
  error    - this will fail, or give wrong results, if started: blocks the start
  warning  - it will run, but you should know (and often can fix it in a minute)
  info     - something was ignored or adjusted

Principles
* A problem is reported where it can be fixed (the step), not only that "something is wrong".
* The expensive part of a run is hours of compute, a 160 GB write or a cloud upload. Every check that can
  catch a failure that would otherwise appear late is made here, where it costs seconds.
* In 'check files' mode the sample-sheet and metadata problems are warnings, not errors: finding them is the
  point of that mode, and it must be allowed to run and report them.
* A check must never crash the validator. A check that cannot run says so (code 'unchecked') and the rest go on.
"""
from __future__ import annotations

import os
import re
import tempfile
import time
from pathlib import Path

from . import pipeline_steps, wizard

LEVELS = ("error", "warning", "info")
MODES = ("check", "pilot", "full")
KRAKEN_FILES = ("hash.k2d", "opts.k2d", "taxo.k2d")
IUPAC = set("ACGTRYSWKMBDHVN")
PROTEIN = set("ACDEFGHIKLMNPQRSTVWYXBZUO*")
# the sample-sheet findings the repair step fixes by itself (the original file is never changed)
REPAIRED = {"CYCLE_MISMATCH", "READS_MISMATCH", "NO_OVERRIDE_CYCLES", "INDEX_SHORTER_THAN_READ"}
MAX_FASTA_BYTES = 400 * 2**20            # a reference panel is a few MB; refuse to parse something absurd
MAX_WINDOWS_PATH = 240                   # legacy MAX_PATH is 260; leave room for what the pipeline appends


class SetupError(ValueError):
    """Raised by `enforce` with the findings that blocked the start."""

    def __init__(self, findings: list):
        self.findings = findings
        errs = [f for f in findings if f["level"] == "error"]
        super().__init__(errs[0]["message"] + (f" (and {len(errs) - 1} more problem{'s' if len(errs) > 2 else ''}: see the setup window)" if len(errs) > 1 else ""))


# ---------------------------------------------------------------- small helpers
_CACHE: dict = {}


def _cached(path, tag: str, fn):
    """Memoise an expensive parse by (file, modification time, size): the window re-validates on every edit."""
    try:
        st = Path(path).stat()
        key = (tag, str(path), st.st_mtime_ns, st.st_size)
    except OSError:
        return fn()
    if key not in _CACHE:
        if len(_CACHE) > 80:
            _CACHE.clear()
        _CACHE[key] = fn()
    return _CACHE[key]


def _step_of(param_id: str) -> str:
    for s in pipeline_steps.STEPS:
        if param_id in s["params"]:
            return s["id"]
    return "run"


def _n(n: int, word: str) -> str:
    return f"{n} {word}{'' if n == 1 else 's'}"


def _short(p) -> str:
    s = str(p)
    return s if len(s) <= 70 else s[:30] + "…" + s[-36:]


class _Findings:
    def __init__(self):
        self.items: list = []

    def add(self, level, step, code, message, fix="", field=None):
        self.items.append({"level": level, "step": step, "field": field, "code": code, "message": message, "fix": fix})

    def err(self, *a, **k):
        self.add("error", *a, **k)

    def warn(self, *a, **k):
        self.add("warning", *a, **k)

    def info(self, *a, **k):
        self.add("info", *a, **k)


def _guard(name, step, fn, *args):
    """Run one check (its last argument is the findings collector); if it blows up, say it could not be
    checked instead of failing the validation."""
    out = args[-1]
    try:
        return fn(*args)
    except Exception as e:  # noqa: BLE001
        out.warn(step, "unchecked", f"{name} could not be checked ({type(e).__name__}: {str(e)[:160]}).")
        return None


# ---------------------------------------------------------------- settings
def _params(cfg: dict, user_defaults, out: _Findings) -> dict:
    """Validate every setting one by one so each error lands on its own field, then return the effective values."""
    given = dict(cfg.get("params") or {})
    for k, v in given.items():
        p = wizard.PARAM_BY_ID.get(k)
        if p is None:
            out.err("run", "unknown_setting", f"Unknown setting '{k}'.", "Reload the page: it may be older than the server.", field=k)
            continue
        try:
            wizard._coerce(p, v)
        except ValueError as e:
            msg = str(e)
            out.err(_step_of(k), "bad_setting", msg, field=k)
    try:
        good = {k: v for k, v in given.items() if k in wizard.PARAM_BY_ID and not any(
            f["field"] == k and f["level"] == "error" for f in out.items)}
        return wizard.validate_params(good, user_defaults)
    except ValueError:
        return wizard.defaults(user_defaults)


# ---------------------------------------------------------------- input data
def _resolve_type(cfg: dict, out: _Findings) -> str:
    t = (cfg.get("input_type") or "bcl").strip()
    if t in ("bcl", "fastq", "fasta", "alignment", "tree"):
        return t
    if t == "auto":
        src = (cfg.get("input_path") or cfg.get("run_dir") or "").strip()
        if not src:
            return "bcl"
        try:
            from . import inputs
            k = inputs.detect_input(src, "auto", peek=False)["kind"]
        except Exception:  # noqa: BLE001
            k = "unknown"
        if k in ("bcl", "fastq", "fasta"):
            return k
        out.err("data", "data_type", "GenoSuv cannot tell what kind of data this is." if k == "unknown" else
                "The folder holds both FASTQ and FASTA files: choose which one to use.", "Pick the data type on the Data step.")
    else:
        out.err("data", "data_type", f"Unknown data type '{t}'.", field="input_type")
    return "bcl"


def _bcl_run(cfg: dict, mode: str, out: _Findings) -> dict:
    """The run folder: present, complete, readable. Returns what later checks need (lanes, cycles, layout)."""
    info: dict = {}
    rd = (cfg.get("run_dir") or "").strip()
    if not rd:
        out.err("data", "no_run_dir", "Choose the sequencing run folder.", field="run_dir")
        return info
    p = Path(rd)
    if not p.is_dir():
        out.err("data", "run_dir_missing", f"The run folder does not exist or is not a folder: {_short(rd)}", "Check the path, and that the drive is connected.", field="run_dir")
        return info
    ri = p / "RunInfo.xml"
    if not ri.is_file():
        (out.warn if mode == "check" else out.err)("data", "no_runinfo", "RunInfo.xml is missing from the run folder: the cycle counts cannot be checked against the sample sheet.",
                                                  "Choose the folder the sequencer wrote (it contains RunInfo.xml and Data/).", field="run_dir")
    else:
        try:
            from . import samplesheet
            info["run_info"] = samplesheet.read_run_info(ri)
            info["cycles"] = sum(r["cycles"] for r in info["run_info"]["reads"])
        except Exception as e:  # noqa: BLE001
            out.err("data", "bad_runinfo", f"RunInfo.xml cannot be read ({str(e)[:120]}).", "The file may be damaged or the copy incomplete.", field="run_dir")
    bc = p / "Data" / "Intensities" / "BaseCalls"
    if not bc.is_dir():
        (out.info if mode == "check" else out.err)("data", "no_bcl", "No BCL data (Data/Intensities/BaseCalls) in this folder."
                                                    + (" Only the file checks can run." if mode == "check" else ""),
                                                    "" if mode == "check" else "Choose the run folder itself, or use FASTQ input.", field="run_dir")
        return info
    lanes = sorted(int(c.name[1:]) for c in bc.glob("L00*") if c.is_dir() and c.name[1:].isdigit())
    info["lanes"] = lanes
    if not lanes:
        out.err("data", "no_lanes", "BaseCalls has no lane folders (L001, ...).", "The run copy is incomplete.", field="run_dir")
        return info
    if mode != "check":
        # a run copied or uploaded halfway fails hours into the split: look at the files now
        cycles = info.get("cycles")
        for ln in lanes:
            d = bc / f"L{ln:03d}"
            for needed in (f"s_{ln}.bci", f"s_{ln}.filter"):
                if not (d / needed).is_file():
                    out.err("data", "lane_incomplete", f"Lane {ln} is missing {needed}.", "The run folder is incomplete: copy it again.", field="run_dir")
            if cycles:
                have = sum(1 for _ in d.glob("*.bcl.bgzf"))
                if have != cycles:
                    out.err("data", "cycles_incomplete", f"Lane {ln} has {have} of {cycles} cycle files.",
                            "The run folder is incomplete (a copy or upload was interrupted). Copy it again before splitting.", field="run_dir")
                    break
        try:
            from . import demux
            rep = demux.online_only_report(p, lanes)
            if rep["count"]:
                out.err("data", "online_only", f"{rep['count']} of {rep['total']} run files are OneDrive 'online-only' placeholders (not on this disk), "
                        f"for example {_short(rep['examples'][0])}.",
                        "Right-click the run folder, choose 'Always keep on this device', and wait for the sync to finish; or copy the run to a normal local folder.", field="run_dir")
        except Exception:  # noqa: BLE001
            pass
        if not (p / "RTAComplete.txt").is_file():
            out.warn("data", "run_not_marked_complete", "RTAComplete.txt is missing: the sequencer may not have finished writing this run.",
                     "Wait for the run to finish, or ignore this if the run was copied without that file.")
    return info


def _study_files(cfg: dict, itype: str, out: _Findings) -> dict:
    """A ready alignment or tree: the same checks the workflow makes, run here so a bad file is found before the run starts."""
    src = (cfg.get("input_path") or "").strip()
    if not src:
        out.err("data", "no_input_path", f"Choose your {itype} file or the folder that holds one per segment.", field="input_path")
        return {}
    if not Path(src).exists():
        out.err("data", "input_missing", f"Not found: {_short(src)}", "Check the path, and that the drive is connected.", field="input_path")
        return {}
    import tempfile

    from . import studyio
    pr = _profile(cfg.get("params") or {})
    from . import pathogens
    prev = pathogens._ACTIVE["id"]
    pathogens.set_active(pr.id)
    try:
        with tempfile.TemporaryDirectory() as td:
            res = studyio.import_study(td, alignment_dir=src if itype == "alignment" else None, tree_dir=src if itype == "tree" else None)
    except studyio.StudyInputError as e:
        out.err("data", "study_input", str(e), "Fix the file, or give the genomes instead and let the pipeline align them.", field="input_path")
        return {"ids": []}
    finally:
        pathogens._ACTIVE["id"] = prev
    for w in res["warnings"][:6]:
        out.warn("data", "input_warning", str(w))
    return {"ids": [r["sample"] for r in res["rows"] if r["kind"] == "genomes"], "n": res["samples"]}


def _reads_or_genomes(cfg: dict, itype: str, out: _Findings) -> dict:
    src = (cfg.get("input_path") or "").strip()
    if not src:
        out.err("data", "no_input_path", "Choose your FASTQ files or FASTA genomes.", field="input_path")
        return {}
    p = Path(src)
    if not p.exists():
        out.err("data", "input_missing", f"Not found: {_short(src)}", "Check the path, and that the drive is connected.", field="input_path")
        return {}
    from . import inputs
    man = inputs.detect_input(p, itype, peek=False)
    ids = [s["id"] for s in man.get("samples", [])]
    if not man.get("samples"):
        out.err("data", "no_samples", f"No usable {'reads' if itype == 'fastq' else 'genomes'} were found there.", "Choose the folder that holds the files.", field="input_path")
        return {"ids": []}
    for w in (man.get("warnings") or [])[:6]:
        out.warn("data", "input_warning", str(w))
    empty = []
    for smp in man["samples"][:3000]:                  # each file, not the pair's total: an empty R2 hides in a non-zero sum
        files = []
        for key in ("r1", "r2", "files", "file", "path"):
            v = smp.get(key)
            files += v if isinstance(v, list) else ([v] if v else [])
        try:
            if any(os.path.getsize(f) == 0 for f in files):
                empty.append(smp["id"])
        except OSError:
            pass
    if empty:
        out.err("data", "empty_files", f"{len(empty)} sample file(s) are empty ({', '.join(empty[:3])}{'…' if len(empty) > 3 else ''}).", "Remove or replace them.", field="input_path")
    if len(set(ids)) != len(ids):
        out.err("data", "duplicate_samples", "Two samples have the same name after tidying.", "Rename the files so every sample is unique.", field="input_path")
    if len(ids) > 400:
        out.info("data", "many_samples", f"{len(ids)} samples: the run will take a while; consider a subset first.")
    return {"ids": ids, "n": len(ids)}


# ---------------------------------------------------------------- sample sheet and metadata
def _sheet(cfg: dict, P: dict, mode: str, run: dict, out: _Findings) -> list:
    """Returns the sample ids on the sheet."""
    soft = "warn" if mode == "check" else "err"
    emit = lambda *a, **k: getattr(out, soft)(*a, **k)  # noqa: E731
    ss = (cfg.get("samplesheet") or "").strip()
    if not ss:
        out.err("sheet", "no_samplesheet", "Choose the SampleSheet.", field="samplesheet")
        return []
    p = Path(ss)
    if not p.is_file():
        out.err("sheet", "samplesheet_missing", f"SampleSheet not found: {_short(ss)}", field="samplesheet")
        return []
    if p.suffix.lower() != ".csv":
        out.warn("sheet", "samplesheet_ext", "A SampleSheet is normally a .csv file.", field="samplesheet")
    from . import demux, samplesheet
    try:
        sheet = _cached(p, "sheet", lambda: samplesheet.SampleSheet.read(p))
    except Exception as e:  # noqa: BLE001
        out.err("sheet", "samplesheet_unreadable", f"The SampleSheet cannot be read ({str(e)[:120]}).", field="samplesheet")
        return []
    rows = sheet.data_rows()
    ids = [r.get("Sample_ID", "") for r in rows if r.get("Sample_ID")]
    if not rows:
        emit("sheet", "samplesheet_empty", "The SampleSheet has no sample rows ([BCLConvert_Data] or [Data]).", field="samplesheet")
        return []
    ri = run.get("run_info")
    strict = bool(P.get("strict_validation"))
    repaired_msgs: list = []
    for i in samplesheet.validate(sheet, ri):
        if i.level == "INFO":
            continue
        repaired = i.code in REPAIRED and not strict
        if i.level == "ERROR" and not repaired:
            emit("sheet", "sheet_" + i.code.lower(), i.message, "Fix it in the sheet; the check-files mode lists every problem." if mode != "check" else "", field="samplesheet")
        elif i.level == "ERROR":
            repaired_msgs.append(i.message.rstrip("."))
        else:
            out.warn("sheet", "sheet_" + i.code.lower(), i.message, field="samplesheet")
    if repaired_msgs:
        # one finding, not one per field: they are all the same problem (the sheet was written for other cycle counts)
        out.warn("sheet", "sheet_repaired", "The SampleSheet's cycle counts do not match this run (" + "; ".join(repaired_msgs[:3])
                 + ("; …" if len(repaired_msgs) > 3 else "") + "). GenoSuv uses a repaired copy; your original is not changed.", field="samplesheet")
    # what the splitter will actually do with the (repaired) sheet: catches duplicate/unsafe ids, mixed index
    # lengths, UMI cycles and indexes longer than their read, which otherwise fail after the upload or at the split
    if mode != "check" and ri:
        try:
            fixed = samplesheet.repair(sheet, ri) if not strict else sheet
            with tempfile.TemporaryDirectory() as td:
                tmp = Path(td) / "sheet.csv"
                tmp.write_text(fixed.to_text(), encoding="utf-8")
                samples = demux.samples_from_sheet(tmp, lanes=None, strict=True)
                if run.get("lanes") is not None and (Path(cfg.get("run_dir", "")) / "RunInfo.xml").is_file():
                    layout = demux.read_layout(Path(cfg["run_dir"]))
                    demux.apply_override(layout, demux.read_override(tmp), samples, lambda *_: None)
        except ValueError as e:
            out.err("sheet", "sheet_demux", str(e).replace("sample sheet problems:\n  - ", "").replace("\n  - ", "; ")[:400],
                    "Correct the sheet (or use BaseSpace, which handles UMI runs).", field="samplesheet")
        except Exception:  # noqa: BLE001
            pass
    lanes = run.get("lanes") or []
    if lanes:
        wrong = sorted({r.get("Lane") for r in rows if str(r.get("Lane", "")).strip().isdigit() and int(r["Lane"]) not in lanes})
        if wrong:
            out.warn("sheet", "sheet_lane", f"The sheet assigns samples to lane(s) {', '.join(wrong)} that this run does not have.", field="samplesheet")
    return ids


def _metadata(cfg: dict, itype: str, mode: str, sheet_ids: list, out: _Findings) -> list:
    """Returns the metadata records (for the checks that need dates)."""
    md = (cfg.get("metadata") or "").strip()
    if not md:
        if itype == "bcl":
            out.err("sheet", "no_metadata", "Choose the metadata workbook.", field="metadata")
        return []
    p = Path(md)
    if not p.is_file():
        out.err("sheet", "metadata_missing", f"Metadata file not found: {_short(md)}", field="metadata")
        return []
    if p.suffix.lower() not in (".xlsx", ".csv", ".tsv", ".txt") or (itype == "bcl" and p.suffix.lower() != ".xlsx"):
        out.warn("sheet", "metadata_ext", "Expected " + (".xlsx for a sequencing run" if itype == "bcl" else ".xlsx, .csv or .tsv") + f", found {p.suffix or 'no extension'}.", field="metadata")
    if p.name.startswith("~$"):
        out.err("sheet", "metadata_lock", "This is an Excel lock file, not the workbook.", "Choose the real .xlsx.", field="metadata")
        return []
    from . import crosswalk, metadata
    try:
        if itype == "bcl":
            recs, warns = _cached(p, "meta", lambda: metadata.load(p))
        else:
            recs, warns, _info = _cached(p, "metaflex:" + repr(sorted((cfg.get("metadata_map") or {}).items())),
                                         lambda: metadata.load_flexible(p, cfg.get("metadata_map") or None))
    except ValueError as e:
        out.err("sheet", "metadata_columns", str(e)[:300], "Name the sample-id column (and the result column) or map them on the Sample sheet step.", field="metadata")
        return []
    except PermissionError:
        out.err("sheet", "metadata_locked", "The metadata file is locked (open in Excel, or still syncing).", "Close it and try again.", field="metadata")
        return []
    if not recs:
        out.err("sheet", "metadata_empty", "The metadata file has no rows.", field="metadata")
        return []
    place_notes = [str(w) for w in (warns or []) if str(w).startswith("place names: ")]
    for w in [str(w) for w in (warns or []) if not str(w).startswith("place names: ")][:5]:
        out.warn("sheet", "metadata_warning", w, field="metadata")
    for w in place_notes[:12]:                                   # Nigerian state, LGA and ward names against the SORMAS lists: tell the user, never stop
        out.warn("sheet", "place_names", w[len("place names: "):], "Correct the name in the sheet, or leave it blank. Blank is allowed.", field="metadata")
    if sheet_ids:
        cw = crosswalk.build(sheet_ids, recs)
        matched = sum(1 for r in cw["rows"] if r.get("lab_id"))
        un_s, un_m = len(cw["unmatched_sheet"]), len(cw["unmatched_meta"])
        if matched == 0:
            (out.warn if mode == "check" else out.err)("sheet", "no_id_match", "None of the sample-sheet IDs match a metadata record: every sample would lose its clinical data.",
                                                      "Check the ID columns; the check-files mode shows how the IDs differ.", field="metadata")
        elif un_s or un_m:
            what = "sample-sheet ID" if itype == "bcl" else "sample name"
            out.warn("sheet", "id_mismatch", f"{_n(un_s, what)} {'has' if un_s == 1 else 'have'} no metadata, and {_n(un_m, 'metadata record')} "
                     f"{'has' if un_m == 1 else 'have'} no sample ({matched} of {len(sheet_ids)} matched). Unmatched samples are analysed without clinical data.",
                     "Run 'Check files' for the full list.", field="metadata")
        if cw.get("ambiguous"):
            out.warn("sheet", "id_ambiguous", f"{cw['ambiguous']} sample ID(s) match more than one metadata record and are left unmatched.", field="metadata")
    elif itype != "bcl":
        pass
    return recs


def _dates_for_treetime(recs: list, out: _Findings):
    from . import phylo
    n = sum(1 for r in recs if phylo.decimal_year(str(r.get("collection_date", "") or r.get("onset_date", "")))) if recs else 0
    if not recs:
        out.warn("treetime", "treetime_no_dates", "No metadata with dates is set, so TreeTime has nothing to date the tips with and will not run.",
                 "Add a metadata table with collection dates, or switch this step off.")
    elif n < 10:
        out.warn("treetime", "treetime_few_dates", f"Only {n} sample(s) have a usable collection date; a dated tree needs at least about 10 and a spread of dates.",
                 "TreeTime will report 'not testable' or fail; switch it off if the dates cannot be completed.")


def _places_for_phylogeo(recs: list, P: dict, out: _Findings):
    trait = str(P.get("phylogeo_trait") or "state")
    need = int(P.get("phylogeo_min_tips") or 5)
    if not recs:
        out.warn("phylogeo", "phylogeo_no_metadata", "No metadata is set, so there is no place for any sample and the phylogeography step will not run.",
                 "Add a metadata table with a state column, or switch this step off.")
        return
    counts: dict = {}
    for r in recs:
        v = str(r.get(trait, "") or "").strip()
        if v and v.lower() not in ("na", "n/a", "unknown", "none", "null"):
            counts[v] = counts.get(v, 0) + 1
    if not counts:
        out.err("phylogeo", "phylogeo_no_trait", f"No sample has a value in the '{trait}' column, so there is nothing to place on the tree.",
                "Choose another column, or complete the metadata.", field="phylogeo_trait")
    elif sum(1 for c in counts.values() if c >= need) < 2:
        out.warn("phylogeo", "phylogeo_few_places",
                 f"Fewer than two values of '{trait}' have {need} or more samples ({', '.join(f'{k}={c}' for k, c in sorted(counts.items(), key=lambda kv: -kv[1])[:4])}); "
                 "the rest are pooled as 'Other', so the step will report that there is nothing to compare.",
                 "Lower the smallest group size only if you accept results from very few sequences, or switch the step off.", field="phylogeo_min_tips")


# ---------------------------------------------------------------- reference panel and optional files
def _read_headers(path: Path):
    ids, lens, bad, cur = [], [], 0, None
    with open(path, "rb") as fh:
        for raw in fh:
            line = raw.decode("utf-8", "replace").strip()
            if not line:
                continue
            if line.startswith(">"):
                ids.append(line[1:].split()[0] if line[1:].split() else "")
                lens.append(0)
            elif ids:
                lens[-1] += len(line)
                bad += sum(1 for c in line.upper() if c not in IUPAC and c not in "U-*")
    return ids, lens, bad


def _fasta(path, step, field, label, out: _Findings, nucleotide=True):
    """Exists, is a FASTA, not absurdly large, no duplicate ids, plausible content. Returns (ids, lengths) or None."""
    p = Path(path)
    if not p.is_file():
        out.err(step, f"{field}_missing", f"{label} not found: {_short(path)}", field=field)
        return None
    if p.stat().st_size == 0:
        out.err(step, f"{field}_empty", f"{label} is an empty file.", field=field)
        return None
    if p.stat().st_size > MAX_FASTA_BYTES and field not in ("host_ref",):
        out.err(step, f"{field}_huge", f"{label} is {p.stat().st_size / 1e6:.0f} MB, far larger than expected for this input.", "Check you chose the right file.", field=field)
        return None
    if field == "host_ref":                           # a human genome is ~3 GB: look at the start only
        with open(p, "rb") as fh:
            if not fh.read(1) == b">":
                out.err(step, f"{field}_not_fasta", f"{label} does not look like a FASTA file (it should start with '>').", field=field)
        return None
    ids, lens, bad = _cached(p, "fasta", lambda: _read_headers(p))
    if not ids:
        out.err(step, f"{field}_not_fasta", f"{label} does not look like a FASTA file (no '>' headers).", field=field)
        return None
    dup = sorted({i for i in ids if ids.count(i) > 1}) if len(ids) < 5000 else []
    if dup:
        out.err(step, f"{field}_duplicates", f"{label} has duplicate sequence ids ({', '.join(dup[:3])}{'…' if len(dup) > 3 else ''}).", "Every id must be unique.", field=field)
    if any(n == 0 for n in lens):
        out.err(step, f"{field}_empty_records", f"{label} has {sum(1 for n in lens if n == 0)} sequence(s) with no bases.", field=field)
    total = max(1, sum(lens))
    if nucleotide and bad / total > 0.02:
        out.err(step, f"{field}_not_nucleotide", f"{label} contains many characters that are not nucleotides ({bad / total:.0%}): is this a protein file?", field=field)
    return ids, lens


def _profile(P: dict):
    """The pathogen profile chosen in the settings (Lassa if none or unknown: the settings check reports an unknown one)."""
    from . import pathogens
    try:
        return pathogens.load(str((P or {}).get("pathogen") or pathogens.DEFAULT))
    except pathogens.ProfileError:
        return pathogens.load(pathogens.DEFAULT)


def _refs(cfg: dict, mode: str, P: dict, *rest):
    """rest = ([itype,] findings): the findings collector is last, as _guard expects; the input type is optional (default: a sequencing run)."""
    out, itype = rest[-1], (rest[0] if len(rest) > 1 else "bcl")
    prof = _profile(P or {})
    refs = (cfg.get("refs") or "").strip()
    if mode == "check":
        return
    if not refs and itype in ("fasta", "alignment", "tree"):
        out.info("refs", "no_refs_ok", "No reference panel: the closest-reference screen is skipped (the tree does not need one). Add a panel to get it.", field="refs")
        return
    if not refs:
        out.err("refs", "no_refs", f"Choose or download a reference panel (the {prof.get('short') if prof.id != 'other' else ''} references the reads are mapped to).".replace("  ", " "), field="refs")
        return
    got = _fasta(refs, "refs", "refs", "The reference panel", out)
    if not got:
        return
    ids, lens = got
    seg_ids = prof.segment_ids
    segs = [(i.split("|") + ["", "", ""])[2].upper() for i in ids]
    counts = {sg: segs.count(sg.upper()) for sg in seg_ids}
    n3 = sum(1 for i in ids if len(i.split("|")) >= 3)
    names = " and ".join(seg_ids)
    example = f"AB123456|II|{seg_ids[0]}"
    if n3 < len(ids) * 0.5:
        out.err("refs", "refs_ids", f"Most reference ids are not in the form accession|label|segment, so the pipeline cannot tell the {names} segment{'s' if len(seg_ids) > 1 else ''} "
                                    f"{'apart' if len(seg_ids) > 1 else 'from anything else'}.",
                f"Rename the headers (for example {example}), or download the panel from NCBI.", field="refs")
    elif any(not n for n in counts.values()):
        missing = [sg for sg, n in counts.items() if not n]
        out.err("refs", "refs_segment", f"The panel has no {' or '.join(missing)} segment reference{'s' if len(missing) > 1 else ''}: that segment cannot be reconstructed.",
                f"Add references for {' and '.join(missing)}, labelled in the third part of the id.", field="refs")
    elif min(counts.values()) < 3 and prof.min_references >= 3:
        out.warn("refs", "refs_few", f"Only {min(counts.values())} reference(s) for one segment: {prof.name} is diverse, and reads from divergent lineages may map poorly "
                 f"(at least {prof.min_references} references are recommended).", field="refs")
    elif min(counts.values()) < 3 and prof.id == "lassa":
        out.warn("refs", "refs_few", f"Only {min(counts.values())} reference(s) for one segment: reads from divergent lineages may map poorly.", field="refs")
    if lens and min(lens) < 500:
        out.warn("refs", "refs_short", f"{sum(1 for n in lens if n < 500)} reference(s) are shorter than 500 bases: they are probably fragments, not genomes.", field="refs")
    # references of the wrong organism: far from every segment's expected size (a ratio test, so a short test panel
    # or a slightly different strain is not refused, while a 30 kb genome offered for a 7 kb segment is)
    exp = prof.expected_lengths()
    real = [n for n in lens if n >= 1000]            # fragments are reported separately (refs_short)
    if exp and real:
        far = sum(1 for n in real if min(max(n / e, e / n) for e in exp.values()) > 2.5)
        if far >= len(real) * 0.5:
            out.err("refs", "refs_wrong_pathogen",
                    f"Most references ({far} of {len(real)}) are far from the genome size of {prof.name} "
                    f"({', '.join(f'{sg} about {e:,}' for sg, e in exp.items())} bases): this looks like a panel for another organism.",
                    "Choose the right pathogen in the first step, or the right reference file.", field="refs")


def _pathogen_notes(cfg: dict, P: dict, itype: str, mode: str, out: _Findings):
    """What a user should be told about the organism before they start."""
    prof = _profile(P)
    if mode == "check":
        return
    variant = str(P.get("variant") or "")
    if variant and variant not in [v["id"] for v in prof.variants]:
        out.err("pathogen", "variant_unknown", f"{prof.name} has no variant '{variant}'"
                + (f" (available: {', '.join(v['id'] for v in prof.variants)})." if prof.variants else ": it has no variants."),
                "Choose one of its variants, or leave the setting blank.", field="variant")
    elif prof.variants and not variant and prof.strategy == "variant-matched":
        out.info("pathogen", "variant_default", f"{prof.name} is several viruses ({', '.join(v['name'] for v in prof.variants)}). No variant is chosen, so "
                 f"{prof.variants[0]['name']} is assumed for the reference and the Nextclade dataset.",
                 "Choose the variant you sequenced, or give a reference panel that holds all of them.", field="variant")
    fl = {} if re.match(r"(?i)^run on real data", prof.status) else prof.flags      # advice for a profile not yet run here
    if fl.get("high_diversity") and prof.strategy != "single":
        out.info("pathogen", "diversity", f"{prof.name} is highly diverse: a single reference maps divergent strains poorly. A panel of at least "
                 f"{prof.min_references} references covering the types you expect gives better genomes.", field="refs")
    if fl.get("recombination"):
        out.info("pathogen", "recombination", f"{prof.name} recombines: one tree can mislead for recombinant genomes.")
    if fl.get("reassortment") and prof.multi_segment:
        out.info("pathogen", "reassortment", f"The segments of {prof.name} reassort: each segment is analysed on its own, and their trees may differ.")
    if prof.target_regions and itype in ("bcl", "fastq"):
        out.info("pathogen", "target_regions", f"Samples that cover only the {' or '.join(r['name'] for r in prof.target_regions)} region are scored as REGION_ONLY, "
                 "not as failed genomes" + (" and typed with the region's Nextclade dataset when Nextclade download is on." if prof.region_datasets() else "."))
    if str(prof.get("topology") or "").startswith("circular") and itype in ("bcl", "fastq"):
        out.info("pathogen", "circular", f"The {prof.name} genome is circular: reads that span the origin map in two pieces on a linear reference, so the ends have lower depth.")
    if not re.match(r"(?i)^run on real data", prof.status):
        vs = prof.validation
        out.info("pathogen", "pathogen_unvalidated", f"{prof.name}: {vs['label']}. " + prof.status + (" Still missing: " + "; ".join(vs["missing"]) + "." if vs["missing"] else ""),
                 "Run it on a small public dataset and check the genomes, lineages and tree before relying on results.")
    if itype in ("bcl", "fastq") and (prof.get("amplicon") or {}).get("typical") and not str(P.get("primer_bed") or "").strip():
        out.info("consensus", "amplicon_no_primers", f"{prof.name} is often sequenced with tiled amplicons, but no primer scheme is set. "
                 "If your reads are amplicons, primer-derived bases can hide real variants.", "Set the primer BED in the mapping step, or ignore this for capture or metagenomic libraries.", field="primer_bed")


def _primer_bed(cfg: dict, P: dict, itype: str, mode: str, out: _Findings):
    path = str(P.get("primer_bed") or "").strip()
    if not path or itype not in ("bcl", "fastq") or mode == "check":
        return
    p = Path(path)
    if not p.is_file():
        out.err("consensus", "primer_bed_missing", f"The primer BED file was not found: {_short(path)}", field="primer_bed")
        return
    contigs, bad, n = set(), 0, 0
    with open(p, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            f = line.rstrip("\n").split("\t")
            n += 1
            try:
                if len(f) < 3 or int(f[1]) >= int(f[2]) or int(f[1]) < 0:
                    raise ValueError
                contigs.add(f[0])
            except ValueError:
                bad += 1
    if not n:
        out.err("consensus", "primer_bed_empty", "The primer BED file has no primers.", field="primer_bed")
    elif bad:
        out.err("consensus", "primer_bed_rows", f"{bad} of {n} primer rows are not valid BED lines (tab-separated contig, start, end with start before end).", field="primer_bed")
    refs = str(cfg.get("refs") or "").strip()
    if refs and contigs and Path(refs).is_file():
        try:
            got = _fasta(refs, "refs", "refs", "The reference panel", _Findings())
            if got:
                acc = {i.split("|")[0].split(".")[0] for i in got[0]}
                if not any(c.split(".")[0] in acc or c in got[0] for c in contigs):
                    out.warn("consensus", "primer_bed_contig", "None of the primer BED's contig names match a reference accession in the panel "
                             f"(BED: {', '.join(sorted(contigs)[:3])}), so no primers would be clipped.",
                             "Use the reference the scheme was designed on, with the same accession as the BED.", field="primer_bed")
        except Exception:  # noqa: BLE001
            pass


def _tool_settings(cfg: dict, P: dict, itype: str, mode: str, out: _Findings):
    """Settings that are each valid alone but wrong together. Ranges and lists are already checked per setting."""
    if itype not in ("bcl", "fastq") or mode == "check":
        return
    if P.get("fastp_adapters") == "custom" and not str(P.get("fastp_adapter_seq") or "").strip():
        out.err("qc", "adapter_missing", "Adapter trimming is set to 'custom' but no adapter sequence is given.",
                "Paste the read 1 adapter, or set adapter trimming back to auto-detect.", field="fastp_adapter_seq")
    elif P.get("fastp_adapters") != "custom" and (str(P.get("fastp_adapter_seq") or "").strip() or str(P.get("fastp_adapter_seq2") or "").strip()):
        out.info("qc", "adapter_unused", "A custom adapter is entered but adapter trimming is not set to 'custom', so it is ignored.", field="fastp_adapters")
    if not P.get("fastp_trim_tail") and not P.get("fastp_cut_right") and (int(P.get("fastp_cut_window") or 4) != 4 or int(P.get("fastp_cut_mean_q") or 20) != 20):
        out.info("qc", "window_unused", "The sliding-window settings only apply when 3' trimming or sliding-window trimming is on.", field="fastp_cut_window")
    if P.get("fastp_min_len") and int(P["fastp_min_len"]) > 150:
        out.warn("qc", "min_len_high", f"Reads shorter than {P['fastp_min_len']} bases are discarded; most Illumina reads here are 75 to 150 bases, so most reads may be lost.",
                 field="fastp_min_len")
    if str(P.get("iqtree_bootstrap")) == "0" and str(P.get("iqtree_alrt")) == "0":
        out.info("tree", "no_support", "Both branch-support measures are off: the tree will have no confidence values.", field="iqtree_bootstrap")
    if float(P.get("call_min_af") or 0.5) >= 0.9:
        out.warn("consensus", "af_strict", "Requiring 90% or more of the reads to agree leaves many positions as N when a sample is mixed or the depth is low.",
                 field="call_min_af")
    if P.get("treetime_clock_rate") and not P.get("run_treetime"):
        out.info("treetime", "rate_unused", "A fixed clock rate is entered but the time-scaled tree is off.", field="treetime_clock_rate")
    # genome QC cut-offs: a blank means the pathogen profile's own value (0.90 and 0.70 for Lassa)
    try:
        prof = _profile(P)
        pf = float(P["qc_pass_frac"]) if str(P.get("qc_pass_frac") or "").strip() else prof.pass_frac
        qf = float(P["qc_partial_frac"]) if str(P.get("qc_partial_frac") or "").strip() else prof.partial_frac
    except (TypeError, ValueError):
        pf = qf = None
    if pf is not None and qf is not None:
        if qf > pf:
            out.err("qcgenome", "qc_cutoffs_order", f"The PARTIAL cut-off ({qf:g}) is higher than the PASS cut-off ({pf:g}), so no genome could be PARTIAL.",
                    "Lower the PARTIAL cut-off or raise the PASS cut-off.", field="qc_partial_frac")
        elif pf < 0.5:
            out.warn("qcgenome", "qc_pass_low", f"A genome with only {pf:.0%} of its bases called would count as PASS: its tree and lineage results will be unreliable.", field="qc_pass_frac")
        if float(P.get("lineage_min_completeness") or 0.7) < qf:
            out.info("qcgenome", "lineage_gate_low", "Genomes that FAIL QC can still get a nearest-reference label because the lineage gate is lower than the PARTIAL cut-off.",
                     field="lineage_min_completeness")


def _gate_set(v) -> bool:
    """Is a gating setting 'set'? A file or folder path is set when not blank; a yes/no setting only when it is on."""
    if isinstance(v, bool):
        return v
    s = str(v or "").strip()
    return s not in ("", "false", "False")


def _optional(cfg: dict, P: dict, itype: str, mode: str, sample_ids: list, recs: list, out: _Findings):
    steps = {s["id"]: s for s in pipeline_steps.STEPS}
    for sid, st in steps.items():
        if not st["optional"]:
            continue
        g = st["gate"]
        vals = {pid: P.get(pid) for pid in [g["param"], *(g.get("also") or [])]}
        on = bool(vals[g["param"]]) if g["kind"] == "bool" else any(_gate_set(v) for v in vals.values())
        if not on:
            continue
        if itype not in st["applies"]:
            out.info(sid, "ignored_for_input", f"“{st['title']}” is set but is not used for {itype.upper()} input: it will be skipped.")
            continue
        if mode not in st["modes"]:
            out.info(sid, "ignored_in_mode", f"“{st['title']}” is set but does not run in “Check files only”.")
            continue
    if mode == "check":
        return
    applicable = lambda sid: itype in steps[sid]["applies"]  # noqa: E731

    host = str(P.get("host_ref") or "").strip()
    if host and applicable("host"):
        _guard("The host reference", "host", _fasta, host, "host", "host_ref", "The host reference", out)
    kdb = str(P.get("kraken_db") or "").strip()
    if kdb and applicable("screen"):
        d = Path(kdb)
        if not d.is_dir():
            out.err("screen", "kraken_missing", f"The Kraken2 database folder was not found: {_short(kdb)}", field="kraken_db")
        else:
            missing = [f for f in KRAKEN_FILES if not (d / f).is_file()]
            if missing:
                out.err("screen", "kraken_incomplete", f"This folder is not a complete Kraken2 database (missing {', '.join(missing)}).",
                        "Choose the folder that contains hash.k2d, opts.k2d and taxo.k2d.", field="kraken_db")
            else:
                gb = (d / "hash.k2d").stat().st_size / 1e9
                try:
                    avail = __import__("genosuv.demux", fromlist=["x"]).avail_ram()
                except Exception:  # noqa: BLE001
                    avail = 0
                if avail and gb * 1e9 > avail * 0.9:
                    out.warn("screen", "kraken_memory", f"The database needs about {gb:.0f} GB of memory and about {avail / 1e9:.0f} GB is free.",
                             "Use a smaller database (for example a Standard-8) or free memory.", field="kraken_db")
    kt = str(P.get("kraken_targets") or "").strip()
    if kt and applicable("screen"):
        if not Path(kt).is_file():
            out.err("screen", "targets_missing", f"The target taxa list was not found: {_short(kt)}", field="kraken_targets")
        elif not any(l.strip() for l in Path(kt).read_text(encoding="utf-8", errors="replace").splitlines()):
            out.err("screen", "targets_empty", "The target taxa list is empty.", field="kraken_targets")
        if not kdb:
            out.warn("screen", "targets_no_db", "A target list is set but there is no Kraken2 database, so it will not be used.", field="kraken_targets")
    ntc = [x for x in str(P.get("ntc_ids") or "").split(",") if x]
    if ntc and sample_ids:
        unknown = [x for x in ntc if x not in sample_ids]
        if unknown:
            out.warn("screen", "ntc_unknown", f"Negative control ID(s) not found among the samples: {', '.join(unknown[:4])}.",
                     "Use the Sample_IDs exactly as written in the SampleSheet.", field="ntc_ids")
    asy = str(P.get("assays") or "").strip()
    if asy and applicable("assays"):
        _guard("The assay table", "assays", _assays, asy, out)
    ot = str(P.get("offtarget") or "").strip()
    if ot and applicable("assays"):
        _guard("The off-target genomes", "assays", _fasta, ot, "assays", "offtarget", "The off-target FASTA", out)
        if not asy:
            out.warn("assays", "offtarget_no_assays", "Off-target genomes are set but there is no assay table, so they will not be used.", field="offtarget")
    gpc = str(P.get("ref_protein") or "").strip()
    if gpc and applicable("gpc"):
        try:
            from . import pathogens
            ant = pathogens.load(str(P.get("pathogen") or pathogens.DEFAULT)).antigen or {}
            expected = (ant.get("gene") or ant.get("product") or "the gene of interest", ant.get("protein_length"))
        except Exception:  # noqa: BLE001  (an unknown pathogen is reported elsewhere)
            expected = ("the gene of interest", None)
        _guard("The reference protein", "gpc", _protein, gpc, expected, out)
    ep = str(P.get("epitopes") or "").strip()
    if ep and applicable("gpc"):
        _guard("The epitope table", "gpc", _epitopes, ep, out)
        if not gpc:
            out.warn("gpc", "epitopes_no_gpc", "An epitope table is set but there is no reference GPC, so it will not be used.", field="epitopes")
    if applicable("amr"):
        _guard("The drug-target tables", "amr", _amr, cfg, P, out)
    for fid in ("nextclade_s", "nextclade_l"):
        d = str(P.get(fid) or "").strip()
        if d and applicable("nextclade"):
            dp = Path(d)
            if not dp.is_dir():
                out.err("nextclade", fid + "_missing", f"The Nextclade dataset folder was not found: {_short(d)}", field=fid)
            elif not (dp / "pathogen.json").is_file() or not (dp / "reference.fasta").is_file():
                out.err("nextclade", fid + "_incomplete", "This is not a Nextclade dataset (it needs pathogen.json and reference.fasta).",
                        "Download one with `nextclade dataset get`.", field=fid)
    if P.get("run_treetime") and applicable("treetime"):
        _dates_for_treetime(recs, out)
    if P.get("run_phylogeo") and applicable("phylogeo"):
        _places_for_phylogeo(recs, P, out)


_EXTRAS_FOR = {"run_beast": ("phylodyn", "beast"), "run_transmission": ("phylodyn", "transmission"), "run_denovo": ("denovo", "denovo"),
               "run_epitope": ("epitope", "epitope"), "run_quarto": ("quarto", "quarto")}


def _optional_modules(cfg: dict, P: dict, itype: str, mode: str, out: _Findings):
    """Things the newer optional steps need that the page can tell the user about before the run starts."""
    if mode == "check":
        return
    if _gate_set(P.get("run_transmission")) and P.get("transmission_method") == "transphylo" and not _gate_set(P.get("run_treetime")):
        out.warn("transmission", "transphylo_needs_treetime", "TransPhylo needs the time-scaled tree, so switch on the TreeTime step too (or choose outbreaker2).",
                 field="transmission_method")
    if _gate_set(P.get("run_epitope")) and not (_gate_set(P.get("ref_protein")) or _gate_set(P.get("run_antigen"))):
        out.warn("epitope", "epitope_needs_gene", "Epitope prediction works on the gene of interest: switch on that step (or give a reference protein).", field="run_epitope")
    if _gate_set(P.get("run_hyphy_tests")) and not (_gate_set(P.get("ref_protein")) or _gate_set(P.get("run_antigen"))):
        out.warn("selection_tests", "selection_tests_need_gene", "The selection and recombination tests work on the gene of interest: switch on that step (or give a reference protein).", field="run_hyphy_tests")
    if _gate_set(P.get("run_submission")) and not (_gate_set(P.get("confirm_release")) and _gate_set(P.get("salt_file"))):
        out.warn("submission", "submission_needs_consent", "The submission package is only built when you confirm consent for public release and give the salt file; "
                 "otherwise it writes a note and nothing else.", field="confirm_release")
    wanted: dict = {}
    for key, (group, step) in _EXTRAS_FOR.items():
        if _gate_set(P.get(key)):
            wanted.setdefault(group, (key, step))
    if not wanted:
        return
    from . import envinfo
    try:
        emode = envinfo.effective_mode()
    except Exception:
        return
    for group, (key, step) in wanted.items():
        try:
            ready = envinfo.extras_ready(group, emode)
        except Exception:
            continue
        if not ready:
            out.warn(step, group + "_tools_missing", f"This step needs {envinfo.EXTRAS[group]['label']}, which is not installed yet.",
                     "Open 'Set up this computer' and install it (optional items). Without it the step is skipped with a note.", field=key)


def _assays(path: str, out: _Findings):
    from . import assays
    p = Path(path)
    if not p.is_file():
        out.err("assays", "assays_missing", f"The assay table was not found: {_short(path)}", field="assays")
        return
    try:
        rows = _cached(p, "assays", lambda: assays.load_assays(p))
    except KeyError as e:
        out.err("assays", "assays_columns", f"The assay table needs the columns assay, role and sequence (missing {e}).", "Start from the template in genosuv/data/assays_template.tsv.", field="assays")
        return
    if not rows:
        out.err("assays", "assays_empty", "The assay table has no oligos.", field="assays")
        return
    bad = []
    for r in rows:
        seq, role = r.get("sequence", ""), r.get("role", "")
        if role not in ("F", "R", "P"):
            bad.append(f"{r.get('assay', '?')}/{r.get('oligo', '?')}: role '{role}' must be F, R or P")
        elif not seq or set(seq) - IUPAC:
            bad.append(f"{r.get('assay', '?')}/{r.get('oligo', '?')}: sequence has characters that are not nucleotide codes")
        elif not 12 <= len(seq) <= 45:
            bad.append(f"{r.get('assay', '?')}/{r.get('oligo', '?')}: {len(seq)} bases is not a primer or probe length")
    if bad:
        out.err("assays", "assays_rows", f"{len(bad)} oligo row(s) are invalid: " + "; ".join(bad[:3]) + ("…" if len(bad) > 3 else ""), field="assays")


def _protein(path: str, expected: tuple, out: _Findings):
    """Checks a user-supplied reference protein. `expected` is (gene name, length in the pathogen profile or None)."""
    gene, want = expected
    p = Path(path)
    if not p.is_file():
        out.err("gpc", "ref_protein_missing", f"The reference protein was not found: {_short(path)}", field="ref_protein")
        return
    text = "".join(l.strip() for l in p.read_text(encoding="utf-8", errors="replace").splitlines() if l.strip() and not l.startswith(">")).upper()
    if not text:
        out.err("gpc", "ref_protein_empty", "The reference protein has no sequence.", field="ref_protein")
    elif set(text) - PROTEIN:
        out.err("gpc", "ref_protein_not_protein", "The reference protein has characters that are not amino acids.", "It must be the protein sequence, not nucleotides.", field="ref_protein")
    elif set(text) <= set("ACGTUN") and len(text) > 50:
        out.warn("gpc", "ref_protein_looks_dna", "This sequence uses only A, C, G, T: is it DNA rather than a protein?", field="ref_protein")
    elif want and not (0.6 * want <= len(text) <= 1.6 * want):
        out.warn("gpc", "ref_protein_length", f"The reference protein is {len(text)} residues; this pathogen's {gene} is about {want}. "
                 "Is it the right gene?", field="ref_protein")


def _epitopes(path: str, out: _Findings):
    from . import gpc
    p = Path(path)
    if not p.is_file():
        out.err("gpc", "epitopes_missing", f"The epitope table was not found: {_short(path)}", field="epitopes")
        return
    try:
        rows = gpc.load_epitopes(p)
    except (ValueError, KeyError) as e:
        out.err("gpc", "epitopes_bad", f"The epitope table cannot be read ({str(e)[:100]}). Positions must look like 120,155-160.", field="epitopes")
        return
    if not rows:
        out.err("gpc", "epitopes_empty", "The epitope table has no rows.", field="epitopes")
    elif not any(r.get("pos_set") for r in rows):
        out.warn("gpc", "epitopes_no_positions", "No epitope has any positions, so nothing can be mapped.", field="epitopes")


def _amr(cfg: dict, P: dict, out: _Findings):
    """The antiviral drug-target tables: present, readable, every row sourced, positions inside the protein."""
    from . import amr_inputs
    markers = str(P.get("resistance_markers") or "").strip()
    targets = str(P.get("resistance_targets") or "").strip()
    if not markers and not targets:
        return
    if markers and not targets:
        out.err("amr", "amr_no_targets", "A marker table is set but no target table, so there is nothing to locate the markers in.",
                "Add a target table naming the gene, segment and numbering for each target.", field="resistance_targets")
        return
    if targets and not markers:
        out.warn("amr", "amr_no_markers", "A target table is set but no marker table, so the screen will not run.",
                 "Add a marker table, or clear the target table.", field="resistance_markers")
        return
    for field, path in (("resistance_targets", targets), ("resistance_markers", markers)):
        if not Path(path).is_file():
            out.err("amr", field + "_missing", f"The table was not found: {_short(path)}", field=field)
            return
    segs = [x["id"] for x in (_profile(P).get("segments") or [])] if isinstance(_profile(P), dict) else None
    chk = amr_inputs.check(targets, markers, str(P.get("resistance_regions") or "").strip() or None,
                           str(P.get("resistance_phenotypes") or "").strip() or None, segments=segs)
    for problem in chk["problems"][:20]:
        field = {"targets": "resistance_targets", "markers": "resistance_markers",
                 "regions": "resistance_regions", "phenotypes": "resistance_phenotypes"}.get(problem.get("table"), "resistance_markers")
        where = f"line {problem['line']}: " if problem.get("line") else ""
        if problem["code"] in ("source_missing",):
            out.err("amr", "amr_source_missing", f"{where}{problem['message']}",
                    "Every row must name where the claim comes from: a citation, DOI or URL.", field=field)
        else:
            out.err("amr", "amr_" + problem["code"], f"{where}{problem['message']}", field=field)
    if not chk["markers"]:
        out.err("amr", "amr_no_usable_markers", "No marker row could be used, so the screen has nothing to look for.",
                "Check the columns and that every row names a source.", field="resistance_markers")
        return
    out.info("amr", "amr_ready", _n(len(chk["markers"]), "marker") + " on " + _n(len(chk["targets"]), "target") +
             " will be screened. Variation at a drug-target site is not resistance: the page reports carriers over readable genomes only.",
             field="resistance_markers")


# ---------------------------------------------------------------- splitting, space, computer
def _demux(cfg: dict, P: dict, mode: str, run: dict, out: _Findings):
    method = P["demux_method"]
    lanes_set = [int(x) for x in str(P.get("lanes") or "").split(",") if x.strip().isdigit()]
    if run.get("lanes") and lanes_set:
        gone = [n for n in lanes_set if n not in run["lanes"]]
        if gone:
            out.err("demux", "lanes_missing", f"Lane(s) {', '.join(map(str, gone))} are not in this run (it has {', '.join(map(str, run['lanes']))}).", field="lanes")
    if method in ("basespace", "both"):
        if not P.get("bs_confirm"):
            out.err("demux", "bs_consent", "Confirm that this run may be uploaded to Illumina's cloud, or split on this computer.",
                    "Tick the confirmation on the Split reads step. It is asked every time.", field="bs_confirm")
        from . import basespace
        if not basespace.find_bs(P.get("bs_cli", "")):
            out.err("demux", "bs_cli", "The BaseSpace command-line tool (bs) was not found.", "Install it from “Set up this computer”, or set its location.", field="bs_cli")
        ss = (cfg.get("samplesheet") or "").strip()
        rd = (cfg.get("run_dir") or "").strip()
        if ss and rd and Path(ss).is_file() and Path(rd).is_dir() and Path(ss).parent.resolve() != Path(rd).resolve():
            out.err("demux", "bs_sheet_location", "For BaseSpace the SampleSheet must be inside the run folder (it is uploaded with the run).",
                    "Copy the sheet into the run folder, or split on this computer.", field="samplesheet")
        if mode == "pilot":
            out.warn("demux", "bs_pilot", "The quick test does not shorten the BaseSpace route: the whole run is uploaded.")
    if method == "local" and mode != "check":
        try:
            from . import demux
            w = int(P.get("workers") or 0)
            cpus = os.cpu_count() or 1
            if w > cpus:
                out.warn("demux", "workers_cpu", f"{w} workers on {cpus} CPUs will not be faster and will use more memory.", field="workers")
            ram = demux.avail_ram()
            if w and ram and w * demux.WORKER_RAM > ram * 0.8:
                out.warn("demux", "workers_ram", f"{w} workers need about {w * demux.WORKER_RAM / 1e9:.1f} GB and {ram / 1e9:.1f} GB is free: the split may run out of memory.",
                         "Lower the number of workers, or close other programs.", field="workers")
        except Exception:  # noqa: BLE001
            pass
    if mode == "pilot" and not lanes_set and run.get("lanes") and 1 not in run["lanes"]:
        out.err("demux", "pilot_lane", "The quick test uses lane 1 and this run has no lane 1.", "Set “Lanes to use”.", field="lanes")


def _space(cfg: dict, P: dict, mode: str, run: dict, runs_dir: Path, out: _Findings):
    if mode != "full" or not run.get("lanes"):
        return
    try:
        from . import wizard as w
        info = w.detect_run(cfg["run_dir"])
        need = info.get("est_fastq_bytes") or 0
        free = w.free_bytes(runs_dir)
    except Exception:  # noqa: BLE001
        return
    if not need or not free:
        return
    where = P.get("nf_workdir", "auto")
    gb = lambda b: f"{b / 1e9:.0f} GB"  # noqa: E731
    if free < need * 1.1:
        out.err("run", "disk_full", f"Not enough free space where runs are stored: {gb(free)} free, about {gb(need)} needed for the FASTQ files alone.",
                "Free space, or choose a bigger working folder (the folder button at the top).")
    elif free < need * 2.5:
        out.warn("run", "disk_tight", f"{gb(free)} free for about {gb(need)} of FASTQ files; the pipeline's intermediate files add more "
                 + ("(they are kept in the run folder)" if where in ("auto", "run") else "") + ".", "Make sure there is room for roughly twice the FASTQ size.")


def _computer(cfg: dict, mode: str, itype: str, env, paths: list, out: _Findings):
    if env:
        needs_pipeline = mode != "check"
        for c in env:
            if c.get("ok"):
                continue
            if c["id"] in ("python", "numpy"):
                out.err("run", "env_" + c["id"], f"{c['label']} is not available: {c.get('detail', '')}", c.get("fix", ""))
            elif needs_pipeline and "timed out" in str(c.get("detail", "")):
                # a check that did not answer in time (WSL waking up, a busy computer) is not evidence that the tool is missing: say so, do not block the start
                out.warn("run", "env_" + c["id"] + "_slow", f"{c['label']} did not answer in time ({c.get('detail', '')}). It may just be slow to wake up.",
                         "Press Re-check (or open a terminal and run  wsl  once) before starting; a run that cannot find it will say so in the console.")
            elif needs_pipeline and not c.get("optional"):
                out.err("run", "env_" + c["id"], f"{c['label']} is not ready ({c.get('detail', '')}).",
                        "Use “Set up this computer” or the fix button on the Review step." if c.get("fix") in ("setup_nextflow", "build_image", "bs_login") else (c.get("fix") or ""))
            elif needs_pipeline and c["id"] == "basespace":
                pass
    if os.name == "nt":
        from . import paths as P_, workspace
        for label, p in paths:
            if not p:
                continue
            s = str(p)
            if P_.is_unc(s):
                out.err("run", "unc_path", f"{label} is on a network share ({_short(s)}), which WSL cannot reach.",
                        "Copy it to a local disk, or map the share to a drive letter.")
            elif len(s) > MAX_WINDOWS_PATH:
                out.warn("run", "long_path", f"The path of {label} is {len(s)} characters long: Windows tools may fail above about 260.", "Move it to a shorter path.")
            elif "onedrive" in s.lower() and mode != "check":
                out.warn("run", "onedrive_path", f"{label} is inside OneDrive: files that sync or are 'online only' can fail or be read slowly during a long run.",
                         "Copy the data to a normal local folder first, or keep OneDrive from syncing it during the run.")
            elif mode != "check" and Path(s).exists():
                try:
                    if not workspace.wsl_can_see(Path(s)):
                        out.err("run", "wsl_invisible", f"{label} is on a drive WSL cannot see ({_short(s)}).",
                                "Reconnect the drive and restart WSL, or use another location.")
                except Exception:  # noqa: BLE001
                    pass


def _run_name(cfg: dict, runs_dir: Path, running, out: _Findings):
    raw = (cfg.get("run_name") or "").strip()
    nm = wizard.run_name(cfg)
    if raw and nm != raw:
        out.info("run", "name_adjusted", f"The run will be stored as “{nm}” (letters, numbers, . _ - only).", field="run_name")
    if not raw:
        out.info("run", "name_default", f"No run name given: “{nm}” will be used.", field="run_name")
    if nm in set(running):
        out.err("run", "name_running", f"“{nm}” already has a run in progress.", "Wait for it, cancel it, or use another name.", field="run_name")
        return
    d = Path(runs_dir) / nm
    if d.is_dir() and any(d.iterdir()):
        st = wizard.read_state(d) or {}
        what = {"failed": "stopped with an error", "cancelled": "was cancelled", "interrupted": "was interrupted"}.get(st.get("state"))
        out.warn("run", "name_exists", f"A run called “{nm}” already exists" + (f" and {what}" if what else "") + ": starting again here reuses and may overwrite its files.",
                 "Use “Resume” on the Runs page to continue it, or choose a new name." if what else "Choose a new name to keep the old results.", field="run_name")


# ---------------------------------------------------------------- the check
def check(cfg: dict, runs_dir, *, user_defaults=None, running=(), env=None, deep: bool = False) -> list:
    """All findings for a setup, errors first. Never raises."""
    out = _Findings()
    runs_dir = Path(runs_dir)
    mode = cfg.get("mode") if cfg.get("mode") in MODES else ("check" if cfg.get("kind") == "prepare" else "full")
    if cfg.get("kind") == "prepare":
        mode = "check"
    itype = _resolve_type(cfg, out)
    if itype != "bcl" and mode == "pilot":
        out.info("run", "pilot_unused", "The quick test applies to sequencing runs; this input is analysed in full.")
        mode = "full"
    P = _guard("The settings", "run", _params, cfg, user_defaults, out) or wizard.defaults(user_defaults)
    run: dict = {}
    sample_ids: list = []
    recs: list = []
    if itype == "bcl":
        run = _guard("The run folder", "data", _bcl_run, cfg, mode, out) or {}
        sample_ids = _guard("The sample sheet", "sheet", _sheet, cfg, P, mode, run, out) or []
        recs = _guard("The metadata", "sheet", _metadata, cfg, itype, mode, sample_ids, out) or []
        _guard("The splitting settings", "demux", _demux, cfg, P, mode, run, out)
        _guard("The disk space", "run", _space, cfg, P, mode, run, runs_dir, out)
    else:
        man = _guard("The input files", "data", _study_files if itype in ("alignment", "tree") else _reads_or_genomes, cfg, itype, out) or {}
        sample_ids = man.get("ids", [])
        if (cfg.get("metadata") or "").strip():
            recs = _guard("The sample table", "sheet", _metadata, cfg, itype, mode, sample_ids, out) or []
            if recs and sample_ids:
                from . import crosswalk
                cw = crosswalk.build(sample_ids, recs)
                if not sum(1 for r in cw["rows"] if r.get("lab_id")):
                    out.warn("sheet", "no_id_match", "None of the sample names match the table's sample-id column: no sample will get its clinical data.", field="metadata")
    _guard("The reference panel", "refs", _refs, cfg, mode, P, itype, out)
    _guard("The pathogen", "pathogen", _pathogen_notes, cfg, P, itype, mode, out)
    _guard("The primer scheme", "consensus", _primer_bed, cfg, P, itype, mode, out)
    _guard("The tool settings", "run", _tool_settings, cfg, P, itype, mode, out)
    _guard("The optional modules", "run", _optional, cfg, P, itype, mode, sample_ids, recs, out)
    _guard("The newer optional steps", "run", _optional_modules, cfg, P, itype, mode, out)
    _guard("The run name", "run", _run_name, cfg, runs_dir, running, out)
    watch = [("The run folder", cfg.get("run_dir")), ("Your data", cfg.get("input_path")), ("The reference panel", cfg.get("refs")),
             ("The sample sheet", cfg.get("samplesheet")), ("The metadata", cfg.get("metadata")), ("The working folder", str(runs_dir))]
    watch += [(wizard.PARAM_BY_ID[k]["label"], P.get(k)) for k in ("host_ref", "kraken_db", "assays", "ref_protein", "nextclade_s", "nextclade_l") if P.get(k)]
    _guard("The computer", "run", _computer, cfg, mode, itype, env, watch, out)
    order = {"error": 0, "warning": 1, "info": 2}
    return sorted(out.items, key=lambda f: order[f["level"]])


def enforce(cfg: dict, runs_dir, **kw) -> list:
    """Raise SetupError if there are errors; otherwise return the findings (warnings and info)."""
    f = check(cfg, runs_dir, **kw)
    if any(x["level"] == "error" for x in f):
        raise SetupError(f)
    return f


def summarise(findings: list) -> dict:
    n = {lv: sum(1 for f in findings if f["level"] == lv) for lv in LEVELS}
    return {"errors": n["error"], "warnings": n["warning"], "info": n["info"], "ok": n["error"] == 0}
