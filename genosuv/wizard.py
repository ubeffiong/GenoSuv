"""Logic behind the web setup window: environment checks, folder browsing, run detection, and the step plan.

No command-line skills are needed by the user: on Windows the Nextflow pipeline is run through WSL by writing a small
script and calling `wsl bash <script>`; everything else runs natively in Python.
"""
from __future__ import annotations

import json
import os
import re
import shlex
import shutil
import string
import subprocess
import sys
import time
from . import paths, proc, tool_params, util
from pathlib import Path

IS_WIN = os.name == "nt"
from .paths import have_workflow, repo_root  # noqa: E402

REPO = repo_root()
PKG = Path(__file__).resolve().parent
IMAGE = "genosuv:0.1.0"
WSL_ENV = 'export JAVA_HOME="$HOME/tools/jdk"; export PATH="$JAVA_HOME/bin:$HOME/tools:/usr/local/bin:/usr/bin:/bin:$PATH"'


# ---------------------------------------------------------------- helpers
def win_to_wsl(p: str | Path) -> str:
    """C:\\a b\\c -> /mnt/c/a b/c; POSIX paths pass through. Delegates to genosuv.paths so there is
    one translator; a network share raises (it used to become '//server/share', which WSL cannot open)."""
    return paths.translate(p, strict=True, allow_relative=True)


def _run(argv, timeout=25) -> tuple[int, str]:
    """One runner for the whole toolkit: see genosuv.proc.run."""
    return proc.run(argv, timeout=timeout)


def _bash(cmd: str, timeout=25):
    """Run a bash snippet in WSL (Windows) or the local shell."""
    argv = ["wsl", "-e", "bash", "-c", cmd] if IS_WIN else ["bash", "-c", cmd]
    rc, out = _run(argv, timeout)
    if rc == 124 and IS_WIN:                 # WSL asleep or busy: its first answer can take longer than a normal one; ask once more, patiently
        rc, out = _run(argv, max(60, timeout * 2))
    return rc, out


def free_bytes(path: str | Path) -> int:
    p = Path(path)
    while not p.exists() and p.parent != p:
        p = p.parent
    return shutil.disk_usage(p).free


# ---------------------------------------------------------------- environment
def _bs_check() -> dict:
    """Optional: Illumina BaseSpace CLI found and signed in."""
    from . import basespace
    exe = basespace.find_bs("")
    if not exe:
        return {"id": "basespace", "label": "Illumina BaseSpace CLI (optional cloud demultiplexing)", "ok": False, "optional": True,
                "detail": "not found", "fix": "Optional. Put bs.exe on PATH or set its location in Advanced settings."}
    ok = basespace.BS(exe).logged_in()
    return {"id": "basespace", "label": "Illumina BaseSpace CLI (optional cloud demultiplexing)", "ok": ok, "optional": True,
            "detail": "found, signed in" if ok else "found, not signed in", "fix": "" if ok else "bs_login"}


_ENV_CACHE: dict = {"at": 0.0, "value": None}
ENV_CACHE_SECONDS = 20.0


def env_check(max_age: float | None = None) -> list[dict]:
    """Each check: id, label, ok, detail, fix (a setup action id the window can run, or '' / a manual instruction).

    Probing WSL, Docker and Nextflow starts processes and takes seconds, and the UI asks for
    this on every status poll, so the result is cached briefly. Pass max_age=0 to force a
    fresh probe (right after an install, for example)."""
    age = ENV_CACHE_SECONDS if max_age is None else max_age
    if age and _ENV_CACHE["value"] is not None and (time.time() - _ENV_CACHE["at"]) < age:
        return [dict(c) for c in _ENV_CACHE["value"]]
    out = _env_check_uncached()
    _ENV_CACHE.update(at=time.time(), value=[dict(c) for c in out])
    return out


def _env_check_uncached() -> list[dict]:
    out = []
    out.append({"id": "python", "label": "Python 3.10+", "ok": sys.version_info >= (3, 10),
                "detail": sys.version.split()[0], "fix": ""})
    try:
        import numpy  # noqa: F401
        out.append({"id": "numpy", "label": "numpy (needed for demultiplexing)", "ok": True, "detail": numpy.__version__, "fix": ""})
    except ImportError:
        out.append({"id": "numpy", "label": "numpy (needed for demultiplexing)", "ok": False, "detail": "missing",
                    "fix": "Run once:  pip install numpy"})
    if IS_WIN:
        rc, o = _run(["wsl", "-l", "-q"])
        if rc == 124:
            rc, o = _run(["wsl", "-l", "-q"], 60)
        ok = rc == 0 and bool(o.strip())
        out.append({"id": "wsl", "label": "WSL2 (Linux layer used to run Nextflow)", "ok": ok,
                    "detail": (o.split()[0] if ok else "not installed"),
                    "fix": "" if ok else "Open PowerShell as administrator, run  wsl --install , restart the PC, then reopen this window."})
        if not ok:
            return out + [{"id": x, "label": l, "ok": False, "detail": "needs WSL", "fix": ""}
                          for x, l in (("docker", "Docker"), ("nextflow", "Nextflow + Java"), ("image", "GenoSuv container image"))]
    rc, o = _bash("docker version --format '{{.Server.Version}}' 2>&1 | head -1")
    dok = rc == 0 and re.match(r"^\d+\.", o or "") is not None
    out.append({"id": "docker", "label": "Docker (runs the analysis tools)", "ok": dok, "detail": o.splitlines()[0] if dok else "not running",
                "fix": "" if dok else "Install/start Docker Desktop (enable 'Use the WSL 2 based engine' and WSL integration), then press Re-check."})
    rc, o = _bash('export JAVA_HOME="$HOME/tools/jdk"; export PATH="$JAVA_HOME/bin:$HOME/tools:$PATH"; '
                  'command -v nextflow >/dev/null && nextflow -version 2>&1 | grep -i "version" | head -1')
    nok = rc == 0 and "version" in o.lower()
    out.append({"id": "nextflow", "label": "Nextflow + Java (workflow engine)", "ok": nok, "detail": o.strip() or "not installed",
                "fix": "" if nok else "setup_nextflow"})
    if dok:
        rc, o = _bash(f"docker image inspect {IMAGE} --format '{{{{.Id}}}}' 2>&1 | head -1")
        iok = rc == 0 and o.startswith("sha256")
    else:
        iok = False
    out.append(_bs_check())
    out.append({"id": "image", "label": f"GenoSuv container image ({IMAGE})", "ok": iok, "detail": "built" if iok else "not built",
                "fix": "" if iok else ("build_image" if dok else "")})
    return out


# ---------------------------------------------------------------- file browser
def browse(path: str | None, runs=None) -> dict:
    """List one folder for the picker. Only places `pathguard` allows: the first call (no path) returns the start points (home, the
    working folder, folders the user added, other drives), never the whole disk. Links that lead out of the allowed places and
    credential or system folders are left out of the listing; `parent` is '' where going up would leave the allowed places."""
    from . import pathguard
    if not path:
        return {"path": "", "parent": "", "entries": pathguard.start_points(runs), "start": True}
    p = pathguard.check(path, runs)
    if not p.is_dir():
        raise ValueError("not a folder")
    ents = []
    try:
        for c in sorted(p.iterdir(), key=lambda c: (not c.is_dir(), c.name.lower())):
            try:
                d = c.is_dir()
                if c.name.startswith("$") or c.name.startswith("."):
                    continue
                if c.is_symlink() or c.name.lower() in pathguard.SECRET_NAMES:
                    try:
                        pathguard.check(c, runs)                       # a link must lead somewhere allowed
                    except pathguard.PathBlocked:
                        continue
            except OSError:
                continue
            ents.append({"name": c.name, "dir": d, "path": str(c)})
    except PermissionError:
        raise ValueError("permission denied")
    try:
        par = pathguard.check(p.parent, runs) if p.parent != p else None
    except pathguard.PathBlocked:
        par = None
    return {"path": str(p), "parent": str(par) if par else "", "entries": ents[:2000], "truncated": len(ents) > 2000}


# ---------------------------------------------------------------- run detection
def detect_files(path: str, kind: str = "auto", metadata_path: str | None = None) -> dict:
    """What the page shows after the user picks FASTQ/FASTA data: kind, layout, samples (capped), warnings, id changes, metadata mapping."""
    from . import inputs, metadata
    if kind in ("alignment", "tree"):                       # a ready alignment or tree: check it the way the run will, and list what it holds
        from . import studyio
        import tempfile
        with tempfile.TemporaryDirectory() as td:
            try:
                res = studyio.import_study(td, alignment_dir=path if kind == "alignment" else None, tree_dir=path if kind == "tree" else None)
            except studyio.StudyInputError as e:
                return {"kind": kind, "layout": kind, "n_samples": 0, "samples": [], "warnings": [str(e)], "n_warnings": 1, "id_changes": [], "n_files": 0, "bytes": 0, "ignored": [], "path": str(path)}
        rows = [{"id": r["sample"], "info": f"{r['segment']}: {r['length'] or ''} {r['note']}".strip(), "files": 1} for r in res["rows"]]
        return {"kind": kind, "layout": kind, "n_samples": res["samples"], "samples": rows, "warnings": res["warnings"][:40], "n_warnings": len(res["warnings"]),
                "id_changes": [], "n_files": len(rows), "bytes": 0, "ignored": [], "path": str(path),
                **({"metadata": metadata_preview(metadata_path)} if metadata_path else {})}
    man = inputs.detect_input(path, kind=kind, peek=True)
    pub = inputs.public(man)
    rows = []
    for s in pub["samples"][:300]:
        if "records" in s:
            rows.append({"id": s["id"], "info": ", ".join(f"{r['segment']} {r['length']:,} nt" for r in s["records"]), "files": 1})
        else:
            pk = (s.get("peek") or {}).get("r1") or {}
            rows.append({"id": s["id"], "info": ("paired" if s["paired"] else "single-end") + (f", {pk['len_mean']:.0f} bp reads" if pk.get("len_mean") else "")
                         + (f", {s['lanes']} lanes" if s.get("lanes", 1) > 1 else "") + ("" if s.get("gz", True) else ", uncompressed"),
                         "files": len(s["r1"]) + len(s["r2"]), "bytes": s.get("bytes", 0)})
    out = {"kind": man["kind"], "layout": man["layout"], "n_samples": len(pub["samples"]), "samples": rows, "warnings": man["warnings"][:40],
           "n_warnings": len(man["warnings"]), "id_changes": man.get("id_changes", [])[:40], "n_files": man.get("n_files", 0), "bytes": man.get("bytes", 0),
           "ignored": man.get("ignored", [])[:20], "path": man.get("path", path)}
    for k in ("n_fastq", "n_fasta", "sheets"):
        if k in man:
            out[k] = man[k]
    if metadata_path:
        out["metadata"] = metadata_preview(metadata_path)
    return out


def metadata_preview(path: str, user_map: dict | None = None) -> dict:
    """Headers, a few rows, the guessed column mapping and what is missing, for the mapping table."""
    from . import metadata
    raw = metadata.read_table(path)
    if not raw:
        raise ValueError("the metadata file has no rows")
    heads = list(raw[0].keys())
    g = metadata.guess_mapping(heads, user_map)
    return {"headers": heads, "rows": [list(r.values())[:12] for r in raw[:5]], "n_rows": len(raw), "mapping": g["mapping"], "unmapped": g["unmapped"],
            "missing": g["missing"], "fields": sorted(metadata.COLUMN_MAP)}


def detect_run(path: str) -> dict:
    p = Path(path)
    if not p.is_dir():
        raise ValueError("not a folder")
    info: dict = {"run_dir": str(p), "has_bcl": (p / "Data" / "Intensities" / "BaseCalls").is_dir(),
                  "runinfo": str(p / "RunInfo.xml") if (p / "RunInfo.xml").exists() else "", "notes": []}
    sheets = sorted(c for c in p.glob("*.csv") if "sample" in c.name.lower() and "fixed" not in c.name.lower())
    info["samplesheet"] = str(sheets[0]) if sheets else ""
    xl = sorted(c for c in p.glob("*.xlsx") if not c.name.startswith("~$"))
    info["metadata"] = str(xl[0]) if xl else ""
    if len(sheets) > 1:
        info["notes"].append(f"{len(sheets)} SampleSheet-like files found; using {sheets[0].name}")
    if len(xl) > 1:
        info["notes"].append(f"{len(xl)} Excel files found; using {xl[0].name}")
    if info["has_bcl"]:
        from . import demux
        bc = p / "Data" / "Intensities" / "BaseCalls"
        lanes = sorted(int(c.name[1:]) for c in bc.glob("L00*"))
        info["lanes"] = lanes
        try:
            clusters = sum(n for ln in lanes for _, n in demux.read_bci(bc / f"L{ln:03d}" / f"s_{ln}.bci"))
            info["clusters"] = clusters
            info["est_fastq_bytes"] = int(clusters * 0.7 * 0.94 * 298)   # PF 70%, ~94% assigned, ~298 B per gzip'd pair (pilot-measured)
            info["bcl_bytes"] = sum(f.stat().st_size for ln in lanes for f in (bc / f"L{ln:03d}").glob("0001.bcl.bgzf")) * 310 \
                if (bc / "L001").exists() else 0
        except Exception as e:  # noqa: BLE001
            info["notes"].append(f"could not read tile index: {e}")
    else:
        info["notes"].append("No Data/Intensities/BaseCalls folder: BCL files not found (use an existing FASTQ folder instead).")
    return info


# ---------------------------------------------------------------- step plan
def genosuv_step(title: str, *args, progress: str | None = None) -> dict:
    return {"title": title, "argv": [sys.executable, "-m", "genosuv", *map(str, args)], "progress": progress}


# Files of the desktop app that the pipeline container never runs: editing them must not force an image rebuild
# (a rebuild also drops the Nextflow resume, so it would throw away finished work for no reason).
_IMAGE_IRRELEVANT = {"wizard.html", "web.py", "wizard.py", "setupcheck.py", "pipeline_steps.py", "installer.py", "workspace.py",
                     "envinfo.py", "gitops.py", "basespace.py", "bsapps.py", "bsdoctor.py", "sessionreport.py", "sessionlog.py",
                     "wslconfig.py", "tool_params.py"}


def source_stamp() -> str:
    """A short fingerprint of everything baked into the container image: the GenoSuv package and the tool environment.

    The image is rebuilt whenever this differs from the stamp stored in the image, so a code change can never run
    against an image built from older code (the workflow's pre-flight check would refuse it minutes into the run)."""
    import hashlib
    h = hashlib.sha256()
    pkg = PKG                                                # the package itself, whether this is a checkout or an installed copy
    files = sorted(p for p in pkg.rglob("*")
                   if p.is_file() and "__pycache__" not in p.parts and p.suffix != ".pyc" and p.name not in _IMAGE_IRRELEVANT)
    files += [REPO / "pyproject.toml", REPO / "containers" / "environment.yml", REPO / "containers" / "Dockerfile"]
    for p in files:
        if p.is_file():
            h.update((p.relative_to(pkg.parent) if pkg in p.parents else p.relative_to(REPO)).as_posix().encode() + b"|" + p.read_bytes().replace(b"\r\n", b"\n") + b"|")
    return h.hexdigest()[:16]


def pipeline_image() -> str:
    """The container image the workflow uses (the default `process.container` of nextflow.config)."""
    try:
        m = re.search(r"^\s*container\s*=\s*'([^']+)'", (REPO / "workflows" / "nextflow.config").read_text(encoding="utf-8"), re.M)
        return m.group(1) if m else "genosuv:0.1.0"
    except OSError:
        return "genosuv:0.1.0"


def image_guard(w, resume: bool) -> str:
    """Bash that makes sure the container image matches this GenoSuv before Nextflow starts, building it when not.

    Sets NF_RESUME: after a rebuild it is empty, because Nextflow cannot tell that the image changed and would
    reuse results made by the old code."""
    img, stamp = pipeline_image(), source_stamp()
    q = shlex.quote
    dockerfile, context = q(w(REPO / "containers" / "Dockerfile")), q(w(REPO))
    lines = [
        f'NF_RESUME="{"-resume" if resume else ""}"',
        "if ! command -v docker >/dev/null 2>&1; then",
        "  echo 'Docker is not available in this environment. Start Docker Desktop (with WSL integration on) or choose the conda mode in Settings.' >&2; exit 1",
        "fi",
        "if ! docker info >/dev/null 2>&1; then",
        "  echo 'Docker is installed but not running. Start Docker Desktop, wait until it says it is running, then start again.' >&2; exit 1",
        "fi",
        "HAVE=$(docker image inspect --format '{{ index .Config.Labels \"org.genosuv.src\" }}' " + q(img) + " 2>/dev/null || true)",
        'if [ "$HAVE" != ' + q(stamp) + " ]; then",
        f'  echo "The container image {img} is missing or older than this GenoSuv: building it now (a few minutes; finished work is kept)."',
        f"  if ! docker build -f {dockerfile} --build-arg GENOSUV_SRC={stamp} -t {q(img)} {context}; then",
        "    echo 'Building the container image failed (see the lines above: usually no internet, no disk space, or Docker stopped).' >&2; exit 1",
        "  fi",
        '  NF_RESUME=""',
        "fi",
    ]
    return "\n".join(lines) + "\n"


def nextflow_script(cfg: dict, run: Path) -> str:
    """Bash script that runs the pipeline (via WSL on Windows)."""
    w = win_to_wsl if IS_WIN else str
    refs = cfg.get("refs") or ""
    itype = cfg.get("input_type") or "bcl"
    if itype == "bcl":
        # prepare writes the repaired sheet before this script runs, but only when a RunInfo.xml was available
        has_ri = bool(cfg.get("run_dir")) and (Path(cfg["run_dir"]) / "RunInfo.xml").exists()
        ss = (run / "prepare" / "SampleSheet.fixed.csv") if has_ri else Path(cfg["samplesheet"])
        input_args = ["--fastq_dir", w(cfg["fastq_dir"]), "--samplesheet", w(ss), "--metadata", w(cfg["metadata"])]
    elif itype == "fastq":
        input_args = ["--fastq_dir", w(run / "reads"), "--prepared_dir", w(run / "prepare")]
    elif itype in ("alignment", "tree"):
        # a ready alignment or tree: the workflow checks it itself; the optional table is read in whatever layout it has
        input_args = [f"--{itype}_dir", w(cfg["input_path"])] + (["--metadata", w(cfg["metadata"])] if cfg.get("metadata") else [])
    else:
        input_args = ["--fasta_dir", w(run / "consensus"), "--prepared_dir", w(run / "prepare")]
    P0 = cfg.get("_P") or validate_params(cfg.get("params"), cfg.get("_user_defaults"))
    where = P0.get("nf_workdir", "auto")
    if where == "auto":
        where = "run" if cfg.get("mode") == "full" else "wsl"
    # Nextflow's work folder holds every intermediate BAM/VCF. In WSL's home it lives on the Windows system drive's virtual disk, which a
    # full run can fill; in the run folder it lives on the user's chosen working folder (slower, but that disk was checked for space).
    workdir = w(run / "nfwork") if where == "run" else "$HOME/nfwork_" + re.sub(r"\W+", "_", run.name)
    mode = P0.get("exec_mode", "auto")
    if mode == "auto":
        from . import envinfo
        mode = envinfo.effective_mode()
    if not have_workflow():
        raise ValueError(f"The pipeline files were not found (looked for workflows/main.nf under {REPO}). This install is missing its data files: "
                         "reinstall GenoSuv, or run it from a source checkout (GENOSUV_ROOT can point at a folder that holds workflows/).")
    parts = ["nextflow", "run", w(REPO / "workflows" / "main.nf"), "-profile", PROFILE_OF.get(mode, "docker"), "-ansi-log", "false", "$NF_RESUME",
             "-w", workdir, "--outdir", w(run / "results"),
             "--run_id", re.sub(r"\W+", "_", run.name), *input_args, *(["--lasv_refs", w(refs)] if refs else [])]
    parts += nf_args(cfg.get("_P") or validate_params(cfg.get("params"), cfg.get("_user_defaults")), w)
    q = " ".join(p if p.startswith(("$HOME", "$NF_RESUME")) else shlex.quote(p) for p in parts)
    guard = image_guard(w, not cfg.get("fresh")) if mode == "docker" else f'NF_RESUME="{"" if cfg.get("fresh") else "-resume"}"\n'
    # Run from the run's own folder: Nextflow keeps its cache and session lock (.nextflow/) in the launch directory, so
    # two runs started from one shared directory fight over the same lock ("Unable to acquire lock on session").
    rd = shlex.quote(w(run))
    env = WSL_ENV + ('\nexport PATH="$HOME/.genosuv/envs/genosuv-tools/bin:$PATH"' if mode == "conda" else "")
    return f"#!/usr/bin/env bash\nset -o pipefail\n{env}\nmkdir -p {rd} && cd {rd}\n{guard}{q}\n"


PROFILE_OF = {"conda": "local", "docker": "docker", "apptainer": "apptainer", "singularity": "singularity_sif"}


def wrap_bash(script_path: Path) -> list[str]:
    return ["wsl", "-e", "bash", win_to_wsl(script_path)] if IS_WIN else ["bash", str(script_path)]


# ---------------------------------------------------------------- user-adjustable settings
# Every setting has a built-in default (shown pre-filled in the setup window); the user may change any of them.
# kind: int | float | bool | choice | text | path.  target: demux = `genosuv demux` flag, nf = Nextflow --param, plan = used by the planner.
PARAMS: list[dict] = [
    # --- demultiplexing
    dict(id="mismatches", group="Splitting reads by sample", label="Index mismatches allowed", kind="choice", choices=["0", "1"], default="1",
         target="demux", help="Per index read. 1 is the BCL Convert default; 0 is stricter and loses reads with a sequencing error in the index."),
    dict(id="i2", group="Splitting reads by sample", label="i5 index orientation", kind="choice", choices=["auto", "forward", "revcomp"],
         default="auto", target="demux", help="Auto tests both orientations on the data and uses the one that matches the sample sheet."),
    dict(id="lanes", group="Splitting reads by sample", label="Lanes to use", kind="text", default="", target="demux", pattern=r"^(\d+(,\d+)*)?$",
         help="Blank = all lanes. Example: 1,2. (The quick test always uses lane 1 unless you set lanes here.)"),
    dict(id="pilot_tiles", group="Splitting reads by sample", label="Tiles per lane in the quick test", kind="int", default=2, min=1, max=50,
         target="plan", help="Only used by the quick test. More tiles = more reads = better genomes, but slower."),
    dict(id="workers", group="Splitting reads by sample", label="Worker processes (0 = automatic)", kind="int", default=0, min=0, max=64,
         target="demux", help="Automatic uses the CPUs and RAM of this computer. Lower it if the computer becomes unresponsive."),
    dict(id="demux_method", group="Splitting reads by sample", label="Splitting method", kind="choice", choices=["local", "basespace", "both"],
         default="local", target="plan", help="local = this computer (private, resumable, no upload). basespace = Illumina's BCL Convert in the cloud "
         "(upload the run, wait, download). both = run both, compare them, and use the one chosen below for the pipeline."),
    dict(id="pipeline_fastq", group="Splitting reads by sample", label="FASTQ the pipeline uses when both are run", kind="choice",
         choices=["local", "basespace"], default="local", target="plan",
         help="With 'local' the pipeline starts as soon as the local split is done and the BaseSpace run follows as a cross-check."),
    dict(id="compare_deep", group="Splitting reads by sample", label="Reads per sample to compare base-by-base (0 = reports only)", kind="int",
         default=1000, min=0, max=100000, target="plan", help="Only for full runs of 'both'. Needs both sides to cover the same clusters."),
    dict(id="bs_confirm", group="Illumina BaseSpace (optional cloud demultiplexing)", label="I confirm the run may be uploaded to Illumina's cloud",
         kind="bool", default=False, target="plan", help="The raw run (patient-derived sequence data, possibly human reads) leaves this computer and may use "
         "iCredits and cloud storage. Check your data-sharing approvals first. Required for basespace/both."),
    dict(id="bs_experiment_name", group="Illumina BaseSpace (optional cloud demultiplexing)", label="BaseSpace run name", kind="text", default="",
         target="plan", pattern=r"^[A-Za-z0-9 _.-]{0,80}$", help="Blank = the run folder name. A run already in BaseSpace is recognised by this name OR by its "
         "RunInfo run id and is reused, never uploaded twice."),
    dict(id="bs_cli", group="Illumina BaseSpace (optional cloud demultiplexing)", label="BaseSpace CLI (bs) location", kind="path", default="", target="plan",
         help="Blank = auto-detect (lassa_upload/bs.exe from your first upload, or bs on PATH)."),
    dict(id="bs_use_run_sheet", group="Illumina BaseSpace (optional cloud demultiplexing)", label="Use the sample sheet already in BaseSpace", kind="bool",
         default=False, target="plan", help="Off (recommended): the corrected sheet is uploaded, because a sheet with the wrong cycle count makes BCL Convert fail."),
    dict(id="bs_replace_partial", group="Illumina BaseSpace (optional cloud demultiplexing)", label="Replace a partial/failed upload", kind="bool",
         default=False, target="plan", help="Moves the partial run to the BaseSpace trash and uploads again. `bs` cannot resume an upload."),
    dict(id="bs_download", group="Illumina BaseSpace (optional cloud demultiplexing)", label="What to download from BaseSpace", kind="choice",
         choices=["auto", "all", "reports", "subset"], default="auto", target="plan",
         help="auto = everything when the pipeline uses Illumina's FASTQ, otherwise reports plus a few samples (enough to compare, no 160 GB download). "
              "reports = report files only."),
    dict(id="bs_subset_n", group="Illumina BaseSpace (optional cloud demultiplexing)", label="Samples whose reads are downloaded for the comparison", kind="int",
         default=4, min=1, max=60, target="plan", help="The busiest samples in our own split are used."),
    dict(id="bs_tiles", group="Illumina BaseSpace (optional cloud demultiplexing)", label="BCL Convert tile filter (advanced)", kind="text", default="",
         target="plan", pattern=r"^[A-Za-z0-9_,:.*-]{0,200}$", help="Blank = whole run. The quick test applies to the local splitter only."),
    dict(id="bs_poll_seconds", group="Illumina BaseSpace (optional cloud demultiplexing)", label="Status check interval (seconds)", kind="int", default=60,
         min=5, max=3600, target="plan", help=""),
    # --- genome calling
    dict(id="min_depth", group="Genome calling", label="Minimum read depth for a base call", kind="int", default=10, min=1, max=1000, target="nf",
         help="Positions below this depth are written as N in the consensus."),
    dict(id="strict_validation", group="Genome calling", label="Stop if the SampleSheet has errors", kind="bool", default=False, target="nf",
         help="Off: report problems and continue (the repaired sheet is used). On: stop at the first error."),
    dict(id="isnv_min_depth", group="Within-host variants (iSNV)", label="Minimum depth", kind="int", default=100, min=1, max=100000, target="nf",
         help="Minority variants are only called where depth is at least this."),
    dict(id="isnv_min_af", group="Within-host variants (iSNV)", label="Minimum allele frequency", kind="float", default=0.03, min=0.001, max=0.5,
         target="nf", help="0.03 = 3%. Lower values find more variants and more sequencing noise."),
    dict(id="isnv_replicates", group="Within-host variants (iSNV)", label="Repeat libraries of one specimen (table)", kind="path", default="", target="nf",
         help="Optional table with columns 'sample' and 'group'. Samples that share a group are repeat sequencing libraries of the same specimen; a minority variant is "
              "kept only if the repeat shows it too (at a similar frequency). Blank = every sample on its own."),
    dict(id="isnv_replicate_tolerance", group="Within-host variants (iSNV)", label="Largest frequency difference between repeats", kind="float", default=0.10, min=0.0, max=0.5,
         target="nf", help="0.10 = repeat libraries may differ by up to 10 percentage points and still confirm each other."),
    # --- phylogeny and clusters
    dict(id="cluster_snps", group="Clusters and trees", label="SNP distance for a cluster", kind="int", default=5, min=0, max=500, target="nf",
         help="Genomes within this many SNPs are grouped. Closeness is not proof of transmission."),
    dict(id="include_refs_in_tree", group="Clusters and trees", label="Include reference genomes in the tree", kind="bool", default=True,
         target="nf", help="Gives context but makes the tree step slower with a large panel."),
    dict(id="run_treetime", group="Clusters and trees", label="Time-scaled tree (TreeTime)", kind="bool", default=False, target="nf",
         help="Needs collection dates and enough temporal signal; exploratory."),
    dict(id="run_place", group="Clusters and trees", label="Place new sequences on an existing tree", kind="bool", default=False, target="nf",
         help="Adds new sequences to a tree you already have without rebuilding it. Parsimony on a fixed topology: not a replacement for a full tree, "
              "and a periodic full rebuild is still advised."),
    dict(id="place_tree", group="Clusters and trees", label="Existing tree to place on (Newick)", kind="path", default="", target="nf",
         help="The tree whose tips are the sequences in the alignment below. Branch lengths are kept; the tree itself is not changed."),
    dict(id="place_alignment", group="Clusters and trees", label="Alignment of that tree (FASTA)", kind="path", default="", target="nf",
         help="The alignment the existing tree was built from: one sequence per tip, same names."),
    dict(id="place_new", group="Clusters and trees", label="New sequences to place (FASTA, aligned to the same columns)", kind="path", default="", target="nf",
         help="Each is placed where it adds the fewest substitutions. Placement order matters and is recorded: each sequence is added before the next."),
    dict(id="place_rebuild_pct", group="Clusters and trees", label="Advise a full rebuild above this percentage placed", kind="float", default=20.0, min=1.0, max=100.0,
         target="nf", help="Advisory only. A default rule of thumb, not a validated cutoff: when more than this share of tips were placed incrementally, rebuild the tree."),
    dict(id="place_max_ambiguous", group="Clusters and trees", label="Largest share of unknown bases to place a sequence", kind="float", default=0.2, min=0.0, max=1.0,
         target="nf", help="Sequences with more N, gap or ambiguity-code sites than this are reported but not placed. A default, not a validated cutoff."),
    dict(id="geo_level", group="Reporting", label="Geographic detail in outputs", kind="choice", choices=["state", "lga"], default="state",
         target="nf", help="LGA is finer and increases re-identification risk in any shared file."),
    # --- contamination / other pathogens
    dict(id="min_reads", group="Other-pathogen screening (needs a Kraken2 database)", label="Minimum reads to call", kind="int", default=10, min=1,
         max=100000, target="nf", help="Detection is not causation: confirm with an orthogonal test."),
    dict(id="min_rpm", group="Other-pathogen screening (needs a Kraken2 database)", label="Minimum reads per million", kind="float", default=1.0,
         min=0.0, max=1000000.0, target="nf", help=""),
    dict(id="ntc_fold", group="Other-pathogen screening (needs a Kraken2 database)", label="Fold over negative control", kind="float", default=10.0,
         min=1.0, max=1000.0, target="nf", help="A sample must exceed the negative controls by this factor."),
    dict(id="ntc_ids", group="Other-pathogen screening (needs a Kraken2 database)", label="Negative-control Sample_IDs", kind="text", default="",
         target="nf", pattern=r"^[A-Za-z0-9_.,-]*$", help="Comma-separated, as written in the SampleSheet."),
    # --- structure
    dict(id="pdb_file", group="GPC structure colouring", label="Structure file (PDB or mmCIF)", kind="path", default="", target="nf",
         help="A structure of this gene, from the PDB or a prediction. With one, the dashboard draws the backbone with each residue coloured by how often it varied here; without one, the colouring scripts for ChimeraX and PyMOL are still written."),
    dict(id="pdb_offset", group="GPC structure colouring", label="Residue numbering offset", kind="int", default=0, min=-1000, max=1000, target="nf",
         help="GPC numbering to structure residue numbering."),
    dict(id="pdb_chain", group="GPC structure colouring", label="Chain", kind="text", default="A", target="nf", pattern=r"^[A-Za-z0-9]{1,4}$", help=""),
    dict(id="pdb_model", group="GPC structure colouring", label="ChimeraX model", kind="text", default="#1", target="nf", pattern=r"^#?\d+(\.\d+)?$", help=""),
    # --- performance
    dict(id="nf_workdir", group="Performance", label="Where the pipeline keeps intermediate files", kind="choice", choices=["auto", "wsl", "run"], default="auto",
         target="plan", help="auto = in the run folder for full runs (on your chosen working folder, which was checked for free space) and inside WSL for quick tests (faster). "
                              "A full run's intermediates can be far larger than the free space on the Windows system drive."),
    dict(id="exec_mode", group="Performance", label="How the analysis tools run", kind="choice", choices=["auto", "docker", "conda", "apptainer", "singularity"], default="auto",
         target="plan", help="auto = the best for this computer (see Set up this computer). docker = tools come in a container (needs Docker). "
                              "conda = tools come from a conda environment GenoSuv creates for you (no Docker needed). "
                              "apptainer / singularity = container image files (.sif) on a cluster; see `genosuv hpc` and `genosuv runtime sif`."),
    dict(id="max_cpus", group="Performance", label="Maximum CPUs for the pipeline (0 = automatic)", kind="int", default=0, min=0, max=256,
         target="nf", help="Automatic uses all CPUs. Lower it to keep the computer usable while a run is going."),
    # --- optional input files (blank = not used)
    dict(id="assays", group="Optional input files", label="Primer/probe table (verified oligos)", kind="path", default="", target="nf", help="Enables assay-mismatch analysis."),
    dict(id="ref_protein", group="Optional input files", label="Reference protein of the gene of interest (FASTA)", kind="path", default="", target="nf",
         help="Enables the gene-of-interest analysis (GPC for Lassa virus) with your own reference protein; blank uses the one in the pathogen profile when that is switched on. 'Fetch from NCBI…' reads it from the RefSeq record (or an accession you give) and says whether it matches the profile's."),
    dict(id="epitopes", group="Optional input files", label="Curated epitope table", kind="path", default="", target="nf", help=""),
    dict(id="host_ref", group="Optional input files", label="Host (human) reference FASTA", kind="path", default="", target="nf", help="Removes host reads before analysis. No file yet? Press 'Download from NCBI…' to fetch the human reference (T2T-CHM13v2.0 or GRCh38; about 1 GB to download, 3 GB on disk)."),
    dict(id="kraken_db", group="Optional input files", label="Kraken2 database folder", kind="path", default="", target="nf", help="Enables other-pathogen screening."),
    dict(id="kraken_targets", group="Optional input files", label="Target taxa list", kind="path", default="", target="nf", help="One taxon name per line."),
    dict(id="offtarget", group="Optional input files", label="Off-target genomes FASTA (assay specificity)", kind="path", default="", target="nf",
         help="Genomes of organisms that are not the target, to test whether your primers and probes also match them. 'Fetch from NCBI…' collects RefSeq genomes of the organisms you name (a suggested list of common look-alikes, not a validated panel)."),
    dict(id="nextclade_s", group="Optional input files", label="Nextclade dataset, S segment", kind="path", default="", target="nf", help=""),
    dict(id="nextclade_l", group="Optional input files", label="Nextclade dataset, L segment", kind="path", default="", target="nf", help=""),
]
PARAMS.extend(tool_params.TOOL_PARAMS)        # the per-tool settings (fastp, Kraken2, bcftools, IQ-TREE ...)
PARAM_BY_ID = {p["id"]: p for p in PARAMS}
NO_SAVE = {"bs_confirm", "bs_replace_partial"}   # consent-type settings are asked every time, never remembered


# Settings that were renamed to a pathogen-neutral name: {old: new}. The old name is still accepted from saved settings, run records and the
# command line (the new name wins if both are given); the page and every new record use the new name.
DEPRECATED_PARAMS = {"ref_gpc": "ref_protein"}


def rename_deprecated(given: dict | None) -> dict:
    out = dict(given or {})
    for old, new in DEPRECATED_PARAMS.items():
        if old in out:
            v = out.pop(old)
            if new not in out or out[new] in ("", None):
                out[new] = v
    return out


def defaults(user_defaults: dict | None = None) -> dict:
    d = {p["id"]: p["default"] for p in PARAMS}
    for k, v in rename_deprecated(user_defaults).items():
        if k in d:
            d[k] = v
    return d


def _coerce(p: dict, v):
    """Validate one value against its schema entry; returns the typed value or raises ValueError with a readable message."""
    name = p["label"]
    k = p["kind"]
    if k == "bool":
        if isinstance(v, bool):
            return v
        if v is None or str(v).strip() == "":
            return False                       # a blank switch is off (an older page blanked the switches of steps that were off)
        if str(v).lower() in ("true", "1", "yes", "on"):
            return True
        if str(v).lower() in ("false", "0", "no", "off"):
            return False
        raise ValueError(f"{name}: must be on or off")
    if k in ("int", "float"):
        try:
            x = int(v) if k == "int" else float(v)
        except (TypeError, ValueError):
            raise ValueError(f"{name}: '{v}' is not a number")
        if x != x or not (p.get("min", -1e18) <= x <= p.get("max", 1e18)):
            raise ValueError(f"{name}: must be between {p.get('min')} and {p.get('max')}")
        return x
    if k == "multi":
        items = [x.strip() for x in (v if isinstance(v, (list, tuple)) else re.split(r"[;,]", str(v or ""))) if str(x).strip()]
        ok = {o["v"] for o in p["options"]}
        for x in items:
            if x not in ok and not (p.get("custom") and re.fullmatch(p.get("custom_pattern", r"^[A-Za-z0-9 ._-]{1,60}$"), x)):
                raise ValueError(f"{name}: '{x}' is not one of the choices")
        return ",".join(dict.fromkeys(items))
    if k == "choice":
        if str(v) not in p["choices"]:
            raise ValueError(f"{name}: choose one of {', '.join(p['choices'])}")
        return str(v)
    s = str(v if v is not None else "").strip()
    if k == "text":
        if not re.match(p.get("pattern", r"^[^\n\r]*$"), s):
            raise ValueError(f"{name}: unexpected characters")
        if p.get("forbid") and re.search(p["forbid"], s):
            raise ValueError(f"{name}: this option is set by the pipeline itself and cannot be repeated here")
        return s
    if k == "path":
        if s and not Path(s).exists():
            raise ValueError(f"{name}: file or folder not found: {s}")
        return s
    raise ValueError(f"{name}: unsupported setting type")


def validate_params(given: dict | None, user_defaults: dict | None = None) -> dict:
    """Full effective settings = defaults (optionally the user's saved defaults) overridden by `given`; every value validated.
    Unknown names are rejected (nothing the user types is ever passed to a command unless it is in the schema)."""
    out = defaults(user_defaults)
    for k, v in rename_deprecated(given).items():
        if k not in PARAM_BY_ID:
            raise ValueError(f"unknown setting '{k}'")
        out[k] = v
    return {k: _coerce(PARAM_BY_ID[k], v) for k, v in out.items()}


def nf_args(P: dict, w) -> list[str]:
    """Nextflow `--name value` arguments for every pipeline setting (always explicit, so the run record is complete)."""
    out: list[str] = []
    for p in PARAMS:
        if p["target"] != "nf":
            continue
        v = P[p["id"]]
        if p["kind"] == "path":
            if v:
                out += [f"--{p['id']}", w(v)]
        elif p["kind"] == "bool":
            out += [f"--{p['id']}", "true" if v else "false"]
        elif p["id"] == "max_cpus":
            if v:
                out += ["--max_cpus", str(v)]
        elif p["kind"] in ("text", "choice", "multi") and v == "":
            continue
        else:
            out += [f"--{p['id']}", str(v)]
    return out


STATE_FILE = "run_state.json"


def read_state(run: Path) -> dict | None:
    try:
        return json.loads((run / STATE_FILE).read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return None


def write_state(run: Path, state: dict):
    util.atomic_write_json(run / STATE_FILE, state)


def resumable(runs: Path) -> list[dict]:
    """Runs whose last attempt did not finish: failed, cancelled, or interrupted (server/PC stopped mid-run)."""
    out = []
    for d in sorted(p for p in runs.iterdir() if p.is_dir() and not p.name.startswith(".")):
        st = read_state(d)
        if st and st.get("state") in ("failed", "cancelled", "interrupted"):
            out.append({"name": d.name, "kind": st.get("kind"), "mode": (st.get("cfg") or {}).get("mode", ""),
                        "state": st["state"], "step": st.get("step", ""), "when": st.get("finished") or st.get("started"),
                        "attempts": len(st.get("history", []))})
    return out


def reveal(path: str, runs: Path, extra_allowed=()) -> str:
    """Show a folder (or select a file) in the system file manager. Only paths inside runs/ or a folder the user chose
    for a run are allowed. Returns what was opened."""
    p = Path(path).resolve()
    allowed = [runs.resolve()] + [Path(x).resolve() for x in extra_allowed if x]
    if not any(p == a or a in p.parents for a in allowed):
        raise ValueError("that location is outside the working folders")
    if not p.exists():
        raise ValueError("path does not exist")
    if IS_WIN:
        subprocess.Popen(["explorer", "/select," + str(p)] if p.is_file() else ["explorer", str(p)])
    elif sys.platform == "darwin":
        subprocess.Popen(["open", "-R", str(p)] if p.is_file() else ["open", str(p)])
    else:
        subprocess.Popen(["xdg-open", str(p if p.is_dir() else p.parent)])
    return str(p)


def bs_cfg_for_run(runs: Path, name: str) -> dict:
    """The BaseSpace settings of a run, derived from what the run was started with (so health checks and fixes use the same names/folders)."""
    run = runs / run_name({"run_name": name})
    st = read_state(run) or {}
    cfg = st.get("cfg") or {}
    try:
        P = json.loads((run / "params_used.json").read_text(encoding="utf-8"))
    except (OSError, ValueError):
        P = {}
    if not cfg.get("run_dir"):
        raise ValueError("this run has no sequencing run folder recorded: start it from the setup window first")
    fixed = run / "prepare" / "SampleSheet.fixed.csv"
    out = {"run_dir": cfg["run_dir"], "samplesheet_name": Path(cfg.get("samplesheet") or "SampleSheet.csv").name,
           "experiment_name": P.get("bs_experiment_name") or re.sub(r"[^A-Za-z0-9_.-]+", "_", Path(cfg["run_dir"]).name),
           "outdir": str(run / "fastq_basespace"), "corrected_sheet": str(fixed) if fixed.exists() else None, "run": run.name}
    return out


def run_name(cfg: dict) -> str:
    return re.sub(r"[^A-Za-z0-9_.-]+", "_", cfg.get("run_name") or Path(cfg.get("run_dir") or "run").name)[:60] or "run"


def _plan_files(cfg: dict, run: Path, kind: str, itype: str) -> list[dict]:
    """FASTQ reads or FASTA genomes as input: no sample sheet and no demultiplexing; metadata is optional."""
    src = (cfg.get("input_path") or "").strip()
    if not src:
        raise ValueError("choose your FASTQ files or FASTA genomes")
    steps = []
    if itype in ("alignment", "tree"):
        chk = ["import-study", "--outdir", run / "study_check", f"--{itype}-dir", src]
        if cfg.get("metadata"):
            chk += ["--metadata", cfg["metadata"]]
        steps.append(genosuv_step(f"Check your {itype} (nothing is run yet)", *chk))
        if kind == "prepare":
            return steps
        if kind != "all":
            raise ValueError("use 'all' or 'prepare' for alignment or tree input")
        if shutil.which("wsl") or not IS_WIN:
            from . import workspace
            workspace.ensure_pipeline_ok(run)
        sh = run / "run_pipeline.sh"
        sh.write_bytes(nextflow_script(dict(cfg), run).encode())
        steps.append({"title": "Run the analysis pipeline (Nextflow)", "argv": wrap_bash(sh), "progress": None})
        return steps
    iargs = ["ingest", "--input", src, "--outdir", run, "--type", itype]
    if cfg.get("metadata"):
        iargs += ["--metadata", cfg["metadata"]]
    for k, v in (cfg.get("metadata_map") or {}).items():
        if not re.fullmatch(r"[^=\n\r]{1,120}", str(k)) or not re.fullmatch(r"[a-z_]{0,40}", str(v)):
            raise ValueError("bad column mapping")
        iargs += ["--map", f"{k}={v}"]
    if kind == "prepare":
        steps.append(genosuv_step("Check your " + ("reads" if itype == "fastq" else "genomes") + " (nothing is copied)", *iargs, "--dry-run"))
        return steps
    if kind != "all":
        raise ValueError("use 'all' or 'prepare' for FASTQ/FASTA input")
    if not cfg.get("refs") and itype == "fastq":
        raise ValueError("choose or download a reference panel first")
    steps.append(genosuv_step("Check and stage your " + ("reads" if itype == "fastq" else "genomes"), *iargs))
    if shutil.which("wsl") or not IS_WIN:
        from . import workspace
        workspace.ensure_pipeline_ok(run)
    sh = run / "run_pipeline.sh"
    sh.write_bytes(nextflow_script(dict(cfg), run).encode())
    steps.append({"title": "Run the analysis pipeline (Nextflow)", "argv": wrap_bash(sh), "progress": None})
    return steps


SESSION_KINDS = ("prepare", "demux", "all")       # the kinds that analyse data and produce results


def session_dir(runs_dir: Path, cfg: dict, resume: Path | None = None) -> Path:
    """The folder one run session writes into.

    A session gets its OWN folder. Reusing `runs/<name>` meant a second run of the same name
    wrote into the first one's results: the report, the sample table and the consensus genomes
    were replaced in place, and the earlier session's outputs could no longer be compared with
    the later one - or even identified as different. Maintenance tasks (installing Nextflow,
    building the image, signing in) keep a single named folder: they produce no results.

    Resuming is not a new session: it continues in the folder it started in."""
    if resume is not None:
        resume = Path(resume)
        if not resume.is_dir():
            raise ValueError(f"there is no run folder to resume at {resume}")
        return resume
    base = run_name(cfg)
    if cfg.get("kind") not in SESSION_KINDS:
        d = runs_dir / base
        d.mkdir(parents=True, exist_ok=True)
        return d
    stamp = time.strftime("%Y%m%d-%H%M%S")
    d = runs_dir / f"{base}_{stamp}"
    n = 2
    while d.exists():                                   # two starts within the same second
        d = runs_dir / f"{base}_{stamp}-{n}"
        n += 1
    d.mkdir(parents=True, exist_ok=False)
    return d


def session_base(folder_name: str) -> str:
    """'261031_20261113-143755' -> '261031'. The run a session belongs to."""
    return re.sub(r"_\d{8}-\d{6}(-\d+)?$", "", folder_name or "")


def build_plan(cfg: dict, runs_dir: Path, run: Path | None = None) -> tuple[Path, list[dict]]:
    """cfg: kind (prepare|demux|all|setup_nextflow|build_image|fetch_refs|fetch_accession|fetch_context), run_dir, samplesheet, metadata, run_name, mode, refs.

    `run` is the session folder to write into; without it the plan uses runs_dir/<run_name>,
    which is what the tests and any direct caller expect."""
    kind = cfg["kind"]
    name = run_name(cfg)
    run = Path(run) if run is not None else runs_dir / name
    run.mkdir(parents=True, exist_ok=True)
    steps: list[dict] = []
    if kind == "setup_nextflow":
        sh = run / "setup_nextflow.sh"
        sh.write_bytes((REPO / "tools" / "setup_wsl.sh").read_bytes())
        return run, [{"title": "Install Java + Nextflow", "argv": wrap_bash(sh), "progress": None}]
    if kind == "build_image":
        sh = run / "build_image.sh"
        sh.write_bytes(f"#!/usr/bin/env bash\nset -e\ncd {shlex.quote(win_to_wsl(REPO))}\n"
                       f"docker build -f containers/Dockerfile -t {IMAGE} .\necho BUILD_OK\n".encode())
        return run, [{"title": "Build container image (about 10 minutes the first time)", "argv": wrap_bash(sh), "progress": None}]
    if kind == "bs_login":
        from . import basespace
        exe = basespace.find_bs(cfg.get("bs_cli", ""))
        if not exe:
            raise ValueError("BaseSpace CLI (bs) not found")
        return run, [{"title": "Sign in to BaseSpace (a browser window opens)", "argv": [*exe, "auth"], "progress": None}]
    if kind in ("fetch_accession", "fetch_context"):
        from . import pathogens
        prof = pathogens.load(str(cfg.get("pathogen") or pathogens.DEFAULT))
        dest = run / ("fetched" if kind == "fetch_accession" else "context")
        if kind == "fetch_accession":
            accs = [a for a in re.split(r"[\s,;]+", str(cfg.get("accessions") or "")) if a]
            if not accs or len(accs) > 50 or not all(re.fullmatch(r"[A-Za-z0-9_.]{4,20}", a) for a in accs):
                raise ValueError("give one or more accessions (GenBank genomes such as MZ123456.1, or sequencing runs such as SRR1234567), separated by spaces or commas")
            mp = int(cfg.get("max_pairs") or 0)
            return run, [{"title": "Fetch " + (accs[0] if len(accs) == 1 else f"{len(accs)} accessions") + " from NCBI / ENA",
                          "argv": [sys.executable, "-m", "genosuv", "--pathogen", prof.id, "fetch", *accs, "--outdir", str(dest), *(["--max-pairs", str(mp)] if mp > 0 else [])],
                          "progress": None}]
        P = cfg.get("params") or {}
        pick = lambda k, d="": P.get(k, cfg.get(k, d))          # the page sends the settings in params; the older card sent them at the top level
        n = max(3, min(int(pick("context_n", 50) or 50), 500))
        strat = str(pick("context_strategy", "closest") or "closest")
        if strat not in ("closest", "temporal_uniform", "geographic_weighted", "max_diversity"):
            raise ValueError("unknown way of choosing context genomes")
        win = str(pick("context_window", "auto") or "auto")
        if win not in ("auto", "wide", "any"):
            raise ValueError("unknown time window")
        argv = [sys.executable, "-m", "genosuv", "--pathogen", prof.id, "context", "--outdir", str(dest), "--n", str(n), "--strategy", strat, "--window", win]
        for k, flag in (("context_since", "--since"), ("context_until", "--until")):
            v = str(pick(k) or "").strip()
            if v:
                if not re.fullmatch(r"\d{4}", v):
                    raise ValueError("years have four digits, for example 2021")
                argv += [flag, v]
        if cfg.get("metadata") and Path(cfg["metadata"]).is_file():
            argv += ["--focal-metadata", cfg["metadata"]]
        from . import context
        for c in re.split(r"[;,]", str(pick("context_country") or "")):
            c = c.strip()
            if c and (c in ("@samples", "@any") or (c.startswith("@") and c[1:] in context.REGIONS) or re.fullmatch(r"[A-Za-z][A-Za-z .()-]{1,60}", c)):
                argv += ["--country", c]
            elif c:
                raise ValueError(f"'{c}' is not a place GenoSuv can use")
        return run, [{"title": "Fetch public context genomes from NCBI", "argv": argv, "progress": None}]
    if kind == "fetch_refs":
        refs = run / "refs"
        from . import pathogens
        pid = str(cfg.get("pathogen") or pathogens.DEFAULT)
        prof = pathogens.load(pid)                     # an unknown name is refused here, with the list of valid ones
        variant = str(cfg.get("variant") or "")
        if prof.id == pathogens.DEFAULT:
            return run, [{"title": "Download LASV references from NCBI and build the panel",
                          "argv": [sys.executable, str(REPO / "tools" / "fetch_lasv_panel.py"), "--outdir", str(refs)], "progress": None}]
        has_ref = any(v.get("accessions") for v in prof.variants) if variant == "all" else bool(prof.reference_accessions(variant or None))
        if not has_ref:
            raise ValueError(f"{prof.name} has no reference accession in its profile{' for that variant' if variant else ''}: provide your own reference panel (accession|label|{prof.primary})")
        return run, [{"title": f"Download the {prof.name} reference from NCBI",
                      "argv": [sys.executable, "-m", "genosuv", "--pathogen", prof.id, "fetch-panel", "--outdir", str(refs), *(["--variant", variant] if variant else [])],
                      "progress": None}]

    P = validate_params(cfg.get("params"), cfg.get("_user_defaults"))
    cfg = dict(cfg, _P=P)
    (run / "params_used.json").write_text(json.dumps(P, indent=1), encoding="utf-8")   # provenance: what this run was set to
    itype = cfg.get("input_type") or "bcl"
    if itype in ("fastq", "fasta", "alignment", "tree"):
        return run, _plan_files(cfg, run, kind, itype)
    ss, md = cfg.get("samplesheet", ""), cfg.get("metadata", "")
    if not (ss and md):
        raise ValueError("a SampleSheet and a metadata workbook are required")
    prep = run / "prepare"
    pargs = ["prepare", "--samplesheet", ss, "--metadata", md, "--outdir", prep]
    if cfg.get("run_dir") and (Path(cfg["run_dir"]) / "RunInfo.xml").exists():
        pargs += ["--run-dir", cfg["run_dir"]]
    steps.append(genosuv_step("Check SampleSheet and metadata", *pargs))
    if kind == "prepare":
        return run, steps
    fq, fqb = run / "fastq", run / "fastq_basespace"
    method = P["demux_method"]
    if kind in ("demux", "all"):
        if not cfg.get("run_dir"):
            raise ValueError("choose the sequencing run folder")
    has_ri = bool(cfg.get("run_dir")) and (Path(cfg["run_dir"]) / "RunInfo.xml").exists()
    fixed = prep / "SampleSheet.fixed.csv"
    use_bs = method in ("basespace", "both")
    if use_bs and kind in ("demux", "all"):
        if not P["bs_confirm"]:
            raise ValueError("BaseSpace needs your confirmation that the run may be uploaded to Illumina's cloud "
                             "(tick the box in Advanced settings or the Splitting method panel).")
        from . import basespace
        bs_exe = basespace.find_bs(P["bs_cli"])
        if not bs_exe:
            raise ValueError("BaseSpace CLI (bs) not found. Set its location in Advanced settings.")
        if Path(cfg["samplesheet"]).parent.resolve() != Path(cfg["run_dir"]).resolve():
            raise ValueError("for BaseSpace the SampleSheet must be inside the run folder (it is uploaded with the run)")

    def local_step():
        d = ["demux", "--run-dir", cfg["run_dir"], "--samplesheet", str(fixed) if has_ri else ss,
             "--outdir", fq, "--progress-file", run / "demux_progress.json", "--mismatches", P["mismatches"], "--i2", P["i2"]]
        if P["workers"]:
            d += ["--workers", P["workers"]]
        if cfg.get("mode") == "pilot":
            d += ["--max-tiles", P["pilot_tiles"], "--lanes", *(P["lanes"].split(",") if P["lanes"] else ["1"])]
        elif P["lanes"]:
            d += ["--lanes", *P["lanes"].split(",")]
        if cfg.get("fresh"):
            d += ["--fresh"]
        return genosuv_step("Split reads by sample (local demultiplexer)", *d, progress=str(run / "demux_progress.json"))

    def bs_step():
        exp = P["bs_experiment_name"] or re.sub(r"[^A-Za-z0-9_.-]+", "_", Path(cfg["run_dir"]).name)
        d = ["basespace", "--run-dir", cfg["run_dir"], "--samplesheet-name", Path(cfg["samplesheet"]).name, "--outdir", fqb,
             "--name", exp, "--confirm-cloud", "--poll-seconds", P["bs_poll_seconds"], "--bs", bs_exe[0],
             "--progress-file", run / "bs_progress.json"]
        if has_ri:
            d += ["--corrected-sheet", fixed]
        if P["bs_use_run_sheet"]:
            d += ["--use-run-sheet"]
        if P["bs_replace_partial"]:
            d += ["--replace-partial"]
        if P["bs_tiles"]:
            d += ["--tiles", P["bs_tiles"]]
        mode = P["bs_download"]
        if mode == "auto":
            mode = "all" if (method == "basespace" or P["pipeline_fastq"] == "basespace") else "subset"
        d += ["--download", mode]
        if mode == "subset":
            d += ["--subset-n", P["bs_subset_n"], "--subset-from", fq]
        return genosuv_step("Illumina BaseSpace: upload, demultiplex in the cloud, download", *d, progress=str(run / "bs_progress.json"))

    def compare_step():
        return genosuv_step("Compare local and Illumina demultiplexing", "demux-compare", "--local", fq, "--illumina", fqb,
                            "--out", run / "compare", *(["--deep", P["compare_deep"]] if P["compare_deep"] else []))

    use_fq = fqb if (method == "basespace" or (method == "both" and P["pipeline_fastq"] == "basespace")) else fq
    cfg = dict(cfg, fastq_dir=str(use_fq))
    if kind in ("demux", "all"):
        if method == "local":
            steps.append(local_step())
        elif method == "basespace":
            steps.append(bs_step())
    if kind == "all":
        if not cfg.get("refs"):
            raise ValueError("choose or download a reference panel first")
        if shutil.which("wsl") or not IS_WIN:
            from . import workspace
            workspace.ensure_pipeline_ok(run)        # WSL must be able to see the drive the run lives on
        sh = run / "run_pipeline.sh"
        sh.write_bytes(nextflow_script(cfg, run).encode())
        pipe = {"title": "Run the analysis pipeline (Nextflow)", "argv": wrap_bash(sh), "progress": None}
    if method == "both" and kind in ("demux", "all"):
        steps.append(local_step())
        if kind == "all" and use_fq == fq:
            steps.append(pipe)                       # results start as soon as the local split is done; BaseSpace follows as a cross-check
            pipe = None
        steps.append(bs_step())
        if cfg.get("mode") == "full":
            steps.append(compare_step())
    if kind == "all" and pipe:
        steps.append(pipe)
    return run, steps
