"""A reproducibility record for a run, and a check that the software it describes has not drifted.

A result is only as reproducible as the facts needed to repeat it. This collects those facts, as hashes and version strings, never data:

  settings   hash of the run's settings (the same rule the dashboard uses for `params_hash`, so the two agree)
  tools      the version each pipeline tool reported (`pipeline_info/VERSIONS.txt`, or what `genosuv verify` read)
  images     container image digests, when `containers/image-digests.json` exists (written from a real build; absent = "not pinned")
  python     the interpreter and the hash of `requirements.lock`
  inputs     a role, a size and a sha256 per input file: never a file name or a value

`record` writes `results/provenance/repro.json`; `check` recomputes and lists what changed. Nothing runs a pipeline or reads sequence or
patient values. Hashing a file is not reading its contents into any output.
"""
from __future__ import annotations

import hashlib
import json
import platform
import re
import sys
from datetime import date
from importlib import metadata
from pathlib import Path

SCHEMA = 1
REPO = Path(__file__).resolve().parent.parent
LOCK = REPO / "requirements.lock"
DIGESTS = REPO / "containers" / "image-digests.json"


def file_digest(path) -> dict:
    h, n = hashlib.sha256(), 0
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
            n += len(chunk)
    return {"sha256": h.hexdigest(), "bytes": n}


def settings_hash(params: dict) -> str:
    """Same rule as dashboard Results.params_hash (salts excluded), but the full digest."""
    safe = {k: v for k, v in sorted((params or {}).items()) if "salt" not in k.lower()}
    return hashlib.sha256(json.dumps(safe, sort_keys=True, default=str).encode()).hexdigest()


def read_params(run_dir, results_dir=None) -> dict:
    for p in (Path(run_dir) / "params_used.json", (Path(results_dir) / ".." / "params_used.json") if results_dir else None):
        if p and p.is_file():
            try:
                return json.loads(p.read_text(encoding="utf-8"))
            except ValueError:
                return {}
    return {}


def parse_versions(text: str) -> dict:
    """{tool: version} from VERSIONS.txt lines such as 'samtools 1.20' or 'fastp: 0.23.4'."""
    out = {}
    for line in (text or "").splitlines():
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        m = re.match(r"^([A-Za-z0-9_.\-]+)\s*[:=\s]\s*v?(\d+(?:\.\d+)+\S*)", line)
        if m:
            out[m.group(1).lower()] = m.group(2)
    return out


def versions_from_probe(found: dict) -> dict:
    """{tool: version} from `verify.probe()` output ({package: (rc, text)}), only for tools that answered."""
    from . import verify
    out = {}
    for pkg, got in (found or {}).items():
        if got and got[0] in (0, 1):
            v = verify.first_version(got[1])
            if v:
                out[pkg] = v
    return out


def collect(results_dir, run_dir=None, tool_versions: dict | None = None, inputs: dict | None = None, lock: Path | None = None,
            digests: Path | None = None) -> dict:
    from . import __version__
    results = Path(results_dir)
    run = Path(run_dir) if run_dir else results.parent
    params = read_params(run, results)
    vt = results / "pipeline_info" / "VERSIONS.txt"
    tools = dict(tool_versions or {}) or (parse_versions(vt.read_text(encoding="utf-8", errors="replace")) if vt.is_file() else {})
    lk = lock or LOCK
    dg = digests or DIGESTS
    images = {}
    if dg.is_file():
        try:
            images = json.loads(dg.read_text(encoding="utf-8"))
        except ValueError:
            images = {}
    ins = {}
    for role, p in (inputs or {}).items():
        if p and Path(p).is_file():
            ins[role] = file_digest(p)
    return {"schema": SCHEMA, "genosuv": __version__,
            "python": f"{sys.version_info.major}.{sys.version_info.minor}.{sys.version_info.micro}", "system": f"{platform.system()} {platform.machine()}",
            "settings": {"count": len(params), "sha256": settings_hash(params)} if params else {},
            "tools": dict(sorted(tools.items())),
            "images": images, "images_pinned": bool(images),
            "lock": file_digest(lk) if lk.is_file() else {},
            "inputs": ins,
            "notes": [n for n in ("settings file not found" if not params else "", "no tool versions recorded" if not tools else "",
                                  "container images are not pinned (no containers/image-digests.json)" if not images else "",
                                  "no requirements.lock" if not lk.is_file() else "") if n]}


def write(results_dir, bundle: dict) -> Path:
    p = Path(results_dir) / "provenance" / "repro.json"
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(json.dumps(bundle, indent=2, sort_keys=True) + "\n", encoding="utf-8", newline="\n")
    return p


def record_versions_file(results_dir, tools: dict) -> bool:
    """Write `pipeline_info/VERSIONS.txt` (what the dashboard methods footer shows) only when it does not exist. True when written."""
    p = Path(results_dir) / "pipeline_info" / "VERSIONS.txt"
    if p.is_file() or not tools:
        return False
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text("# written by genosuv repro\n" + "\n".join(f"{k} {v}" for k, v in sorted(tools.items())) + "\n", encoding="utf-8", newline="\n")
    return True


def drift(recorded: dict, current: dict) -> list:
    """What differs between a recorded bundle and a freshly collected one: [{component, recorded, current}]."""
    out = []

    def add(c, a, b):
        if a != b:
            out.append({"component": c, "recorded": a, "current": b})

    add("genosuv", recorded.get("genosuv"), current.get("genosuv"))
    add("python", recorded.get("python"), current.get("python"))
    add("settings", (recorded.get("settings") or {}).get("sha256"), (current.get("settings") or {}).get("sha256"))
    add("lock", (recorded.get("lock") or {}).get("sha256"), (current.get("lock") or {}).get("sha256"))
    for t in sorted(set(recorded.get("tools") or {}) | set(current.get("tools") or {})):
        add(f"tool:{t}", (recorded.get("tools") or {}).get(t), (current.get("tools") or {}).get(t))
    for i in sorted(set(recorded.get("images") or {}) | set(current.get("images") or {})):
        add(f"image:{i}", (recorded.get("images") or {}).get(i), (current.get("images") or {}).get(i))
    for r in sorted(set(recorded.get("inputs") or {}) | set(current.get("inputs") or {})):
        add(f"input:{r}", (recorded.get("inputs") or {}).get(r, {}).get("sha256"), (current.get("inputs") or {}).get(r, {}).get("sha256"))
    return out


# ---------------------------------------------------------------- the Python lock file
def closure(roots=("genosuv",)) -> dict:
    """{distribution: version} for the roots and everything they require (unconditional requirements and the ones whose markers hold here)."""
    seen, todo = {}, list(roots)
    while todo:
        name = todo.pop()
        key = re.sub(r"[-_.]+", "-", name).lower()
        if key in seen:
            continue
        try:
            d = metadata.distribution(name)
        except metadata.PackageNotFoundError:
            continue
        seen[key] = d.version
        for req in d.requires or []:
            if "extra ==" in req:
                continue
            m = re.match(r"^\s*([A-Za-z0-9_.\-]+)", req)
            if not m:
                continue
            if ";" in req:
                try:
                    from packaging.markers import Marker
                    if not Marker(req.split(";", 1)[1].strip()).evaluate():
                        continue
                except Exception:
                    pass
            todo.append(m.group(1))
    return dict(sorted(seen.items()))


def lock_text(pins: dict | None = None, today: date | None = None) -> str:
    pins = closure() if pins is None else pins
    pins = {k: v for k, v in pins.items() if k != "genosuv"}
    head = [f"# GenoSuv Python lock: exact versions this release was tested with.",
            f"# Generated {(today or date.today()).isoformat()} with Python {sys.version_info.major}.{sys.version_info.minor}.{sys.version_info.micro} by `genosuv repro lock`.",
            "# Versions only (no file hashes), valid for the Python above; on another Python use the ranges in pyproject.toml. Install: pip install -r requirements.lock && pip install --no-deps ."]
    return "\n".join(head + [f"{k}=={v}" for k, v in pins.items()]) + "\n"
