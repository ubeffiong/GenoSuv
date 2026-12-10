"""After an install: does each tool actually run, and is it the version the pins say?

`containers/environment.yml` pins every tool. Installing is not the same as working: a tool can be present and
broken (a missing library), or the solver can have chosen another version. This asks each program for its
version, in the environment the pipeline uses, and compares it with the pin. A mismatch is a warning, not a
failure (a run records the versions it used); a program that does not start at all is a failure.

`pins()` and `compare()` are pure and tested; `probe()` is the only part that runs programs.
"""
from __future__ import annotations

import re
from pathlib import Path

from . import envinfo, preflight

ENV_FILE = Path(__file__).resolve().parent.parent / "containers" / "environment.yml"
# conda package -> (program, arguments). The program is what the workflow calls, which is not always the package name.
PROGRAM = {"fastp": ("fastp", "--version"), "multiqc": ("multiqc", "--version"), "minimap2": ("minimap2", "--version"),
           "samtools": ("samtools", "--version"), "bcftools": ("bcftools", "--version"), "mosdepth": ("mosdepth", "--version"),
           "kraken2": ("kraken2", "--version"), "mafft": ("mafft", "--version"), "iqtree": ("iqtree2", "--version"),
           "treetime": ("treetime", "--version"), "nextclade": ("nextclade", "--version"), "hyphy": ("hyphy", "--version")}


def pins(path: Path | None = None) -> dict:
    """{package: version} for every `- name=version` line of the environment file."""
    out = {}
    for line in (path or ENV_FILE).read_text(encoding="utf-8").splitlines():
        m = re.match(r"^\s*-\s*([A-Za-z0-9_.\-]+)=([0-9][^\s#=]*)", line)
        if m:
            out[m.group(1).lower()] = m.group(2)
    return out


def first_version(text: str):
    m = re.search(r"(\d+\.\d+(?:\.\d+)*)", text or "")
    return m.group(1) if m else None


def compare(pin: dict, found: dict) -> list:
    """One row per pinned tool: status 'ok' | 'different' | 'unreadable' | 'missing'. `found` is {package: (rc, text)} or absent."""
    rows = []
    for pkg, want in pin.items():
        if pkg not in PROGRAM:
            continue
        got = found.get(pkg)
        if got is None or got[0] in (126, 127):
            rows.append({"tool": pkg, "pinned": want, "found": "", "status": "missing", "detail": "the program was not found or cannot start"})
            continue
        rc, text = got
        v = first_version(text)
        if rc not in (0, 1) and not v:                       # some tools print their version and exit 1
            rows.append({"tool": pkg, "pinned": want, "found": "", "status": "missing", "detail": (text or "no output").strip()[:120]})
        elif not v:
            rows.append({"tool": pkg, "pinned": want, "found": "", "status": "unreadable", "detail": "runs, but its version could not be read"})
        elif v == want or v.startswith(want + ".") or want.startswith(v + "."):
            rows.append({"tool": pkg, "pinned": want, "found": v, "status": "ok", "detail": ""})
        else:
            rows.append({"tool": pkg, "pinned": want, "found": v, "status": "different", "detail": f"pinned {want}, found {v}"})
    return rows


def probe(env_name: str = envinfo.TOOLS_ENV_NAME, timeout: int = 180) -> dict:
    """Ask each program its version inside the tools environment. Returns {package: (rc, text)}."""
    lines = ['H="${GENOSUV_HOME:-$HOME/.genosuv}"', f'B="$H/envs/{env_name}/bin"', 'export PATH="$B:$PATH"']
    for pkg, (prog, arg) in PROGRAM.items():
        lines.append(f'o=$("$B/{prog}" {arg} 2>&1 | head -3 | tr "\\n" " "); rc=$?; [ -x "$B/{prog}" ] || rc=127; echo "{pkg}|$rc|$o"')
    lines.append('o=$("$B/genosuv" --version 2>&1 | head -1); echo "genosuv|$?|$o"')
    rc, out = preflight._script_run("\n".join(lines), timeout)
    found = {}
    for line in (out or "").splitlines():
        p = line.split("|", 2)
        if len(p) == 3:
            try:
                found[p[0]] = (int(p[1]), p[2])
            except ValueError:
                pass
    return found


def run(env_name: str = envinfo.TOOLS_ENV_NAME, finder=probe, image_checker=None) -> dict:
    found = finder(env_name)
    rows = compare(pins(), found)
    g = found.get("genosuv")
    rows.append({"tool": "genosuv (inside the environment)", "pinned": "", "found": first_version(g[1]) if g else "",
                 "status": "ok" if g and g[0] == 0 else "missing", "detail": "" if g and g[0] == 0 else "the pipeline's steps call `genosuv` from this environment"})
    bad = [r for r in rows if r["status"] == "missing"]
    # Container images pinned by content (containers/image-digests.json). Absent pin file = nothing to check, and Docker is not asked.
    from . import images
    imgs = (image_checker or images.check)()
    return {"rows": rows, "ok": not bad, "missing": [r["tool"] for r in bad], "different": [r["tool"] for r in rows if r["status"] == "different"],
            "images": imgs, "images_different": [r["image"] for r in imgs if r["status"] != "ok"]}


def render(res: dict) -> str:
    mark = {"ok": "[ OK ]", "different": "[WARN]", "unreadable": "[WARN]", "missing": "[FAIL]"}
    lines = [f"  {mark[r['status']]} {r['tool']}: " + (f"{r['found']}" if r["found"] else "-") + (f"  (pinned {r['pinned']})" if r["pinned"] else "")
             + (f"  {r['detail']}" if r["detail"] else "") for r in res["rows"]]
    lines.append("\nAll tools start." if res["ok"] else "\nThese tools do not start: " + ", ".join(res["missing"]))
    if res["different"]:
        lines.append("Different from the pins (a run records what it used): " + ", ".join(res["different"]))
    for r in res.get("images", []):
        lines.append(f"  {'[ OK ]' if r['status'] == 'ok' else '[WARN]'} image {r['image']}: " + {"ok": "matches the pinned digest",
                     "different": "is NOT the image that was pinned (rebuilt or pulled again)", "not_built": "is pinned but not present here"}[r["status"]])
    return "\n".join(lines)
