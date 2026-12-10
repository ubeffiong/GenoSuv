"""Which container images a run used, pinned by content: `containers/image-digests.json`, written from a real build.

A tag such as `genosuv:0.1.0` can be rebuilt to different contents under the same name. A digest cannot. This module
reads the images the workflow names, asks Docker for each one's content id (and registry digest when it was pulled), writes that
down, and later says whether the images on this computer are still the ones that were recorded.

  pin()    write the file from the images Docker has now        (tools/pin_images.py, run after a real build)
  check()  compare the file with the images Docker has now      (genosuv verify, the reproducibility bundle)

Honest limits. Nothing here builds an image. A file that was never written means "not pinned", which is reported as such and is
not an error. An image Docker does not have is reported as `not_built`, never as `ok`. The Nextflow config does NOT read this
file: changing how every run resolves its containers cannot be tested without a Nextflow run, so the pin is a check and a record.
"""
from __future__ import annotations

import json
import re
import subprocess
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
DIGESTS = REPO / "containers" / "image-digests.json"
CONFIG = REPO / "workflows" / "nextflow.config"
# Images that cannot be redistributed or built here (the vendor's demultiplexer) are named by the user, not pinned.
NOT_PINNED = ("bclconvert",)
_NAME = re.compile(r"""container\s*=\s*['"]([A-Za-z0-9._/-]+:[A-Za-z0-9._-]+)['"]""")


def wanted(config: Path | None = None) -> list:
    """The image names the workflow config pins by literal tag, in file order, without repeats."""
    text = (config or CONFIG).read_text(encoding="utf-8", errors="replace")
    out = []
    for m in _NAME.finditer(text):
        n = m.group(1)
        if any(n.startswith(p) for p in NOT_PINNED) or n in out:
            continue
        out.append(n)
    return out


def docker_inspect(name: str, timeout: int = 30) -> dict | None:
    """{'id': 'sha256:..', 'repo_digest': 'name@sha256:..' or ''} for a local image, or None when Docker lacks it or is unavailable."""
    try:
        p = subprocess.run(["docker", "image", "inspect", "--format", "{{.Id}}|{{join .RepoDigests \",\"}}", name],
                           capture_output=True, text=True, timeout=timeout)
    except (OSError, subprocess.SubprocessError):
        return None
    if p.returncode != 0 or "|" not in p.stdout:
        return None
    ident, _, digests = p.stdout.strip().partition("|")
    return {"id": ident, "repo_digest": digests.split(",")[0] if digests else ""}


def read(path: Path | None = None) -> dict:
    p = path or DIGESTS
    if not p.is_file():
        return {}
    try:
        d = json.loads(p.read_text(encoding="utf-8"))
    except ValueError:
        return {}
    return {k: v for k, v in d.items() if isinstance(v, dict) and v.get("id")} if isinstance(d, dict) else {}


def pin(names: list | None = None, path: Path | None = None, inspect=docker_inspect) -> dict:
    """Write the digests file for every wanted image Docker has. {'written': [...], 'missing': [...]}. Writes nothing when none are found."""
    names = list(names) if names is not None else wanted()
    found, missing = {}, []
    for n in names:
        r = inspect(n)
        if r:
            found[n] = r
        else:
            missing.append(n)
    if found:
        p = path or DIGESTS
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text(json.dumps(dict(sorted(found.items())), indent=1) + "\n", encoding="utf-8", newline="\n")
    return {"written": sorted(found), "missing": missing}


def check(path: Path | None = None, inspect=docker_inspect) -> list:
    """One row per pinned image: {image, status, pinned, found}. status: ok | different | not_built. Empty when nothing is pinned.

    Docker is only asked when the file exists, so a computer without Docker and without a pin file is not slowed down or reported on."""
    rows = []
    for name, rec in read(path).items():
        now = inspect(name)
        if not now:
            rows.append({"image": name, "status": "not_built", "pinned": rec["id"], "found": ""})
        else:
            rows.append({"image": name, "status": "ok" if now["id"] == rec["id"] else "different", "pinned": rec["id"], "found": now["id"]})
    return rows
