"""What the Nextflow workflow needs from the installed `genosuv`, derived from the workflow itself.

`genosuv selftest` runs inside the container before a long run and says whether the image is as new
as the workflow. It used to check a hand-written table of flags, which had to be kept in step by hand
and was not: most of the flags the workflow passes were not listed, so a half-stale image passed.

The table is now generated from the process scripts (tools/gen_workflow_requirements.py writes
genosuv/data/workflow_requirements.json, which ships with the package so it exists inside the
image), and a test fails when the committed file no longer matches the workflow.
"""
from __future__ import annotations

import json
import re
from pathlib import Path

DATA = Path(__file__).parent / "data" / "workflow_requirements.json"
_CALL = re.compile(r"genosuv\s+([a-z][a-z0-9-]+)((?:[^\n]*\\\\\n)*[^\n]*(?:\n\s*\"[^\n]*)*)")
_FLAG = re.compile(r"(?<![\w-])(--[a-z][a-z0-9-]*)")
# 'selftest' is the check itself; --help is how a flag is looked for
_SKIP_SUBCOMMANDS = {"selftest"}
_SKIP_FLAGS = {"--help"}


def extract(workflows_dir) -> dict:
    """{subcommand: sorted flags} for every `genosuv <sub> ...` in the process scripts.

    Only the module files are read: main.nf's help text and error messages mention commands and
    flags that are not calls."""
    root = Path(workflows_dir)
    files = sorted((root / "modules").glob("*.nf")) + sorted((root / "lib").glob("*.groovy"))     # lib/ builds some shell (the Nextclade runs)
    text = "\n".join(p.read_text(encoding="utf-8") for p in files)
    calls: dict = {}
    for m in _CALL.finditer(text):
        sub = m.group(1)
        if sub in _SKIP_SUBCOMMANDS:
            continue
        flags = calls.setdefault(sub, set())
        flags.update(f for f in _FLAG.findall(m.group(2)) if f not in _SKIP_FLAGS)
    return {k: sorted(v) for k, v in sorted(calls.items())}


def write(workflows_dir, dest=DATA) -> dict:
    calls = extract(workflows_dir)
    Path(dest).write_text(json.dumps(calls, indent=1, sort_keys=True) + "\n", encoding="utf-8")
    return calls


def load(path=DATA) -> dict:
    try:
        return json.loads(Path(path).read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return {}
