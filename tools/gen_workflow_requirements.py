"""Regenerate genosuv/data/workflow_requirements.json from workflows/modules/*.nf.

Run after changing any `genosuv <command> --flag` call in the workflow:

    python tools/gen_workflow_requirements.py

The test suite fails when the committed file is out of date, so a flag added to the workflow
cannot reach a release without the container selftest knowing to check for it.
"""
from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from genosuv import workflowreq  # noqa: E402

if __name__ == "__main__":
    calls = workflowreq.write(ROOT / "workflows")
    print(f"{len(calls)} commands, {sum(len(v) for v in calls.values())} flags -> {workflowreq.DATA}")
