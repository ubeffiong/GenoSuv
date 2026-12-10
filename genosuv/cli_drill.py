"""`genosuv drill`: rehearse readiness on a synthetic outbreak.

    genosuv drill [--score] [--stages simulate sharing repro diagnose preflight score] [--workdir DIR] [--json]

`score` (every analysis run on the simulated outbreak and scored against planted truth) is slow (about 23 minutes on a busy laptop), so it runs only
when you ask for it with --score or name it in --stages.
Exit codes: 0 every stage passed, 1 a stage failed, 2 a wrong option. Synthetic data only; this is not a validation on real data.
"""
from __future__ import annotations

import json
import sys

from . import drill


def cmd_drill(a):
    stages = list(a.stages) if a.stages else [s for s in drill.STAGES if s != "score" or a.score]
    try:
        res = drill.run(stages, a.workdir)
    except ValueError as e:
        print(str(e), file=sys.stderr)
        return 2
    print(json.dumps(res, indent=2) if a.json else drill.render(res))
    return 0 if res["ok"] else 1


def register(sp):
    s = sp.add_parser("drill", help="rehearse readiness on a synthetic outbreak: simulate, sharing, reproducibility, diagnosis, setup checks (and, on request, scoring)")
    s.add_argument("--stages", nargs="+", metavar="STAGE", help=f"only these stages ({', '.join(drill.STAGES)})")
    s.add_argument("--score", action="store_true", help="also run every analysis on the simulated outbreak and score it against the planted truth (slow: tens of minutes)")
    s.add_argument("--workdir", help="where to write the drill's files (default: a temporary folder)")
    s.add_argument("--json", action="store_true", help="print the result as JSON")
    s.set_defaults(f=cmd_drill)
