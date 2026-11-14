"""Commands for the optional case-count models: epi-rt, epi-nowcast, epi-anomaly, epi-seir and epi-models (all four).

Registered by genosuv.cli when this module is listed there. Each command writes into --outdir and prints what it did; a part that cannot
run (too few cases, no delays) records why in epi_models_status.json and the command still succeeds, so a finished pipeline run never fails
because of an optional model. Read caveats.txt in the output folder.
"""
from __future__ import annotations

import json

from . import epimodels

_PARTS = {"epi-rt": ("rt",), "epi-nowcast": ("nowcast",), "epi-anomaly": ("anomaly",), "epi-seir": ("seir",),
          "epi-models": ("rt", "nowcast", "anomaly", "seir")}
_HELP = {"epi-rt": "effective reproduction number (Cori-style sliding window, Gamma posterior)",
         "epi-nowcast": "weekly counts corrected for the reporting delay (nowcast)",
         "epi-anomaly": "flag unusual weeks (Farrington-style regression limit and EARS C2)",
         "epi-seir": "SEIR transmission scenario (not a prediction)",
         "epi-models": "all four of the above, from the sample table or your own case-count file"}


def _run(a):
    cfg = {k: getattr(a, k) for k in epimodels.DEFAULTS if getattr(a, k, None) is not None}
    st = epimodels.run_all(a.table, a.outdir, a.case_counts or None, a.k, _PARTS[a.cmd], cfg)
    print(f"basis: {st['basis']}; wrote {a.outdir}")
    for k, v in st["parts"].items():
        print(f"  {k}: {v}")
    print(f"  rows: rt {st.get('n_rt', 0)}, nowcast {st.get('n_nowcast', 0)}, signals {st.get('n_anomaly_rows', 0)}")
    print("Read caveats.txt: these are exploratory and not validated on real surveillance data.")
    return 0


def register(sp):
    for name in _PARTS:
        s = sp.add_parser(name, help=_HELP[name])
        s.set_defaults(f=_run, cmd=name)
        s.add_argument("--table", help="the pipeline's sample table (11_summary/sample_table.tsv)")
        s.add_argument("--case-counts", dest="case_counts", default="",
                       help="optional CSV/TSV with columns date, place, cases: real incidence; preferred over the sample table when given")
        s.add_argument("--outdir", required=True)
        s.add_argument("--k", type=int, default=5, help="smallest count that may be shown (sample-table outputs only)")
        for key, default in epimodels.DEFAULTS.items():
            typ = type(default)
            s.add_argument("--" + key.replace("_", "-"), dest=key, type=typ, default=None, help=f"default {default}")
    return sp


def describe() -> str:
    return json.dumps({k: v for k, v in epimodels.DEFAULTS.items()}, indent=1)
