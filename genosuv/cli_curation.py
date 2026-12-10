"""`genosuv catalogue-review`: compare a new catalogue release with the approved one before anyone approves it.

    genosuv catalogue-review NEW.tsv --old APPROVED.tsv --key marker_id --value effect

Prints blockers (rows without a source or licence, conflicting values, rows without a key) and notes
(removed or changed rows, licences to review), and the release hash. It changes no file: approval stays with
a person, and exits non-zero when there are blockers so a script cannot approve past them.
"""
from __future__ import annotations

import csv
import json


def _read(path):
    from .core.tsv import read_rows
    return read_rows(path, missing_ok=False, comments=True, normalise=True, errors="replace")


def cmd_review(a):
    from . import curation
    rows = _read(a.new)
    old = _read(a.old) if a.old else None
    keys = tuple(k.strip() for k in a.key.split(",") if k.strip())
    gate = curation.review_gate(rows, old=old, key_fields=keys, value_field=a.value or None)
    gate["provenance"] = curation.provenance(rows, a.source or a.new, release=a.release)
    print(json.dumps(gate, indent=2, ensure_ascii=False))
    return 0 if gate["approvable"] else 2


def register(sp):
    s = sp.add_parser("catalogue-review", help="compare a new catalogue release with the approved one; lists blockers and changes, approves nothing")
    s.add_argument("new", help="the new release (TSV with a header)")
    s.add_argument("--old", default=None, help="the approved release to compare against")
    s.add_argument("--key", default="marker_id", help="comma-separated key columns (default marker_id)")
    s.add_argument("--value", default=None, help="a column whose values must not conflict for the same key (for example effect)")
    s.add_argument("--source", default=None, help="source id to record in the provenance")
    s.add_argument("--release", default=None, help="release label to record")
    s.set_defaults(f=cmd_review)
