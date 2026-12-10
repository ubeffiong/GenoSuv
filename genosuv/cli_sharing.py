"""`genosuv share`: release records according to a sharing policy, and keep a tamper-evident ledger.

    genosuv share template  > policy.json          # a starting policy to edit
    genosuv share check policy.json                # problems with the policy
    genosuv share plan  --policy policy.json --records samples.tsv --destination public_repository
    genosuv share apply --policy policy.json --records samples.tsv --destination public_repository --out release.tsv --ledger sharing_ledger.jsonl --yes
    genosuv share ledger sharing_ledger.jsonl      # verify the chain; list the releases

Output shows counts and field names only, never a record value. `apply` writes a file and a ledger entry; it never uploads. Exit codes:
0 ok, 2 a wrong option or invalid policy, 3 nothing may be released, 21 consent to write needed (add --yes).
"""
from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

from . import sharing


def _policy(path) -> dict:
    return json.loads(Path(path).read_text(encoding="utf-8-sig"))


def _records(path) -> list:
    with open(path, newline="", encoding="utf-8-sig", errors="replace") as fh:
        return [{(k or "").strip(): (v or "").strip() for k, v in r.items() if k} for r in csv.DictReader(fh, delimiter="\t")]


def _load(a):
    try:
        return _policy(a.policy)
    except (OSError, ValueError) as e:
        print(f"cannot read the policy: {e}", file=sys.stderr)
        return None


def cmd_share(a):
    if a.sub == "template":
        print(json.dumps(sharing.TEMPLATE, indent=2))
        return 0
    if a.sub == "ledger":
        v = sharing.verify_ledger(a.path)
        ents = sharing.read_ledger(a.path)
        print(f"{v['entries']} entr{'y' if v['entries'] == 1 else 'ies'}; chain " + ("intact" if v["ok"] else f"BROKEN at entry {v['broken_at']}"))
        for e in ents:
            print(f"  #{e['seq']} {e['time']} {e['action']} -> {e.get('destination', '')} ({e.get('level', '')}): {e.get('records_released', 0)} released, {e.get('records_withheld', 0)} withheld")
        return 0 if v["ok"] else 3
    pol = _load(a)
    if pol is None:
        return 2
    if a.sub == "check":
        probs = sharing.validate(pol)
        for p in probs:
            print(f"[{p['level']}] {p['field']}: {p['message']}")
        print("policy usable" if not [p for p in probs if p["level"] == "error"] else "policy NOT usable")
        return 0 if not [p for p in probs if p["level"] == "error"] else 2
    try:
        recs = _records(a.records)
    except OSError as e:
        print(f"cannot read the records: {e}", file=sys.stderr)
        return 2
    pl = sharing.plan(recs, pol, a.destination)
    if not pl["ok"]:
        for p in pl["problems"]:
            print(f"[{p['level']}] {p['field']}: {p['message']}", file=sys.stderr)
        return 2
    print(f"destination {pl['destination']} ({pl['level']}): {pl['records_released']} of {pl['records_in']} records can be released, {pl['records_withheld']} withheld"
          + (" (" + ", ".join(f"{n} {k}" for k, n in pl["withheld_reasons"].items()) + ")" if pl["withheld_reasons"] else ""))
    print("fields shared  : " + (", ".join(pl["fields_shared"]) or "none"))
    print("fields withheld: " + (", ".join(pl["fields_withheld"]) or "none"))
    if a.sub == "plan":
        return 0 if pl["records_released"] else 3
    if not a.yes:
        print("\nNothing written. Add --yes to write the release file and the ledger entry.")
        return 21
    try:
        res = sharing.apply(recs, pol, a.destination, a.out, a.ledger, a.purpose or "")
    except ValueError as e:
        print(str(e), file=sys.stderr)
        return 3
    print(f"\nwrote {res['file']} (ledger entry #{res['ledger_entry']}). Upload it yourself; this command does not.")
    return 0


def register(sp):
    s = sp.add_parser("share", help="release records according to a sharing policy; keeps a tamper-evident ledger; never uploads")
    h = s.add_subparsers(dest="sub", required=True)
    h.add_parser("template", help="print a starting policy to edit (tiers, per-field limits, destinations, consent and terms)")
    c = h.add_parser("check", help="list the problems with a policy file")
    c.add_argument("policy", help="the policy JSON file")
    c = h.add_parser("ledger", help="verify the ledger's hash chain and list the releases")
    c.add_argument("path", help="the ledger file (sharing_ledger.jsonl)")
    for nm in ("plan", "apply"):
        x = h.add_parser(nm, help="what would be released (counts and field names only)" if nm == "plan" else "write the release file and a ledger entry (never uploads)")
        x.add_argument("--policy", required=True, help="the policy JSON file")
        x.add_argument("--records", required=True, help="a TSV of sample records (read, never printed)")
        x.add_argument("--destination", required=True, help="a destination named in the policy, e.g. public_repository")
        if nm == "apply":
            x.add_argument("--out", required=True, help="the release file to write (TSV)")
            x.add_argument("--ledger", required=True, help="the ledger file to append to")
            x.add_argument("--purpose", help="why this release is made (stored in the ledger, 200 characters)")
            x.add_argument("--yes", action="store_true", help="really write the file and the ledger entry (default: show the plan only)")
    s.set_defaults(f=cmd_share)
