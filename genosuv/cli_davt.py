"""DAVT sharing commands: davt-export, davt-validate, davt-push, davt-mock-server, davt-catalog.

The pipeline only BUILDS payloads (davt-export). Sending is a separate, explicit step (davt-push --send): nothing is posted by a run.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path


def cmd_export(a):
    from .davt import export
    try:
        r = export.export(a.results, a.out, tier=a.tier, confirm_restricted=a.confirm_restricted, run_dir=a.run_dir, k=a.k, geo_level=a.geo_level)
    except export.RestrictedRefused as e:
        print(str(e), file=sys.stderr)
        return 3
    except ValueError as e:
        print(f"davt-export: {e}", file=sys.stderr)
        return 2
    if a.json:
        print(json.dumps(r, indent=1))
        return 0
    print(f"built {r['kind']} payload {r['payload_id']} (batch {r['batch_id']}, schema {r['schema_version']}, k={r['k']}, geo={r['geo_level']})")
    print(f"archived in {r['folder']} (immutable; CSV copies and MANIFEST.json alongside)")
    for n, c in r["tables"].items():
        print(f"  {n}: {c} rows")
    for s in r["skipped"]:
        print(f"  not built: {s['table']}: {s['reason']}")
    print("Nothing was sent. To send: genosuv davt-push <folder> --send (endpoint and token come from environment variables).")
    return 0


def cmd_validate(a):
    from .davt import envelope
    p = Path(a.payload)
    f = p / "envelope.json" if p.is_dir() else p
    try:
        env = json.loads(f.read_text(encoding="utf-8"))
    except (OSError, ValueError) as e:
        print(f"cannot read {f}: {e}", file=sys.stderr)
        return 2
    errs = envelope.validate_envelope(env)
    if p.is_dir():
        errs += envelope.verify_archive(p)
    if errs:
        print(f"INVALID ({len(errs)} problem(s)):")
        for e in errs[:30]:
            print("  " + e)
        return 1
    print(f"valid: {env['PayloadKind']} payload {env['PayloadId']}, schema {env['SchemaVersion']}, {sum(len(t['Rows']) for t in env['Tables'].values())} rows in {len(env['Tables'])} tables")
    return 0


def cmd_push(a):
    from .davt import push
    folder = Path(a.payload)
    if folder.is_dir() and not (folder / "envelope.json").exists():              # a davt output folder: take the latest payload of the chosen kind
        ptr = folder / f"latest_{'RestrictedCaseLevel' if a.restricted else 'PublicAggregate'}.json"
        if not ptr.exists():
            print(f"no payload found in {folder}", file=sys.stderr)
            return 2
        folder = folder / json.loads(ptr.read_text(encoding="utf-8"))["Folder"]
    try:
        r = push.push(folder, send=a.send, use_gzip=not a.no_gzip, retries=a.retries, timeout=a.timeout, confirm_restricted=a.confirm_restricted)
    except push.PushError as e:
        print(f"davt-push refused: {e}", file=sys.stderr)
        return 3
    print(r["message"])
    return 0 if r["outcome"] in ("dry_run", "sent", "duplicate") else 1


def cmd_mock(a):
    from .davt import mock
    mock.serve(a.dir, a.host, a.port, a.token, a.fail_first)
    return 0


def cmd_catalog(a):
    from .davt import catalog
    cat = catalog.load()
    errs = catalog.validate(cat)
    if errs:
        print("catalog problems:\n  " + "\n  ".join(errs), file=sys.stderr)
        return 1
    if a.markdown:
        Path(a.markdown).write_text(catalog.to_markdown(cat), encoding="utf-8", newline="\n")
        print(f"wrote {a.markdown}")
    c = catalog.counts(cat)
    print("catalog {} : {}".format(cat["catalog_version"], ", ".join(f"{k} {v}" for k, v in c.items())))
    if a.schemas:
        from .davt import contract
        for p in contract.export_schemas(a.schemas):
            print("  schema " + str(p))
    return 0


def cmd_dictionary(a):
    from .davt import dictionary
    d = dictionary.dictionary()
    if a.markdown:
        Path(a.markdown).write_text(dictionary.to_markdown(d), encoding="utf-8", newline="\n")
        print(f"wrote {a.markdown}")
    if a.json:
        Path(a.json).write_text(json.dumps(d, indent=1, ensure_ascii=False) + "\n", encoding="utf-8", newline="\n")
        print(f"wrote {a.json}")
    print(f"{len(d['tables'])} tables, {sum(len(t['columns']) for t in d['tables'])} columns, {len(d['relationships'])} relationships")
    return 0


def register(sp):
    s = sp.add_parser("davt-export", help="build a versioned payload (JSON envelope + CSV copies) for DAVT from a results folder; never sends")
    s.add_argument("results", help="the run's results folder")
    s.add_argument("--out", required=True, help="folder for the archive (payloads/<PayloadId>/, CHANGELOG.tsv)")
    s.add_argument("--tier", choices=["public", "restricted"], default="public")
    s.add_argument("--confirm-restricted", action="store_true", help="required for --tier restricted (case-level results, secure side only)")
    s.add_argument("--run-dir"); s.add_argument("--k", type=int); s.add_argument("--geo-level", choices=["state", "lga"]); s.add_argument("--json", action="store_true")
    s.set_defaults(f=cmd_export)
    s = sp.add_parser("davt-validate", help="check a payload folder or envelope.json against the contract (and its MANIFEST)")
    s.add_argument("payload"); s.set_defaults(f=cmd_validate)
    s = sp.add_parser("davt-push", help="send an archived payload to DAVT (dry run unless --send). Endpoint and token: environment variables only")
    s.add_argument("payload", help="a payload folder, or the davt output folder (latest payload is used)")
    s.add_argument("--send", action="store_true"); s.add_argument("--restricted", action="store_true", help="with a davt output folder: take the latest restricted payload")
    s.add_argument("--confirm-restricted", action="store_true"); s.add_argument("--no-gzip", action="store_true")
    s.add_argument("--retries", type=int, default=3); s.add_argument("--timeout", type=float, default=30.0)
    s.set_defaults(f=cmd_push)
    s = sp.add_parser("davt-mock-server", help="reference receiver that validates payloads (a conformance target for DAVT, and for tests)")
    s.add_argument("--dir", default="davt_mock_store"); s.add_argument("--host", default="127.0.0.1"); s.add_argument("--port", type=int, default=8089)
    s.add_argument("--token"); s.add_argument("--fail-first", type=int, default=0)
    s.set_defaults(f=cmd_mock)
    s = sp.add_parser("davt-dictionary", help="write the data dictionary (Markdown and JSON) generated from the table specs")
    s.add_argument("--markdown"); s.add_argument("--json"); s.set_defaults(f=cmd_dictionary)
    s = sp.add_parser("davt-catalog", help="validate the analytics catalog; optionally write docs/analytics_catalog.md and the JSON Schemas")
    s.add_argument("--markdown", help="write the catalog as Markdown to this file"); s.add_argument("--schemas", help="write the JSON Schemas to this folder")
    s.set_defaults(f=cmd_catalog)
