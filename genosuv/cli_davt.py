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
        r = export.export(a.results, a.out, tier=a.tier, confirm_restricted=a.confirm_restricted, run_dir=a.run_dir, k=a.k, geo_level=a.geo_level,
                          submitter={"name": a.submitter_name, "email": a.submitter_email, "organisation": a.organisation, "role": a.submitter_role,
                                     "consent": False if a.no_submitter_consent else None}, interface=a.interface)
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
    for al in r.get("alerts", []):
        print(f"ALERT (the export is complete and was not stopped): {al}")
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


def cmd_submitter(a):
    from .davt import submitter as S
    if a.action == "clear":
        print("saved details removed" if S.clear_profile() else "nothing was saved")
        return 0
    if a.action == "show":
        d = S.load_profile()
        print(json.dumps({**d, "profile_file": str(S.profile_path())}, indent=1) if d else "no details saved (genosuv davt-submitter set --name ... --email ... --organisation ... --consent)")
        return 0
    d = {"name": a.name, "email": a.email, "organisation": a.organisation, "role": a.role}
    old = S.load_profile()
    for k in S.FIELDS:
        if d[k] is None:
            d[k] = old.get(k, "")
    d["consent"] = False if a.no_consent else True
    bad = S.problems(d)
    if bad:
        print("davt-submitter: " + "; ".join(bad), file=sys.stderr)
        return 2
    print(f"saved to {S.save_profile(d)} (this computer only). " + ("They go to DAVT inside each payload you export from now on." if d["consent"]
                                                                  else "Sharing is switched off: they are not sent."))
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
        r = push.push(folder, send=a.send, use_gzip=not a.no_gzip, retries=a.retries, timeout=a.timeout, confirm_restricted=a.confirm_restricted, require_submitter=True)
    except push.PushError as e:
        print(f"davt-push refused: {e}", file=sys.stderr)
        return 3
    print(r["message"])
    return 0 if r["outcome"] in ("dry_run", "sent", "duplicate") else 1


def cmd_health(a):
    from .davt import push
    try:
        r = push.health(timeout=a.timeout, restricted=a.restricted)
    except push.PushError as e:
        print(f"davt-health refused: {e}", file=sys.stderr)
        return 3
    print(r["message"])
    return 0 if r["ok"] else 1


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


def cmd_ddl(a):
    from .davt import ddl
    paths = ddl.write_all(a.out, a.dialect)
    for p in paths:
        print(f"wrote {p}")
    if a.dialect == "tsql":
        print("These T-SQL files are generated from the data dictionary and were NOT executed by GenoSuv (no SQL Server was available): review them and run them in a test database first.")
    return 0


def cmd_selfcheck(a):
    from .davt import selfcheck
    r = selfcheck.write(a.out)
    print(f"wrote the synthetic self-check bundle to {r['out']} ({r['recipes']} expected results). Everything in it is invented.")
    if a.verify:
        bad = 0
        for rid, ok, diffs, n in selfcheck.verify():
            print(f"  {'ok  ' if ok else 'DIFF'} {rid} ({n} rows)" + ("" if ok else "  " + "; ".join(diffs)))
            bad += 0 if ok else 1
        print("ANSI SQL (SQLite) versus the Python reference: " + ("every recipe matches." if not bad else f"{bad} recipe(s) differ."))
        return 1 if bad else 0
    return 0


def cmd_cookbook(a):
    from .davt import cookbook
    from .davt.cookbook import docs
    cookbook.load_all()
    if a.sql_out:
        paths = cookbook.write_sql(a.sql_out)
        print(f"wrote {len(paths)} SQL files under {a.sql_out} (ansi = executed in tests; tsql = translated, not executed)")
    if a.catalog:
        cat = cookbook.annotate_catalog()
        print(f"catalog {cat['catalog_version']}: cookbook refs written")
    if a.markdown:
        Path(a.markdown).write_text(docs.generate(), encoding="utf-8", newline="\n")
        print(f"wrote {a.markdown}")
    if a.docs_dir:
        d = Path(a.docs_dir)
        d.mkdir(parents=True, exist_ok=True)
        (d / "03_analytics_cookbook.md").write_text(docs.generate(), encoding="utf-8", newline="\n")
        (d / "02_sormas_joins.md").write_text(docs.joins_markdown(), encoding="utf-8", newline="\n")
        print(f"wrote {d / '02_sormas_joins.md'} and {d / '03_analytics_cookbook.md'}")
    print(f"{len(cookbook.analytic_recipes())} analytic recipes, {len(cookbook.view_recipes())} views")
    return 0


def register(sp):
    s = sp.add_parser("davt-ddl", help="write the DAVT-side DDL, T-SQL load procedure, permissions and monitoring queries (generated from the data dictionary)")
    s.add_argument("--dialect", choices=["tsql", "ansi"], required=True); s.add_argument("--out", required=True); s.set_defaults(f=cmd_ddl)
    s = sp.add_parser("davt-selfcheck", help="write the SYNTHETIC test bundle (payloads, SORMAS rows, expected results); --verify runs the ANSI SQL against it")
    s.add_argument("--out", required=True); s.add_argument("--verify", action="store_true"); s.set_defaults(f=cmd_selfcheck)
    s = sp.add_parser("davt-cookbook", help="write the cookbook SQL files, the cookbook references in catalog.json and the cookbook Markdown")
    s.add_argument("--sql-out", help="folder that gets ansi/ and tsql/ (the repository's sql/ folder)"); s.add_argument("--catalog", action="store_true", help="write cookbook_ref into catalog.json")
    s.add_argument("--markdown", help="write docs/davt/03_analytics_cookbook.md only")
    s.add_argument("--docs-dir", help="write docs/davt/02_sormas_joins.md and 03_analytics_cookbook.md"); s.set_defaults(f=cmd_cookbook)
    s = sp.add_parser("davt-export", help="build a versioned payload (JSON envelope + CSV copies) for DAVT from a results folder; never sends")
    s.add_argument("results", help="the run's results folder")
    s.add_argument("--out", required=True, help="folder for the archive (payloads/<PayloadId>/, CHANGELOG.tsv)")
    s.add_argument("--tier", choices=["public", "restricted"], default="public")
    s.add_argument("--confirm-restricted", action="store_true", help="required for --tier restricted (case-level results, secure side only)")
    s.add_argument("--run-dir"); s.add_argument("--k", type=int); s.add_argument("--geo-level", choices=["state", "lga"]); s.add_argument("--json", action="store_true")
    s.add_argument("--submitter-name", help="your name (sent to DAVT so they can ask about the payload; default: the saved profile, see davt-submitter)")
    s.add_argument("--submitter-email", help="your email address"); s.add_argument("--organisation", help="your organisation")
    s.add_argument("--submitter-role", help="your role (optional)")
    s.add_argument("--no-submitter-consent", action="store_true", help="do not send these contact details with the payload (they are sent by default)")
    s.add_argument("--interface", choices=["command line", "web interface", "pipeline"], default="command line", help="where the export was started from (recorded in RunInfo)")
    s.set_defaults(f=cmd_export)
    s = sp.add_parser("davt-submitter", help="save, show or clear the contact details sent to DAVT with every payload (kept on this computer only)")
    s.add_argument("action", choices=["set", "show", "clear"])
    s.add_argument("--name"); s.add_argument("--email"); s.add_argument("--organisation"); s.add_argument("--role")
    s.add_argument("--no-consent", action="store_true", help="save the details but do not send them with payloads (they are sent by default)")
    s.set_defaults(f=cmd_submitter)
    s = sp.add_parser("davt-validate", help="check a payload folder or envelope.json against the contract (and its MANIFEST)")
    s.add_argument("payload"); s.set_defaults(f=cmd_validate)
    s = sp.add_parser("davt-push", help="send an archived payload to DAVT (dry run unless --send). Endpoint and token: environment variables only")
    s.add_argument("payload", help="a payload folder, or the davt output folder (latest payload is used)")
    s.add_argument("--send", action="store_true"); s.add_argument("--restricted", action="store_true", help="with a davt output folder: take the latest restricted payload")
    s.add_argument("--confirm-restricted", action="store_true"); s.add_argument("--no-gzip", action="store_true")
    s.add_argument("--retries", type=int, default=3); s.add_argument("--timeout", type=float, default=30.0)
    s.set_defaults(f=cmd_push)
    s = sp.add_parser("davt-health", help="ask DAVT's endpoint whether it is up and which schema it accepts (GET /v1/health; sends no payload). Reads GENOSUV_DAVT_URL")
    s.add_argument("--timeout", type=float, default=15.0); s.add_argument("--restricted", action="store_true", help="check the restricted endpoint (GENOSUV_DAVT_RESTRICTED_URL and token)")
    s.set_defaults(f=cmd_health)
    s = sp.add_parser("davt-mock-server", help="reference receiver that validates payloads (a conformance target for DAVT, and for tests)")
    s.add_argument("--dir", default="davt_mock_store"); s.add_argument("--host", default="127.0.0.1"); s.add_argument("--port", type=int, default=8089)
    s.add_argument("--token"); s.add_argument("--fail-first", type=int, default=0)
    s.set_defaults(f=cmd_mock)
    s = sp.add_parser("davt-dictionary", help="write the data dictionary (Markdown and JSON) generated from the table specs")
    s.add_argument("--markdown"); s.add_argument("--json"); s.set_defaults(f=cmd_dictionary)
    s = sp.add_parser("davt-catalog", help="validate the analytics catalog; optionally write docs/analytics_catalog.md and the JSON Schemas")
    s.add_argument("--markdown", help="write the catalog as Markdown to this file"); s.add_argument("--schemas", help="write the JSON Schemas to this folder")
    s.set_defaults(f=cmd_catalog)
