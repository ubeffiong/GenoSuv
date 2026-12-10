"""Assemble, validate and archive a DAVT payload.

`validate` is a small JSON-Schema validator for exactly the subset the generated schemas use (type incl. lists and null, properties, required,
additionalProperties false, items, enum, pattern, minimum), so GenoSuv needs no new dependency. The mock receiver and the tests use it too.

An archived payload is immutable: <out>/payloads/<PayloadId>/ holds envelope.json, one CSV per table and MANIFEST.json (sha256 and size of every
file); the files are made read-only and an existing PayloadId folder is never overwritten. <out>/CHANGELOG.tsv gets one line per payload.
"""
from __future__ import annotations

import csv
import datetime as dt
import gzip
import hashlib
import io
import json
import os
import re
import stat
import uuid
from pathlib import Path

from .. import __version__
from . import contract as C

SECRET_KEYS = re.compile(r"submitter|salt|token|secret|password|passwd|credential|api[_-]?key|authorization", re.I)


# ---------------------------------------------------------------- validator
_TYPES = {"string": str, "boolean": bool, "object": dict, "array": list, "null": type(None)}


def _is(v, t) -> bool:
    if t == "integer":
        return isinstance(v, int) and not isinstance(v, bool)
    if t == "number":
        return isinstance(v, (int, float)) and not isinstance(v, bool) and v == v and v not in (float("inf"), float("-inf"))
    return isinstance(v, _TYPES[t]) and not (t in ("string", "object", "array") and isinstance(v, bool))


def validate(inst, schema: dict, path: str = "$", limit: int = 50) -> list:
    """Errors as 'path: message' (empty list = valid). Stops collecting at `limit`."""
    errs: list = []

    def err(p, m):
        if len(errs) < limit:
            errs.append(f"{p}: {m}")

    def walk(v, s, p):
        if len(errs) >= limit:
            return
        t = s.get("type")
        if t is not None:
            ts = t if isinstance(t, list) else [t]
            if not any(_is(v, x) for x in ts):
                return err(p, f"expected {'/'.join(ts)}, got {type(v).__name__}")
        if "enum" in s and v not in s["enum"]:
            return err(p, f"{v!r} is not one of {s['enum']}")
        if isinstance(v, str) and "pattern" in s and not re.search(s["pattern"], v):
            return err(p, f"{v!r} does not match {s['pattern']}")
        if isinstance(v, (int, float)) and not isinstance(v, bool) and "minimum" in s and v < s["minimum"]:
            return err(p, f"{v} is below the minimum {s['minimum']}")
        if isinstance(v, dict):
            for r in s.get("required", []):
                if r not in v:
                    err(p, f"missing required '{r}'")
            props = s.get("properties", {})
            if s.get("additionalProperties") is False:
                for k in v:
                    if k not in props:
                        err(p, f"unexpected property '{k}'")
            for k, sub in props.items():
                if k in v:
                    walk(v[k], sub, f"{p}.{k}")
        if isinstance(v, list) and "items" in s:
            for i, x in enumerate(v):
                walk(x, s["items"], f"{p}[{i}]")

    walk(inst, schema, path)
    return errs


def load_schema(name: str = "envelope") -> dict:
    return json.loads((C.SCHEMA_DIR / f"{name}.json").read_text(encoding="utf-8"))


def validate_envelope(env: dict) -> list:
    """Schema errors plus the cross-checks a schema cannot express (row key uniqueness, table versions)."""
    errs = validate(env, load_schema("envelope") if (C.SCHEMA_DIR / "envelope.json").exists() else C.envelope_schema())
    if errs:
        return errs
    from . import submitter as _sub
    errs += _sub.validate_block(env.get("Submitter"))
    for name, tab in env["Tables"].items():
        spec = C.TABLES.get(name)
        if spec is None:                       # a table from a later minor version: tolerated and ignored, like unknown columns
            continue
        if tab["TableVersion"].split(".")[0] != spec.version.split(".")[0]:
            errs.append(f"$.Tables.{name}.TableVersion: major {tab['TableVersion']} is not supported (this contract has {spec.version})")
        seen = set()
        for i, r in enumerate(tab["Rows"]):
            k = tuple(r.get(c) for c in spec.key)
            if k in seen:
                errs.append(f"$.Tables.{name}.Rows[{i}]: duplicate key {k}")
            seen.add(k)
            if r["PayloadId"] != env["PayloadId"] or r["RunId"] != env["RunId"]:
                errs.append(f"$.Tables.{name}.Rows[{i}]: PayloadId/RunId differ from the envelope")
    if env["PayloadKind"] == C.KIND[C.PUBLIC]:
        bad = [n for n in env["Tables"] if n in C.TABLES and C.TABLES[n].tier != C.PUBLIC]
        if bad:
            errs.append(f"$.Tables: a public payload must not carry restricted tables ({', '.join(bad)})")
    else:
        bad = [n for n in env["Tables"] if n in C.TABLES and C.TABLES[n].tier != C.RESTRICTED]
        if bad:
            errs.append(f"$.Tables: a restricted payload carries only restricted tables ({', '.join(bad)})")
    return errs


# ---------------------------------------------------------------- build
def params_hash(params: dict) -> str:
    safe = {k: v for k, v in sorted((params or {}).items()) if not SECRET_KEYS.search(str(k))}
    return hashlib.sha256(json.dumps(safe, sort_keys=True, default=str).encode("utf-8")).hexdigest()


def _changelog_rows(out: Path) -> list:
    p = Path(out) / "CHANGELOG.tsv"
    if not p.is_file():
        return []
    with open(p, encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def next_batch(out: Path, run_id: str, kind: str) -> tuple:
    """(BatchId, Supersedes): the run id with a generation counter, and the previous PayloadId of the same run and kind."""
    rows = [r for r in _changelog_rows(out) if r.get("RunId") == run_id and r.get("PayloadKind") == kind]
    return f"{run_id}#{len(rows) + 1}", (rows[-1]["PayloadId"] if rows else None)


def make_envelope(*, tier: str, run_id: str, pathogen: str, tables: dict, params: dict, k: int, geo_level: str, data_cutoff, out: Path,
                  generated_at: str | None = None, payload_id: str | None = None, submitter: dict | None = None, run_info: dict | None = None) -> dict:
    """`tables` {name: rows}. Adds PayloadId and RunId to every row, orders columns as in the spec, fills the version fields."""
    kind = C.KIND[tier]
    pid = payload_id or str(uuid.uuid4())
    batch, sup = next_batch(Path(out), run_id, kind)
    body = {}
    for name, rows in tables.items():
        spec = C.TABLES[name]
        if spec.tier != tier:
            raise ValueError(f"{name} is a {spec.tier} table and cannot go in a {tier} payload")
        full = []
        for r in rows:
            r = dict(r, PayloadId=pid, RunId=run_id)
            full.append({c: r.get(c) for c in spec.colnames})
        body[name] = {"TableVersion": spec.version, "Rows": full}
    env = {"SchemaVersion": C.SCHEMA_VERSION, "PayloadKind": kind, "PayloadId": pid, "BatchId": batch, "Supersedes": sup,
            "GeneratedAt": generated_at or dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"), "DataCutoff": data_cutoff,
            "GenosuvVersion": __version__, "PathogenProfile": pathogen, "RunId": run_id, "ParamsHash": params_hash(params), "KAnonymity": int(k),
            "GeoLevel": geo_level, "Tables": body}
    if submitter:
        env["Submitter"] = submitter
    if run_info:
        env["RunInfo"] = run_info
    return env


# ---------------------------------------------------------------- files
def csv_text(table: str, rows: list) -> str:
    spec = C.TABLES[table]
    buf = io.StringIO(newline="")
    w = csv.writer(buf, lineterminator="\r\n", quoting=csv.QUOTE_MINIMAL)
    w.writerow(spec.colnames)
    for r in rows:
        w.writerow([_cell(r[c]) for c in spec.colnames])
    return buf.getvalue()


def _cell(v) -> str:
    if v is None:
        return C.NULL_TOKEN
    if isinstance(v, bool):
        return "true" if v else "false"
    return str(v)


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def to_json_bytes(env: dict) -> bytes:
    return json.dumps(env, ensure_ascii=False, separators=(",", ":"), allow_nan=False).encode("utf-8")


def gzip_bytes(b: bytes) -> bytes:
    return gzip.compress(b, 6, mtime=0)


def archive(env: dict, out, notes: list | None = None) -> Path:
    """Write the immutable archive folder, append CHANGELOG.tsv, return the folder. Refuses to overwrite an existing PayloadId."""
    out = Path(out)
    errs = validate_envelope(env)
    if errs:
        raise ValueError("the payload does not match the schema:\n  " + "\n  ".join(errs[:10]))
    d = out / "payloads" / env["PayloadId"]
    if d.exists():
        raise FileExistsError(f"payload {env['PayloadId']} is already archived and archives are immutable")
    d.mkdir(parents=True)
    files = {"envelope.json": to_json_bytes(env)}
    for name, tab in env["Tables"].items():
        files[f"{name}.csv"] = csv_text(name, tab["Rows"]).encode("utf-8")
    from . import dictionary
    files["DATA_DICTIONARY.json"] = json.dumps(dictionary.dictionary(), indent=1).encode("utf-8")
    if notes:
        files["NOTES.tsv"] = ("Table\tReason\n" + "".join(f"{n['table']}\t{n['reason']}\n" for n in notes)).encode("utf-8")
    manifest = {"PayloadId": env["PayloadId"], "SchemaVersion": env["SchemaVersion"], "NullToken": C.NULL_TOKEN,
                "Files": {n: {"sha256": hashlib.sha256(b).hexdigest(), "bytes": len(b)} for n, b in files.items()},
                "Rows": {n: len(t["Rows"]) for n, t in env["Tables"].items()}}
    files["MANIFEST.json"] = json.dumps(manifest, indent=1).encode("utf-8")
    for n, b in files.items():
        p = d / n
        p.write_bytes(b)
        try:
            os.chmod(p, stat.S_IRUSR | stat.S_IRGRP | stat.S_IROTH)
        except OSError:
            pass
    cl = out / "CHANGELOG.tsv"
    head = ["GeneratedAt", "PayloadId", "BatchId", "RunId", "PayloadKind", "SchemaVersion", "Supersedes", "ParamsHash", "NTables", "NRows", "EnvelopeSha256"]
    new = not cl.exists()
    with open(cl, "a", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        if new:
            w.writerow(head)
        w.writerow([env["GeneratedAt"], env["PayloadId"], env["BatchId"], env["RunId"], env["PayloadKind"], env["SchemaVersion"], env["Supersedes"] or "",
                    env["ParamsHash"], len(env["Tables"]), sum(len(t["Rows"]) for t in env["Tables"].values()), manifest["Files"]["envelope.json"]["sha256"]])
    (out / f"latest_{env['PayloadKind']}.json").write_text(json.dumps({"PayloadId": env["PayloadId"], "BatchId": env["BatchId"],
                                                                      "Folder": f"payloads/{env['PayloadId']}"}, indent=1), encoding="utf-8")
    return d


def verify_archive(folder) -> list:
    """Re-hash every file against MANIFEST.json (tamper check). Returns problems."""
    d = Path(folder)
    try:
        m = json.loads((d / "MANIFEST.json").read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return ["MANIFEST.json is missing or unreadable"]
    out = []
    for n, meta in m["Files"].items():
        p = d / n
        if not p.is_file():
            out.append(f"{n}: missing")
        elif sha256_file(p) != meta["sha256"]:
            out.append(f"{n}: content changed since it was archived")
    return out
