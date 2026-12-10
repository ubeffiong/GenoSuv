"""Reference RECEIVER for the DAVT contract (standard library only): a conformance target for DAVT's real endpoint and the test double for `davt-push`.

POST /v1/payloads   body = the envelope (JSON, optionally gzip). Header Idempotency-Key must equal the envelope's PayloadId.
   201 accepted | 200 duplicate (same PayloadId: nothing is applied twice) | 400 bad request | 401 auth | 403 restricted needs auth | 413 | 422 schema errors
GET  /v1/payloads   list; GET /v1/payloads/<PayloadId>   the stored envelope.
A payload that names an earlier one in Supersedes marks it not current (IsCurrent false), like DAVT's tables should.
`fail_first=N` makes the first N posts answer 503 (to test retries). It stores payloads as files and keeps no credentials.
"""
from __future__ import annotations

import gzip
import json
import secrets
import threading
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path

from . import contract as C, envelope

MAX_BYTES = 64 * 1024 * 1024


def _meta(e: dict) -> dict:
    return {"BatchId": e["BatchId"], "Kind": e["PayloadKind"], "GeneratedAt": e["GeneratedAt"], "Supersedes": e["Supersedes"], "IsCurrent": True,
            "Rows": {n: len(t["Rows"]) for n, t in e["Tables"].items()},
            "SubmitterOrganisation": (e.get("Submitter") or {}).get("Organisation"), "HasSubmitter": bool(e.get("Submitter"))}      # the contact itself is not listed


class Store:
    def __init__(self, directory):
        self.dir = Path(directory)
        self.dir.mkdir(parents=True, exist_ok=True)
        self.lock = threading.Lock()
        self.index: dict = {}
        for p in sorted(self.dir.glob("*.json")):
            try:
                e = json.loads(p.read_text(encoding="utf-8"))
                self.index[e["PayloadId"]] = _meta(e)
            except (OSError, ValueError, KeyError):
                continue
        for m in list(self.index.values()):
            if m["Supersedes"] in self.index:
                self.index[m["Supersedes"]]["IsCurrent"] = False

    def add(self, env: dict) -> dict:
        pid = env["PayloadId"]
        (self.dir / f"{pid}.json").write_text(json.dumps(env), encoding="utf-8")
        self.index[pid] = _meta(env)
        if env["Supersedes"] in self.index:
            self.index[env["Supersedes"]]["IsCurrent"] = False
        return self.index[pid]["Rows"]


def make_server(directory, host="127.0.0.1", port=0, token=None, fail_first: int = 0):
    store = Store(directory)
    state = {"posts": 0}

    class H(BaseHTTPRequestHandler):
        server_version = "GenosuvMockDavt/1"

        def log_message(self, *a):
            pass

        def _send(self, code, obj):
            b = json.dumps(obj).encode("utf-8")
            self.send_response(code)
            self.send_header("Content-Type", "application/json")
            self.send_header("Content-Length", str(len(b)))
            self.end_headers()
            self.wfile.write(b)

        def _authed(self) -> bool:
            return token is not None and secrets.compare_digest(self.headers.get("Authorization", ""), f"Bearer {token}")

        def do_GET(self):
            if self.path.split("?")[0].strip("/") != "v1/health" and token is not None and not self._authed():
                return self._send(401, {"Error": "authentication required"})
            parts = self.path.split("?")[0].strip("/").split("/")
            if parts == ["v1", "health"]:
                return self._send(200, {"status": "ok", "schemaVersion": C.SCHEMA_VERSION, "acceptsKinds": ["PublicAggregate"] + (["RestrictedCaseLevel"] if self._authed() else [])})
            if parts[:2] == ["v1", "payloads"] and len(parts) == 2:
                with store.lock:
                    return self._send(200, [{"PayloadId": k, **v} for k, v in store.index.items()])
            if parts[:2] == ["v1", "payloads"] and len(parts) == 3 and parts[2] in store.index:
                return self._send(200, json.loads((store.dir / f"{parts[2]}.json").read_text(encoding="utf-8")))
            self._send(404, {"Error": "not found"})

        def do_POST(self):
            path = self.path.split("?")[0].rstrip("/")
            n = int(self.headers.get("Content-Length") or 0)
            if n > MAX_BYTES:
                return self._send(413, {"Error": "payload too large"})
            raw = self.rfile.read(n)
            if path != f"/v{C.SCHEMA_MAJOR}/payloads":
                return self._send(404, {"Error": f"unknown endpoint {path} (this receiver implements /v{C.SCHEMA_MAJOR}/payloads)"})
            state["posts"] += 1
            if state["posts"] <= fail_first:
                return self._send(503, {"Error": "temporarily unavailable"})
            if token is not None and not self._authed():
                return self._send(401, {"Error": "authentication required"})
            try:
                if self.headers.get("Content-Encoding", "").lower() == "gzip":
                    raw = gzip.decompress(raw)
                env = json.loads(raw.decode("utf-8"))
            except (OSError, ValueError, EOFError):
                return self._send(400, {"Error": "the body is not valid JSON (or gzip)"})
            if not isinstance(env, dict) or "PayloadId" not in env:
                return self._send(400, {"Error": "not a payload envelope"})
            if self.headers.get("Idempotency-Key") != env["PayloadId"]:
                return self._send(400, {"Error": "Idempotency-Key must equal the PayloadId"})
            errs = envelope.validate_envelope(env)
            if errs:
                return self._send(422, {"Error": "schema validation failed", "Errors": errs[:20]})
            if env["PayloadKind"] == C.KIND[C.RESTRICTED] and not self._authed():
                return self._send(403, {"Error": "a restricted payload is accepted only on an authenticated endpoint"})
            with store.lock:
                if env["PayloadId"] in store.index:
                    return self._send(200, {"PayloadId": env["PayloadId"], "Status": "duplicate", "RowCounts": store.index[env["PayloadId"]]["Rows"], "Quarantined": 0})
                rows = store.add(env)
            self._send(201, {"PayloadId": env["PayloadId"], "Status": "accepted", "RowCounts": rows, "Quarantined": 0})

    srv = ThreadingHTTPServer((host, port), H)
    srv.store, srv.state = store, state
    return srv


def serve(directory, host="127.0.0.1", port=8089, token=None, fail_first=0):
    srv = make_server(directory, host, port, token, fail_first)
    print(f"mock DAVT receiver on http://{host}:{srv.server_address[1]}/v{C.SCHEMA_MAJOR}/payloads (payloads stored in {directory}); Ctrl+C to stop", flush=True)
    try:
        srv.serve_forever()
    except KeyboardInterrupt:
        pass
