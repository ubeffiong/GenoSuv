"""Send an archived payload to DAVT. Only ever runs when the user asks (`genosuv davt-push --send`); the pipeline never posts.

* The endpoint and token come from ENVIRONMENT VARIABLES or from a file named by `<NAME>_FILE` (mode 0600 on POSIX): never from the command line,
  never written into a payload, a log or a state file. Public and restricted payloads use different variables, so a restricted payload cannot be
  sent to the public endpoint by mistake.
* Dry run by default. https is required (plain http only for localhost, for tests). TLS is verified. Redirects are not followed.
* 5xx, timeouts and network errors are retried with backoff; 4xx are not (except 408, 425 and 429, which mean "try again later").
* The Idempotency-Key header is the PayloadId, so a re-send is a no-op on the receiver.
"""
from __future__ import annotations

import csv
import gzip
import json
import os
import re
import stat
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

from . import contract as C, envelope

VARS = {C.PUBLIC: ("GENOSUV_DAVT_URL", "GENOSUV_DAVT_TOKEN"), C.RESTRICTED: ("GENOSUV_DAVT_RESTRICTED_URL", "GENOSUV_DAVT_RESTRICTED_TOKEN")}
RETRY_4XX = {408, 425, 429}
LOCAL = {"localhost", "127.0.0.1", "::1"}


class PushError(RuntimeError):
    pass


def secret(name: str, environ=None, required: bool = False):
    """Value of $NAME, else the first line of the file named by $NAME_FILE (refuses a group- or world-readable file on POSIX)."""
    env = os.environ if environ is None else environ
    v = env.get(name)
    if v:
        return v.strip()
    f = env.get(name + "_FILE")
    if f:
        p = Path(f)
        if not p.is_file():
            raise PushError(f"{name}_FILE points to a file that does not exist")
        if os.name == "posix" and p.stat().st_mode & (stat.S_IRWXG | stat.S_IRWXO):
            raise PushError(f"{name}_FILE is readable by other users: run chmod 600 on it")
        lines = p.read_text(encoding="utf-8").splitlines()
        return lines[0].strip() if lines else None
    if required:
        raise PushError(f"{name} is not set (set the variable, or {name}_FILE to a file holding it)")
    return None


def scrub(text: str, *secrets_) -> str:
    out = str(text)
    for s in secrets_:
        if s:
            out = out.replace(s, "***")
    return re.sub(r"(?i)(bearer\s+)\S+", r"\1***", out)[:300]


def target_url(base: str) -> str:
    u = urllib.parse.urlsplit(base)
    if u.scheme not in ("https", "http") or not u.hostname:
        raise PushError("the endpoint must be an http(s) address")
    if u.scheme == "http" and u.hostname not in LOCAL:
        raise PushError("plain http is only allowed for localhost: DAVT's endpoint must use https")
    if u.username or u.password:
        raise PushError("credentials do not belong in the endpoint address: use the token variable")
    path = u.path.rstrip("/")
    path = path if path.endswith(f"/v{C.SCHEMA_MAJOR}/payloads") else f"{path}/v{C.SCHEMA_MAJOR}/payloads"
    return urllib.parse.urlunsplit((u.scheme, u.netloc, path, "", ""))


def shown(url: str) -> str:
    u = urllib.parse.urlsplit(url)
    return f"{u.scheme}://{u.netloc}{u.path}"


class _NoRedirect(urllib.request.HTTPRedirectHandler):
    def redirect_request(self, *a, **k):
        return None


def _post(url, body: bytes, headers: dict, timeout: float):
    req = urllib.request.Request(url, data=body, headers=headers, method="POST")
    opener = urllib.request.build_opener(_NoRedirect)
    try:
        with opener.open(req, timeout=timeout) as r:
            return r.status, r.read()
    except urllib.error.HTTPError as e:
        return e.code, e.read()


def load_payload(folder) -> tuple:
    d = Path(folder)
    problems = envelope.verify_archive(d)
    if problems:
        raise PushError("the archived payload does not match its MANIFEST (it was changed): " + "; ".join(problems))
    env = json.loads((d / "envelope.json").read_text(encoding="utf-8"))
    errs = envelope.validate_envelope(env)
    if errs:
        raise PushError("the payload does not match the schema: " + "; ".join(errs[:3]))
    return env, (d / "envelope.json").read_bytes()


def push(folder, log_dir=None, send: bool = False, environ=None, use_gzip: bool = True, retries: int = 3, backoff: float = 1.0, timeout: float = 30.0,
         confirm_restricted: bool = False, sleep=time.sleep) -> dict:
    """Returns {outcome: dry_run|sent|duplicate|failed, ...}. Raises PushError for a refusal (missing endpoint or token, bad address, unconfirmed restricted)."""
    env, raw = load_payload(folder)
    tier = C.RESTRICTED if env["PayloadKind"] == C.KIND[C.RESTRICTED] else C.PUBLIC
    if tier == C.RESTRICTED and not confirm_restricted:
        raise PushError("this payload holds case-level results: add --confirm-restricted, and send it only to an authenticated endpoint on DAVT's secure side")
    uvar, tvar = VARS[tier]
    url = target_url(secret(uvar, environ, required=True))
    token = secret(tvar, environ, required=(tier == C.RESTRICTED))
    rep = {"payload_id": env["PayloadId"], "tier": tier, "target": shown(url), "rows": {n: len(t["Rows"]) for n, t in env["Tables"].items()}, "attempts": 0}
    if not send:
        rep.update(outcome="dry_run", message=f"Dry run: payload {env['PayloadId']} ({sum(rep['rows'].values())} rows in {len(rep['rows'])} tables) would be sent to "
                                              f"{rep['target']}. Nothing was sent. Add --send to send it.")
        return rep
    body = gzip.compress(raw, 6, mtime=0) if use_gzip else raw
    headers = {"Content-Type": "application/json", "Accept": "application/json", "Idempotency-Key": env["PayloadId"], "X-Genosuv-Schema-Version": env["SchemaVersion"]}
    if use_gzip:
        headers["Content-Encoding"] = "gzip"
    if token:
        headers["Authorization"] = f"Bearer {token}"
    log = Path(log_dir or Path(folder).parent.parent) / "push_log.tsv"
    new = not log.exists()
    last = (None, "")
    for attempt in range(1, retries + 2):
        rep["attempts"] = attempt
        code, detail = None, ""
        try:
            code, data = _post(url, body, headers, timeout)
            detail = data.decode("utf-8", "replace")
        except (urllib.error.URLError, TimeoutError, OSError, ConnectionError) as e:
            detail = f"network error: {type(e).__name__}"
        retryable = code is None or code >= 500 or code in RETRY_4XX
        outcome = "ok" if code in (200, 201) else ("retry" if retryable and attempt <= retries else "failed")
        with open(log, "a", encoding="utf-8", newline="") as fh:
            w = csv.writer(fh, delimiter="\t", lineterminator="\n")
            if new:
                w.writerow(["Time", "PayloadId", "Attempt", "Target", "HttpStatus", "Outcome", "Detail"])
                new = False
            w.writerow([time.strftime("%Y-%m-%dT%H:%M:%S", time.gmtime()), env["PayloadId"], attempt, shown(url), code if code is not None else "", outcome,
                        scrub(detail, token).replace("\t", " ").replace("\n", " ")])
        last = (code, detail)
        if code in (200, 201):
            try:
                resp = json.loads(detail)
            except ValueError:
                resp = {}
            if resp.get("PayloadId") != env["PayloadId"] or resp.get("Status") not in ("accepted", "duplicate"):
                rep.update(outcome="failed", message="DAVT answered, but the reply did not confirm this payload (unexpected PayloadId or Status). "
                                                      "Treat it as NOT delivered and check with DAVT.")
                return rep
            if resp.get("RowCounts") and resp["RowCounts"] != rep["rows"]:
                rep.update(outcome="failed", message="DAVT's row counts differ from what was sent. Treat it as NOT delivered and check with DAVT.")
                return rep
            dup = resp["Status"] == "duplicate"
            rep.update(outcome="duplicate" if dup else "sent",
                       message="DAVT already had this payload (same PayloadId): nothing was applied twice." if dup else f"Delivered: payload {env['PayloadId']} was accepted by DAVT.")
            return rep
        if not retryable:
            break
        if attempt <= retries:
            sleep(backoff * 2 ** (attempt - 1))
    code = last[0]
    hint = {401: "DAVT rejected the token.", 403: "DAVT refused the payload (check the endpoint and the token).", 404: "The endpoint address is wrong (expected the /v1/payloads path).",
            413: "The payload is too large for DAVT.", 422: "DAVT's schema check rejected the payload."}.get(code, "")
    rep.update(outcome="failed", http_status=code,
               message=f"Not delivered after {rep['attempts']} attempt(s)" + (f" (HTTP {code})" if code else " (no answer)") + ". " + hint + " See push_log.tsv.")
    return rep
