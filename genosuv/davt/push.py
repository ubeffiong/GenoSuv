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
import ssl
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
CA_VAR = "GENOSUV_DAVT_CA_BUNDLE"      # a file of extra trusted certificates (a self-signed development certificate); verification is never switched off
PROVENANCE = ("GenomicRunSummary", "GenomicPipelineVersions", "GenomicSuppressionReport", "GenomicDataQualityChecks")
MAX_WAIT = 300.0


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


def _opener(ca_bundle=None):
    handlers = [_NoRedirect]
    if ca_bundle:
        handlers.append(urllib.request.HTTPSHandler(context=ssl.create_default_context(cafile=str(ca_bundle))))
    return urllib.request.build_opener(*handlers)


def _post(url, body: bytes, headers: dict, timeout: float, ca_bundle=None, reply_headers: dict | None = None):
    req = urllib.request.Request(url, data=body, headers=headers, method="POST")
    try:
        with _opener(ca_bundle).open(req, timeout=timeout) as r:
            if reply_headers is not None:
                reply_headers.update({k.lower(): v for k, v in r.headers.items()})
            return r.status, r.read()
    except urllib.error.HTTPError as e:
        if reply_headers is not None:
            reply_headers.update({k.lower(): v for k, v in e.headers.items()})
        return e.code, e.read()


def _ca_bundle(environ=None):
    v = (os.environ if environ is None else environ).get(CA_VAR)
    if not v:
        return None
    if not Path(v).is_file():
        raise PushError(f"{CA_VAR} points to a file that does not exist")
    return v


def _retry_after(headers: dict, default: float) -> float:
    try:
        return min(MAX_WAIT, max(default, float(headers.get("retry-after", ""))))
    except ValueError:
        return default


def fingerprint_problems(env: dict) -> list:
    """What DAVT checks before it accepts a payload without a token (the GenoSuv fingerprint). Checked here so a refusal is found before sending."""
    bad = []
    if not str(env.get("GenosuvVersion") or "").strip():
        bad.append("GenosuvVersion is empty")
    if not re.fullmatch(r"[0-9a-fA-F]{64}", str(env.get("ParamsHash") or "")):
        bad.append("ParamsHash is not 64 hex characters")
    for f in ("RunId", "PathogenProfile", "DataCutoff"):
        if not env.get(f):
            bad.append(f"{f} is empty")
    tables = env.get("Tables") or {}
    if not any(t in tables for t in PROVENANCE):
        bad.append("no provenance table (" + ", ".join(PROVENANCE) + ")")
    if any(not (t or {}).get("TableVersion") for t in tables.values()):
        bad.append("a table has no TableVersion")
    return bad


def health(environ=None, timeout: float = 15.0, restricted: bool = False) -> dict:
    """GET <site>/v1/health. {ok, status, schema_version, accepts, message}. Sends nothing but the request; no payload, no token needed."""
    tier = C.RESTRICTED if restricted else C.PUBLIC
    url = secret(VARS[tier][0], environ, required=True)
    pay = target_url(url)
    hurl = pay[:-len("/payloads")] + "/health"
    hdrs = {"Accept": "application/json"}
    if restricted:                                    # the restricted endpoint answers only a known caller
        hdrs["Authorization"] = f"Bearer {secret(VARS[tier][1], environ, required=True)}"
    req = urllib.request.Request(hurl, headers=hdrs, method="GET")
    try:
        with _opener(_ca_bundle(environ)).open(req, timeout=timeout) as r:
            code, data = r.status, r.read()
    except urllib.error.HTTPError as e:
        return {"ok": False, "target": shown(hurl), "message": f"DAVT answered HTTP {e.code} at {shown(hurl)}."}
    except (urllib.error.URLError, TimeoutError, OSError) as e:
        return {"ok": False, "target": shown(hurl), "message": f"No answer from {shown(hurl)} ({type(getattr(e, 'reason', e)).__name__})."}
    try:
        body = {str(k).lower(): v for k, v in json.loads(data.decode("utf-8", "replace")).items()}
    except (ValueError, AttributeError):
        body = {}
    ver, kinds = str(body.get("schemaversion") or ""), body.get("acceptskinds") or []
    ok = code == 200 and str(body.get("status", "")).lower() == "ok" and ver.split(".")[0] == C.SCHEMA_MAJOR and C.KIND[tier] in kinds
    msg = (f"DAVT is up: schema {ver}, accepts {', '.join(kinds)}." if ok else
           f"DAVT's health reply is not what GenoSuv expects (status {body.get('status')!r}, schema {ver or '?'}, accepts {kinds or '?'}); do not send until DAVT confirms.")
    if ok and tuple(int(x) for x in ver.split(".")[:2]) < tuple(int(x) for x in C.SCHEMA_VERSION.split(".")[:2]):
        msg += f" Note: DAVT's schema {ver} is older than this payload's {C.SCHEMA_VERSION}; tables it does not know are ignored."
    return {"ok": ok, "target": shown(hurl), "status": body.get("status"), "schema_version": ver, "accepts": kinds, "message": msg}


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
         confirm_restricted: bool = False, sleep=time.sleep, require_submitter: bool = False) -> dict:
    """Returns {outcome: dry_run|sent|duplicate|failed, ...}. Raises PushError for a refusal (missing endpoint or token, bad address, unconfirmed restricted)."""
    env, raw = load_payload(folder)
    tier = C.RESTRICTED if env["PayloadKind"] == C.KIND[C.RESTRICTED] else C.PUBLIC
    if tier == C.RESTRICTED and not confirm_restricted:
        raise PushError("this payload holds case-level results: add --confirm-restricted, and send it only to an authenticated endpoint on DAVT's secure side")
    if tier == C.PUBLIC:
        problems = fingerprint_problems(env)
        if problems:
            raise PushError("DAVT would refuse this payload without a token (GenoSuv fingerprint): " + "; ".join(problems))
    if require_submitter and send and not env.get("Submitter"):
        raise PushError("this payload carries no submitter details (name, email, organisation), which DAVT asks for. Set them with genosuv davt-submitter set "
                        "(or the web interface), then build the payload again with genosuv davt-export")
    uvar, tvar = VARS[tier]
    ca = _ca_bundle(environ)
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
        code, detail, rh = None, "", {}
        try:
            code, data = _post(url, body, headers, timeout, ca, rh)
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
            if isinstance(resp, dict):                                  # a receiver may write the reply in camelCase (payloadId, status, rowCounts): read both
                resp = {(k[:1].upper() + k[1:]) if isinstance(k, str) else k: v for k, v in resp.items()}
            else:
                resp = {}
            if resp.get("PayloadId") != env["PayloadId"] or resp.get("Status") not in ("accepted", "duplicate"):
                rep.update(outcome="failed", message="DAVT answered, but the reply did not confirm this payload (unexpected PayloadId or Status). "
                                                      "Treat it as NOT delivered and check with DAVT.")
                return rep
            quarantined = int(resp.get("Quarantined") or 0)
            got = resp.get("RowCounts")
            if got:
                unknown = sorted(n for n in rep["rows"] if n not in got)          # a table the receiver does not know yet (a later minor version): ignored by design, not a failure
                known = {n: v for n, v in rep["rows"].items() if n in got}
                rep["not_stored_by_receiver"] = unknown
                short = sum(known.values()) - sum(int(got.get(n, 0)) for n in known)
                same = all(int(got.get(n, -1)) == v for n, v in known.items())
                if not same and not (quarantined and short == quarantined and all(int(got.get(n, 0)) <= v for n, v in known.items())):
                    diff = [f"{n} sent {v} stored {int(got.get(n, 0))}" for n, v in known.items() if int(got.get(n, -1)) != v]
                    rep["row_differences"] = diff
                    rep.update(outcome="failed", message="DAVT's row counts differ from what was sent and the difference is not the quarantined rows ("
                                                          + "; ".join(diff[:6]) + (" ..." if len(diff) > 6 else "") + "). Treat it as NOT delivered and check with DAVT.")
                    return rep
            rep["quarantined"] = quarantined
            note_unknown = (f" The receiver did not list {len(rep.get('not_stored_by_receiver') or [])} table(s) it does not know yet: {', '.join((rep.get('not_stored_by_receiver') or [])[:6])}."
                            if rep.get("not_stored_by_receiver") else "")
            dup = resp["Status"] == "duplicate"
            rep.update(outcome="duplicate" if dup else "sent",
                       message="DAVT already had this payload (same PayloadId): nothing was applied twice." if dup else f"Delivered: payload {env['PayloadId']} was accepted by DAVT." + note_unknown)
            if tier == C.RESTRICTED and not dup:
                rep["message"] += (f" Send the approval reference that covers these case-level results to the DAVT administrator: DAVT records it next to PayloadId {env['PayloadId']} "
                                   "and keeps the rows 365 days from approval (from receipt if never approved).")
            if quarantined and not dup:
                rep["message"] += (f" DAVT quarantined {quarantined} row(s) it judged unsafe (a visible small cell or an identifier-like column): "
                                   "report this to the privacy owner and find the cause before the next send.")
            return rep
        if not retryable:
            break
        if attempt <= retries:
            sleep(_retry_after(rh, backoff * 2 ** (attempt - 1)) if code == 429 else backoff * 2 ** (attempt - 1))
    code = last[0]
    hint = {401: "DAVT rejected the token.", 403: "DAVT refused the payload (restricted tier, address not allowed, or the GenoSuv fingerprint is missing).", 404: "The endpoint address is wrong (expected the /v1/payloads path).",
            413: "The payload is too large for DAVT (limit 25 MB compressed).", 422: "DAVT's schema check rejected the payload (see the Errors in push_log.tsv).",
            400: "DAVT could not read the envelope or JSON.", 409: "DAVT already holds a different payload with this PayloadId: build a new payload for new content.",
            415: "DAVT does not accept this content type or encoding.", 429: "DAVT's rate limit was still in force after the retries."}.get(code, "")
    rep.update(outcome="failed", http_status=code,
               message=f"Not delivered after {rep['attempts']} attempt(s)" + (f" (HTTP {code})" if code else " (no answer)") + ". " + hint + " See push_log.tsv.")
    return rep
