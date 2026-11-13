"""The user's NCBI API key: where it is kept, how it is added to E-utilities requests, and how it is kept out of sight.

An NCBI key lifts the E-utilities limit from about three requests a second to ten, which matters when a run or a profile check looks up
dozens of records. It is a credential, so:

* it lives in ~/.genosuv/ncbi.json (per user, outside every working folder and every repository), or in the environment variable
  NCBI_API_KEY, which wins when both are set;
* it is NEVER returned by the web API (only whether one is set and where it comes from), never written to a log or a run folder, and is
  redacted from any text the app shows (`proc.redact` knows `api_key=...`);
* only commands started by the app on this computer receive it (the pipeline's containers do not, because a key in a task's environment
  is copied into the task's work files).

Nothing here is needed for the pipeline to run: without a key NCBI is simply asked more slowly.
"""
from __future__ import annotations

import json
import os
import re
import time
import urllib.parse
import urllib.request

from . import util, workspace

KEY_RE = re.compile(r"^[A-Za-z0-9]{20,64}$")
ENV_NAMES = ("NCBI_API_KEY", "GENOSUV_NCBI_API_KEY")
TOOL = "genosuv"


def _path():
    return workspace.home_dir() / "ncbi.json"


def get_key() -> str:
    """The key in use: the environment first, then the settings file. Empty when there is none."""
    for n in ENV_NAMES:
        v = (os.environ.get(n) or "").strip()
        if v:
            return v
    try:
        return str(json.loads(_path().read_text(encoding="utf-8")).get("api_key") or "").strip()
    except (OSError, ValueError):
        return ""


def source() -> str | None:
    if any((os.environ.get(n) or "").strip() for n in ENV_NAMES):
        return "environment"
    return "settings" if get_key() else None


def set_key(key: str) -> None:
    key = (key or "").strip()
    if not KEY_RE.match(key):
        raise ValueError("that does not look like an NCBI API key (20 to 64 letters and digits)")
    util.atomic_write_json(_path(), {"api_key": key})
    try:
        os.chmod(_path(), 0o600)                      # a no-op on Windows, where the user profile folder is already private
    except OSError:
        pass


def clear_key() -> None:
    try:
        _path().unlink()
    except OSError:
        pass


def status() -> dict:
    """What the page may know: whether a key is set and where it comes from. Never the key, or any part of it."""
    return {"set": bool(get_key()), "source": source()}


def sign(url: str) -> str:
    """The URL with the key and the tool name added (E-utilities only; any other host is returned unchanged)."""
    if "eutils.ncbi.nlm.nih.gov" not in url:
        return url
    q = {"tool": TOOL}
    k = get_key()
    if k:
        q["api_key"] = k
    return url + ("&" if "?" in url else "?") + urllib.parse.urlencode(q)


def pause() -> None:
    """Sleep long enough to stay inside NCBI's limit: about 0.34 s without a key, 0.11 s with one."""
    time.sleep(0.12 if get_key() else 0.35)


def test_key(timeout: int = 30) -> dict:
    """Ask NCBI one small question with the key. Returns {'ok': bool, 'message': str}; the key is never part of the message."""
    k = get_key()
    if not k:
        return {"ok": False, "message": "No key is set."}
    url = sign("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/einfo.fcgi?db=nuccore&retmode=json")
    try:
        with urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": "genosuv"}), timeout=timeout) as r:
            body = json.loads(r.read())
        if body.get("error"):
            return {"ok": False, "message": "NCBI rejected the request: " + str(body["error"])[:120]}
        return {"ok": True, "message": "NCBI accepted the key (up to 10 requests a second)."}
    except urllib.error.HTTPError as e:
        return {"ok": False, "message": f"NCBI answered {e.code}: the key may be wrong or revoked."}
    except Exception as e:  # noqa: BLE001
        return {"ok": False, "message": f"NCBI could not be reached ({type(e).__name__}); the key was not checked."}


def child_env(env: dict | None = None) -> dict:
    """The environment for a command the app starts on this computer, with the key added when there is one."""
    out = dict(env if env is not None else os.environ)
    k = get_key()
    if k:
        out["NCBI_API_KEY"] = k
    return out
