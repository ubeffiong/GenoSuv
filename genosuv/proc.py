"""One subprocess runner for the whole toolkit.

Nine modules had their own copy (`wizard._run`, `envinfo._run`, `gitops.run`, `BS.run`,
`bsdoctor`, `installer`, `bsapps`, `workspace`, `web.run_job`), each with slightly different
timeout handling, text decoding and error reporting - and each missing something another had.
This module is the single implementation:

  * decoding never raises (errors="replace") and NUL bytes are stripped;
  * a timeout is mandatory and reported as an exit code, not an exception, unless asked for;
  * secrets in command lines and output are redacted before anything is logged;
  * `kill_tree` terminates the whole process tree, including the Windows/WSL case where
    killing `wsl.exe` leaves nextflow and Docker running inside the distribution;
  * `shell=True` is never used anywhere: arguments stay a list.
"""
from __future__ import annotations

import os
import re
import subprocess
import time
from pathlib import Path

NO_WINDOW = getattr(subprocess, "CREATE_NO_WINDOW", 0)
DETACHED = getattr(subprocess, "DETACHED_PROCESS", 0) | getattr(subprocess, "CREATE_NEW_PROCESS_GROUP", 0)
IS_WIN = os.name == "nt"

# Tokens that must never reach a log file or the UI.
SECRET_RE = re.compile(
    r"(ghp_|gho_|github_pat_)[A-Za-z0-9_]+"
    r"|(?<=://)[^/@\s:]+:[^/@\s]+@"
    r"|(?<![A-Za-z])(api[_-]?key|access[_-]?token|authorization|password|passwd|secret|salt)\b\s*[:=]\s*\S+",   # also NCBI_API_KEY=...
    re.IGNORECASE)


def redact(text: str) -> str:
    """Replace anything that looks like a credential with <redacted>."""
    return SECRET_RE.sub("<redacted>", text or "")


def env(extra: dict | None = None, strip_prompts: bool = True) -> dict:
    """Environment for a child process: no interactive prompts, stable text encoding."""
    e = dict(os.environ)
    if strip_prompts:
        e["GIT_TERMINAL_PROMPT"] = "0"
        e.pop("GIT_ASKPASS", None)
        e.pop("SSH_ASKPASS", None)
    e.setdefault("PYTHONIOENCODING", "utf-8")
    e.update(extra or {})
    return e


def run(argv, timeout: float = 60, cwd=None, input_text: str | None = None, extra_env: dict | None = None,
        check: bool = False, raise_timeout: bool = False):
    """Run a command and return (exit_code, combined_output).

    Exit codes used for failures that are not the program's own: 124 timed out,
    127 not found, 126 not executable/permission denied."""
    argv = [str(a) for a in argv]
    try:
        # encoding is explicit: text=True alone decodes with the locale codec (cp1252 on Windows),
        # which mangles the UTF-8 that Python children and git emit
        p = subprocess.run(argv, capture_output=True, text=True, encoding="utf-8", errors="replace", timeout=timeout,
                           cwd=str(cwd) if cwd else None, input=input_text, env=env(extra_env),
                           creationflags=NO_WINDOW)
    except subprocess.TimeoutExpired:
        if raise_timeout:
            raise
        return 124, f"timed out after {timeout:g}s: {argv[0]}"
    except FileNotFoundError:
        return 127, f"not found: {argv[0]}"
    except PermissionError as e:
        return 126, str(e)
    out = ((p.stdout or "") + (p.stderr or "")).replace("\x00", "").strip()
    if check and p.returncode != 0:
        raise RuntimeError(redact(out) or f"{argv[0]} failed (exit {p.returncode})")
    return p.returncode, out


def out(argv, timeout: float = 60, **kw) -> str:
    """Just the output (empty string on any failure)."""
    code, text = run(argv, timeout=timeout, **kw)
    return text if code == 0 else ""


def popen(argv, cwd=None, stdout=subprocess.PIPE, detached: bool = False, extra_env: dict | None = None):
    """Start a long-running child with the toolkit's standard settings."""
    return subprocess.Popen([str(a) for a in argv], cwd=str(cwd) if cwd else None, stdout=stdout,
                            stderr=subprocess.STDOUT if stdout == subprocess.PIPE else None,
                            text=True, encoding="utf-8", errors="replace", bufsize=1, env=env(extra_env),
                            creationflags=(DETACHED if detached else NO_WINDOW) if IS_WIN else 0,
                            start_new_session=(not IS_WIN) and detached)


def _descendants(pid: int) -> list:
    """Child PIDs of pid (best effort, POSIX)."""
    kids = []
    try:
        import signal  # noqa: F401  (import kept local: this helper is POSIX-only)
        code, text = run(["ps", "-A", "-o", "pid=,ppid="], timeout=10)   # -A: every process, not just this terminal's
        if code == 0:
            tree: dict = {}
            for line in text.splitlines():
                parts = line.split()
                if len(parts) == 2 and parts[0].isdigit() and parts[1].isdigit():
                    tree.setdefault(int(parts[1]), []).append(int(parts[0]))
            stack = [pid]
            while stack:
                cur = stack.pop()
                for c in tree.get(cur, []):
                    kids.append(c)
                    stack.append(c)
    except Exception:  # noqa: BLE001
        pass
    return kids


def kill_tree(proc, wsl_markers: list | None = None, timeout: float = 10.0) -> dict:
    """Stop a child process and everything it started.

    On Windows `taskkill /T` covers the Windows-side tree, but a job started through
    `wsl.exe` keeps running inside the distribution after wsl.exe dies - nextflow and its
    Docker containers survived a Stop. So the Linux-side processes are stopped too, by the
    markers given (e.g. ['nextflow', 'genosuv']). On POSIX the whole process group is
    signalled instead of the single leader, which used to orphan the workers."""
    report = {"windows_tree": False, "wsl": [], "posix_group": False, "errors": []}
    if proc is None:
        return report
    try:
        if IS_WIN:
            code, _ = run(["taskkill", "/PID", str(proc.pid), "/T", "/F"], timeout=timeout)
            report["windows_tree"] = code == 0
            for marker in (wsl_markers or []):
                # pkill returns 1 when nothing matched, which is not an error here
                code, text = run(["wsl", "-e", "bash", "-lc", f"pkill -TERM -f {marker!r} || true"],
                                 timeout=timeout)
                report["wsl"].append({"marker": marker, "exit": code})
        else:
            import signal
            try:
                pgid = os.getpgid(proc.pid)
                if pgid == os.getpgid(0):
                    # The child shares THIS process's group (it was not started in its own
                    # session). Signalling the group would signal ourselves, so fall back to
                    # the child's descendants.
                    raise OSError("child shares the caller's process group")
                os.killpg(pgid, signal.SIGTERM)
                report["posix_group"] = True
            except (ProcessLookupError, PermissionError, OSError):
                for pid in _descendants(proc.pid) + [proc.pid]:
                    try:
                        os.kill(pid, signal.SIGTERM)
                    except OSError:
                        pass
            deadline = time.time() + timeout
            while proc.poll() is None and time.time() < deadline:
                time.sleep(0.2)
            if proc.poll() is None:
                try:
                    pgid = os.getpgid(proc.pid)
                    if pgid == os.getpgid(0):
                        raise OSError("shared process group")
                    os.killpg(pgid, signal.SIGKILL)
                except OSError:
                    proc.kill()
    except Exception as e:  # noqa: BLE001
        report["errors"].append(str(e))
    return report


def which(name: str, extra_dirs=()) -> str | None:
    """Locate an executable, searching the given directories before PATH."""
    import shutil
    for d in extra_dirs:
        for suffix in ((".exe", "") if IS_WIN else ("",)):
            p = Path(d) / (name + suffix)
            if p.is_file() and os.access(p, os.X_OK):
                return str(p)
    return shutil.which(name)
