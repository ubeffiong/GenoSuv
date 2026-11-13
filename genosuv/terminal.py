"""A terminal for the console pane, rooted in the working folder — Ubuntu (WSL) by default.

What this is for: the parts of a real analysis that never fit a wizard — listing what a run
produced, moving a reference panel into place, re-running one `genosuv` subcommand over a
finished run, tidying up after a failed attempt. Those happen in a shell today, in a separate
window, and nothing records that they happened. Here they run in the working folder and every
command is written to the session log, so the record of a run includes what was done to it by
hand.

**Which shell, and why.** The terminal offers the shell that can actually reach the pipeline
on this computer, which differs by platform:

  * **Windows**: the WSL distribution, because that is where Nextflow, Docker, minimap2 and the
    container live, and none of them is on the Windows PATH. A PowerShell-only terminal would
    be unable to touch the very thing it sits next to. PowerShell stays available for the
    Windows side: drive letters, Explorer, the BaseSpace CLI.
  * **Linux**: the login shell, which is where the tools already are.
  * **macOS**: the login shell (zsh or bash), likewise. Docker Desktop and the conda tools are
    on its PATH.

PowerShell is offered anywhere `pwsh` exists, and on Windows always. The default is whichever
shell the pipeline runs in on this machine.

**What it is NOT: a sandbox.** A terminal runs commands, and a command can do anything the
user can do. Three limits are enforced here rather than left to the page:

  * it requires this session's access key, like every other endpoint;
  * it refuses to run when the server listens on a non-loopback address, because "anyone who
    can reach the port" must never mean "anyone can run code on this machine";
  * it starts in the working folder and refuses a starting directory outside it, which stops a
    mistyped path quietly operating elsewhere on the disk.

Output is captured, capped and timed out, so one runaway command cannot fill memory or hang
the page.
"""
from __future__ import annotations

import os
import shutil
import subprocess
import sys
import threading
import time
from pathlib import Path

from . import paths, proc

MAX_OUTPUT = 200_000          # characters kept per command
DEFAULT_TIMEOUT = 600         # seconds; a long build should be started as a run, not typed here
MAX_COMMAND = 8_000

IS_WIN = os.name == "nt"
IS_MAC = sys.platform == "darwin"

# The PATH the installer sets up inside the WSL distribution. Without it, `nextflow` typed in
# this terminal is "command not found" while the pipeline runs it perfectly.
WSL_ENV = 'export JAVA_HOME="$HOME/tools/jdk"; export PATH="$JAVA_HOME/bin:$HOME/tools:$PATH"; '


class TerminalError(RuntimeError):
    pass


def wsl_available() -> bool:
    if not IS_WIN or not shutil.which("wsl"):
        return False
    code, _ = proc.run(["wsl", "-e", "true"], timeout=60)
    return code == 0


def powershell_argv() -> list[str] | None:
    """pwsh (cross-platform) or Windows PowerShell."""
    for exe in ("pwsh", "powershell"):
        p = shutil.which(exe)
        if p:
            return [p, "-NoProfile", "-NonInteractive", "-Command"]
    return None


def posix_argv() -> list[str] | None:
    """The login shell of this computer: $SHELL, else zsh on macOS, else bash, else sh."""
    cands = [os.environ.get("SHELL", "")] + (["zsh"] if IS_MAC else []) + ["bash", "sh"]
    for c in cands:
        if not c:
            continue
        p = c if os.path.isabs(c) and os.path.exists(c) else shutil.which(Path(c).name)
        if p:
            return [p, "-lc"]
    return None


def available_shells() -> dict:
    """{id: what it reaches}, in the order they should be offered on this platform."""
    out: dict = {}
    if wsl_available():
        out["wsl"] = "Ubuntu (WSL) - where Nextflow, Docker and the analysis tools run"
    if posix_argv() and not IS_WIN:
        out["posix"] = ("the login shell (zsh/bash) - where Nextflow, Docker and the analysis tools run"
                        if not IS_MAC else
                        "the login shell (zsh) - where Nextflow, Docker and the analysis tools run")
    elif posix_argv() and IS_WIN:
        out["posix"] = "a POSIX shell on Windows (Git Bash/MSYS) - no access to the WSL tools"
    if powershell_argv():
        out["powershell"] = ("PowerShell - drive letters, Explorer, the BaseSpace CLI" if IS_WIN
                             else "PowerShell (pwsh)")
    return out


def default_shell() -> str:
    """The shell the pipeline runs in on this computer."""
    sh = available_shells()
    for name in (("wsl", "posix", "powershell") if IS_WIN else ("posix", "powershell", "wsl")):
        if name in sh:
            return name
    return ""


def shell_label(name: str) -> str:
    return {"wsl": "Ubuntu (WSL)", "posix": "Shell", "powershell": "PowerShell"}.get(name, name or "none")


class Terminal:
    """One terminal per server, with its own current directory inside the working folder."""

    def __init__(self, root: Path, log=None, allow: bool = True, shell: str = ""):
        self.root = Path(root)
        self.cwd = Path(root)
        self.log = log
        self.allow = allow
        self.shell = shell or default_shell()
        self.history: list[dict] = []
        self.lock = threading.Lock()

    # ---------------------------------------------------------------- helpers
    def _check_allowed(self):
        if not self.allow:
            raise TerminalError(
                "the terminal is disabled because this server is reachable from the network. "
                "A terminal runs commands on this computer, so it is only available when the "
                "server is listening on 127.0.0.1.")
        if not available_shells():
            raise TerminalError("no shell was found on this computer (looked for WSL, bash, PowerShell)")

    def use_shell(self, name: str):
        name = (name or "").strip().lower()
        shells = available_shells()
        if name not in shells:
            raise TerminalError(f"'{name}' is not available on this computer; this machine offers: "
                                + ", ".join(shells) if shells else "no shell is available here")
        self.shell = name

    def _inside(self, p: Path) -> bool:
        try:
            return paths.inside(p, self.root)
        except OSError:
            return False

    def set_cwd(self, rel: str) -> Path:
        """Change directory, staying inside the working folder."""
        target = (self.cwd / rel).resolve() if rel and not Path(rel).is_absolute() else Path(rel or self.root).resolve()
        if not target.is_dir():
            raise TerminalError(f"no such folder: {target}")
        if not self._inside(target):
            raise TerminalError(
                f"{target} is outside the working folder ({self.root}). The terminal stays inside it, "
                "so a mistyped path cannot operate on the rest of the disk.")
        self.cwd = target
        return target

    def rel_cwd(self) -> str:
        try:
            r = self.cwd.relative_to(self.root)
            return "." if str(r) == "." else str(r).replace("\\", "/")
        except ValueError:
            return str(self.cwd)

    def wsl_cwd(self) -> str | None:
        """Where the WSL distribution sees the current folder, or None when it cannot reach it.
        Off Windows there is no boundary to cross, so this is just the path."""
        return paths.to_wsl(self.cwd)

    def prompt(self) -> str:
        """A prompt that shows which shell this is, so a Windows user can see at a glance
        whether the next command lands in WSL or in PowerShell."""
        if self.shell == "wsl":
            return f"{self.wsl_cwd() or self.cwd}$"
        if self.shell == "powershell":
            return f"PS {self.rel_cwd()}>"
        return f"{self.rel_cwd()}$"

    # ---------------------------------------------------------------- running
    def _argv(self, command: str) -> list[str]:
        if self.shell == "powershell":
            ps = powershell_argv()
            if not ps:
                raise TerminalError("PowerShell was not found on this computer")
            return ps + [command]
        if self.shell == "wsl":
            wcwd = self.wsl_cwd()
            if not wcwd:
                raise TerminalError(
                    f"WSL cannot reach {self.cwd}. A network share is not visible as a /mnt path: "
                    "move the working folder to a local disk, or switch the terminal to PowerShell.")
            # cd inside the distribution: its view of the folder is not the Windows path
            return ["wsl", "-e", "bash", "-lc", f"{WSL_ENV}cd {_q(wcwd)} && {command}"]
        sh = posix_argv()
        if not sh:
            raise TerminalError("no shell is available on this computer")
        return sh + [command]

    def run(self, command: str, timeout: float = DEFAULT_TIMEOUT) -> dict:
        self._check_allowed()
        command = (command or "").strip()
        if not command:
            raise TerminalError("type a command first")
        if len(command) > MAX_COMMAND:
            raise TerminalError(f"that command is longer than {MAX_COMMAND} characters")
        # `cd` is handled here: a child process cannot change its parent's directory, so a
        # typed `cd` would appear to work and then not.
        parts = command.split()
        if parts and parts[0].lower() in ("cd", "set-location", "chdir") and len(parts) <= 2:
            target = parts[1] if len(parts) == 2 else str(self.root)
            self.set_cwd(target.strip('"').strip("'"))
            self._record(command, 0, self.rel_cwd(), 0.0)
            return {"exit": 0, "output": self.rel_cwd(), "cwd": self.rel_cwd(),
                    "prompt": self.prompt(), "seconds": 0.0}

        argv = self._argv(command)
        started = time.time()
        try:
            # WSL is told where to go inside the distribution; the others start in the folder.
            p = subprocess.run(argv, cwd=None if self.shell == "wsl" else str(self.cwd),
                               capture_output=True, text=True, errors="replace", timeout=timeout,
                               env=proc.env(),
                               creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0))
            code, text = p.returncode, (p.stdout or "") + (p.stderr or "")
        except subprocess.TimeoutExpired:
            code, text = 124, f"(stopped after {timeout:g}s)"
        except OSError as e:
            code, text = 127, str(e)
        seconds = round(time.time() - started, 2)
        text = text.replace("\x00", "").replace("\r\n", "\n")
        if len(text) > MAX_OUTPUT:
            text = text[:MAX_OUTPUT] + f"\n... output truncated at {MAX_OUTPUT} characters"
        self._record(command, code, text, seconds)
        return {"exit": code, "output": text, "cwd": self.rel_cwd(), "prompt": self.prompt(),
                "seconds": seconds, "shell": self.shell}

    def _record(self, command: str, code: int, output: str, seconds: float):
        entry = {"when": time.strftime("%Y-%m-%d %H:%M:%S"), "cwd": self.rel_cwd(),
                 "shell": self.shell, "command": command, "exit": code, "seconds": seconds,
                 "output_chars": len(output)}
        self.history.append(entry)
        del self.history[:-200]
        if self.log:
            # Into the session log, so the record of a run includes what was done to it by hand.
            self.log.event("terminal", shell=self.shell, cwd=self.rel_cwd(),
                           command=command[:400], exit=code, seconds=seconds)

    def state(self) -> dict:
        shells = available_shells()
        return {"shell": self.shell, "shell_label": shell_label(self.shell),
                "shells": [{"id": k, "label": shell_label(k), "what": v} for k, v in shells.items()],
                "cwd": self.rel_cwd(),
                "wsl_cwd": self.wsl_cwd() or "", "root": str(self.root),
                "prompt": self.prompt(),
                "enabled": bool(self.allow) and bool(shells),
                "history": [h["command"] for h in self.history[-50:]],
                "note": ("commands run in the working folder and are written to the session log"
                         if self.allow else
                         "disabled: this server is reachable from the network")}


def _q(s: str) -> str:
    """Single-quote a path for a POSIX shell."""
    return "'" + str(s).replace("'", "'\\''") + "'"
