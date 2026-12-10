"""Everything GenoSuv needs on this computer, with one-click installation.

`status()` reports every item (required / optional), whether it is ready, why not, and what the fix is.
`plan(selected)` turns a selection into ordered steps for the job engine, respecting dependencies:
    WSL  ->  Docker  ->  container image
    WSL  ->  Java + Nextflow
Items that need a Windows restart (WSL, Docker) end the plan: later items are reported as 'after restart' and the user simply
presses the same button again afterwards (every step is idempotent: already-installed items are skipped).

Installs run through winget (Windows), pip, the WSL script in tools/, or a vendor download. Nothing is installed silently behind the
user's back: the user selects items and presses a button; admin prompts (UAC) are the operating system's own.
"""
from __future__ import annotations

import os
import shlex
import shutil
import stat
import subprocess
import sys
import urllib.request
from pathlib import Path

from . import gitops, proc, wizard, workspace

IS_WIN = os.name == "nt"
from .paths import repo_root  # noqa: E402

REPO = repo_root()
BS_URLS = {"win32": "https://launch.basespace.illumina.com/CLI/latest/amd64-windows/bs.exe",
           "linux": "https://launch.basespace.illumina.com/CLI/latest/amd64-linux/bs",
           "darwin": "https://launch.basespace.illumina.com/CLI/latest/amd64-osx/bs"}

# id, label, group, why, depends, needs_admin, needs_restart, size/time note
ITEMS = [
    dict(id="python", label="Python 3.10+", group="required", why="runs GenoSuv itself", depends=[], note=""),
    dict(id="numpy", label="numpy (Python package)", group="required", why="needed by the local demultiplexer", depends=["python"], note="about 15 MB"),
    dict(id="wsl", label="WSL2 (Linux layer)", group="required", why="runs the Nextflow pipeline on Windows", depends=[], admin=True, restart=True,
         note="needs administrator approval and a restart", only="win"),
    dict(id="docker", label="Docker Desktop", group="required", why="runs the analysis tools in containers", depends=["wsl"], admin=True, restart=True,
         note="about 600 MB; needs administrator approval, a restart, and accepting Docker's licence on first start", only="win"),
    dict(id="nextflow", label="Java + Nextflow", group="required", why="the workflow engine", depends=["wsl"], note="about 250 MB, no administrator needed"),
    dict(id="image", label="GenoSuv container image", group="required", why="all bioinformatics tools in one tested image", depends=["docker"],
         note="about 1.3 GB, builds in roughly 10 minutes"),
    dict(id="tools_env", label="Conda tool environment (no Docker)", group="required", modes=["conda"], depends=["nextflow"],
         why="all bioinformatics tools from bioconda, in a private environment", note="about 3 GB, 10 minutes, no administrator needed"),
    dict(id="extras_phylodyn", label="BEAST + R (optional: BEAST skygrid, transmission trees)", group="optional", depends=["nextflow"],
         why="only needed if you switch those steps on", note="about 2 GB, 15 minutes"),
    dict(id="extras_denovo", label="SPAdes + MEGAHIT (optional: de novo assembly)", group="optional", depends=["nextflow"],
         why="only needed if you switch the de novo step on", note="about 1.5 GB, 10 minutes"),
    dict(id="extras_epitope", label="MHCflurry (optional: epitope prediction)", group="optional", depends=["nextflow"],
         why="only needed if you switch epitope prediction on (NetMHCpan/NetNGlyc are licensed: you install those yourself)", note="about 6 GB, 20 minutes"),
    dict(id="extras_quarto", label="Quarto (optional: editable report)", group="optional", depends=["nextflow"],
         why="only needed if you switch the Quarto report on", note="about 400 MB"),
    dict(id="git", label="Git", group="optional", why="version control from the Git panel", depends=[], admin=True, note="about 60 MB", only="win"),
    dict(id="gh", label="GitHub CLI", group="optional", why="sign in to GitHub and create repositories from the Git panel", depends=[], admin=True,
         note="about 40 MB", only="win"),
    dict(id="basespace", label="Illumina BaseSpace CLI", group="optional", why="cloud demultiplexing with Illumina BCL Convert", depends=[],
         note="about 15 MB, downloaded from Illumina"),
]
ORDER = [i["id"] for i in ITEMS]
BY_ID = {i["id"]: i for i in ITEMS}
WINGET = {"git": "Git.Git", "gh": "GitHub.cli", "docker": "Docker.DockerDesktop"}
MANUAL = {  # what to do by hand when we cannot automate it on this system
    "git": {"linux": "sudo apt install git", "darwin": "xcode-select --install"},
    "gh": {"linux": "sudo apt install gh   (or see https://cli.github.com)", "darwin": "brew install gh"},
    "wsl": {}, "docker": {"linux": "https://docs.docker.com/engine/install/", "darwin": "https://www.docker.com/products/docker-desktop/"},
}


def _plat() -> str:
    return "win" if IS_WIN else sys.platform


def status(env: list[dict] | None = None) -> list[dict]:
    """Every item with: ok, detail, blocked_by (unmet dependencies), auto (can be installed from here), manual (what to do otherwise)."""
    env = env if env is not None else wizard.env_check()
    e = {c["id"]: c for c in env}
    ok: dict = {}
    detail: dict = {}
    ok["python"], detail["python"] = sys.version_info >= (3, 10), sys.version.split()[0]
    try:
        import numpy
        ok["numpy"], detail["numpy"] = True, numpy.__version__
    except ImportError:
        ok["numpy"], detail["numpy"] = False, "not installed"
    for k in ("wsl", "docker", "nextflow", "image"):
        c = e.get(k)
        ok[k], detail[k] = (bool(c and c["ok"]), (c or {}).get("detail", "not checked"))
    if not IS_WIN:                                    # Linux/macOS: WSL is not a thing; Docker/Nextflow run natively
        ok["wsl"], detail["wsl"] = True, "not needed on this system"
    g = gitops.find_git()
    ok["git"], detail["git"] = bool(g), (gitops.run(None, "--version", check=False).stdout.strip().replace("git version ", "") if g else "not installed")
    gh = gitops.find_gh()
    ok["gh"], detail["gh"] = bool(gh), ("installed" if gh else "not installed")
    from . import basespace
    exe = basespace.find_bs("")
    ok["basespace"], detail["basespace"] = bool(exe), ("found" if exe else "not installed")
    try:
        from . import envinfo
        mode = envinfo.effective_mode()
        ok["tools_env"], detail["tools_env"] = bool(envinfo.tools_env_ready()), "ready" if envinfo.tools_env_ready() else "not created"
    except Exception:
        mode, ok["tools_env"], detail["tools_env"] = "docker", False, "not checked"
    for g in ("phylodyn", "denovo", "epitope", "quarto"):
        try:
            ready = bool(envinfo.extras_ready(g, mode))
            ok["extras_" + g], detail["extras_" + g] = ready, "ready" if ready else "not installed"
        except Exception:
            ok["extras_" + g], detail["extras_" + g] = False, "not checked"
    out = []
    winget = bool(shutil.which("winget")) if IS_WIN else False
    for it in ITEMS:
        i = dict(it)
        i.update(ok=bool(ok.get(it["id"])), detail=detail.get(it["id"], ""))
        if it.get("modes") and mode not in it["modes"]:
            i["group"], i["detail"] = "optional", "only needed in conda mode (" + (i["detail"] or "") + ")"
        if mode == "conda" and it["id"] in ("docker", "image"):
            i["group"] = "optional"
        i["blocked_by"] = [d for d in it["depends"] if not ok.get(d)]
        auto, manual = True, ""
        if it["id"] == "python":
            auto, manual = False, "Install Python 3.10 or newer from python.org, then restart GenoSuv."
        elif it["id"] in WINGET:
            if IS_WIN:
                auto = winget
                manual = "" if winget else "winget is not available: install 'App Installer' from the Microsoft Store, or download the installer from the vendor."
            else:
                auto, manual = False, MANUAL.get(it["id"], {}).get(sys.platform, "install it with your system's package manager")
        elif it["id"] == "wsl":
            auto = IS_WIN
        elif it["id"] == "nextflow" and not IS_WIN:
            auto = bool(shutil.which("curl"))
            manual = "" if auto else "install curl (sudo apt install curl / brew install curl), then retry"
        elif it["id"] == "image" and not IS_WIN:
            auto = bool(shutil.which("docker"))
            manual = "" if auto else "Install Docker (https://docs.docker.com/engine/install/) or switch to conda mode in Advanced settings"
        elif it["id"] == "tools_env":
            auto = bool(shutil.which("curl")) or IS_WIN
        elif it["id"].startswith("extras_"):
            auto = (bool(shutil.which("curl")) or IS_WIN) if mode == "conda" else (True if IS_WIN else bool(shutil.which("docker")))
        i.update(auto=auto, manual=manual)
        out.append(i)
    return out


def download_bs(dest_dir: Path | None = None, log=print, opener=urllib.request.urlopen) -> Path:
    """Download Illumina's BaseSpace CLI for this platform into ~/.genosuv/bin. Verifies it is really an executable, not an error page."""
    plat = sys.platform if sys.platform in BS_URLS else "linux"
    url = BS_URLS["win32" if IS_WIN else plat]
    dest_dir = Path(dest_dir or workspace.home_dir() / "bin")
    dest_dir.mkdir(parents=True, exist_ok=True)
    dest = dest_dir / ("bs.exe" if IS_WIN else "bs")
    tmp = dest.with_suffix(dest.suffix + ".part")
    log(f"downloading {url}")
    with opener(url, timeout=120) as r, open(tmp, "wb") as f:
        shutil.copyfileobj(r, f, 1 << 20)
    head = tmp.read_bytes()[:4]
    if tmp.stat().st_size < 5_000_000 or not (head[:2] == b"MZ" or head == b"\x7fELF" or head[:4] in (b"\xcf\xfa\xed\xfe", b"\xca\xfe\xba\xbe")):
        tmp.unlink()
        raise RuntimeError("the download is not a BaseSpace CLI program (the address may have changed): get it from Illumina and set its location in Advanced settings")
    os.replace(tmp, dest)
    if not IS_WIN:
        dest.chmod(dest.stat().st_mode | stat.S_IXUSR | stat.S_IXGRP)
    try:
        rc, text = proc.run([str(dest), "--version"], timeout=30)
        if rc in (124, 126, 127):
            raise OSError(text)
        v = text.strip()
        log(f"installed {dest} ({v.splitlines()[0] if v else 'version unknown'})")
    except OSError:
        log(f"installed {dest} (could not run it to check the version)")
    return dest


def _bash_step(title: str, script: str, name: str) -> dict:
    d = workspace.home_dir() / "setup"
    d.mkdir(exist_ok=True)
    p = d / name
    p.write_bytes(script.replace("\r\n", "\n").encode())     # a script saved with Windows line endings cannot run under bash
    return {"title": title, "argv": wizard.wrap_bash(p), "progress": None}


def step_for(item_id: str) -> dict:
    """The one step that installs this item (caller checks applicability and dependencies)."""
    if item_id == "numpy":
        return {"title": "Install numpy", "argv": [sys.executable, "-m", "pip", "install", "--upgrade", "numpy"], "progress": None}
    if item_id in WINGET:
        title = f"Install {BY_ID[item_id]['label']} (Windows may ask for administrator approval)"
        return {"title": title, "progress": None, "argv": ["winget", "install", "--id", WINGET[item_id], "-e", "--silent",
                                                             "--accept-package-agreements", "--accept-source-agreements"]}
    if item_id == "wsl":
        ps = "Start-Process -FilePath wsl.exe -ArgumentList '--install','--no-launch' -Verb RunAs -Wait"
        return {"title": "Install WSL2 (approve the administrator prompt; a restart is needed afterwards)",
                "argv": ["powershell", "-NoProfile", "-NonInteractive", "-Command", ps], "progress": None}
    if item_id == "nextflow":
        return _bash_step("Install Java + Nextflow", (REPO / "tools" / "setup_nextflow.sh").read_text(encoding="utf-8"), "setup_nextflow.sh")
    if item_id == "tools_env":
        return _bash_step("Create the conda tool environment (about 10 minutes)",
                          (REPO / "tools" / "setup_conda_env.sh").read_text(encoding="utf-8").replace("${1:?usage: setup_conda_env.sh <GenoSuv repository path>}",
                                                                                                   shlex.quote(wizard.win_to_wsl(REPO) if IS_WIN else str(REPO))),
                          "setup_conda_env.sh")
    if item_id.startswith("extras_"):
        from . import envinfo
        g = item_id[len("extras_"):]
        repo = shlex.quote(wizard.win_to_wsl(REPO) if IS_WIN else str(REPO))
        if envinfo.effective_mode() == "conda":
            return _bash_step(f"Create the conda environment for {envinfo.EXTRAS[g]['label']}",
                              f"#!/usr/bin/env bash\nset -e\nbash {repo}/tools/setup_extras.sh {g} {repo}\n", f"setup_extras_{g}.sh")
        envfile = {"quarto": "publish.yml"}.get(g, f"{g}.yml")
        return _bash_step(f"Build the container image for {envinfo.EXTRAS[g]['label']}",
                          f"#!/usr/bin/env bash\nset -e\ncd {repo}\ndocker build -f containers/Dockerfile.extras --build-arg GROUP={g} --build-arg ENVFILE={envfile} "
                          f"-t {envinfo.extras_image(g)} .\necho BUILD_OK\n", f"build_extras_{g}.sh")
    if item_id == "image":
        return _bash_step("Build the GenoSuv container image (about 10 minutes)",
                          f"#!/usr/bin/env bash\nset -e\ncd {shlex.quote(wizard.win_to_wsl(REPO))}\ndocker build -f containers/Dockerfile -t {wizard.IMAGE} .\necho BUILD_OK\n",
                          "build_image.sh")
    if item_id == "basespace":
        return {"title": "Download the BaseSpace CLI from Illumina", "argv": [sys.executable, "-m", "genosuv", "install-bs"], "progress": None}
    raise ValueError(f"nothing to install for '{item_id}'")


# ---------------------------------------------------------------- removing and updating
# Installing is additive and a mistake costs disk space. Removing is not: it can take the program apart
# from underneath itself, or delete a three-gigabyte environment somebody waited ten minutes for. So each
# item says whether it can be removed from here and, when it cannot, what to do instead - the same shape
# `status` already uses for auto/manual, and for the same reason.
NEVER_REMOVE = {
    "python": "GenoSuv is running on this Python. Removing it from here would stop the program part-way "
              "through removing it.",
    "numpy": "GenoSuv reads sequencing data through numpy. Removing it would leave the program installed "
             "and unable to run, which is worse than either state.",
}
REMOVE_MANUAL = {
    "wsl": "WSL is a Windows feature, and removing it takes Docker, the tool environments and the whole "
           "pipeline with it. Use Settings > Apps > Optional features to remove the feature, or "
           "'wsl --unregister <distribution>' to remove one distribution's data.",
}


def removable(item_id: str, st: list[dict] | None = None) -> tuple:
    """(can it be removed from here, why not). Independent of whether it is currently installed."""
    if item_id in NEVER_REMOVE:
        return False, NEVER_REMOVE[item_id]
    if item_id in REMOVE_MANUAL:
        return False, REMOVE_MANUAL[item_id]
    if item_id in WINGET:
        if not IS_WIN:
            return False, MANUAL.get(item_id, {}).get(sys.platform, "remove it with your system's package manager")
        if not shutil.which("winget"):
            return False, "winget is not available, so this has to be removed from Settings > Apps."
        return True, ""
    if item_id in ("image", "tools_env", "nextflow", "basespace") or item_id.startswith("extras_"):
        return True, ""
    return False, "GenoSuv did not install this and will not remove it."


def _home_posix() -> str:
    """$HOME as the shell that does the removing sees it; on Windows that shell is inside WSL."""
    return "$HOME"


def removal_for(item_id: str) -> dict:
    """The one step that removes this item, plus `deletes`: what the user is about to lose, in words.

    Every path is written out rather than globbed. A remove step that expands a pattern is a remove step
    that can delete something nobody named.
    """
    if item_id in WINGET:
        return {"title": f"Remove {BY_ID[item_id]['label']} (Windows may ask for administrator approval)",
                "argv": ["winget", "uninstall", "--id", WINGET[item_id], "-e", "--silent"],
                "progress": None, "deletes": f"{BY_ID[item_id]['label']}, through winget"}
    if item_id == "image":
        tag = wizard.IMAGE
        return dict(_bash_step(f"Remove the container image {tag}",
                               f"#!/usr/bin/env bash\nset -e\ndocker image rm -f {tag}\necho REMOVE_OK\n",
                               "remove_image.sh"),
                    deletes=f"the Docker image {tag} (about 1.3 GB); rebuilding it takes roughly ten minutes")
    if item_id == "tools_env":
        from . import envinfo
        d = f"{_home_posix()}/.genosuv/envs/{envinfo.TOOLS_ENV_NAME}"
        return dict(_bash_step("Remove the conda tool environment",
                               f"#!/usr/bin/env bash\nset -e\nrm -rf {d}\necho REMOVE_OK\n",
                               "remove_tools_env.sh"),
                    deletes=f"{d} (about 3 GB); rebuilding it takes roughly ten minutes")
    if item_id == "nextflow":
        return dict(_bash_step("Remove Java + Nextflow",
                               f"#!/usr/bin/env bash\nset -e\nrm -rf {_home_posix()}/tools/jdk "
                               f"{_home_posix()}/tools/nextflow\necho REMOVE_OK\n",
                               "remove_nextflow.sh"),
                    deletes=f"{_home_posix()}/tools/jdk and {_home_posix()}/tools/nextflow (about 250 MB)")
    if item_id.startswith("extras_"):
        from . import envinfo
        g = item_id[len("extras_"):]
        if envinfo.effective_mode() == "conda":
            d = f"{_home_posix()}/.genosuv/envs/genosuv-{g}"
            return dict(_bash_step(f"Remove the conda environment for {envinfo.EXTRAS[g]['label']}",
                                   f"#!/usr/bin/env bash\nset -e\nrm -rf {d}\necho REMOVE_OK\n",
                                   f"remove_extras_{g}.sh"),
                        deletes=f"{d}")
        tag = envinfo.extras_image(g)
        return dict(_bash_step(f"Remove the container image for {envinfo.EXTRAS[g]['label']}",
                               f"#!/usr/bin/env bash\nset -e\ndocker image rm -f {tag}\necho REMOVE_OK\n",
                               f"remove_extras_{g}.sh"),
                    deletes=f"the Docker image {tag}")
    if item_id == "basespace":
        # This one lives on the host, not inside WSL, so it is removed by this Python rather than by a shell.
        code = ("import pathlib,sys;"
                "p=[pathlib.Path(sys.argv[1])/n for n in ('bs','bs.exe')];"
                "[q.unlink() for q in p if q.exists()];"
                "print('REMOVE_OK')")
        return {"title": "Remove the BaseSpace CLI", "progress": None,
                "argv": [sys.executable, "-c", code, str(workspace.home_dir() / "bin")],
                "deletes": str(workspace.home_dir() / "bin" / ("bs.exe" if IS_WIN else "bs"))}
    raise ValueError(f"nothing to remove for '{item_id}'")


def uninstall_plan(selected: list[str], st: list[dict] | None = None) -> dict:
    """Ordered removal steps, dependents first, with everything that will be deleted named.

    Two refusals matter more than the steps. An item nothing installed is not removed, because a remove
    step that runs on nothing still reports success and teaches the reader to trust it. And an item another
    INSTALLED item depends on is not removed unless that one is going too, because the alternative is a
    Docker image with no Docker under it.
    """
    st = st if st is not None else status()
    by = {s["id"]: s for s in st}
    unknown = [i for i in selected if i not in by]
    if unknown:
        raise ValueError("unknown item: " + ", ".join(unknown))
    chosen = set(selected)
    steps, skipped, deletes = [], [], []
    for iid in [i for i in reversed(ORDER) if i in chosen]:        # dependents before dependencies
        s = by[iid]
        can, why = removable(iid, st)
        if not can:
            skipped.append({"id": iid, "reason": why})
            continue
        if not s["ok"]:
            skipped.append({"id": iid, "reason": "not installed"})
            continue
        needed_by = [o["id"] for o in st
                     if iid in o["depends"] and o["ok"] and o["id"] not in chosen]
        if needed_by:
            skipped.append({"id": iid, "reason": "still needed by " + ", ".join(BY_ID[n]["label"] for n in needed_by)
                            + " (select those too, or remove them first)"})
            continue
        step = removal_for(iid)
        deletes.append({"id": iid, "label": BY_ID[iid]["label"], "what": step.pop("deletes", "")})
        steps.append(step)
    return {"steps": steps, "skipped": skipped, "deletes": deletes, "needs_restart": False}


def update_for(item_id: str) -> dict:
    """The one step that updates this item in place.

    For most items updating is installing again: the conda scripts run `install -f` over an existing
    environment, and a container image rebuilds. Only the system package managers need a different verb.
    """
    if item_id in NEVER_REMOVE and item_id != "numpy":
        raise ValueError(f"'{item_id}' cannot be updated from here")
    if item_id in WINGET:
        return {"title": f"Update {BY_ID[item_id]['label']} (Windows may ask for administrator approval)",
                "progress": None,
                "argv": ["winget", "upgrade", "--id", WINGET[item_id], "-e", "--silent",
                         "--accept-package-agreements", "--accept-source-agreements"]}
    if item_id == "wsl":
        return {"title": "Update the WSL2 kernel",
                "argv": ["powershell", "-NoProfile", "-NonInteractive", "-Command", "wsl.exe --update"],
                "progress": None}
    step = dict(step_for(item_id))
    step["title"] = step["title"].replace("Install ", "Update ").replace("Create ", "Update ").replace("Build ", "Rebuild ").replace("Download ", "Re-download ")
    return step


def update_plan(selected: list[str], st: list[dict] | None = None) -> dict:
    """Update what is installed. Nothing here installs something that was not there before."""
    st = st if st is not None else status()
    by = {s["id"]: s for s in st}
    unknown = [i for i in selected if i not in by]
    if unknown:
        raise ValueError("unknown item: " + ", ".join(unknown))
    steps, skipped = [], []
    for iid in [i for i in ORDER if i in selected]:
        s = by[iid]
        if not s["ok"]:
            skipped.append({"id": iid, "reason": "not installed: install it rather than update it"})
            continue
        if not s["auto"]:
            skipped.append({"id": iid, "reason": s["manual"] or "cannot be updated from here"})
            continue
        try:
            steps.append(update_for(iid))
        except ValueError as e:
            skipped.append({"id": iid, "reason": str(e)})
    return {"steps": steps, "skipped": skipped, "needs_restart": False}


def plan(selected: list[str], st: list[dict] | None = None) -> dict:
    """Ordered steps for the selected items. Skips what is ready, honours dependencies, and stops at a required restart."""
    st = st if st is not None else status()
    by = {s["id"]: s for s in st}
    unknown = [i for i in selected if i not in by]
    if unknown:
        raise ValueError("unknown item: " + ", ".join(unknown))
    ready = {s["id"] for s in st if s["ok"]}
    steps, ids, skipped, restart = [], [], [], False
    for iid in [i for i in ORDER if i in selected]:
        s = by[iid]
        if s["ok"]:
            skipped.append({"id": iid, "reason": "already installed"})
            continue
        if not s["auto"]:
            skipped.append({"id": iid, "reason": s["manual"] or "cannot be installed from here"})
            continue
        missing = [d for d in s["depends"] if d not in ready]
        if missing:
            skipped.append({"id": iid, "reason": "after restart: needs " + ", ".join(BY_ID[m]["label"] for m in missing)
                            if restart else "needs " + ", ".join(BY_ID[m]["label"] for m in missing) + " first (select it too)"})
            continue
        steps.append(step_for(iid))
        ids.append(iid)
        if s.get("restart"):
            restart = True
        else:
            ready.add(iid)
    return {"steps": steps, "ids": ids, "skipped": skipped, "needs_restart": restart}
