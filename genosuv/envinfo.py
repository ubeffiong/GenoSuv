"""Where is GenoSuv running, and how should the analysis tools run there?

`detect()` describes the machine: OS (Windows / Linux / macOS), CPU architecture, whether GenoSuv itself runs INSIDE WSL, the Python
environment (system / venv / conda), container runtimes, Java / Nextflow / conda tools, and resources. `recommend()` turns that into
a plan: which way to run the pipeline's tools (Docker container, or a conda environment) and the steps to get there, with the
limits stated plainly. `genosuv doctor` prints it; the setup panel shows it.

Platform facts this encodes:
  * Windows: GenoSuv (Python + the web page) runs natively; the Nextflow pipeline runs inside WSL2, because bioconda tools and Nextflow
    do not run on native Windows. Docker Desktop (WSL2 backend) or a conda environment inside WSL provides the tools.
  * Linux and WSL2 (GenoSuv itself inside Ubuntu): everything runs natively. Docker (sudo needed to install) or a conda environment (no sudo).
  * macOS: native; Docker Desktop or conda. Apple Silicon: the container image is linux/amd64 (runs emulated: slow) and some bioconda
    packages have no osx-arm64 build, so it works but is the least tested path (not tested here).
"""
from __future__ import annotations

import os
import platform
import shutil
import subprocess
import sys
from pathlib import Path

from . import workspace
from . import proc, util

TOOLS_ENV_NAME = "genosuv-tools"


def _read(p: str) -> str:
    try:
        return Path(p).read_text(encoding="utf-8", errors="replace")
    except OSError:
        return ""


def _run(argv, timeout=15) -> tuple[int, str]:
    """One runner for the whole toolkit: see genosuv.proc.run."""
    return proc.run(argv, timeout=timeout)


def os_kind() -> str:
    s = platform.system()
    return "windows" if s == "Windows" else "macos" if s == "Darwin" else "linux"


def in_wsl() -> bool:
    return os_kind() == "linux" and (bool(os.environ.get("WSL_DISTRO_NAME")) or "microsoft" in _read("/proc/version").lower())


def arch() -> str:
    m = platform.machine().lower()
    return "x86_64" if m in ("x86_64", "amd64", "x64") else "arm64" if m in ("arm64", "aarch64") else m


def distro() -> str:
    for line in _read("/etc/os-release").splitlines():
        if line.startswith("PRETTY_NAME="):
            return line.split("=", 1)[1].strip().strip('"')
    return platform.platform()


def python_env() -> dict:
    prefix = Path(sys.prefix)
    conda = bool(os.environ.get("CONDA_PREFIX")) or (prefix / "conda-meta").exists()
    venv = sys.prefix != getattr(sys, "base_prefix", sys.prefix)
    return {"version": platform.python_version(), "executable": sys.executable, "kind": "conda" if conda else "venv" if venv else "system",
            "env": os.environ.get("CONDA_DEFAULT_ENV") or (prefix.name if (conda or venv) else ""), "prefix": str(prefix),
            "externally_managed": (Path(sys.base_prefix) / "lib" / f"python{sys.version_info.major}.{sys.version_info.minor}" / "EXTERNALLY-MANAGED").exists()}


def pipeline_host() -> str:
    """Where Nextflow runs: 'wsl' (GenoSuv on Windows calls into WSL2) or 'native' (Linux, macOS, or GenoSuv inside WSL)."""
    return "wsl" if os_kind() == "windows" else "native"


def _bash(cmd: str, timeout=20) -> tuple[int, str]:
    """Run a shell snippet where the pipeline runs (inside WSL when GenoSuv is on Windows)."""
    if pipeline_host() == "wsl":
        return _run(["wsl", "-e", "bash", "-c", cmd], timeout)
    return _run(["bash", "-c", cmd], timeout)


def wsl_installed() -> bool:
    if os_kind() != "windows":
        return False
    rc, out = _run(["wsl", "-l", "-q"], 20)
    return rc == 0 and bool(out.replace("\x00", "").strip())


def tools() -> dict:
    """Presence of the helper tools where the pipeline runs. Values: path/version text or '' when missing."""
    pre = 'export PATH="$HOME/tools:$HOME/tools/jdk/bin:$HOME/.genosuv/bin:$PATH"; '
    out = {}
    probe = {"docker": "command -v docker >/dev/null && docker --version", "podman": "command -v podman >/dev/null && podman --version",
             "java": "command -v java >/dev/null && java -version 2>&1 | head -1", "nextflow": "command -v nextflow >/dev/null && nextflow -version 2>&1 | grep -i version | head -1",
             "micromamba": "command -v micromamba >/dev/null && micromamba --version", "conda": "command -v conda >/dev/null && conda --version",
             "curl": "command -v curl", "bash": "command -v bash"}
    if pipeline_host() == "wsl" and not wsl_installed():
        return {k: "" for k in probe}
    script = pre + "; ".join(f'echo "{k}=$({c} 2>/dev/null | head -1)"' for k, c in probe.items())
    rc, text = _bash(script, 40)
    for line in text.splitlines():
        if "=" in line:
            k, _, v = line.partition("=")
            if k.strip() in probe:
                out[k.strip()] = v.strip()
    for k in probe:
        out.setdefault(k, "")
    return out


def docker_running() -> bool:
    rc, out = _bash("docker version --format '{{.Server.Version}}' 2>&1 | head -1", 30)
    return rc == 0 and bool(out) and out[0].isdigit()


def image_present(image: str = "genosuv:0.1.0") -> bool:
    rc, out = _bash(f"docker image inspect {image} --format '{{{{.Id}}}}' 2>&1 | head -1", 30)
    return rc == 0 and out.startswith("sha256")


def tools_env_ready() -> bool:
    """The conda environment with all the bioinformatics tools (created by tools/setup_conda_env.sh) exists where the pipeline runs."""
    rc, out = _bash(f'test -x "$HOME/.genosuv/envs/{TOOLS_ENV_NAME}/bin/minimap2" && test -x "$HOME/.genosuv/envs/{TOOLS_ENV_NAME}/bin/genosuv" && echo yes', 20)
    return out.strip().endswith("yes")


# optional tool groups: image tag, conda environment name and a program that proves the environment is usable
EXTRAS = {
    "phylodyn": dict(label="BEAST + R (BEAST skygrid, transmission trees)", probe="beast", steps="BEAST skygrid, Transmission trees"),
    "denovo": dict(label="SPAdes + MEGAHIT (de novo assembly)", probe="spades.py", steps="De novo assembly"),
    "epitope": dict(label="MHCflurry (epitope prediction)", probe="mhcflurry-predict", steps="Epitope prediction"),
    "quarto": dict(label="Quarto (editable report)", probe="quarto", steps="Quarto report"),
}


def extras_image(group: str) -> str:
    return f"genosuv-{group}:0.1.0"


def extras_ready(group: str, mode: str) -> bool:
    """The tools of one optional group exist where the pipeline runs (image in Docker mode, conda environment otherwise)."""
    if mode == "docker":
        return image_present(extras_image(group))
    rc, out = _bash(f'test -x "$HOME/.genosuv/envs/genosuv-{group}/bin/{EXTRAS[group]["probe"]}" && echo yes', 20)
    return out.strip().endswith("yes")


def package_managers() -> list[str]:
    return [m for m in ("apt", "dnf", "yum", "pacman", "zypper", "brew", "winget", "choco") if shutil.which(m)]


def resources(path: str | Path | None = None) -> dict:
    from . import demux
    free = None
    try:
        p = Path(path or ".")
        while not p.exists() and p.parent != p:
            p = p.parent
        free = shutil.disk_usage(p).free
    except OSError:
        pass
    ram = demux.total_ram()
    return {"cpus": os.cpu_count() or 1, "ram_gb": round(ram / 2**30, 1) if ram else None, "free_disk_gb": round(free / 2**30) if free is not None else None}


def detect(fast: bool = False, workdir: str | Path | None = None) -> dict:
    """The machine. fast=True skips the slow probes (Docker, WSL calls)."""
    o = os_kind()
    info = {"os": o, "os_label": {"windows": "Windows", "macos": "macOS", "linux": "Linux"}[o], "arch": arch(), "in_wsl": in_wsl(),
            "distro": distro() if o == "linux" else platform.platform(), "python": python_env(), "pipeline_host": pipeline_host(),
            "package_managers": package_managers(), "resources": resources(workdir), "home": str(workspace.home_dir())}
    if in_wsl():
        info["os_label"] = "Linux (WSL2 inside Windows)"
    if not fast:
        info["wsl_installed"] = wsl_installed() if o == "windows" else None
        info["tools"] = tools()
        info["docker_running"] = docker_running() if (info["tools"].get("docker") or "") else False
        info["tools_env_ready"] = tools_env_ready()
    return info


# ---------------------------------------------------------------- how should the tools run?
def recommend(info: dict) -> dict:
    """{'mode': 'docker'|'conda', 'summary', 'reasons': [...], 'steps': [...], 'warnings': [...], 'alternatives': [...]}"""
    o, a = info["os"], info["arch"]
    tl = info.get("tools") or {}
    reasons, steps, warns, alts = [], [], [], []
    mode = "docker"
    if o == "windows":
        summary = "Windows: GenoSuv runs here; the Nextflow pipeline runs inside WSL2 with Docker."
        reasons.append("Nextflow and the bioconda tools need Linux, so the pipeline runs inside WSL2 (Ubuntu). GenoSuv starts it for you.")
        if not info.get("wsl_installed"):
            steps.append("Install WSL2 (needs administrator approval and a restart).")
        if not tl.get("docker"):
            steps.append("Install Docker Desktop with the WSL2 backend (administrator approval and a restart), or choose the conda mode below (no Docker).")
        steps.append("Install Java + Nextflow inside WSL (no administrator needed), then build the container image (or the conda environment).")
        alts.append("Conda instead of Docker: tools are installed into a conda environment inside WSL (about 3 GB), no Docker Desktop needed.")
        alts.append("Run GenoSuv itself inside WSL (Ubuntu): then everything is native Linux. Install with install.sh inside Ubuntu.")
        warns.append("Keep run data on a normal Windows drive letter (C:, D:, an external drive) or inside WSL; network shares (\\\\server\\share) cannot be used by the pipeline.")
        if a == "arm64":
            warns.append("Windows on ARM: the container image and bioconda tools are x86_64; they run only under emulation. Not supported/tested.")
    elif info["in_wsl"]:
        summary = "Linux inside WSL2: everything runs natively here."
        reasons.append("GenoSuv, Nextflow and the tools all run in this Ubuntu; no Windows-side WSL call is needed.")
        if not tl.get("docker"):
            mode = "conda"
            reasons.append("Docker is not available in this WSL distribution: the conda mode needs no Docker and no sudo.")
            steps.append("Create the conda environment with the analysis tools (about 3 GB, ten minutes).")
        else:
            steps.append("Docker found (Docker Desktop WSL integration or Docker Engine): build the container image.")
            alts.append("Conda instead of Docker: no container needed.")
        steps.append("Install Java + Nextflow in your home folder (no sudo).")
        warns.append("Speed: keep the working folder on WSL's own disk (under /home) rather than /mnt/c, which is much slower for many small files.")
        warns.append("Open the page from Windows at the address shown when GenoSuv starts (localhost is forwarded to WSL2).")
    elif o == "linux":
        summary = "Linux: everything runs natively."
        if tl.get("docker"):
            reasons.append("Docker is installed: the container image has every tool pinned.")
            steps.append("Build the container image; install Java + Nextflow in your home folder (no sudo).")
            alts.append("Conda instead of Docker: no container needed.")
        else:
            mode = "conda"
            reasons.append("No Docker found: the conda mode installs the tools into your home folder without sudo (installing Docker Engine needs sudo).")
            steps.append("Create the conda environment with the analysis tools (about 3 GB, ten minutes); install Java + Nextflow in your home folder.")
            alts.append("Docker: https://docs.docker.com/engine/install/ (needs sudo and adding your user to the docker group).")
        if a == "arm64":
            warns.append("ARM64 Linux: the container image is x86_64; use the conda mode. Some bioconda packages may be missing for linux-aarch64.")
    else:
        summary = "macOS: runs natively; tools via Docker Desktop or conda."
        if a == "arm64":
            mode = "conda"
            reasons.append("Apple Silicon: the container image is linux/amd64 and runs emulated (slow); the conda mode uses native osx-arm64 builds where bioconda has them.")
            warns.append("Apple Silicon is the least tested path (not tested here). Some bioconda tools (for example HyPhy or Nextclade) may have no osx-arm64 build; those steps then skip or need Rosetta.")
            alts.append("Docker Desktop with Rosetta emulation: works but slow.")
        else:
            reasons.append("Intel Mac: Docker Desktop or conda both work.")
            alts.append("Conda instead of Docker: no Docker Desktop needed.")
        steps.append("Install Java + Nextflow in your home folder (no sudo), then the conda environment (or Docker Desktop and the image).")
        warns.append("macOS has not been tested by the authors; the scripts are POSIX shell and avoid GNU-only options, but report problems.")
    py = info["python"]
    if py["externally_managed"] and py["kind"] == "system":
        warns.append("This Python is 'externally managed' (Debian/Ubuntu): pip will refuse to install packages system-wide. Use install.sh (it creates a virtual environment or a conda environment).")
    if tuple(map(int, py["version"].split(".")[:2])) < (3, 10):
        warns.append(f"Python {py['version']} is too old: GenoSuv needs 3.10 or newer.")
    res = info.get("resources") or {}
    if res.get("ram_gb") and res["ram_gb"] < 12:
        warns.append(f"{res['ram_gb']} GB RAM: enough for quick tests; a full run of a large sequencing run is more comfortable with 16 GB or more (fewer demultiplexing workers are used automatically).")
    return {"mode": mode, "summary": summary, "reasons": reasons, "steps": steps, "warnings": warns, "alternatives": alts}


def effective_mode(info: dict | None = None) -> str:
    """The run mode in force: the user's saved choice, else the recommendation."""
    saved = workspace.load_config().get("exec_mode")
    if saved in ("docker", "conda", "apptainer", "singularity"):
        return saved
    return recommend(info or detect(fast=True))["mode"]


def report(info: dict) -> str:
    rec = recommend(info)
    py = info["python"]
    L = [f"System        : {info['os_label']} ({info['arch']}), {info['distro']}",
         f"Python        : {py['version']} ({py['kind']}{': ' + py['env'] if py['env'] else ''}) at {py['executable']}",
         f"Resources     : {info['resources']['cpus']} CPUs, {info['resources']['ram_gb']} GB RAM, {info['resources']['free_disk_gb']} GB free here",
         f"Pipeline runs : {'inside WSL2 (called from Windows)' if info['pipeline_host'] == 'wsl' else 'natively on this system'}"]
    tl = info.get("tools") or {}
    if tl:
        L.append("Tools         : " + ", ".join(f"{k} {'ok' if v else '-'}" for k, v in tl.items()))
        L.append(f"Docker        : {'running' if info.get('docker_running') else ('installed, not running' if tl.get('docker') else 'not installed')}")
        L.append(f"Conda env     : {'ready (' + TOOLS_ENV_NAME + ')' if info.get('tools_env_ready') else 'not created'}")
    L += ["", f"Recommended   : {rec['mode'].upper()} mode. {rec['summary']}"] + [f"  - {r}" for r in rec["reasons"]]
    if rec["steps"]:
        L += ["Next steps    :"] + [f"  {i}. {s}" for i, s in enumerate(rec["steps"], 1)]
    if rec["alternatives"]:
        L += ["Alternatives  :"] + [f"  - {s}" for s in rec["alternatives"]]
    if rec["warnings"]:
        L += ["Heads-up      :"] + [f"  ! {s}" for s in rec["warnings"]]
    return "\n".join(L)
