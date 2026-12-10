"""Is this computer ready to install and run GenoSuv, and if not, exactly what is wrong and how to fix it?

One engine for the installer scripts, the `genosuv preflight` command and the setup page:

    facts = gather(workdir=...)          # every probe that touches the machine; returns plain data
    checks = evaluate(facts, mode=...)   # pure judgement; no I/O, so it is tested with recorded facts

Every check is a row: id, group, label, level ('pass' | 'warn' | 'fail' | 'info'), detail, fix (a sentence),
cmd (a runnable command or ''), item (the installer item that fixes it, or ''). A check that the chosen way
of running does not need (Docker, in conda mode) is 'info', never a failure. Unknown is reported as unknown,
with the evidence, and is never guessed to be fine.

Exit codes of `genosuv preflight`: 0 nothing blocking, 3 a required check failed, 2 a wrong option.
Nothing here installs or changes anything; the installer (`genosuv setup`) acts on the result.
"""
from __future__ import annotations

import json
import os
import re
import shutil
import sys
import time
from pathlib import Path

from . import envinfo, proc, workspace

IS_WIN = os.name == "nt"
from .paths import have_workflow, is_checkout, repo_root  # noqa: E402

REPO = repo_root()
JAVA_MIN = 17
NEXTFLOW_MIN = (23, 10)              # a floor, not a tested exact version: DSL2 and `-preview` are what the workflow relies on
MIN_TOOLS_GB = 8                     # the conda tool environment (~3 GB) plus the solver's package cache
MIN_VHD_GB, WARN_VHD_GB = 10, 30
MIN_WORK_GB, WARN_WORK_GB = 10, 60   # a full run's reads are ~44 GB and the pipeline writes several times that
MIN_WSL_MEM_GB = 6                   # below this the assemblers thrash (measured on this project)
SKEW_SECONDS = 300
CLOUD = ("onedrive", "dropbox", "google drive", "googledrive", "icloud", "box sync", "sync")

# service id -> (host, url, needed at install time?, what needs it)
SERVICES = {
    "conda":      ("conda.anaconda.org", "https://conda.anaconda.org/conda-forge/noarch/repodata.json.zst", True, "the analysis tools (conda-forge)"),
    "bioconda":   ("conda.anaconda.org", "https://conda.anaconda.org/bioconda/noarch/repodata.json.zst", True, "the analysis tools (bioconda)"),
    "micromamba": ("micro.mamba.pm", "https://micro.mamba.pm/api/micromamba/linux-64/latest", True, "the conda front end"),
    "adoptium":   ("api.adoptium.net", "https://api.adoptium.net/v3/info/available_releases", True, "Java 17"),
    "nextflow":   ("get.nextflow.io", "https://get.nextflow.io", True, "Nextflow"),
    "github":     ("github.com", "https://github.com", False, "release downloads and updates"),
    "pypi":       ("pypi.org", "https://pypi.org/simple/pip/", True, "Python packages"),
    "ncbi":       ("eutils.ncbi.nlm.nih.gov", "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/einfo.fcgi", False, "reference downloads (optional)"),
}


# ---------------------------------------------------------------- small helpers
def _row(id, group, label, level, detail="", fix="", cmd="", item="", optional=False):
    return {"id": id, "group": group, "label": label, "level": level, "detail": detail, "fix": fix, "cmd": cmd, "item": item, "optional": optional}


def _num(v, default=None):
    try:
        return float(str(v).strip())
    except (TypeError, ValueError):
        return default


def parse_java(text: str):
    m = re.search(r'version "?(\d+)(?:\.(\d+))?', text or "")
    if not m:
        return None
    major = int(m.group(1))
    return int(m.group(2) or 0) if major == 1 else major          # "1.8.0" means Java 8


def parse_nextflow(text: str):
    m = re.search(r"version\s+(\d+)\.(\d+)(?:\.(\d+))?", text or "", re.I)
    return (int(m.group(1)), int(m.group(2)), int(m.group(3) or 0)) if m else None


def classify_docker(cli: str, info: str, windows_host: bool = False, desktop_installed: bool = False) -> tuple:
    """(state, plain-language explanation) from `docker info` output. The states are the ones a person can act on."""
    t = (info or "").lower()
    if not cli:
        if windows_host and desktop_installed:
            return "wsl_integration_off", ("Docker Desktop is installed on Windows but this Linux (WSL) cannot see it. "
                                            "Docker Desktop > Settings > Resources > WSL integration > switch on this distribution.")
        return "not_installed", "Docker is not installed here."
    if "could not be found in this wsl" in t:
        return "wsl_integration_off", "Docker Desktop's WSL integration is off for this distribution."
    if "permission denied" in t:
        return "permission_denied", "Docker is installed but this user may not use it (add the user to the 'docker' group, then open a new session)."
    if "cannot connect to the docker daemon" in t or "is the docker daemon running" in t or "error during connect" in t:
        return "daemon_stopped", "Docker is installed but its engine is not running. Start Docker Desktop (or the docker service)."
    if re.match(r"^\s*\d+\.\d+", info or ""):
        return "ready", "Docker answers."
    return "unknown", (info or "no answer").strip()[:200]


def mask_proxy(url: str) -> str:
    return re.sub(r"://[^/@\s]*@", "://<hidden>@", url or "")


# ---------------------------------------------------------------- gathering (the only part that touches the machine)
WSL_PROBE = r'''
export PATH="$HOME/tools:$HOME/tools/jdk/bin:$HOME/.genosuv/bin:$PATH"
H="${GENOSUV_HOME:-$HOME/.genosuv}"
kv() { printf '%s=%s\n' "$1" "$2"; }
kv distro "$(. /etc/os-release 2>/dev/null; echo "$PRETTY_NAME")"
kv kernel "$(uname -r)"
kv mem_total_mb "$(awk '/MemTotal/{print int($2/1024)}' /proc/meminfo)"
kv mem_avail_mb "$(awk '/MemAvailable/{print int($2/1024)}' /proc/meminfo)"
kv swap_mb "$(awk '/SwapTotal/{print int($2/1024)}' /proc/meminfo)"
kv cpus "$(nproc 2>/dev/null)"
mkdir -p "$H" 2>/dev/null
kv home_free_gb "$(df -Pk "$HOME" 2>/dev/null | awk 'NR==2{print int($4/1048576)}')"
kv tmp_free_gb "$(df -Pk /tmp 2>/dev/null | awk 'NR==2{print int($4/1048576)}')"
kv home_fs "$(df -PT "$HOME" 2>/dev/null | awk 'NR==2{print $2}')"
kv home_writable "$(touch "$H/.preflight_w" 2>/dev/null && rm -f "$H/.preflight_w" && echo 1 || echo 0)"
T() { if command -v timeout >/dev/null 2>&1; then timeout "$@"; else shift; "$@"; fi; }
kv java "$(T 15 java -version 2>&1 | head -1)"
kv nextflow "$(T 40 nextflow -version 2>&1 | grep -i version | head -1)"
for c in curl tar bzip2 git bash unzip; do kv has_$c "$(command -v $c >/dev/null 2>&1 && echo 1 || echo 0)"; done
kv python "$(python3 --version 2>&1 | head -1)"
kv micromamba "$(micromamba --version 2>/dev/null | head -1)"
kv docker_cli "$(command -v docker 2>/dev/null)"
kv docker_info "$(T 10 docker info --format '{{.ServerVersion}}' 2>&1 | head -2 | tr '\n' ' ')"
kv podman "$(command -v podman 2>/dev/null)"
kv tools_env "$([ -x "$H/envs/genosuv-tools/bin/minimap2" ] && [ -x "$H/envs/genosuv-tools/bin/genosuv" ] && echo 1 || echo 0)"
for g in phylodyn denovo epitope quarto; do
  case $g in phylodyn) p=beast;; denovo) p=spades.py;; epitope) p=mhcflurry-predict;; quarto) p=quarto;; esac
  kv extra_$g "$([ -x "$H/envs/genosuv-$g/bin/$p" ] && echo 1 || echo 0)"
done
kv envs "$(ls "$H/envs" 2>/dev/null | tr '\n' ',')"
kv epoch "$(date +%s)"
kv proxy_vars "$(env | grep -i '^\(https\?\|all\|no\)_proxy=' | sed 's/=.*//' | tr '\n' ',')"
kv https_proxy "$(env | grep -i '^https\?_proxy=' | head -1 | sed 's/^[^=]*=//')"
kv procs "$(pgrep -f 'nextflow|java|fastp|minimap2|iqtree|spades|kraken|mafft|bcftools|samtools' 2>/dev/null | wc -l)"
kv locale "$(locale charmap 2>/dev/null)"
'''

NET_PROBE = r'''
t=$(mktemp -d)
probe() { id=$1; host=$2; url=$3
  dns=0; getent hosts "$host" >/dev/null 2>&1 && dns=1
  out=$(curl -sS -o /dev/null -I -L -w '%{http_code}' --max-time 8 "$url" 2>&1); rc=$?
  printf '%s|%s|%s|%s\n' "$id" "$dns" "$rc" "$(echo "$out" | tail -c 120 | tr '\n|' '  ')" > "$t/$id"; }
'''


def _script_run(script: str, timeout: int):
    """Run a bash script where the pipeline runs. Written to a file: quoting a long script through wsl.exe is unreliable."""
    d = workspace.home_dir() / "setup"
    d.mkdir(exist_ok=True)
    p = d / f"preflight_{os.getpid()}.sh"
    p.write_bytes(script.replace("\r\n", "\n").encode("utf-8"))
    try:
        if envinfo.pipeline_host() == "wsl":
            from . import wizard
            return proc.run(["wsl", "-e", "bash", wizard.win_to_wsl(p)], timeout=timeout)
        return proc.run(["bash", str(p)], timeout=timeout)
    finally:
        try:
            p.unlink()
        except OSError:
            pass


def _kv(text: str) -> dict:
    out = {}
    for line in (text or "").splitlines():
        if "=" in line:
            k, _, v = line.partition("=")
            out[k.strip()] = v.strip()
    return out


def _windows_probe() -> dict:
    ps = r'''
$o=@{}
$os=Get-CimInstance Win32_OperatingSystem
$o.build=[int]$os.BuildNumber
$o.ram_total_gb=[math]::Round($os.TotalVisibleMemorySize/1MB,1); $o.ram_free_gb=[math]::Round($os.FreePhysicalMemory/1MB,1)
$cs=Get-CimInstance Win32_ComputerSystem; $o.hypervisor=[bool]$cs.HypervisorPresent
$o.virt_firmware=[bool]((Get-CimInstance Win32_Processor|Select-Object -First 1).VirtualizationFirmwareEnabled)
$o.long_paths=[int](Get-ItemPropertyValue 'HKLM:\SYSTEM\CurrentControlSet\Control\FileSystem' LongPathsEnabled -ErrorAction SilentlyContinue)
$o.winget=[bool](Get-Command winget -ErrorAction SilentlyContinue)
$o.docker_desktop=[bool](Test-Path "$env:ProgramFiles\Docker\Docker\Docker Desktop.exe")
$o.docker_desktop_running=[bool](Get-Process 'Docker Desktop' -ErrorAction SilentlyContinue)
$o.pending_reboot=[bool]((Test-Path 'HKLM:\SOFTWARE\Microsoft\Windows\CurrentVersion\Component Based Servicing\RebootPending') -or (Test-Path 'HKLM:\SOFTWARE\Microsoft\Windows\CurrentVersion\WindowsUpdate\Auto Update\RebootRequired'))
$d=@{}; Get-PSDrive -PSProvider FileSystem | ForEach-Object { if ($_.Free -ne $null) { $d[$_.Name]=[math]::Round($_.Free/1GB,1) } }; $o.drives=$d
$v=@{}; Get-ChildItem 'HKCU:\Software\Microsoft\Windows\CurrentVersion\Lxss' -ErrorAction SilentlyContinue | ForEach-Object { $p=Get-ItemProperty $_.PSPath; if ($p.DistributionName -and $p.BasePath) { $v[$p.DistributionName]=($p.BasePath -replace '^\\\\\?\\','').Substring(0,1) } }; $o.vhd_drive=$v
$o | ConvertTo-Json -Compress -Depth 4
'''
    rc, out = proc.run(["powershell", "-NoProfile", "-NonInteractive", "-Command", ps], timeout=60)
    try:
        return json.loads(out[out.index("{"):])
    except (ValueError, json.JSONDecodeError):
        return {"error": (out or "no answer")[:200]}


def _wsl_state() -> dict:
    """WSL as Windows sees it: installed, which distributions, their versions, and whether the default one answers."""
    rc, out = proc.run(["wsl", "-l", "-v"], timeout=30)
    text = (out or "").replace("\x00", "")
    rows = []
    for line in text.splitlines()[1:]:
        m = re.match(r"^\s*(\*?)\s*(\S+)\s+(\S+)\s+(\d)\s*$", line)
        if m:
            rows.append({"default": bool(m.group(1)), "name": m.group(2), "state": m.group(3), "version": int(m.group(4))})
    ok = rc == 0 and bool(rows)
    return {"installed": ok, "distros": rows}


def _network(timeout: int = 90) -> dict:
    lines = [NET_PROBE]
    for sid, (host, url, _, _) in SERVICES.items():
        lines.append(f'probe {sid} {host} "{url}" &')
    lines.append('wait\ncat "$t"/* 2>/dev/null; rm -rf "$t"')
    rc, out = _script_run("\n".join(lines), timeout)
    res = {}
    for line in (out or "").splitlines():
        p = line.split("|", 3)
        if len(p) == 4 and p[0] in SERVICES:
            res[p[0]] = {"dns": p[1] == "1", "curl_rc": int(p[2] or 0), "detail": p[3].strip(), "http": p[3].strip()[:3]}
    return res


def _repo_crlf() -> list:
    bad = []
    for pat in ("install.sh", "run.sh", "tools/*.sh", "containers/env/*.sh"):
        for f in REPO.glob(pat):
            try:
                if b"\r\n" in f.read_bytes():
                    bad.append(str(f.relative_to(REPO)).replace("\\", "/"))
            except OSError:
                pass
    return bad


def gather(workdir=None, network: bool = True) -> dict:
    """Every probe, once. Failures become missing values; nothing here raises."""
    f = {"time": time.time(), "os": envinfo.os_kind(), "arch": envinfo.arch(), "in_wsl": envinfo.in_wsl(), "host": envinfo.pipeline_host(),
         "workdir": str(workdir) if workdir else "", "repo": str(REPO), "python": sys.version.split()[0], "crlf": _repo_crlf(),
         "workflow_found": have_workflow(), "install_kind": "source checkout" if is_checkout() else "installed copy"}
    if workdir:
        p = Path(workdir)
        probe = p
        while not probe.exists() and probe.parent != probe:
            probe = probe.parent
        try:
            f["workdir_free_gb"] = round(shutil.disk_usage(probe).free / 2**30, 1)
            t = probe / f".preflight_{os.getpid()}"
            t.write_text("x")
            t.unlink()
            f["workdir_writable"] = True
        except OSError:
            f.setdefault("workdir_free_gb", None)
            f["workdir_writable"] = False
    if IS_WIN:
        f["windows"] = _windows_probe()
        f["wsl"] = _wsl_state()
        from . import wslconfig
        f["wslconfig"] = wslconfig.read().get("values", {})
        f["wslconfig_exists"] = wslconfig.read().get("exists", False)
    if (not IS_WIN) or f.get("wsl", {}).get("installed"):
        rc, out = _script_run(WSL_PROBE, 150)
        f["linux"] = _kv(out)
        if not f["linux"].get("kernel"):                    # one retry: the first call after WSL idles can fail while the VM wakes
            rc, out = _script_run(WSL_PROBE, 150)
            f["linux"] = _kv(out)
        f["linux_ok"] = bool(f["linux"].get("kernel"))
        if network:
            f["network"] = _network()
    f["mode_saved"] = workspace.load_config().get("exec_mode")
    return f


# ---------------------------------------------------------------- judging (pure)
def evaluate(f: dict, mode: str | None = None) -> list:
    lx0 = f.get("linux") or {}
    if not mode:
        mode = f.get("mode_saved")
    if not mode:        # nothing saved: Docker if it answers, else conda (no administrator needed)
        mode = "docker" if classify_docker(lx0.get("docker_cli", ""), lx0.get("docker_info", ""))[0] == "ready" else "conda"
    out = []
    add = out.append
    win = f.get("os") == "windows"
    w = f.get("windows") or {}
    lx = f.get("linux") or {}
    wsl = f.get("wsl") or {}

    # ---- this computer
    add(_row("os", "This computer", "Operating system", "pass" if f.get("arch") == "x86_64" else "warn",
             f"{f.get('os')} {f.get('arch')}", "" if f.get("arch") == "x86_64" else "The container image and several bioconda tools are x86_64 only; use the conda mode and expect gaps."))
    if sys.version_info < (3, 10) or tuple(int(x) for x in (f.get("python") or "0.0").split(".")[:2]) < (3, 10):
        add(_row("python", "This computer", "Python 3.10 or newer", "fail", f"Python {f.get('python')}", "Install Python 3.10+ (winget install Python.Python.3.12), then run the installer again."))
    else:
        add(_row("python", "This computer", "Python 3.10 or newer", "pass", f"Python {f.get('python')}"))
    if f.get("workflow_found") is False:
        add(_row("workflow_files", "This computer", "GenoSuv workflow files", "fail", f"No workflows/main.nf under {f.get('repo')} ({f.get('install_kind')})",
                 "Reinstall GenoSuv from a build that includes its data files (pip install the wheel again), or run it from a source checkout; GENOSUV_ROOT can point at a folder that holds workflows/.", "", ""))
    else:
        add(_row("workflow_files", "This computer", "GenoSuv workflow files", "pass", f"{f.get('install_kind', '')}"))
    if f.get("crlf"):
        add(_row("crlf", "This computer", "Shell scripts have Unix line endings", "fail", "Windows line endings in: " + ", ".join(f["crlf"][:6]),
                 "bash cannot run a script saved with Windows line endings. Run: git config core.autocrlf false, then git checkout -- tools install.sh (or: sed -i 's/\\r$//' on each).", "", ""))
    else:
        add(_row("crlf", "This computer", "Shell scripts have Unix line endings", "pass"))

    if win:
        if w.get("error"):
            add(_row("windows_probe", "Windows", "Reading Windows facts", "warn", w["error"], "PowerShell did not answer; the Windows checks below are skipped, not passed."))
        else:
            build = int(w.get("build") or 0)
            add(_row("windows_build", "Windows", "Windows version supports WSL2", "pass" if build >= 19041 else "fail", f"build {build}",
                     "" if build >= 19041 else "WSL2 needs Windows 10 version 2004 (build 19041) or newer, or Windows 11. Update Windows."))
            virt = bool(w.get("hypervisor") or w.get("virt_firmware"))
            add(_row("virtualization", "Windows", "Hardware virtualization is on", "pass" if virt else "fail",
                     "a hypervisor is active" if w.get("hypervisor") else ("enabled in firmware" if virt else "off"),
                     "" if virt else "Turn on virtualization (Intel VT-x / AMD SVM) in the BIOS/UEFI, then enable the 'Virtual Machine Platform' Windows feature."))
            if w.get("pending_reboot"):
                add(_row("reboot", "Windows", "No restart is pending", "warn", "Windows has a pending restart", "Restart Windows before installing WSL or Docker; installs started with a restart pending often fail half-way."))
            else:
                add(_row("reboot", "Windows", "No restart is pending", "pass"))
            add(_row("long_paths", "Windows", "Long file paths", "pass" if w.get("long_paths") == 1 else "info",
                     "enabled" if w.get("long_paths") == 1 else "not enabled", "" if w.get("long_paths") == 1 else "Only matters for very deep folders; enable LongPathsEnabled if a path-too-long error appears.", optional=True))
            add(_row("winget", "Windows", "winget (installs Git, Docker Desktop)", "pass" if w.get("winget") else "warn", "found" if w.get("winget") else "not found",
                     "" if w.get("winget") else "Install 'App Installer' from the Microsoft Store, or install Git / Docker Desktop by hand.", optional=True))
            ram_t, ram_f = _num(w.get("ram_total_gb")), _num(w.get("ram_free_gb"))
            if ram_t is not None:
                lvl = "fail" if ram_t < 8 else ("warn" if ram_t < 12 else "pass")
                add(_row("host_ram", "Memory", "Windows memory", lvl, f"{ram_t:g} GB installed, {ram_f:g} GB free now",
                         "" if lvl == "pass" else "A full run is more comfortable with 16 GB; with less, lower the worker count and keep WSL at 6 GB or more only if Windows keeps 3 GB."))
                if ram_f is not None and ram_f < 2:
                    add(_row("host_free_ram", "Memory", "Memory free on Windows right now", "warn", f"{ram_f:g} GB free of {ram_t:g}",
                             "Close programs (or give WSL back its idle memory with autoMemoryReclaim=gradual) before a long install; a conda solve needs about 2 GB."))
                else:
                    add(_row("host_free_ram", "Memory", "Memory free on Windows right now", "pass", f"{ram_f:g} GB free"))
            drives = w.get("drives") or {}
            c_free = _num(drives.get("C"))
            if c_free is not None:
                add(_row("c_free", "Disk", "Free space on C:", "fail" if c_free < 5 else ("warn" if c_free < 15 else "pass"), f"{c_free:g} GB free",
                         "" if c_free >= 15 else "Windows, WSL's disk image and Docker's usually live on C:. Free space there, or move WSL's disk (wsl --export / --import) to a larger drive."))
            vhd = (w.get("vhd_drive") or {})
            default = next((d["name"] for d in wsl.get("distros", []) if d.get("default")), "")
            vd = vhd.get(default)
            if vd and _num(drives.get(vd)) is not None:
                vf = _num(drives.get(vd))
                add(_row("vhd_host", "Disk", f"Drive holding WSL's disk image ({default})", "fail" if vf < MIN_VHD_GB else ("warn" if vf < WARN_VHD_GB else "pass"),
                         f"{vd}: has {vf:g} GB free (the disk image can grow up to this)", "" if vf >= WARN_VHD_GB else f"Free space on {vd}: so the Linux disk can grow."))

        # WSL itself
        if not wsl.get("installed"):
            add(_row("wsl", "WSL", "WSL2 with a Linux distribution", "fail", "not installed or not answering",
                     "Run the installer's 'WSL2' step (needs administrator approval and a restart): wsl --install", "wsl --install", "wsl"))
        else:
            names = ", ".join(f"{d['name']} (WSL{d['version']}, {d['state']})" for d in wsl["distros"])
            real = [d for d in wsl["distros"] if not d["name"].lower().startswith("docker-desktop")]
            if not real:
                add(_row("wsl", "WSL", "WSL2 with a Linux distribution", "fail", "only Docker's internal distribution exists: " + names, "Install Ubuntu: wsl --install -d Ubuntu", "wsl --install -d Ubuntu"))
            else:
                v1 = [d for d in real if d["version"] == 1]
                dflt = next((d for d in wsl["distros"] if d["default"]), None)
                if dflt and dflt["name"].lower().startswith("docker-desktop"):
                    add(_row("wsl_default", "WSL", "Default distribution is a normal Linux", "warn", "the default is Docker's internal distribution",
                             f"Make Ubuntu the default: wsl --set-default {real[0]['name']}", f"wsl --set-default {real[0]['name']}"))
                add(_row("wsl", "WSL", "WSL2 with a Linux distribution", "fail" if v1 and len(v1) == len(real) else "pass", names,
                         "A WSL1 distribution cannot run the pipeline: wsl --set-version <name> 2" if v1 else ""))
            cfg = f.get("wslconfig") or {}
            from . import wslconfig as _wc
            mem = _wc._parse_size_gb(cfg.get("memory", "")) if cfg.get("memory") else None
            if mem is None:
                add(_row("wslconfig_mem", "WSL", "WSL memory limit (.wslconfig)", "info", "not set: WSL may take up to half of Windows' memory",
                         "Set memory=8GB (assemblers slow down below ~6 GB) in the setup page's WSL card.", optional=True))
            else:
                rt = _num(w.get("ram_total_gb")) or 0
                lvl = "warn" if (mem < MIN_WSL_MEM_GB or (rt and mem > rt - 3)) else "pass"
                add(_row("wslconfig_mem", "WSL", "WSL memory limit (.wslconfig)", lvl, f"{mem:g} GB of {rt:g} GB",
                         "" if lvl == "pass" else ("Below 6 GB the assemblers thrash." if mem < MIN_WSL_MEM_GB else "Leaves Windows under 3 GB; it will stall.") +
                         " Change it in the setup page's WSL card, then restart WSL when nothing is running."))
            if cfg and cfg.get("autoMemoryReclaim", "").lower() not in ("gradual", "dropcache"):
                add(_row("wslconfig_reclaim", "WSL", "WSL gives idle memory back", "info", "autoMemoryReclaim is not set",
                         "autoMemoryReclaim=gradual stops WSL holding memory after a job (otherwise Windows-side tools can run out).", optional=True))

    # ---- the Linux side (WSL, native Linux, macOS shell)
    if "linux" in f and not f.get("linux_ok"):
        add(_row("linux_probe", "Linux side", "Reading the Linux side", "fail", "the Linux shell did not answer (or timed out)",
                 "Open Ubuntu once from the Start menu to finish its first-time setup, then check again. If it hangs, 'wsl --shutdown' only when nothing is running."))
    elif lx:
        total = _num(lx.get("mem_total_mb"), 0) / 1024
        avail = _num(lx.get("mem_avail_mb"), 0) / 1024
        add(_row("linux_mem", "Memory", "Memory available to Linux", "fail" if total < 4 else ("warn" if avail < 2 else "pass"),
                 f"{avail:.1f} GB free of {total:.1f} GB (swap {(_num(lx.get('swap_mb'), 0) / 1024):.1f} GB)",
                 "" if (total >= 4 and avail >= 2) else "Something in Linux is holding memory. Look at what is running (below); installs and assemblies need about 4 GB free."))
        hf = _num(lx.get("home_free_gb"))
        if hf is not None:
            add(_row("home_free", "Disk", "Free space where the tools install (Linux home)", "fail" if hf < MIN_TOOLS_GB else ("warn" if hf < 30 else "pass"), f"{hf:g} GB free",
                     "" if hf >= 30 else f"The tools need about {MIN_TOOLS_GB} GB (more with optional groups). Free space on this disk."))
        add(_row("home_writable", "Disk", "Install folder is writable", "pass" if lx.get("home_writable") == "1" else "fail", "~/.genosuv",
                 "" if lx.get("home_writable") == "1" else "The folder cannot be written; check its permissions (ls -ld ~/.genosuv)."))
        if lx.get("home_fs") in ("9p", "drvfs", "fuseblk", "vboxsf"):
            add(_row("home_fs", "Disk", "Install folder is on Linux's own disk", "warn", f"filesystem {lx['home_fs']}", "Install into the Linux home (ext4); a Windows-mounted folder is slow and breaks file permissions."))
        add(_row("clock", "Linux side", "Clock agrees with Windows", "pass", ""))
        if f.get("time") and lx.get("epoch") and abs(_num(lx["epoch"], 0) - f["time"]) > SKEW_SECONDS:
            out[-1] = _row("clock", "Linux side", "Clock agrees with Windows", "warn", f"differs by {abs(_num(lx['epoch'], 0) - f['time']) / 60:.0f} minutes",
                           "A wrong clock breaks HTTPS downloads. In WSL: sudo hwclock -s  (or wsl --shutdown when idle).")
        if lx.get("locale") and "utf" not in lx["locale"].lower():
            add(_row("locale", "Linux side", "UTF-8 locale", "warn", lx["locale"], "export LANG=C.UTF-8 (add to ~/.profile)."))
        # required small tools
        for t, why in (("curl", "downloads"), ("tar", "unpacking"), ("bzip2", "unpacking micromamba"), ("bash", "running the scripts")):
            ok = lx.get("has_" + t) == "1"
            add(_row("has_" + t, "Linux side", f"{t} ({why})", "pass" if ok else "fail", "found" if ok else "missing",
                     "" if ok else f"sudo apt install {t}" if t != "bash" else "install bash", f"sudo apt install -y {t}" if not ok else ""))
        add(_row("has_git", "Linux side", "git", "pass" if lx.get("has_git") == "1" else "info", "found" if lx.get("has_git") == "1" else "missing",
                 "" if lx.get("has_git") == "1" else "Only needed to install from a clone or use the Git panel: sudo apt install git", optional=True))
        procs = int(_num(lx.get("procs"), 0))
        add(_row("busy", "Linux side", "Nothing is running that an install or restart would disturb", "warn" if procs else "pass",
                 f"{procs} analysis-type process(es) running" if procs else "idle",
                 "Something is running in Linux (a run, a container or an assembler). Do not restart WSL (wsl --shutdown) until it ends; installing alongside it is fine but slower." if procs else ""))
        # Java and Nextflow
        jv = parse_java(lx.get("java", ""))
        add(_row("java", "Workflow engine", f"Java {JAVA_MIN} or newer", "pass" if jv and jv >= JAVA_MIN else "fail",
                 lx.get("java") or "not found", "" if jv and jv >= JAVA_MIN else "Install Java 17 (no administrator needed).", "genosuv setup --install nextflow", "nextflow"))
        nv = parse_nextflow(lx.get("nextflow", ""))
        okn = bool(nv and nv[:2] >= NEXTFLOW_MIN)
        add(_row("nextflow", "Workflow engine", "Nextflow", "pass" if okn else "fail",
                 (lx.get("nextflow") or "not found").strip() + ("" if okn or not nv else f" (needs {NEXTFLOW_MIN[0]}.{NEXTFLOW_MIN[1]} or newer)"),
                 "" if okn else "Install or update Nextflow (no administrator needed).", "genosuv setup --install nextflow", "nextflow"))
        # how the tools run
        dstate, dtext = classify_docker(lx.get("docker_cli", ""), lx.get("docker_info", ""), win, bool(w.get("docker_desktop")))
        if mode == "docker":
            add(_row("docker", "Tools", "Docker answers", "pass" if dstate == "ready" else "fail", dtext,
                     "" if dstate == "ready" else ("Install Docker Desktop (winget; asks for administrator approval and a restart)." if dstate == "not_installed" else dtext + " Or switch 'How the analysis tools run' to conda: no Docker needed."),
                     "", "docker" if dstate == "not_installed" else ""))
        else:
            add(_row("docker", "Tools", "Docker (not needed in conda mode)", "info", dtext, "", optional=True))
        envs = [e for e in (lx.get("envs") or "").split(",") if e]
        if mode == "conda":
            ok = lx.get("tools_env") == "1"
            add(_row("tools_env", "Tools", "Analysis tools environment (genosuv-tools)", "pass" if ok else "fail",
                     "ready" if ok else "not created" + (f"; other environments found: {', '.join(envs)}" if envs else ""),
                     "" if ok else "Create it (about 3 GB, ten minutes, no administrator needed).", "genosuv setup --install tools_env", "tools_env"))
        else:
            add(_row("tools_env", "Tools", "Analysis tools conda environment", "info", "ready" if lx.get("tools_env") == "1" else "not created (Docker mode uses the image instead)", optional=True))
        for g, label in (("phylodyn", "BEAST + R"), ("denovo", "SPAdes + MEGAHIT"), ("epitope", "MHCflurry"), ("quarto", "Quarto")):
            ok = lx.get("extra_" + g) == "1"
            add(_row("extra_" + g, "Optional tools", label, "pass" if ok else "info", "ready" if ok else "not installed (only needed if you switch the matching step on)",
                     "" if ok else f"genosuv setup --install extras_{g}", f"genosuv setup --install extras_{g}" if not ok else "", f"extras_{g}", optional=True))
        if lx.get("https_proxy"):
            add(_row("proxy", "Network", "Proxy", "info", f"set ({mask_proxy(lx['https_proxy'])})", "Downloads go through the proxy; if one fails, check the proxy's address and that it allows conda.anaconda.org.", optional=True))

        # network
        net = f.get("network")
        if net is not None:
            offline_all = bool(net) and not any(v["curl_rc"] == 0 for v in net.values())
            if offline_all:
                dns_ok = any(v["dns"] for v in net.values())
                add(_row("network", "Network", "Internet access from Linux", "fail", "no service reachable" + (" (names do not resolve: a DNS problem)" if not dns_ok else ""),
                         ("Names do not resolve inside WSL. Check the VPN/DNS; 'wsl --shutdown' (when idle) often repairs it." if not dns_ok else "Check the internet connection, VPN and proxy.") +
                         " An install needs the internet; with the tools already installed GenoSuv still runs."))
            else:
                for sid, (host, _, needed, why) in SERVICES.items():
                    v = net.get(sid)
                    if v is None:
                        continue
                    good = v["curl_rc"] == 0
                    kind = "ok" if good else ("dns" if not v["dns"] else "tls" if v["curl_rc"] in (35, 51, 58, 60) else "timeout" if v["curl_rc"] == 28 else "refused" if v["curl_rc"] == 7 else "other")
                    add(_row("net_" + sid, "Network", f"Reach {host} ({why})", "pass" if good else ("fail" if needed else "warn"),
                             "reachable" if good else f"not reachable ({kind}; curl {v['curl_rc']})",
                             "" if good else "Needed to install " + why + ". Check the proxy/VPN/firewall for " + host + ".", optional=not needed))

    # ---- the working folder
    if f.get("workdir"):
        wd = f["workdir"]
        if wd.startswith("\\\\"):
            add(_row("workdir_unc", "Working folder", "Working folder is a local drive", "fail", wd, "A network share cannot be used by the pipeline. Pick a drive letter or a folder inside WSL."))
        else:
            if f.get("workdir_writable") is False:
                add(_row("workdir_write", "Working folder", "Working folder is writable", "fail", wd, "Pick a folder you can write to."))
            free = f.get("workdir_free_gb")
            if free is not None:
                add(_row("workdir_free", "Working folder", "Free space for run data", "fail" if free < MIN_WORK_GB else ("warn" if free < WARN_WORK_GB else "pass"),
                         f"{free:g} GB free where {wd} is",
                         "" if free >= WARN_WORK_GB else "A full run's reads are about 44 GB and the pipeline keeps several times that while it works. Use a drive with more space."))
            low = wd.lower().replace("\\", "/")
            if any(c in low for c in CLOUD):
                add(_row("workdir_cloud", "Working folder", "Working folder is not cloud-synced", "warn", wd, "A synced folder slows runs and can lock files mid-run. Use a plain local folder."))
            if low.startswith("/mnt/") and not win:
                add(_row("workdir_mnt", "Working folder", "Working folder is on Linux's own disk", "info", wd, "A Windows drive seen from Linux (/mnt/...) is much slower for many small files.", optional=True))
    return out


# ---------------------------------------------------------------- summary and display
def summarise(checks: list) -> dict:
    n = {k: sum(1 for c in checks if c["level"] == k) for k in ("pass", "warn", "fail", "info")}
    blockers = [c for c in checks if c["level"] == "fail"]
    return {**n, "ok": not blockers, "blocking": [c["id"] for c in blockers],
            "fixable": sorted({c["item"] for c in checks if c["item"] and c["level"] in ("fail", "warn")})}


GROUP_ORDER = ["This computer", "Windows", "WSL", "Memory", "Disk", "Linux side", "Workflow engine", "Tools", "Optional tools", "Network", "Working folder"]
MARK = {"pass": "[ OK ]", "warn": "[WARN]", "fail": "[FAIL]", "info": "[info]"}


def render(checks: list, quiet_ok: bool = False) -> str:
    lines, group = [], None
    rank = {g: i for i, g in enumerate(GROUP_ORDER)}
    for c in sorted(checks, key=lambda c: rank.get(c["group"], 99)):
        if quiet_ok and c["level"] == "pass":
            continue
        if c["group"] != group:
            group = c["group"]
            lines.append(f"\n{group}")
        lines.append(f"  {MARK[c['level']]} {c['label']}" + (f": {c['detail']}" if c["detail"] else ""))
        if c["fix"] and c["level"] in ("fail", "warn"):
            lines.append(f"         -> {c['fix']}")
        elif c["fix"] and c["level"] == "info" and not c["optional"]:
            lines.append(f"         -> {c['fix']}")
    s = summarise(checks)
    lines.append(f"\n{s['pass']} ok, {s['warn']} warning(s), {s['fail']} blocking problem(s)." + ("" if s["ok"] else "  Fix the [FAIL] lines first."))
    return "\n".join(lines).lstrip("\n")


def run(workdir=None, mode: str | None = None, network: bool = True) -> dict:
    f = gather(workdir, network)
    checks = evaluate(f, mode)
    return {"facts": f, "checks": checks, "summary": summarise(checks)}
