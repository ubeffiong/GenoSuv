"""Desktop viewers a user can open a result file with: alignments in AliView, trees in FigTree or TreeViewer, mappings in IGV.

These are tools outside the pipeline. Nothing here runs on its own: a viewer is installed only when the user presses Install, and started only when the
user presses Open on a file of theirs.

Install is PORTABLE and needs no administrator rights: the official download is fetched over HTTPS, checked against a SHA-256 pinned in this file
(a file that differs is deleted, never run), and unpacked into the user's own folder (<GenoSuv home>/viewers/<tool>). Nothing is registered with
Windows. Removing the folder removes the tool. On Linux and macOS, or for a tool without a portable download (IGV), the page shows the publisher's own
download link instead of pretending to install.
"""
from __future__ import annotations

import hashlib
import json
import os
import shutil
import subprocess
import sys
import urllib.request
import zipfile
from pathlib import Path

UA = {"User-Agent": "genosuv"}
MAX_UNPACKED = 3_000_000_000          # a package that unpacks to more than this is refused (zip bomb guard)

# kinds of file a tool can open; the extension table is below
TOOLS = {
    "aliview": {"label": "AliView", "what": "alignments and sequences (FASTA, Phylip, Nexus)", "kinds": ["sequence"], "home": "https://ormbunkar.se/aliview/",
                "windows": {"type": "msi", "url": "https://ormbunkar.se/aliview/downloads/windows/AliView-1.33-Windows-x64.msi", "version": "1.33",
                            "sha256": "06736ef8f7987778104bff2b1d6d65f0047cd1f8b118e3e2a83d5d836e305e12", "size": 32301199, "exe": "AliView/AliView.exe"}},
    "figtree": {"label": "FigTree", "what": "phylogenetic trees (Newick, Nexus)", "kinds": ["tree"], "home": "http://tree.bio.ed.ac.uk/software/figtree/", "needs": ["java"],
                "windows": {"type": "zip", "url": "https://github.com/rambaut/figtree/releases/download/v1.4.4/FigTree.v1.4.4.zip", "version": "1.4.4",
                            "sha256": "1cc52b3bb702364e3cbf111f2eb903e1ae3653f79174dfbbc466091bd18d4e35", "size": 3461023, "exe": "FigTree v1.4.4/FigTree v1.4.4.exe"}},
    "treeviewer": {"label": "TreeViewer", "what": "phylogenetic trees (Newick, Nexus), publication figures", "kinds": ["tree"], "home": "https://treeviewer.org/",
                   "windows": {"type": "zip", "url": "https://github.com/arklumpus/TreeViewer/releases/download/v2.2.0/TreeViewer-Win-x64.zip", "version": "2.2.0",
                               "sha256": "1944aba6da03913854e5a9ea61fff9d1710ea1462f2d80bee629dd0d16f9dbb1", "size": 116232628, "exe": "TreeViewer-Win-x64/TreeViewer.exe"}},
    "igv": {"label": "IGV", "what": "read mappings (BAM) and variants (VCF)", "kinds": ["bam", "vcf"], "home": "https://igv.org/doc/desktop/#DownloadPage/",
            "manual": "IGV only publishes an installer that needs its own installation steps: download it from the page and install it yourself."},
}

# what a file is, by name; what can open each kind
EXT = {
    "tree": {".nwk", ".newick", ".tree", ".treefile", ".contree", ".nex", ".nexus", ".tre", ".tre"},
    "sequence": {".fasta", ".fa", ".fna", ".faa", ".aln", ".afa", ".fas", ".phy", ".phylip", ".msa"},
    "bam": {".bam", ".cram"},
    "vcf": {".vcf"},
}
OPENERS = {"tree": ["figtree", "treeviewer"], "sequence": ["aliview"], "bam": ["igv"], "vcf": ["igv"]}


class ViewerError(Exception):
    pass


def kind_of(name: str) -> str:
    n = str(name).lower()
    ext = Path(n).suffix
    for k, exts in EXT.items():
        if ext in exts:
            return k
    return ""


def tools_for(name: str) -> list:
    return list(OPENERS.get(kind_of(name), []))


def platform_key() -> str:
    return "windows" if os.name == "nt" else ("mac" if sys.platform == "darwin" else "linux")


def root_dir() -> Path:
    from . import workspace
    return workspace.home_dir() / "viewers"


def java_ok() -> bool:
    if shutil.which("java"):
        return True
    jh = os.environ.get("JAVA_HOME", "")
    return bool(jh) and (Path(jh) / "bin" / ("java.exe" if os.name == "nt" else "java")).is_file()


def installed_exe(tool: str) -> str:
    """The program of an installed tool, or ''. Looks in GenoSuv's own tools folder first, then on the PATH (a copy the user installed themselves)."""
    t = TOOLS.get(tool) or {}
    spec = t.get(platform_key())
    if spec:
        exe = root_dir() / tool / spec["exe"]
        if exe.is_file() and (root_dir() / tool / "installed.json").is_file():
            return str(exe)
    for cand in (tool, tool + ".exe"):
        w = shutil.which(cand)
        if w:
            return w
    return ""


def status() -> list:
    out = []
    plat = platform_key()
    for tid, t in TOOLS.items():
        spec = t.get(plat)
        exe = installed_exe(tid)
        needs = t.get("needs") or []
        out.append({"id": tid, "label": t["label"], "what": t["what"], "kinds": t["kinds"], "home": t["home"], "installed": bool(exe), "exe": exe,
                    "can_install": bool(spec), "manual": t.get("manual", "") if not spec else "", "version": (spec or {}).get("version", ""),
                    "size_mb": round((spec or {}).get("size", 0) / 1e6, 1), "needs": needs, "needs_ok": all(java_ok() for n in needs if n == "java"),
                    "platform": plat})
    return out


def _download(url: str, dest: Path, want_sha: str, want_size: int, log, opener=urllib.request.urlopen, chunk: int = 1 << 20) -> None:
    h = hashlib.sha256()
    done, last = 0, -1
    try:
        with opener(urllib.request.Request(url, headers=UA), timeout=300) as r, open(dest, "wb") as out:
            total = int(getattr(r, "headers", {}).get("Content-Length") or want_size or 0) if hasattr(r, "headers") else want_size
            while True:
                b = r.read(chunk)
                if not b:
                    break
                out.write(b)
                h.update(b)
                done += len(b)
                pct = int(100 * done / total) if total else -1
                if pct != last and pct % 10 == 0:
                    last = pct
                    log(f"  downloaded {done / 1e6:.0f} of {total / 1e6:.0f} MB ({pct}%)")
    except Exception as e:  # noqa: BLE001
        dest.unlink(missing_ok=True)
        raise ViewerError(f"the download stopped ({type(e).__name__}: {e}). Nothing was kept; try again.")
    if h.hexdigest() != want_sha:
        dest.unlink(missing_ok=True)
        raise ViewerError("the downloaded file does not match the checksum GenoSuv expects for it, so it was deleted and NOT run. The publisher may have replaced the file: "
                          "download it from the tool's own page instead.")


def _unzip(zpath: Path, target: Path) -> None:
    base = target.resolve()
    with zipfile.ZipFile(zpath) as z:
        total = 0
        for info in z.infolist():
            dest = (target / info.filename).resolve()
            if base != dest and base not in dest.parents:
                raise ViewerError(f"the package holds a file outside its folder ({info.filename}): refused")
            total += info.file_size
            if total > MAX_UNPACKED:
                raise ViewerError("the package unpacks to an unreasonable size: refused")
        z.extractall(target)


def _msi_extract(msi: Path, target: Path) -> None:
    """Unpack an installer's files WITHOUT installing it: msiexec /a writes the file tree to a folder and touches no system setting."""
    r = subprocess.run(["msiexec", "/a", str(msi), "/qn", f"TARGETDIR={target}"], capture_output=True, text=True, timeout=600)
    if r.returncode != 0:
        raise ViewerError(f"the installer package could not be unpacked (msiexec exit {r.returncode})")


def install(tool: str, log=print, opener=urllib.request.urlopen, root: Path | None = None) -> dict:
    t = TOOLS.get(tool)
    if not t:
        raise ViewerError(f"unknown tool '{tool}'")
    spec = t.get(platform_key())
    if not spec:
        raise ViewerError(t.get("manual") or f"{t['label']} has no automatic install on this computer: download it from {t['home']}")
    for n in t.get("needs") or []:
        if n == "java" and not java_ok():
            raise ViewerError(f"{t['label']} needs Java, and none was found on this computer. Install Java (for example Eclipse Temurin or Amazon Corretto, version 11 or newer), then try again.")
    base = (root or root_dir()) / tool
    exe = base / spec["exe"]
    if exe.is_file() and (base / "installed.json").is_file():
        log(f"{t['label']} is already installed: {exe}")
        return {"tool": tool, "exe": str(exe), "reused": True}
    work = base.parent / (tool + ".part")
    shutil.rmtree(work, ignore_errors=True)
    work.mkdir(parents=True)
    pkg = work / ("package." + spec["type"])
    try:
        log(f"downloading {t['label']} {spec['version']} ({spec['size'] / 1e6:.0f} MB) from the publisher ...")
        _download(spec["url"], pkg, spec["sha256"], spec["size"], log, opener)
        log("checksum matches. Unpacking ...")
        unpack = work / "files"
        unpack.mkdir()
        (_unzip if spec["type"] == "zip" else _msi_extract)(pkg, unpack)
        if not (unpack / spec["exe"]).is_file():
            raise ViewerError(f"the package does not contain the program ({spec['exe']})")
        pkg.unlink(missing_ok=True)
        (unpack / "installed.json").write_text(json.dumps({"tool": tool, "version": spec["version"], "sha256": spec["sha256"], "source": spec["url"]}, indent=1), encoding="utf-8")
        shutil.rmtree(base, ignore_errors=True)
        unpack.replace(base)
    except ViewerError:
        raise
    except Exception as e:  # noqa: BLE001
        raise ViewerError(f"installing {t['label']} failed ({type(e).__name__}: {e})")
    finally:
        shutil.rmtree(work, ignore_errors=True)
    log(f"ready: {exe}")
    return {"tool": tool, "exe": str(exe), "reused": False}


def launch(tool: str, path) -> int:
    """Start an installed tool on one file. The file is passed as a single argument (no shell); the process is detached from this server."""
    exe = installed_exe(tool)
    if not exe:
        raise ViewerError(f"{TOOLS.get(tool, {}).get('label', tool)} is not installed")
    p = Path(path)
    if not p.is_file():
        raise ViewerError("that file does not exist")
    kw = {"stdin": subprocess.DEVNULL, "stdout": subprocess.DEVNULL, "stderr": subprocess.DEVNULL, "cwd": str(Path(exe).parent)}
    if os.name == "nt":
        kw["creationflags"] = 0x00000008 | 0x00000200            # DETACHED_PROCESS | CREATE_NEW_PROCESS_GROUP: it outlives this server
    else:
        kw["start_new_session"] = True
    return subprocess.Popen([exe, str(p)], **kw).pid
