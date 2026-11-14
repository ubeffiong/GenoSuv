"""`genosuv desktop-icon`: a GenoSuv icon on the desktop and in the applications menu, on every kind of computer.

Clicking it starts GenoSuv (scripts/genosuv_launcher.sh: finds Python, runs the start-up checks, then `genosuv serve`) and
opens its window; if GenoSuv is already running it only brings the window back (see web.running_instance).
Ported from PlasBench's desktop.py (same author), with GenoSuv's name, launcher and mark.

  Linux                    ~/.local/share/applications/genosuv.desktop (applications menu) and a copy on the desktop
  macOS                    ~/Applications/GenoSuv.app, and a link to it on the desktop
  Windows, GenoSuv in WSL  a Windows desktop + Start-menu shortcut that runs the launcher inside that WSL distribution
  Windows, native          a desktop + Start-menu shortcut to %LOCALAPPDATA%/GenoSuv/GenoSuv.cmd

The icon itself (a DNA double helix) is drawn here and written as PNG, ICO and ICNS: nothing is downloaded.
`genosuv desktop-icon --remove` takes everything away again.
"""
from __future__ import annotations

import math
import os
import plistlib
import shlex
import shutil
import struct
import subprocess
import sys
import zlib
from pathlib import Path

ICON_DIR = Path(os.environ.get("GENOSUV_HOME", Path.home() / ".genosuv")) / "icons"
APP_NAME = "GenoSuv"
COMMENT = "Genomic surveillance for Lassa and other viruses"


# ------------------------------------------------------------------------------------------------ the icon
# A DNA double helix in a 64-unit square: two strands crossing, joined by rungs. Drawn with signed distances (a sinusoid's distance
# is its horizontal gap over sqrt(1 + slope^2)), so every size is sharp and anti-aliased without a drawing library.
AMP, TOP, BOTTOM, TURNS = 12.0, 10.0, 54.0, 1.5
STRAND_W, RUNG_W = 4.6, 2.2
BLUE, DARK, LIGHT, TILE_LINE = (29, 95, 167), (18, 63, 114), (157, 187, 224), (200, 210, 222)
RUNGS = tuple(TOP + (BOTTOM - TOP) * (k + 0.5) / 6 for k in range(6))
MARK_SCALE = 0.84                                  # the mark inside the white tile


def _strand(y: float, sign: int):
    """(x, slope) of one strand at height y."""
    ph = 2 * math.pi * TURNS * (y - TOP) / (BOTTOM - TOP)
    return 32 + sign * AMP * math.sin(ph), sign * AMP * math.cos(ph) * 2 * math.pi * TURNS / (BOTTOM - TOP)


def _box(px, py, cx, cy, hx, hy, r=0.0):
    qx, qy = abs(px - cx) - hx + r, abs(py - cy) - hy + r
    return math.hypot(max(qx, 0.0), max(qy, 0.0)) + min(max(qx, qy), 0.0) - r


def _cover(dist_px):
    return min(1.0, max(0.0, 0.5 - dist_px))


def _over(dst, rgb, a):
    return tuple(round(rgb[i] * a + dst[i] * (1 - a)) for i in range(3))


def icon_rgba(size: int = 256, tile: bool = True) -> bytes:
    """RGBA pixels of the GenoSuv icon: the mark on a white rounded tile (tile=False: the mark alone)."""
    unit = size / 64.0                              # pixels per tile unit
    scale = MARK_SCALE if tile else 1.0
    mpx = unit * scale                              # pixels per mark unit
    out = bytearray()
    for y in range(size):
        for x in range(size):
            u, v = (x + 0.5) / unit, (y + 0.5) / unit
            if tile:
                a_tile = _cover(_box(u, v, 32, 32, 30, 30, 13) * unit)
                if a_tile <= 0:
                    out += b"\0\0\0\0"
                    continue
                border = _cover((abs(_box(u, v, 32, 32, 30, 30, 13)) - 0.5) * unit)
                col = _over((255, 255, 255), TILE_LINE, border)
            else:
                a_tile, col = 0.0, (255, 255, 255)
            mx, my = 32 + (u - 32) / scale, 32 + (v - 32) / scale
            layers = []
            if TOP - 3 <= my <= BOTTOM + 3:
                yy = min(max(my, TOP), BOTTOM)
                x1, m1 = _strand(yy, 1)
                x2, m2 = _strand(yy, -1)
                d1 = abs(mx - x1) / math.sqrt(1 + m1 * m1)
                d2 = abs(mx - x2) / math.sqrt(1 + m2 * m2)
                for ry in RUNGS:                                     # rungs sit behind the strands
                    ax, _ = _strand(ry, 1)
                    bx, _ = _strand(ry, -1)
                    lo, hi = min(ax, bx), max(ax, bx)
                    layers.append((LIGHT, _cover(_box(mx, my, (lo + hi) / 2, ry, (hi - lo) / 2, RUNG_W / 2) * mpx)))
                layers.append((BLUE, _cover((d1 - STRAND_W / 2) * mpx)))
                layers.append((DARK, _cover((d2 - STRAND_W / 2) * mpx)))
            alpha = a_tile
            for rgb, a in layers:
                if a > 0:
                    col = _over(col, rgb, a)
                    alpha = alpha + a * (1 - alpha)
            if not tile and alpha > 0:              # un-premultiply against the white we composited over
                col = tuple(min(255, max(0, round((c - 255 * (1 - alpha)) / alpha))) for c in col)
            out += bytes((*col, round(255 * alpha)))
    return bytes(out)


def png_bytes(size: int = 256, tile: bool = True) -> bytes:
    raw = icon_rgba(size, tile)
    rows = b"".join(b"\0" + raw[y * size * 4:(y + 1) * size * 4] for y in range(size))

    def chunk(kind, data):
        return struct.pack(">I", len(data)) + kind + data + struct.pack(">I", zlib.crc32(kind + data) & 0xFFFFFFFF)
    return (b"\x89PNG\r\n\x1a\n" + chunk(b"IHDR", struct.pack(">IIBBBBB", size, size, 8, 6, 0, 0, 0))
            + chunk(b"IDAT", zlib.compress(rows, 9)) + chunk(b"IEND", b""))


def ico_bytes() -> bytes:
    """A Windows icon holding a 256x256 PNG (Windows Vista and later) and a 48x48 PNG."""
    images = [(256, png_bytes(256)), (48, png_bytes(48))]
    header = struct.pack("<HHH", 0, 1, len(images))
    offset = 6 + 16 * len(images)
    entries, data = b"", b""
    for size, png in images:
        entries += struct.pack("<BBBBHHII", 0 if size == 256 else size, 0 if size == 256 else size, 0, 0, 1, 32,
                               len(png), offset + len(data))
        data += png
    return header + entries + data


def icns_bytes() -> bytes:
    """A macOS icon: 256x256 ('ic08') and 512x512 ('ic09') PNG entries."""
    body = b""
    for kind, size in ((b"ic08", 256), (b"ic09", 512)):
        png = png_bytes(size)
        body += kind + struct.pack(">I", len(png) + 8) + png
    return b"icns" + struct.pack(">I", len(body) + 8) + body


def write_icons(folder: Path = ICON_DIR) -> dict:
    folder.mkdir(parents=True, exist_ok=True)
    files = {"png": folder / "genosuv.png", "ico": folder / "genosuv.ico", "icns": folder / "genosuv.icns"}
    files["png"].write_bytes(png_bytes(256))
    files["ico"].write_bytes(ico_bytes())
    if sys.platform == "darwin":
        files["icns"].write_bytes(icns_bytes())
    return files


# ------------------------------------------------------------------------------------------------ where am I
def in_wsl() -> bool:
    try:
        return "microsoft" in Path("/proc/sys/kernel/osrelease").read_text(encoding="utf-8").lower()
    except OSError:
        return False


def _run(argv, **kw):
    return subprocess.run(argv, capture_output=True, text=True, errors="replace", timeout=60,
                          creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0), **kw)


def _launcher(root: Path) -> Path:
    return Path(root).resolve() / "scripts" / "genosuv_launcher.sh"


# ------------------------------------------------------------------------------------------------ Linux
def linux_entry(root: Path, icon: Path) -> str:
    return "\n".join([
        "[Desktop Entry]", "Type=Application", "Version=1.0", f"Name={APP_NAME}", f"Comment={COMMENT}",
        f"Exec=bash {shlex.quote(str(_launcher(root)))}", f"Icon={icon}", "Terminal=false",
        "Categories=Science;Biology;Education;", "StartupNotify=true", "StartupWMClass=GenoSuv", ""])


def linux_desktop_dir() -> Path:
    try:
        out = _run(["xdg-user-dir", "DESKTOP"]).stdout.strip()
        if out and Path(out).is_dir() and Path(out) != Path.home():
            return Path(out)
    except (OSError, subprocess.TimeoutExpired):
        pass
    return Path.home() / "Desktop"


def install_linux(root: Path, icons: dict, desktop: bool = True) -> list:
    made = []
    apps = Path(os.environ.get("XDG_DATA_HOME", Path.home() / ".local" / "share")) / "applications"
    apps.mkdir(parents=True, exist_ok=True)
    entry = apps / "genosuv.desktop"
    entry.write_text(linux_entry(root, icons["png"]), encoding="utf-8")
    entry.chmod(0o755)
    made.append(str(entry))
    if desktop and linux_desktop_dir().is_dir():
        copy = linux_desktop_dir() / "genosuv.desktop"
        shutil.copyfile(entry, copy)
        copy.chmod(0o755)
        if shutil.which("gio"):                  # GNOME: allow launching without the "untrusted" prompt
            _run(["gio", "set", str(copy), "metadata::trusted", "true"])
        made.append(str(copy))
    if shutil.which("update-desktop-database"):
        _run(["update-desktop-database", str(apps)])
    return made


# ------------------------------------------------------------------------------------------------ macOS
def install_macos(root: Path, icons: dict, desktop: bool = True) -> list:
    app = Path.home() / "Applications" / f"{APP_NAME}.app"
    macos_dir, res = app / "Contents" / "MacOS", app / "Contents" / "Resources"
    macos_dir.mkdir(parents=True, exist_ok=True)
    res.mkdir(parents=True, exist_ok=True)
    exe = macos_dir / APP_NAME
    exe.write_text("#!/bin/bash\n# GenoSuv: start it (or bring its window back).\n"
                   f"exec /bin/bash {shlex.quote(str(_launcher(root)))}\n", encoding="utf-8")
    exe.chmod(0o755)
    shutil.copyfile(icons["icns"], res / "genosuv.icns")
    with open(app / "Contents" / "Info.plist", "wb") as handle:
        plistlib.dump({"CFBundleName": APP_NAME, "CFBundleDisplayName": APP_NAME, "CFBundleExecutable": APP_NAME,
                       "CFBundleIdentifier": "org.genosuv.window", "CFBundleIconFile": "genosuv.icns",
                       "CFBundlePackageType": "APPL", "CFBundleShortVersionString": _version(),
                       "LSUIElement": False, "NSHighResolutionCapable": True}, handle)
    made = [str(app)]
    link = Path.home() / "Desktop" / f"{APP_NAME}.app"
    if desktop and link.parent.is_dir():
        if link.is_symlink() or link.exists():
            link.unlink() if link.is_symlink() else None
        if not link.exists():
            link.symlink_to(app)
            made.append(str(link))
    return made


# ------------------------------------------------------------------------------------------------ Windows
PS_SHORTCUT = r"""
$ErrorActionPreference = 'Stop'
$shell = New-Object -ComObject WScript.Shell
$made = @()
foreach ($folder in @([Environment]::GetFolderPath('Desktop'), (Join-Path ([Environment]::GetFolderPath('Programs')) '')) ) {
  if ($env:GS_NO_DESKTOP -eq '1' -and $folder -eq [Environment]::GetFolderPath('Desktop')) { continue }
  $lnk = Join-Path $folder 'GenoSuv.lnk'
  $s = $shell.CreateShortcut($lnk)
  $s.TargetPath = $env:GS_TARGET
  $s.Arguments = $env:GS_ARGS
  $s.WorkingDirectory = $env:GS_WORKDIR
  $s.IconLocation = $env:GS_ICON
  $s.Description = 'GenoSuv genomic surveillance'
  $s.WindowStyle = 7
  $s.Save()
  $made += $lnk
}
$made -join "`n"
"""


def _powershell():
    return shutil.which("powershell.exe") or shutil.which("powershell") or ("/mnt/c/Windows/System32/WindowsPowerShell/v1.0/powershell.exe"
                                                                             if Path("/mnt/c/Windows/System32/WindowsPowerShell/v1.0/powershell.exe").exists() else None)


def _make_shortcuts(target: str, args: str, workdir: str, icon: str, desktop: bool) -> list:
    ps = _powershell()
    if not ps:
        raise RuntimeError("PowerShell was not found, so no Windows shortcut could be made")
    env = dict(os.environ, GS_TARGET=target, GS_ARGS=args, GS_WORKDIR=workdir, GS_ICON=icon,
               GS_NO_DESKTOP="" if desktop else "1")
    if in_wsl():   # pass the values through to the Windows process
        env["WSLENV"] = ":".join(filter(None, [os.environ.get("WSLENV", ""), "GS_TARGET", "GS_ARGS", "GS_WORKDIR",
                                                "GS_ICON", "GS_NO_DESKTOP"]))
    p = _run([ps, "-NoProfile", "-NonInteractive", "-ExecutionPolicy", "Bypass", "-Command", PS_SHORTCUT], env=env,
             cwd="/mnt/c" if in_wsl() else None)
    if p.returncode != 0:
        raise RuntimeError("PowerShell could not make the shortcut: " + (p.stderr or p.stdout).strip()[-400:])
    return [line.strip() for line in p.stdout.splitlines() if line.strip()]


def _windows_localappdata_from_wsl():
    p = _run(["cmd.exe", "/c", "echo", "%LOCALAPPDATA%"], cwd="/mnt/c")
    win = p.stdout.strip()
    if not win or "%" in win:
        raise RuntimeError("could not find the Windows user folder from WSL")
    unix = _run(["wslpath", "-u", win]).stdout.strip()
    return win, Path(unix)


def install_windows_from_wsl(root: Path, icons: dict, desktop: bool = True) -> list:
    win_dir, unix_dir = _windows_localappdata_from_wsl()
    folder = unix_dir / "GenoSuv"
    folder.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(icons["ico"], folder / "genosuv.ico")
    distro = os.environ.get("WSL_DISTRO_NAME", "")
    launcher = shlex.quote(str(_launcher(root)))
    args = (f"-d {distro} " if distro else "") + f'--cd ~ -- bash -lc "bash {launcher}"'
    return _make_shortcuts("C:\\Windows\\System32\\wsl.exe", args, "C:\\Windows\\System32",
                           f"{win_dir}\\GenoSuv\\genosuv.ico", desktop)


def install_windows_native(root: Path, icons: dict, desktop: bool = True) -> list:
    folder = Path(os.environ.get("LOCALAPPDATA", Path.home() / "AppData" / "Local")) / "GenoSuv"
    folder.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(icons["ico"], folder / "genosuv.ico")
    cmd = folder / "GenoSuv.cmd"
    cmd.write_text("@echo off\r\nrem GenoSuv: start it (or bring its window back). Written by genosuv desktop-icon.\r\n"
                   f'cd /d "{Path(root).resolve()}"\r\n"{sys.executable}" -m genosuv serve\r\n', encoding="utf-8")
    return [str(cmd)] + _make_shortcuts(str(cmd), "", str(Path(root).resolve()), str(folder / "genosuv.ico"), desktop)


# ------------------------------------------------------------------------------------------------ entry points
def _version() -> str:
    try:
        from . import __version__
        return __version__
    except ImportError:
        return "0"


def install(root, desktop: bool = True) -> dict:
    """Make the icon for this computer. Returns {'platform', 'made': [paths], 'note'}."""
    root = Path(root).resolve()
    icons = write_icons()
    if os.name == "nt":
        return {"platform": "Windows", "made": install_windows_native(root, icons, desktop),
                "note": "The pipeline itself runs in WSL2 with Docker; the window runs natively. See Set up this computer."}
    if in_wsl():
        made = install_windows_from_wsl(root, icons, desktop)
        try:
            made += install_linux(root, icons, desktop=False)   # also in WSLg's Linux application menu
        except OSError:
            pass
        return {"platform": "Windows (GenoSuv inside WSL)", "made": made, "note": ""}
    if sys.platform == "darwin":
        return {"platform": "macOS", "made": install_macos(root, icons, desktop), "note": ""}
    return {"platform": "Linux", "made": install_linux(root, icons, desktop), "note": ""}


def remove() -> list:
    removed = []
    cands = [Path(os.environ.get("XDG_DATA_HOME", Path.home() / ".local" / "share")) / "applications" / "genosuv.desktop",
             Path.home() / "Desktop" / "genosuv.desktop", Path.home() / "Applications" / f"{APP_NAME}.app",
             Path.home() / "Desktop" / f"{APP_NAME}.app"]
    if os.name != "nt" and not in_wsl() and sys.platform != "darwin":
        cands.append(linux_desktop_dir() / "genosuv.desktop")
    for p in cands:
        if p.is_symlink() or p.is_file():
            p.unlink()
            removed.append(str(p))
        elif p.is_dir() and p.suffix == ".app":
            shutil.rmtree(p)
            removed.append(str(p))
    if os.name == "nt" or in_wsl():
        ps = _powershell()
        if ps:
            script = ("foreach ($f in @([Environment]::GetFolderPath('Desktop'), [Environment]::GetFolderPath('Programs'))) "
                      "{ $l = Join-Path $f 'GenoSuv.lnk'; if (Test-Path $l) { Remove-Item $l; $l } }")
            p = _run([ps, "-NoProfile", "-NonInteractive", "-Command", script], cwd="/mnt/c" if in_wsl() else None)
            removed += [line.strip() for line in p.stdout.splitlines() if line.strip()]
    return removed


def main(argv=None) -> int:
    import argparse
    ap = argparse.ArgumentParser(prog="genosuv desktop-icon", description=__doc__.splitlines()[0])
    ap.add_argument("--project-root", default=str(Path(__file__).resolve().parent.parent), help="the GenoSuv folder that holds scripts/")
    ap.add_argument("--remove", action="store_true")
    ap.add_argument("--no-desktop", action="store_true", help="Applications menu / Start menu only, not the desktop.")
    args = ap.parse_args(argv)
    if args.remove:
        gone = remove()
        print("Removed:\n  " + "\n  ".join(gone) if gone else "No GenoSuv icon was found.")
        return 0
    try:
        res = install(args.project_root, desktop=not args.no_desktop)
    except (OSError, RuntimeError) as exc:
        print(f"Could not make the GenoSuv icon: {exc}", file=sys.stderr)
        return 1
    print(f"GenoSuv icon for {res['platform']}:\n  " + "\n  ".join(res["made"]))
    if res["note"]:
        print(res["note"])
    return 0


if __name__ == "__main__":
    sys.exit(main())
