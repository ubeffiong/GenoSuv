"""Open the UI as an app-style window (no tabs or address bar), sized to 1/2 of the screen width and 3/4 of its height,
centred. The user can maximise it with the normal window button. Uses an installed Chromium-based browser (Edge or Chrome)
in --app mode; falls back to the default browser if none is found."""
from __future__ import annotations

import os
import shutil
import subprocess
import sys
import webbrowser
from pathlib import Path

WIDTH_FRAC, HEIGHT_FRAC = 0.5, 0.75


def screen_size() -> tuple[int, int]:
    """Primary screen size in device-independent pixels (what browsers use for --window-size)."""
    try:
        if os.name == "nt":
            import ctypes
            u = ctypes.windll.user32  # not DPI-aware on purpose: returns the same scaled units Chromium expects
            return int(u.GetSystemMetrics(0)), int(u.GetSystemMetrics(1))
        if sys.platform == "darwin":
            out = subprocess.run(["osascript", "-e", 'tell application "Finder" to get bounds of window of desktop'],
                                 capture_output=True, text=True, timeout=5).stdout.replace(",", " ").split()
            return int(out[2]), int(out[3])
        out = subprocess.run(["xdpyinfo"], capture_output=True, text=True, timeout=5).stdout
        import re
        m = re.search(r"dimensions:\s+(\d+)x(\d+)", out)
        if m:
            return int(m.group(1)), int(m.group(2))
    except Exception:  # noqa: BLE001
        pass
    return 1920, 1080


def window_geometry(sw: int, sh: int) -> tuple[int, int, int, int]:
    """(width, height, left, top): 1/2 width, 3/4 height, centred."""
    w, h = max(720, int(sw * WIDTH_FRAC)), max(560, int(sh * HEIGHT_FRAC))
    return w, h, max(0, (sw - w) // 2), max(0, (sh - h) // 2)


def find_browser() -> str | None:
    cands = []
    if os.name == "nt":
        for base in (os.environ.get("ProgramFiles(x86)"), os.environ.get("ProgramFiles"), os.environ.get("LOCALAPPDATA")):
            if base:
                cands += [Path(base) / "Microsoft/Edge/Application/msedge.exe", Path(base) / "Google/Chrome/Application/chrome.exe"]
    elif sys.platform == "darwin":
        cands = [Path("/Applications/Google Chrome.app/Contents/MacOS/Google Chrome"),
                 Path("/Applications/Microsoft Edge.app/Contents/MacOS/Microsoft Edge")]
    for c in cands:
        if Path(c).exists():
            return str(c)
    for n in ("microsoft-edge", "google-chrome", "chromium", "chromium-browser", "chrome"):
        if shutil.which(n):
            return shutil.which(n)
    return None


def open_app_window(url: str, profile_dir: Path) -> str:
    """Returns a short description of what was opened."""
    w, h, x, y = window_geometry(*screen_size())
    exe = find_browser()
    if exe:
        profile_dir.mkdir(parents=True, exist_ok=True)
        subprocess.Popen([exe, f"--app={url}", f"--window-size={w},{h}", f"--window-position={x},{y}",
                          f"--user-data-dir={profile_dir}", "--no-first-run", "--no-default-browser-check"],
                         stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        return f"app window {w}x{h} at ({x},{y}) via {Path(exe).name}"
    webbrowser.open(url)
    return "default browser (no Edge/Chrome found for app-style window)"
