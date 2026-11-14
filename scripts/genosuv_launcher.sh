#!/usr/bin/env bash
# GenoSuv launcher: what the desktop icon runs (genosuv desktop-icon).
# Finds a Python (3.10+), runs the start-up checks, then starts the GenoSuv window (`genosuv serve`). If GenoSuv is already
# running it only brings its window back. Output goes to ~/.genosuv/launcher.log because a desktop icon has no terminal.
set -u

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
HOME_DIR="${GENOSUV_HOME:-$HOME/.genosuv}"
mkdir -p "$HOME_DIR"
LOG="$HOME_DIR/launcher.log"
echo "=== $(date '+%Y-%m-%d %H:%M:%S') GenoSuv launcher: $HERE" >>"$LOG"

note() {   # a desktop icon has no terminal: say it where the person will see it
  echo "$*" >>"$LOG"
  if command -v notify-send >/dev/null 2>&1; then notify-send "GenoSuv" "$*"; fi
}

# a virtual environment inside the GenoSuv folder, then the conda environment, then whatever Python is on PATH
for act in "$HERE/.venv/bin/activate" "$HOME/.genosuv/venv/bin/activate"; do
  if [ -f "$act" ]; then . "$act" && echo "activated $act" >>"$LOG" && break; fi
done
if ! command -v python3 >/dev/null 2>&1 && ! command -v python >/dev/null 2>&1; then
  for base in "$HOME/miniforge3" "$HOME/mambaforge" "$HOME/miniconda3" "$HOME/anaconda3" /opt/conda; do
    if [ -f "$base/etc/profile.d/conda.sh" ]; then . "$base/etc/profile.d/conda.sh"; conda activate "${GENOSUV_ENV_NAME:-base}" >>"$LOG" 2>&1 && break; fi
  done
fi

PY=""
for cand in python3 python; do
  if command -v "$cand" >/dev/null 2>&1 && "$cand" -c 'import sys; sys.exit(sys.version_info < (3, 10))' 2>/dev/null; then PY="$cand"; break; fi
done
if [ -z "$PY" ]; then
  note "Python 3.10 or newer was not found. See $LOG"
  exit 1
fi

cd "$HERE" || exit 1
# the package must be importable from this folder (a source checkout) or installed
if ! "$PY" -c 'import genosuv' >>"$LOG" 2>&1; then
  note "GenoSuv is not installed for $PY: run   $PY -m pip install -e $HERE   once. See $LOG"
  exit 1
fi

# start-up checks: what this computer has and what is missing; written to the log, and the window's Set up page shows the same
"$PY" -m genosuv doctor >>"$LOG" 2>&1 || echo "(the computer check reported a problem; the window explains it)" >>"$LOG"

exec "$PY" -m genosuv serve "$@" >>"$LOG" 2>&1
