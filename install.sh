#!/usr/bin/env bash
# One-step install of GenoSuv (the program and its web page) on Linux, macOS or WSL. No sudo.
#   ./install.sh            create a Python virtual environment in ~/.genosuv/venv (needs python3 >= 3.10 with venv)
#   ./install.sh --conda    use a micromamba-managed Python instead (works when python3 is missing, too old, or has no venv module)
# Afterwards:  ./run.sh     (or  ~/.genosuv/venv/bin/genosuv serve)
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
HOME_DIR="${GENOSUV_HOME:-$HOME/.genosuv}"
VENV="${GENOSUV_VENV:-$HOME_DIR/venv}"
MODE=venv
[ "${1:-}" = "--conda" ] && MODE=conda
mkdir -p "$HOME_DIR"

py_ok() { command -v "$1" >/dev/null 2>&1 && "$1" -c 'import sys; sys.exit(0 if sys.version_info >= (3,10) else 1)' 2>/dev/null; }

make_venv() {
  local py=""
  for c in python3 python3.13 python3.12 python3.11 python3.10 python; do if py_ok "$c"; then py="$c"; break; fi; done
  [ -n "$py" ] || { echo "no Python 3.10+ found" >&2; return 1; }
  rm -rf "$VENV"
  "$py" -m venv "$VENV" 2>/dev/null || { echo "python venv module missing (Debian/Ubuntu: sudo apt install python3-venv)" >&2; return 1; }
  "$VENV/bin/python" -m pip install --quiet --upgrade pip
  echo "$VENV/bin"
}

make_conda() {
  local mm="$HOME_DIR/bin/micromamba"
  if [ ! -x "$mm" ]; then
    echo "installing micromamba ..." >&2
    bash "$HERE/tools/setup_conda_env.sh" --help >/dev/null 2>&1 || true
    OS=$(uname -s); ARCH=$(uname -m)
    case "$OS-$ARCH" in Linux-x86_64) P=linux-64;; Linux-aarch64) P=linux-aarch64;; Darwin-x86_64) P=osx-64;; Darwin-arm64) P=osx-arm64;; *) echo "unsupported system" >&2; return 1;; esac
    mkdir -p "$HOME_DIR/bin"; T=$(mktemp -d)
    curl -fsSL -o "$T/mm.tar.bz2" "https://micro.mamba.pm/api/micromamba/$P/latest"
    tar -xjf "$T/mm.tar.bz2" -C "$T" bin/micromamba && mv "$T/bin/micromamba" "$mm" && chmod +x "$mm"
  fi
  export MAMBA_ROOT_PREFIX="$HOME_DIR/mamba"
  "$mm" create -y -p "$HOME_DIR/pyenv" -c conda-forge "python>=3.10" numpy pip >&2
  echo "$HOME_DIR/pyenv/bin"
}

if [ "$MODE" = conda ]; then BIN=$(make_conda); else BIN=$(make_venv) || { echo "falling back to the conda route" >&2; MODE=conda; BIN=$(make_conda); }; fi
"$BIN/python" -m pip install --quiet numpy
"$BIN/python" -m pip install --quiet -e "$HERE"
"$BIN/genosuv" --version
cat > "$HERE/run.sh" <<EOF
#!/usr/bin/env bash
# Start GenoSuv's web page (an app-style window opens, or use --no-window and the address printed).
exec "$BIN/genosuv" serve "\$@"
EOF
chmod +x "$HERE/run.sh"
echo "GenoSuv installed ($MODE). Start it with:  $HERE/run.sh"
echo "First, check this computer:  $BIN/genosuv doctor"
