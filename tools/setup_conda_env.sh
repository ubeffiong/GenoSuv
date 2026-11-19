#!/usr/bin/env bash
# Create the conda environment with every bioinformatics tool GenoSuv's pipeline uses, WITHOUT Docker and WITHOUT sudo.
#   usage: setup_conda_env.sh <path to the GenoSuv repository, as this shell sees it>
# Installs micromamba (a single static program) into $HOME/.genosuv/bin, then creates $HOME/.genosuv/envs/genosuv-tools from
# containers/environment.yml (bioconda + conda-forge) and installs GenoSuv into it. Linux (x86_64, aarch64), macOS (Intel, Apple Silicon), WSL.
# Needs: bash, curl, tar with bzip2. About 3 GB and ten minutes. Safe to re-run (an existing environment is updated).
# Environment variable GENOSUV_ENV_FILE overrides the environment file (used by the tests with a tiny one).
set -euo pipefail
REPO="${1:?usage: setup_conda_env.sh <GenoSuv repository path>}"
HOME_DIR="${GENOSUV_HOME:-$HOME/.genosuv}"
ENV_NAME=genosuv-tools
mkdir -p "$HOME_DIR/bin" "$HOME_DIR/envs"

OS=$(uname -s)
ARCH=$(uname -m)
case "$OS-$ARCH" in
  Linux-x86_64|Linux-amd64)   PLAT=linux-64 ;;
  Linux-aarch64|Linux-arm64)  PLAT=linux-aarch64 ;;
  Darwin-x86_64)              PLAT=osx-64 ;;
  Darwin-arm64)               PLAT=osx-arm64 ;;
  *) echo "unsupported system: $OS $ARCH" >&2; exit 2 ;;
esac
command -v curl >/dev/null 2>&1 || { echo "curl is required" >&2; exit 2; }

MM="$HOME_DIR/bin/micromamba"
if [ ! -x "$MM" ]; then
  echo "downloading micromamba ($PLAT) ..."
  TMP=$(mktemp -d)
  curl -fsSL --retry 3 --max-time 300 -o "$TMP/mm.tar.bz2" "https://micro.mamba.pm/api/micromamba/$PLAT/latest"
  if ! tar -xjf "$TMP/mm.tar.bz2" -C "$TMP" bin/micromamba 2>/dev/null; then
    python3 -c "import tarfile,sys; tarfile.open(sys.argv[1]).extract('bin/micromamba', sys.argv[2])" "$TMP/mm.tar.bz2" "$TMP"
  fi
  mv "$TMP/bin/micromamba" "$MM" && chmod +x "$MM" && rm -rf "$TMP"
fi
"$MM" --version

SRC="${GENOSUV_ENV_FILE:-$REPO/containers/environment.yml}"
LOCAL="$HOME_DIR/environment.local.yml"
# The environment file lists the bioinformatics tools and nothing else. It once carried a pip entry
# installing GenoSuv from /opt/genosuv (the Docker build path), which this sed rewrote to point here; that
# entry is gone, so the rewrite is kept only for an older or custom file that still has one. GenoSuv itself
# is installed into the environment further down, the way the Dockerfile does it.
sed "s#/opt/genosuv#$REPO#" "$SRC" > "$LOCAL"

export MAMBA_ROOT_PREFIX="$HOME_DIR/mamba"
PREFIX="$HOME_DIR/envs/$ENV_NAME"
if [ -d "$PREFIX/conda-meta" ]; then
  echo "updating the existing environment ..."
  "$MM" install -y -p "$PREFIX" -f "$LOCAL"
else
  echo "creating the environment (about 3 GB; this takes several minutes) ..."
  "$MM" create -y -p "$PREFIX" -f "$LOCAL"
fi
"$MM" clean -a -y >/dev/null 2>&1 || true

# GenoSuv goes INTO the environment, not just beside it. In conda engine mode the pipeline's own steps call
# `genosuv ...` from inside this environment, so without this the first step fails; and envinfo's readiness
# check looks for exactly this program, so without it the setup page reports "not created" however well the
# tools installed. --no-deps because numpy is already pinned here, which is what the Dockerfile does too.
if [ -f "$REPO/pyproject.toml" ]; then
  echo "installing GenoSuv into the environment ..."
  "$PREFIX/bin/python" -m pip install --no-deps --no-cache-dir -e "$REPO"
else
  echo "warning: $REPO has no pyproject.toml, so GenoSuv was not installed into the environment;" >&2
  echo "         conda engine mode needs it and the setup page will report the environment as missing." >&2
fi

if [ -x "$PREFIX/bin/genosuv" ]; then "$PREFIX/bin/genosuv" --version; fi
echo "CONDA_ENV_OK $PREFIX"
