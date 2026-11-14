#!/usr/bin/env bash
# Create the conda environment for ONE optional tool group, without Docker and without sudo.
#   usage: setup_extras.sh <phylodyn|denovo|epitope|quarto> <GenoSuv repository path as this shell sees it>
# micromamba must exist (tools/setup_conda_env.sh installs it; this script downloads it if missing).
# Environment: $HOME/.genosuv/envs/genosuv-<group>. Safe to re-run.
set -euo pipefail
GROUP="${1:?usage: setup_extras.sh <phylodyn|denovo|epitope|quarto> <repository path>}"
REPO="${2:?usage: setup_extras.sh <group> <repository path>}"
case "$GROUP" in phylodyn) YML=phylodyn.yml;; denovo) YML=denovo.yml;; epitope) YML=epitope.yml;; quarto) YML=publish.yml;;
  *) echo "unknown group: $GROUP" >&2; exit 2;; esac
HOME_DIR="${GENOSUV_HOME:-$HOME/.genosuv}"
MM="$HOME_DIR/bin/micromamba"
if [ ! -x "$MM" ]; then bash "$REPO/tools/setup_conda_env.sh" "$REPO" >/dev/null 2>&1 || true; fi
[ -x "$MM" ] || { echo "micromamba is missing: run the 'Conda tool environment' item first" >&2; exit 1; }
export MAMBA_ROOT_PREFIX="$HOME_DIR/mamba"
PREFIX="$HOME_DIR/envs/genosuv-$GROUP"
ENVFILE="${GENOSUV_EXTRAS_FILE:-$REPO/containers/env/$YML}"
if [ -d "$PREFIX/conda-meta" ]; then "$MM" install -y -p "$PREFIX" -f "$ENVFILE"; else MAMBA_EXTRACT_THREADS=1 "$MM" create -y -p "$PREFIX" -f "$ENVFILE"; fi
"$MM" install -y -p "$PREFIX" -c conda-forge "python>=3.10" numpy
"$PREFIX/bin/python" -m pip install --quiet --no-deps -e "$REPO"          # the processes call `genosuv ...`
if [ "$GROUP" = phylodyn ]; then bash "$REPO/containers/env/install_outbreaker2.sh" "$PREFIX"; fi
if [ "$GROUP" = epitope ]; then "$PREFIX/bin/mhcflurry-downloads" fetch models_class1_pan --release 2.3.0; fi
"$MM" clean -a -y >/dev/null 2>&1 || true
echo "EXTRAS_OK $GROUP $PREFIX"
