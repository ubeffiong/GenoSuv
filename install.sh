#!/usr/bin/env bash
# One-step install of GenoSuv on Linux, macOS or WSL. No sudo, no version numbers.
#
#   ./install.sh                 from a clone: installs this working copy, editable
#   curl -fsSL URL | bash        from anywhere: fetches the LATEST release and installs that
#
# Options, in any order:
#   --conda      use a micromamba-managed Python instead of python3 -m venv (also the automatic
#                fallback when python3 is missing, too old, or has no venv module)
#   --no-tools   skip the pipeline's bioinformatics tools (see below)
#   --python-only   the same as --no-tools
#
# WHAT GETS INSTALLED. GenoSuv itself is a Python program with one dependency, and on its own it
# gives you the toolkit, the web page and the dashboards. The analysis pipeline additionally needs
# fastp, minimap2, samtools, bcftools, mosdepth, kraken2, mafft, iqtree, treetime, nextclade and
# hyphy. Those are installed here too, by default, from containers/environment.yml with every
# version pinned - about 3 GB and roughly ten minutes - because an install that cannot run the
# pipeline it documents is not an install. Pass --no-tools if you only want the viewer, or if you
# intend to run the tools from Docker instead.
#
# VERSIONS. You never name one. Run from a clone and you get that working copy; run the one-liner
# and you get whatever GitHub currently calls the latest release, resolved at install time. Set
# GENOSUV_REPO to install from a different fork.
#
# Afterwards:  ./run.sh     (or  <prefix>/bin/genosuv serve)
set -euo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]:-$0}")" 2>/dev/null && pwd || echo "")
HOME_DIR="${GENOSUV_HOME:-$HOME/.genosuv}"
VENV="${GENOSUV_VENV:-$HOME_DIR/venv}"
REPO_SLUG="${GENOSUV_REPO:-ubeffiong/GenoSuv}"
MODE=venv
TOOLS=yes
for arg in "$@"; do
  case "$arg" in
    --conda)                  MODE=conda ;;
    --no-tools|--python-only) TOOLS=no ;;
    -h|--help)                sed -n '2,24p' "${BASH_SOURCE[0]:-$0}"; exit 0 ;;
    *) echo "unknown option: $arg (try --help)" >&2; exit 2 ;;
  esac
done
mkdir -p "$HOME_DIR"

py_ok() { command -v "$1" >/dev/null 2>&1 && "$1" -c 'import sys; sys.exit(0 if sys.version_info >= (3,10) else 1)' 2>/dev/null; }

micromamba_bin() {
  local mm="$HOME_DIR/bin/micromamba"
  if [ ! -x "$mm" ]; then
    echo "installing micromamba ..." >&2
    local OS ARCH P T
    OS=$(uname -s); ARCH=$(uname -m)
    case "$OS-$ARCH" in
      Linux-x86_64|Linux-amd64)  P=linux-64 ;;
      Linux-aarch64|Linux-arm64) P=linux-aarch64 ;;
      Darwin-x86_64)             P=osx-64 ;;
      Darwin-arm64)              P=osx-arm64 ;;
      *) echo "unsupported system: $OS $ARCH" >&2; return 1 ;;
    esac
    mkdir -p "$HOME_DIR/bin"; T=$(mktemp -d)
    curl -fsSL --retry 3 --max-time 300 -o "$T/mm.tar.bz2" "https://micro.mamba.pm/api/micromamba/$P/latest"
    if ! tar -xjf "$T/mm.tar.bz2" -C "$T" bin/micromamba 2>/dev/null; then
      python3 -c "import tarfile,sys; tarfile.open(sys.argv[1]).extract('bin/micromamba', sys.argv[2])" "$T/mm.tar.bz2" "$T"
    fi
    mv "$T/bin/micromamba" "$mm" && chmod +x "$mm" && rm -rf "$T"
  fi
  echo "$mm"
}

make_venv() {
  local py="" c
  for c in python3 python3.13 python3.12 python3.11 python3.10 python; do if py_ok "$c"; then py="$c"; break; fi; done
  [ -n "$py" ] || { echo "no Python 3.10+ found" >&2; return 1; }
  rm -rf "$VENV"
  "$py" -m venv "$VENV" 2>/dev/null || { echo "python venv module missing (Debian/Ubuntu: sudo apt install python3-venv)" >&2; return 1; }
  "$VENV/bin/python" -m pip install --quiet --upgrade pip
  echo "$VENV/bin"
}

make_conda() {
  local mm; mm=$(micromamba_bin) || return 1
  export MAMBA_ROOT_PREFIX="$HOME_DIR/mamba"
  "$mm" create -y -p "$HOME_DIR/pyenv" -c conda-forge "python>=3.10" numpy pip >&2
  echo "$HOME_DIR/pyenv/bin"
}

# ---------------------------------------------------------------- where the source comes from
# Run from a clone and that clone is installed, editable, so edits take effect without reinstalling.
# Run with no source beside the script - the curl one-liner - and the latest release is fetched.
# Neither path asks for a version: there is no flag for it, deliberately, because a user who has to
# know a tag has to keep knowing it.
latest_release_source() {
  local dest="$HOME_DIR/src" tag="" tarball=""
  mkdir -p "$dest"
  if command -v gh >/dev/null 2>&1 && gh auth status >/dev/null 2>&1; then
    tag=$(gh release view --repo "$REPO_SLUG" --json tagName -q .tagName 2>/dev/null || true)
    if [ -n "$tag" ]; then
      echo "latest release: $tag (via gh)" >&2
      rm -rf "$dest/unpack"; mkdir -p "$dest/unpack"
      gh release download "$tag" --repo "$REPO_SLUG" --archive tar.gz --output "$dest/src.tar.gz" --clobber >&2
      tar -xzf "$dest/src.tar.gz" -C "$dest/unpack"
      echo "$(find "$dest/unpack" -maxdepth 1 -mindepth 1 -type d | head -1)"
      return 0
    fi
  fi
  # No gh, or not signed in: ask the API. GITHUB_TOKEN is used when set, which is what a private
  # repository needs; without it a private repository answers 404 and cannot be told apart from a
  # repository that has no releases, so the message covers both.
  local api="https://api.github.com/repos/$REPO_SLUG/releases/latest" hdr=()
  [ -n "${GITHUB_TOKEN:-}" ] && hdr=(-H "Authorization: Bearer $GITHUB_TOKEN")
  local json
  json=$(curl -fsSL --retry 3 --max-time 120 "${hdr[@]}" -H "Accept: application/vnd.github+json" "$api" 2>/dev/null || true)
  tag=$(printf '%s' "$json" | sed -n 's/.*"tag_name"[[:space:]]*:[[:space:]]*"\([^"]*\)".*/\1/p' | head -1)
  tarball=$(printf '%s' "$json" | sed -n 's/.*"tarball_url"[[:space:]]*:[[:space:]]*"\([^"]*\)".*/\1/p' | head -1)
  if [ -z "$tag" ] || [ -z "$tarball" ]; then
    cat >&2 <<MSG
Could not work out the latest release of $REPO_SLUG.

That happens for two different reasons and the answer looks the same from here:
  * the repository is private - sign in with 'gh auth login', or set GITHUB_TOKEN, and run this again;
  * the repository has no published release yet - clone it and run ./install.sh from the clone.

Set GENOSUV_REPO to install from a different fork.
MSG
    return 1
  fi
  echo "latest release: $tag" >&2
  rm -rf "$dest/unpack"; mkdir -p "$dest/unpack"
  curl -fsSL --retry 3 --max-time 600 "${hdr[@]}" -o "$dest/src.tar.gz" "$tarball"
  tar -xzf "$dest/src.tar.gz" -C "$dest/unpack"
  find "$dest/unpack" -maxdepth 1 -mindepth 1 -type d | head -1
}

SRC=""
EDITABLE=yes
if [ -n "$HERE" ] && [ -f "$HERE/pyproject.toml" ]; then
  SRC="$HERE"
  echo "installing this working copy: $SRC" >&2
else
  EDITABLE=no
  SRC=$(latest_release_source) || exit 1
  [ -n "$SRC" ] && [ -f "$SRC/pyproject.toml" ] || { echo "the downloaded release does not look like GenoSuv" >&2; exit 1; }
  printf '%s\n' "$SRC" > "$HOME_DIR/src/CURRENT"
fi

# ---------------------------------------------------------------- the program
if [ "$MODE" = conda ]; then
  BIN=$(make_conda)
else
  BIN=$(make_venv) || { echo "falling back to the conda route" >&2; MODE=conda; BIN=$(make_conda); }
fi
"$BIN/python" -m pip install --quiet numpy
if [ "$EDITABLE" = yes ]; then
  "$BIN/python" -m pip install --quiet -e "$SRC"
else
  "$BIN/python" -m pip install --quiet "$SRC"
fi
"$BIN/genosuv" --version

# ---------------------------------------------------------------- the pipeline's tools
TOOLS_PREFIX="$HOME_DIR/envs/genosuv-tools"
if [ "$TOOLS" = yes ]; then
  if [ -x "$SRC/tools/setup_conda_env.sh" ] || [ -f "$SRC/tools/setup_conda_env.sh" ]; then
    echo "installing the pipeline's bioinformatics tools (about 3 GB; several minutes) ..." >&2
    echo "  skip this next time with --no-tools" >&2
    if bash "$SRC/tools/setup_conda_env.sh" "$SRC" >&2; then
      echo "tools installed: $TOOLS_PREFIX" >&2
    else
      # A failed tools install must not undo a working program install: say what is missing and
      # what still works, rather than exiting non-zero and leaving the user thinking nothing landed.
      echo "" >&2
      echo "The tools environment did not finish. GenoSuv itself IS installed and the toolkit, the" >&2
      echo "web page and the dashboards work. To run the analysis pipeline, either re-run" >&2
      echo "  bash $SRC/tools/setup_conda_env.sh $SRC" >&2
      echo "or use Docker instead (set 'How the analysis tools run' to docker in the setup page)." >&2
    fi
  else
    echo "no tools/setup_conda_env.sh in $SRC: skipping the pipeline tools" >&2
  fi
else
  echo "skipping the pipeline's bioinformatics tools (--no-tools)." >&2
  echo "  the toolkit, the web page and the dashboards work; the analysis pipeline needs either" >&2
  echo "  'bash $SRC/tools/setup_conda_env.sh $SRC' or Docker." >&2
fi

# ---------------------------------------------------------------- how to start it
TARGET="${HERE:-$HOME_DIR}"
[ -n "$HERE" ] && [ -w "$HERE" ] || TARGET="$HOME_DIR"
cat > "$TARGET/run.sh" <<EOF
#!/usr/bin/env bash
# Start GenoSuv's web page (an app-style window opens, or use --no-window and the address printed).
exec "$BIN/genosuv" serve "\$@"
EOF
chmod +x "$TARGET/run.sh"
echo "GenoSuv installed ($MODE, tools=$TOOLS). Start it with:  $TARGET/run.sh"
echo "First, check this computer:  $BIN/genosuv doctor"
echo "Check everything the pipeline needs:  $BIN/genosuv preflight     (fix what is missing: $BIN/genosuv setup;  prove it works: $BIN/genosuv verify)" >&2
echo "Cluster?  $BIN/genosuv hpc check     Something failed?  $BIN/genosuv diagnose <run folder>" >&2
