#!/usr/bin/env bash
# Install a user-space JDK 17 and Nextflow in $HOME/tools (no sudo). Linux (x86_64, aarch64), macOS (Intel, Apple Silicon) and WSL.
# Safe to re-run: what is already installed is skipped. Needs: bash, curl, tar.
set -euo pipefail
OS=$(uname -s)
ARCH=$(uname -m)
case "$OS" in Linux) JOS=linux ;; Darwin) JOS=mac ;; *) echo "unsupported operating system: $OS" >&2; exit 2 ;; esac
case "$ARCH" in x86_64|amd64) JARCH=x64 ;; aarch64|arm64) JARCH=aarch64 ;; *) echo "unsupported CPU: $ARCH" >&2; exit 2 ;; esac
command -v curl >/dev/null 2>&1 || { echo "curl is required (apt install curl / brew install curl)" >&2; exit 2; }

mkdir -p "$HOME/tools"
cd "$HOME/tools"

java_home() {   # prints the JAVA_HOME of the extracted JDK (macOS tarballs nest it under Contents/Home)
  if [ -x jdk/bin/java ]; then echo "$PWD/jdk"; elif [ -x jdk/Contents/Home/bin/java ]; then echo "$PWD/jdk/Contents/Home"; fi
}

if [ -z "$(java_home)" ]; then
  echo "downloading JDK 17 ($JOS/$JARCH) ..."
  curl -fsSL --retry 3 --max-time 900 -o jdk.tgz "https://api.adoptium.net/v3/binary/latest/17/ga/$JOS/$JARCH/jdk/hotspot/normal/eclipse"
  rm -rf jdk && mkdir jdk && tar xzf jdk.tgz -C jdk --strip-components=1 && rm -f jdk.tgz
fi
JH=$(java_home)
[ -n "$JH" ] || { echo "JDK extraction failed" >&2; exit 1; }
# GenoSuv's launch scripts look for $HOME/tools/jdk/bin/java: give macOS the same layout
if [ ! -x jdk/bin/java ]; then ln -sfn "$JH/bin" jdk/bin; fi
export JAVA_HOME="$JH"
export PATH="$JH/bin:$PATH"
java -version 2>&1 | head -1

if [ ! -x nextflow ]; then
  echo "downloading Nextflow ..."
  curl -fsSL --retry 3 --max-time 300 https://get.nextflow.io -o nf_get.sh
  bash nf_get.sh > /dev/null 2>&1 || true
  rm -f nf_get.sh
fi
./nextflow -version 2>&1 | grep -i "version" | head -1
echo "SETUP_OK"
