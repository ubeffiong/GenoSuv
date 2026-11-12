#!/usr/bin/env bash
# Kept for older callers: the real script is setup_nextflow.sh (works on Linux, macOS and WSL).
exec bash "$(cd "$(dirname "$0")" && pwd)/setup_nextflow.sh" "$@"
