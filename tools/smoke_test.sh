#!/usr/bin/env bash
# End-to-end pipeline smoke test on the synthetic FASTQs in tests/data (needs Java 17+, Nextflow, Docker and the
# image:  docker build -f containers/Dockerfile -t genosuv:0.1.0 .).
# Nextflow does not run on native Windows: use WSL2 (or Linux/macOS).
set -euo pipefail
cd "$(dirname "$0")/.."
WORK="${NF_WORK:-$HOME/nfwork}"
OUT="${NF_OUT:-$HOME/nfout}"
nextflow run workflows/main.nf -profile test,docker -w "$WORK" --outdir "$OUT" -resume "$@"
echo "outputs in $OUT"
