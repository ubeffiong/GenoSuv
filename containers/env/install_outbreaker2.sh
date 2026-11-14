#!/usr/bin/env bash
# Install the R package outbreaker2 (CRAN only: it is on neither conda-forge nor bioconda) into the genosuv-phylodyn / genosuv-r conda
# environment, using that environment's compilers. Run once after creating the environment:
#   micromamba create -y -p ~/.genosuv/envs/genosuv-r -f containers/env/phylodyn.yml
#   bash containers/env/install_outbreaker2.sh ~/.genosuv/envs/genosuv-r
# Tested 2026-11-13: outbreaker2 1.1.4 with R 4.5.3 (the installed versions are also written to <env>/outbreaker2_version.txt).
set -euo pipefail
ENV="${1:?usage: install_outbreaker2.sh <conda environment path>}"
export PATH="$ENV/bin:$PATH"
CRAN="${CRAN_MIRROR:-https://cloud.r-project.org}"
"$ENV/bin/Rscript" -e "options(repos=c(CRAN='$CRAN'), Ncpus=1); install.packages('outbreaker2', lib=.libPaths()[1]); stopifnot(requireNamespace('outbreaker2')); writeLines(paste('outbreaker2', as.character(packageVersion('outbreaker2')), 'R', as.character(getRversion())), '$ENV/outbreaker2_version.txt')"
cat "$ENV/outbreaker2_version.txt"
