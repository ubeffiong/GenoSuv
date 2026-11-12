# docker build -f containers/Dockerfile -t genosuv:0.1.0 .   (run from the repository root)
FROM mambaorg/micromamba:1.5-jammy
USER root
COPY pyproject.toml /opt/genosuv/pyproject.toml
COPY genosuv /opt/genosuv/genosuv
COPY containers/environment.yml /tmp/environment.yml
RUN micromamba install -y -n base -f /tmp/environment.yml && micromamba clean -a -y
ENV PATH=/opt/conda/bin:$PATH
# bash + procps are needed by Nextflow task wrappers
RUN apt-get update && apt-get install -y --no-install-recommends procps && rm -rf /var/lib/apt/lists/*
ENTRYPOINT []
