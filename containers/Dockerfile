# docker build -f containers/Dockerfile -t genosuv:0.1.0 .   (run from the repository root)
#
# Base image: an exact patch tag, overridable by digest. A floating tag such as `1.5-jammy`
# is republished, so two builds of "the same" Dockerfile can contain different software and
# produce different results with no record of why.
#
# Pin it for a release by passing the digest of the image you actually tested:
#   docker buildx imagetools inspect mambaorg/micromamba:1.5.8-jammy --format '{{.Manifest.Digest}}'
#   docker build --build-arg BASE_IMAGE=mambaorg/micromamba@sha256:<digest> ...
# and record that digest in the release notes. No digest is hard-coded here, because an
# unverified one would be a guess.
ARG BASE_IMAGE=mambaorg/micromamba:1.5.8-jammy
FROM ${BASE_IMAGE}

USER root
WORKDIR /opt/genosuv

# Tools first: this layer is the expensive one and changes only when the pinned environment does.
COPY containers/environment.yml /tmp/environment.yml
# One extraction thread, two downloads. With micromamba's default (parallel extraction of ~200 packages) the Docker daemon
# died while unpacking on an 8 GB machine ("rpc error: Unavailable ... EOF" / "unexpected EOF"), with no message from
# micromamba. The same install with a single extract thread finishes; it is slower by a minute or two, not by much.
RUN MAMBA_EXTRACT_THREADS=1 MAMBA_DOWNLOAD_THREADS=2 micromamba install -y -n base -f /tmp/environment.yml && micromamba clean -a -y
ENV PATH=/opt/conda/bin:$PATH

# bash + procps are needed by the Nextflow task wrappers
RUN apt-get update && apt-get install -y --no-install-recommends procps \
    && rm -rf /var/lib/apt/lists/*

# GenoSuv itself last, so a code change rebuilds only this layer
COPY pyproject.toml README.md /opt/genosuv/
COPY genosuv /opt/genosuv/genosuv
RUN pip install --no-deps --no-cache-dir -e /opt/genosuv && genosuv --version

# Recorded in the image so a result can be traced back to the software that produced it.
# Pass with: docker build --build-arg GENOSUV_REV=$(git rev-parse --short HEAD) ...
ARG GENOSUV_REV=unknown
ENV GENOSUV_REV=${GENOSUV_REV}
RUN micromamba list -n base > /opt/genosuv/VERSIONS.txt \
    && echo "genosuv_rev=${GENOSUV_REV}" >> /opt/genosuv/VERSIONS.txt

# A fingerprint of the GenoSuv source baked into the image. The app compares it with the source it is about to run
# and rebuilds the image when they differ (a stale image fails the pre-flight check minutes into a run).
ARG GENOSUV_SRC=unknown
LABEL org.genosuv.src="${GENOSUV_SRC}"

LABEL org.opencontainers.image.title="GenoSuv" \
      org.opencontainers.image.description="Genomic-surveillance pipeline for Lassa virus sequencing runs" \
      org.opencontainers.image.source="https://github.com/ubeffiong/GenoSuv" \
      org.opencontainers.image.revision="${GENOSUV_REV}"

ENTRYPOINT []
