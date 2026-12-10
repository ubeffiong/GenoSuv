# Reproducibility record and lock file

A result is only as trustworthy as your ability to say what made it. GenoSuv records hashes and versions, never data.

## What is recorded

`genosuv repro record RUN` writes `results/provenance/repro.json` with:

* a hash of the settings used (`params_used.json`),
* tool versions (`--versions` reads each from the tools environment, which starts the tools; they also go to `pipeline_info/VERSIONS.txt`, which the dashboard methods footer shows),
* container image digests when known,
* the lock file hash,
* a hash per input you name with `--input role=path`. Only the hash is stored, no name and no value.

## Checking for drift

`genosuv repro check RUN` recomputes everything and lists what changed (exit 3 if anything did, 0 if the settings, tools, images, lock and given inputs match). Run it before you compare or re-report an old result.

## The Python lock file

`genosuv repro lock --out requirements.lock` writes the exact versions of the Python packages GenoSuv uses on this install. The header states the Python version it is valid for; a lock written on one Python is not a promise on another. It pins versions only, not hashes of wheels.

## What this does not do

It does not make the run bit-for-bit reproducible, and it does not pin the operating system. Container image digests are only as good as the images you built; CI has not yet run the build (see `docs/gap_analysis.md`).
