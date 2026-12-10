# Readiness drill

`genosuv drill` rehearses the parts of GenoSuv that decide whether a lab can rely on it, on a synthetic outbreak, and says pass or fail. Everything is synthetic; nothing leaves the machine.

| Stage | What it checks |
|---|---|
| `simulate` | a synthetic outbreak with planted truth is generated |
| `score` | every analysis is run on it and scored against the planted truth. Slow (tens of minutes), so opt-in with `--score` |
| `sharing` | planted consent and embargo gaps: exactly the planted records are released, restricted fields stay out, the ledger verifies, tampering is detected |
| `repro` | a run record is written, matches itself, and a changed setting is reported as drift |
| `diagnose` | planted failure logs (out of memory, disk full, Windows line endings, a lock) get the right cause |
| `preflight` | the setup judge passes a healthy synthetic machine and fails a broken one for the right reasons |

```
genosuv drill                          # fast stages
genosuv drill --score                  # also the slow scoring
genosuv drill --stages sharing repro   # only some stages
genosuv drill --workdir D:/drill --json
```

A pass means these parts work on synthetic data. It does not run Nextflow, Docker or real reads and is not a validation on real data (`genosuv validation`).
