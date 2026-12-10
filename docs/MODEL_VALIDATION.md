# Model validation: what has and has not been checked

The machine-readable record is `genosuv/data/model_validation.json` (statuses: `validated_on_simulation`, `not_run`, `failed`).
Every output that shows a model's status takes the wording from it (`genosuv.modelcheck.label`). No status removes the caveat that the model
is not validated on real data.

## Rt from case counts (`rt_cori`)
`genosuv model-check` simulates renewal epidemics with a planted piecewise-constant R and a known generation time, runs `rt_cori`, and
reports bias and 95% interval coverage. The gated baseline must give coverage within 3 binomial standard errors (plus 0.01) of 0.95 and a
mean relative bias within 5%. Sensitivity scenarios (too few cases, a wrong generation time, 30% reporting, a reporting delay) are reported, not gated; a
wrong generation time breaks coverage, which is the point. `--write` rewrites the record; it records `failed` if the criteria are not met.

## Transmission trees (outbreaker2, TransPhylo)
Not run. The Python parts (input preparation, output parsing, scoring of inferred infectors against a planted tree) are unit-tested.
`tools/validate_transmission.py` (outbreaker2 through the wrapper) and `tools/validate_transmission.R` (TransPhylo; an unverified skeleton)
are for a person with R to run, then record the result in the JSON by hand.

## BDSKY
`genosuv bdsky` writes `xml_validation: NOT VALIDATED` in `bdsky_status.json`: the generated XML has not been run through BEAST2. To validate:
simulate under a known birth-death process, run `genosuv bdsky`, check that the posterior of the reproductive number covers the truth in
most replicates with adequate ESS (state the criteria before looking), and record the result here. `tools/validate_bdsky.py` is a stub.

## Selection and recombination tests (HyPhy)
The BUSTED, aBSREL, RELAX and GARD parsers were written from remembered field names and tested on hand-written JSON only; they have not seen
real HyPhy output. See the notes in `genosuv/selection.py`.
