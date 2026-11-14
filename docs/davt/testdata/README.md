# DAVT self-check bundle (SYNTHETIC)

Everything here is invented: no real person, case, place count or date. It is the test data for the DAVT cookbook.

- `payloads/`  public and restricted payload envelopes exactly as GenoSuv sends them (A1 is superseded by A2; B1 is a second run).
- `sormas/`    synthetic SORMAS rows with only whitelisted columns plus IngestedAt and IsDeleted (the SORMAS bookkeeping columns).
- `expected/`  the result every recipe must return, one CSV per recipe, computed by genosuv/davt/reference.py.

How to use it: load `payloads/` with your load procedure, load `sormas/` into tables with the same names, run each query in sql/tsql/analytics/ and compare with `expected/`.
The ANSI versions of these queries were executed against this bundle in SQLite and matched exactly; the T-SQL versions were translated and have not been executed by GenoSuv.
Planted facts: see genosuv/davt/selfcheck.py (docstring). Small-cell rule k = 5.
