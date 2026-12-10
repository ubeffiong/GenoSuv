"""Small primitives that many modules need, defined once. A test (tests/test_core_primitives.py) fails if a module grows its own copy.

* `core.tsv`   reading delimited tables into a list of dicts
Wilson intervals live in `genosuv.stats.wilson`; the small-count rule in `genosuv.disclosure`; path translation in `genosuv.paths`.
"""
