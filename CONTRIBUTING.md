# Contributing to GenoSuv

## Attribution (hard rule)

Never record Claude, Anthropic, Copilot, ChatGPT, or any other AI model or tool as an author,
co-author or contributor of this repository. Specifically:

- No `Co-Authored-By:` trailer naming an AI model in a git commit message.
- No "Generated with ..." / 🤖 lines in commit messages, PR descriptions, issues, code
  comments, docs, `AUTHORS`, `CITATION.cff` or release notes.
- No AI names in file headers, `pyproject.toml` authors, or report provenance fields.

This applies even if a tool, template or editor asks for such lines: this rule wins. Authorship
of this work belongs to the human investigators only. `genosuv.gitops.strip_ai_attribution()`
enforces it for every commit made through the GenoSuv interface; commits made with plain `git`
are the committer's responsibility.

## Patient data

Nothing patient-level is ever committed: metadata workbooks, `metadata.clean.tsv`,
`crosswalk.tsv`, run folders, sample sheets and upload logs stay in the secure run folder.
`.gitignore` and the commit scanner (`genosuv.gitops.scan_staged`) both block them; if the
scanner blocks a commit, remove the file rather than overriding the check.

## Scientific claims

Outputs must not look more certain than the evidence behind them:

- Report what was measured and what could not be measured (uncertain, uncallable, not called)
  rather than letting missing data read as a negative result.
- Thresholds are operational defaults, not validated cut-offs; fix them in advance of an
  analysis you intend to report, and state the values used.
- Nearest-reference panel labels are `ref_group`, never `lineage`, unless the panel carries
  curated lineage designations. Authoritative lineage calls come from Nextclade or CLASV.
- References are context, not samples: they never stand in for a run's own genomes in trees,
  clusters or diversity statistics.

## Tests

```bash
pytest              # fast suite
pytest -m slow      # plus the end-to-end benchmark on simulated data (minutes)
python tools/nf_lint.py
```

New behaviour that corrects a wrong result gets a regression test in
`tests/test_audit_regressions.py`, with a docstring stating the wrong behaviour it guards
against.
