# GenoSuv documentation

Start here. Pages marked *generated* are rebuilt from the code and a test fails when they go stale, so they are the safest reference.

## I want to...

| Goal | Read |
|---|---|
| Install and check this computer | [SETUP.md](SETUP.md), then `genosuv doctor` |
| Learn the toolkit on simulated data with a known answer | [tutorial.md](tutorial.md) (also `tutorial.ipynb`) |
| Look up a command and every option | [COMMANDS.md](COMMANDS.md) *(generated)* |
| Understand a dashboard panel | [dashboard_framework.md](dashboard_framework.md); the interpretation card on each panel says what it shows, its denominator and its limits |
| See every analysis in the pipeline and why it exists | [research_plan.md](research_plan.md) (workstreams and numbered addenda) |
| Check what is and is not validated | [BENCHMARKING.md](BENCHMARKING.md), [MODEL_VALIDATION.md](MODEL_VALIDATION.md) |
| Add new sequences to an existing tree | [PLACEMENT.md](PLACEMENT.md) |
| Run in the cloud | [CLOUD.md](CLOUD.md) (profiles never run on a real account) |
| Work with amplicon or nanopore data | [NANOPORE_USAGE.md](NANOPORE_USAGE.md) (how), [NANOPORE.md](NANOPORE.md) (design and what is unverified) |
| Fix a problem | [TROUBLESHOOTING.md](TROUBLESHOOTING.md) *(generated)* |
| Reproduce or lock a run | [REPRODUCIBILITY.md](REPRODUCIBILITY.md) |
| Share results between sites | [SHARING.md](SHARING.md) |
| Rehearse an outbreak response | [DRILL.md](DRILL.md) |
| Plan wastewater surveillance | [design_wastewater.md](design_wastewater.md) (design only) |
| Share results with the public data layer | DAVT: [contract](davt_contract.md), [data dictionary](davt_data_dictionary.md), [changelog](davt_changelog.md), [analytics catalogue](analytics_catalog.md), and the guides in [davt/](davt/README.md) |
| See what is still missing | [gap_analysis.md](gap_analysis.md) |

## The rules everything follows

* **Small counts are never shown.** One rule (`genosuv/disclosure.py`): a count below the threshold is masked, and the masked cell cannot be recovered from a margin. See [davt/04_governance_disclosure.md](davt/04_governance_disclosure.md).
* **Python computes, the page draws.** Dashboards, reports and exports read the same tables, so a number means the same thing everywhere.
* **Variation, not resistance.** Drug-target findings are variation at catalogued sites with a stated source and evidence tier, never a resistance call.
* **Validation tiers are computed from records**, not asserted. `validated` needs real data; simulation alone gives `reads_pass` at most. Nothing ships `validated` today.
* **Nothing is uploaded.** Submission and sharing commands write local files for you to review and send yourself.
* **Not-assessed is a result.** A missing input produces a panel that says what to add, not an empty chart.

## Keeping the reference pages current

| Page | Rebuild | Checked by |
|---|---|---|
| `COMMANDS.md` | `python tools/gen_commands.py` | `tests/test_command_catalog.py` |
| Help topics in the web UI | `python tools/gen_help.py` | `tests/test_help.py` |
| Test and validation counts in the README | `python tools/gen_facts.py --write` | `tests/test_docs_facts.py` |
| Analytics catalogue and data dictionary | `genosuv davt-catalog --markdown`, `genosuv davt-dictionary` | DAVT tests |
