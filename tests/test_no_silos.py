"""No feature works on its own: every folder the workflow publishes is read by something other than the step list, and every folder the
dashboard or reports read is written by the workflow or a documented command. Exceptions are listed with the reason; adding one needs a reason."""
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
FOLDER = re.compile(r"\b(\d{2}_[a-z][a-z0-9_]+)\b")

# published but not read by python code
PUBLISHED_UNREAD = {
    "00_input": "a copy of the inputs for the run record; read by people and by the provenance hash, not by a panel",
    "06_clasv": "CLASV's own output folder, published as is: its prediction table layout is not documented, so nothing parses it yet",
    "06_pangolin": "Pangolin's own output folder, published as is; its table is not read into the sample table yet",
}
# read by python code but not written by the workflow
READ_NOT_PUBLISHED = {
    "21_benchmark": "written by `genosuv benchmark-run`, not by the Nextflow workflow",
}


def _published():
    out = set()
    for f in list((ROOT / "workflows").rglob("*.nf")) + [ROOT / "workflows" / "nextflow.config"]:
        for line in f.read_text(encoding="utf-8", errors="replace").splitlines():
            if "publishDir" in line or "outdir" in line.lower():
                out.update(FOLDER.findall(line))
    return out


def _readers():
    seen = {}
    for f in (ROOT / "genosuv").rglob("*.py"):
        if f.name == "pipeline_steps.py":
            continue            # the step list only names folders; it is not a consumer
        for d in set(FOLDER.findall(f.read_text(encoding="utf-8", errors="replace"))):
            seen.setdefault(d, set()).add(f.name)
    return seen


def test_every_published_folder_has_a_reader():
    readers = _readers()
    orphan = sorted(d for d in _published() if d not in readers and d not in PUBLISHED_UNREAD)
    assert not orphan, f"published but nothing reads them (a silo): {orphan}"


def test_every_read_folder_is_written_by_something():
    pub = _published()
    seen = _readers()
    ghosts = sorted(d for d in seen if d not in pub and d not in READ_NOT_PUBLISHED and d in {x for x in seen if re.match(r"^(0|1|2|3)\d_", x)}
                    and any(n.startswith(("dashboard", "qreport", "sessionreport", "export")) for n in seen[d]))
    assert not ghosts, f"read by the dashboard/reports but written by no step: {ghosts}"


def test_allowlist_entries_are_still_needed_and_explained():
    for d, why in {**PUBLISHED_UNREAD, **READ_NOT_PUBLISHED}.items():
        assert len(why) > 20, d
    readers = _readers()
    assert all(d not in readers for d in PUBLISHED_UNREAD), "a reader now exists: remove it from PUBLISHED_UNREAD"


# ---------------------------------------------------------------- the other direction: every CLI command is in the workflow or listed with a reason
OPERATIONAL = "interactive or operational command (set-up, checks, desktop/web app, data fetching, sharing or repair): a person runs it, a workflow stage would make no sense"
HARNESS = "validation, benchmark or simulation harness run by a developer or reviewer, not part of a surveillance run"
DAVT = "DAVT tooling for the data warehouse owner (schema, dictionary, cookbook, mock server, validation); the workflow stage is `davt-export`"
HUMAN = "needs a person in the loop (curation, review, choosing references or uploading), so it is deliberately not automated"
WRAPPED = "a single-purpose entry point to library code that a workflow process already runs through its wrapper command"
# CLI-only ANALYSIS commands: they work, they are tested, but no Nextflow process calls them. docs/gap_analysis.md section 9 lists them.
ANALYSIS_ONLY = "analysis command with no Nextflow process: run it by hand on a finished run's tables"

CLI_ONLY = {
    **{c: OPERATIONAL for c in (
        "baseline-lock basespace bs install-bs install-viewer clean demo desktop-icon diagnose disk doctor fix fetch fetch-host fetch-ref fetch-refs "
        "hpc lock ops-selftest pathogens preflight readiness repro runtime serve setup share support-bundle verify wsl primer-scheme demux "
        "detect drill demux-compare run-yield build-refs submit-ncbi wastewater-check wastewater-deconvolve repair").split()},
    **{c: HARNESS for c in "benchmark benchmark-plan compare-pipelines read-benchmark read-sim simulate model-check validation".split()},
    **{c: DAVT for c in "davt-catalog davt-cookbook davt-ddl davt-dictionary davt-health davt-mock-server davt-selfcheck davt-validate".split()},
    **{c: HUMAN for c in "catalogue-review curate-panel fetch-catalogue".split()},
    **{c: ANALYSIS_ONLY for c in "cluster-link cluster-kmer transmission-superspread epi-sampling-plan epi-completeness epi-importation epi-signal-lag".split()},
    "beast-input": WRAPPED + " (`beast-run` builds the XML, runs BEAST and summarises)",
    "beast-xml": WRAPPED + " (`beast-run`)",
    "beast-summary": WRAPPED + " (`beast-run`)",
    "transmission-prepare": WRAPPED + " (`transmission-run`)",
    "transmission-summary": WRAPPED + " (`transmission-run`)",
    "denovo-annotate": WRAPPED + " (`denovo-run`)",
    "denovo-select": WRAPPED + " (`denovo-run`)",
    "epi-rt": WRAPPED + " (`epi-models` runs rt, nowcast, anomaly and SEIR through epimodels.run_all)",
    "epi-nowcast": WRAPPED + " (`epi-models`)",
    "epi-anomaly": WRAPPED + " (`epi-models`)",
    "epi-seir": WRAPPED + " (`epi-models`)",
    **{c: ANALYSIS_ONLY for c in (
        "bdsky bdsky-prepare bdsky-summarise codetect cohort ct-mismatch epitope-summary federated-summary fhir-export haplotype-check "
        "lineage-concordance lineage-regions serial-interval submission-table training-table variant-outcome vaccine-match partial-genome cluster-kmer cluster-link epi-completeness epi-importation epi-sampling-plan epi-signal-lag transmission-superspread").split()},
}


def _workflow_text():
    return "\n".join(f.read_text(encoding="utf-8", errors="replace")
                    for f in list((ROOT / "workflows").rglob("*.nf")) + list((ROOT / "workflows").rglob("*.groovy")))


def _reachable(name: str, wf: str) -> bool:
    return re.search(r"genosuv\s+" + re.escape(name) + r"(?![\w-])", wf) is not None


def test_every_cli_command_is_in_the_workflow_or_listed_with_a_reason():
    from genosuv import commandcatalog
    wf = _workflow_text()
    cmds = set(commandcatalog.build())
    missing = sorted(c for c in cmds if not _reachable(c, wf) and c not in CLI_ONLY)
    assert not missing, ("these commands are called by no workflow process and are not in CLI_ONLY: add a process, or list them with the reason "
                         f"they are CLI-only: {missing}")


def test_cli_only_list_is_current_and_explained():
    from genosuv import commandcatalog
    wf = _workflow_text()
    cmds = set(commandcatalog.build())
    gone = sorted(c for c in CLI_ONLY if c not in cmds)
    assert not gone, f"no longer a command: remove from CLI_ONLY: {gone}"
    now_wired = sorted(c for c in CLI_ONLY if _reachable(c, wf))
    assert not now_wired, f"a workflow process now calls these: remove from CLI_ONLY: {now_wired}"
    assert all(len(why) > 30 for why in CLI_ONLY.values())

