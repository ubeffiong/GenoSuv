"""Choosing what runs: studies, stages, prerequisites, entry points; the same rules in Python and in the workflow."""
import json
import re
import shutil
import subprocess
from pathlib import Path

import pytest

from genosuv import studies

ROOT = Path(__file__).resolve().parents[1]


def states(plan):
    return {r["id"]: r["state"] for r in plan}


def test_every_stage_names_real_prerequisites_and_entries():
    sp = studies.spec()
    for sid, s in sp["stages"].items():
        assert set(s["needs"]) <= set(sp["stages"]), sid
        assert set(e.rstrip("*") for e in s["entries"]) <= set(sp["entries"]), sid
        assert sid not in s["needs"]
    for k, st in sp["studies"].items():
        assert st["select"] == "all" or set(st["select"]) <= set(sp["stages"]), k
        assert set(st.get("optional", [])) <= set(sp["stages"]) if st.get("optional") != "all" else True


def test_the_prerequisites_have_no_cycle():
    S = studies.spec()["stages"]
    done, stack = set(), []

    def visit(n):
        assert n not in stack, f"cycle through {stack + [n]}"
        if n in done:
            return
        stack.append(n)
        for m in S[n]["needs"]:
            visit(m)
        stack.pop()
        done.add(n)
    for n in S:
        visit(n)


def test_the_phylogenetics_study_runs_the_tree_and_only_what_it_needs():
    st = states(studies.resolve("phylo", entry="genomes"))
    assert st["tree"] == "run" and st["clusters"] == "run" and st["signal"] == "run"
    assert st["qc"] == "auto" and st["summary"] == "auto"                      # added because the tree and the signal checks need them
    for off in ("surveillance", "report", "export", "dashboard", "assays", "antigen", "forecast", "quarto", "submission"):
        assert st[off] == "off", off


def test_an_optional_module_joins_only_when_switched_on():
    assert states(studies.resolve("phylo", entry="genomes"))["treetime"] == "off"
    on = studies.resolve("phylo", entry="genomes", flags={"run_treetime": True})
    assert states(on)["treetime"] == "run"
    assert states(studies.resolve("phylo", entry="genomes", flags={"run_epi_models": True}))["epi_models"] == "off"   # not part of this study


def test_naming_an_optional_module_switches_it_on():
    st = states(studies.resolve("full", stages="tree,treetime", entry="genomes"))
    assert st["treetime"] == "run" and st["signal"] == "auto" and st["summary"] == "auto" and st["report"] == "off"


def test_skipping_a_stage_that_something_needs_is_refused_with_the_reason():
    with pytest.raises(studies.PlanError, match="needs 'qc'"):
        studies.resolve("phylo", skip="qc", entry="genomes")
    assert states(studies.resolve("full", skip="report,dashboard", entry="genomes"))["report"] == "skipped"
    with pytest.raises(studies.PlanError, match="needs 'report'"):
        studies.resolve("full", skip="report", entry="genomes", flags={"run_quarto": True})


def test_unknown_names_are_refused_not_ignored():
    for kw in (dict(study="nope"), dict(stages="tree,nope"), dict(skip="nope"), dict(entry="nope")):
        with pytest.raises(studies.PlanError):
            studies.resolve(**kw)


def test_genomes_given_on_their_own_skip_the_read_steps():
    st = states(studies.resolve("full", entry="genomes"))
    assert st["read_evidence"] == "unavailable" and st["denovo"] == "off" and st["qc"] == "run" and st["tree"] == "run"


def test_an_alignment_starts_at_the_tree_and_a_tree_needs_an_alignment_for_the_rest():
    a = states(studies.resolve("phylo", entry="alignment"))
    assert a["tree"] == "run" and a["clusters"] == "run"
    t = studies.resolve("phylo", entry="tree")
    ts = states(t)
    assert ts["signal"] == "run" and ts["summary"] == "auto" and ts["qc"] == "off"
    assert ts["clusters"] == "unavailable" and ts["evolution"] == "unavailable"
    assert "alignment" in next(r for r in t if r["id"] == "clusters")["reason"]
    assert states(studies.resolve("phylo", entry="tree", has_alignment=True))["clusters"] == "run"


def test_a_study_whose_stages_cannot_run_is_refused_rather_than_an_empty_run():
    with pytest.raises(studies.PlanError, match="nothing can run"):
        studies.resolve("typing", entry="genomes", nextclade_ok=False)
    with pytest.raises(studies.PlanError, match="nothing can run"):
        studies.resolve("antigen", entry="tree")


def test_an_unconfigured_optional_analysis_is_off_not_an_error_in_the_full_study():
    st = states(studies.resolve("full", entry="genomes", assays_ok=False, antigen_ok=False, nextclade_ok=False))
    assert st["assays"] == "off" and st["antigen"] == "off" and st["nextclade"] == "off"


def test_the_plan_follows_the_pathogen_and_the_inputs_given():
    from genosuv import pathogens
    covid = pathogens.load("sars-cov-2")
    plan = studies.plan_for({"study": "typing", "fasta_dir": "x"}, covid)
    assert states(plan)["nextclade"] == "run" and states(plan)["qc"] == "auto"
    other = pathogens.load("other")
    with pytest.raises(studies.PlanError):
        studies.plan_for({"study": "typing", "fasta_dir": "x"}, other)             # no dataset for 'other'
    assert states(studies.plan_for({"study": "full", "fasta_dir": "x", "nextclade_s": "ds"}, other))["nextclade"] == "run"
    assert states(studies.plan_for({"study": "full", "fasta_dir": "x", "ref_protein": "p.faa"}, other))["antigen"] == "run"


def test_the_settings_page_offers_exactly_the_studies_in_the_data_file():
    from genosuv import wizard
    p = wizard.PARAM_BY_ID["study"]
    assert p["choices"] == studies.study_ids() and p["default"] == "full"
    assert wizard.PARAM_BY_ID["require_tree"]["default"] is False
    cfg = (ROOT / "workflows" / "nextflow.config").read_text(encoding="utf-8")
    for k in ("study = 'full'", "stages = ''", "skip_stages = ''", "require_tree = false", "alignment_dir = null", "tree_dir = null"):
        assert k in cfg, k


@pytest.mark.skipif(not (shutil.which("groovy") or shutil.which("nextflow")), reason="needs Groovy or Nextflow to run the workflow's copy of the rules")
def test_the_workflow_resolves_every_case_the_same_way_as_python():
    """Stages.groovy and studies.py read the same file and must agree; run both on a table of cases (needs Nextflow)."""
    cases = [dict(study="full", entry="genomes"), dict(study="phylo", entry="genomes"), dict(study="phylo", entry="tree"), dict(study="phylo", entry="alignment"),
             dict(study="full", entry="reads"), dict(study="surveillance", entry="genomes"), dict(study="full", entry="genomes", stages="tree,treetime")]
    # the Groovy side is exercised by tools/smoke_stages.nf; here the cases are written for it and its output compared
    out = ROOT / "tests" / "_stage_cases.json"
    exp = {json.dumps(c, sort_keys=True): studies.resolve(**c) for c in cases}
    out.write_text(json.dumps({"cases": cases, "expected": [{"case": k, "states": {r["id"]: r["state"] for r in v}} for k, v in exp.items()]}), encoding="utf-8")
    try:
        r = subprocess.run(["nextflow", "run", str(ROOT / "tools" / "smoke_stages.nf"), "-lib", str(ROOT / "workflows" / "lib"), "--cases", str(out)], capture_output=True, text=True, timeout=300)
    finally:
        out.unlink(missing_ok=True)
    assert r.returncode == 0, r.stdout[-800:] + r.stderr[-800:]
    assert "STAGES_MATCH" in r.stdout


def test_the_groovy_file_has_the_same_rules_in_view():
    g = (ROOT / "workflows" / "lib" / "Stages.groovy").read_text(encoding="utf-8")
    for needle in ("tree*", "needed by", "which you skipped", "nothing can run", "needs an alignment: add --alignment_dir", "not part of this study"):
        assert needle in g, needle
    for needle in ("tree*", "needed by", "which you skipped", "nothing can run", "needs an alignment: add --alignment_dir", "not part of this study"):
        assert needle in (ROOT / "genosuv" / "studies.py").read_text(encoding="utf-8"), needle
    assert re.search(r"studies\.json", g)
