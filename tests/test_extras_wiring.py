"""The optional modules are reachable from the workflow and the setup window, and the page tells the user what each still needs."""
import re
from pathlib import Path

from genosuv import envinfo, installer, pipeline_steps, setupcheck, wizard

REPO = Path(__file__).resolve().parent.parent
MAIN = (REPO / "workflows" / "main.nf").read_text(encoding="utf-8")
CONFIG = (REPO / "workflows" / "nextflow.config").read_text(encoding="utf-8")

GATES = {"run_beast": "BEAST_SKYGRID", "run_transmission": "TRANSMISSION", "run_denovo": "DENOVO", "run_epitope": "EPITOPE", "run_hyphy_tests": "GPC_SELECTION_TESTS",
         "run_epi_models": "EPI_MODELS", "run_quarto": "QUARTO_REPORT", "run_submission": "SUBMISSION_PACKAGE"}


def test_every_optional_module_is_gated_called_and_a_step():
    steps = {s["gate"]["param"]: s for s in pipeline_steps.STEPS if s.get("gate")}
    for gate, proc in GATES.items():
        assert gate in wizard.PARAM_BY_ID and wizard.PARAM_BY_ID[gate]["default"] is False, gate        # off by default, in the page's schema
        assert gate in steps, f"{gate} has no step in the workflow panel"
        assert re.search(r"\b%s\(" % proc, MAIN), f"{proc} is never called in main.nf"
        assert f"'{gate}'" in MAIN, f"{gate} is not boolean-validated in main.nf"
        assert re.search(r"\b%s\s*=\s*false" % gate, CONFIG)


def test_tool_groups_have_a_container_a_local_path_and_an_installer_item():
    for g in envinfo.EXTRAS:
        assert envinfo.extras_image(g) in CONFIG and f"genosuv-{g}/bin" in CONFIG
        assert any(i["id"] == "extras_" + g for i in installer.status(env=[])), g
        assert installer.step_for("extras_" + g)["argv"]
    assert (REPO / "containers" / "Dockerfile.extras").exists() and (REPO / "tools" / "setup_extras.sh").exists()


def test_missing_tools_and_prerequisites_are_reported_before_the_run(monkeypatch):
    monkeypatch.setattr(envinfo, "extras_ready", lambda g, mode: False)
    monkeypatch.setattr(envinfo, "effective_mode", lambda info=None: "docker")
    P = wizard.defaults(None)
    P.update(run_beast=True, run_transmission=True, run_epitope=True, run_submission=True, run_quarto=True)
    out = setupcheck._Findings()
    setupcheck._optional_modules({}, P, "fastq", "full", out)
    codes = {f["code"] for f in out.items}
    assert {"transphylo_needs_treetime", "epitope_needs_gene", "submission_needs_consent", "phylodyn_tools_missing", "epitope_tools_missing", "quarto_tools_missing"} <= codes
    monkeypatch.setattr(envinfo, "extras_ready", lambda g, mode: True)
    P.update(run_treetime=True, run_antigen=True, confirm_release=True, salt_file="x")
    out = setupcheck._Findings()
    setupcheck._optional_modules({}, P, "fastq", "full", out)
    assert not out.items
