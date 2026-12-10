"""The cloud profiles exist, say they have not been run, and fail early without a registry (G15). Text checks only: no cloud was used."""
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parent.parent
CFG = (ROOT / "workflows" / "nextflow.config").read_text(encoding="utf-8")
MAIN = (ROOT / "workflows" / "main.nf").read_text(encoding="utf-8")


def test_both_profiles_exist_with_their_executors():
    assert "awsbatch {" in CFG and "process.executor = 'awsbatch'" in CFG
    assert "googlebatch {" in CFG and "process.executor = 'google-batch'" in CFG
    assert CFG.count("NOT RUN") == 2


def test_every_optional_tool_image_comes_from_the_registry():
    for image in ("genosuv", "genosuv-phylodyn", "genosuv-denovo", "genosuv-epitope", "genosuv-quarto"):
        assert CFG.count(f'${{params.container_registry}}/{image}:0.1.0') == 2, image


def test_the_workflow_refuses_a_cloud_profile_without_a_registry():
    assert "awsbatch', 'googlebatch'" in MAIN and "GENOSUV_REGISTRY" in MAIN


def test_the_docs_do_not_claim_a_cloud_run_happened():
    doc = (ROOT / "docs" / "CLOUD.md").read_text(encoding="utf-8")
    assert "never been run" in doc
    ww = (ROOT / "docs" / "design_wastewater.md").read_text(encoding="utf-8")
    assert "nothing in GenoSuv has been run on real wastewater data" in ww      # only the deconvolution core is built, on simulation


def test_the_workflow_still_lints():
    r = subprocess.run([sys.executable, str(ROOT / "tools" / "nf_lint.py")], capture_output=True, text=True, cwd=str(ROOT))
    assert r.returncode == 0, r.stdout + r.stderr
