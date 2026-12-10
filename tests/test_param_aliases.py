"""The Lassa-specific --ref_gpc is now the pathogen-neutral --ref_protein; the old name still works everywhere it was accepted (G22)."""
from pathlib import Path
import pytest
from genosuv import wizard

ROOT = Path(__file__).resolve().parent.parent
W = lambda p: str(p)


def test_old_name_is_translated_and_the_new_name_wins():
    assert wizard.validate_params({"ref_gpc": ""})["ref_protein"] == ""
    assert "ref_gpc" not in wizard.validate_params({"ref_gpc": ""})
    f = ROOT / "tests" / "data" / "ref_gpc.faa"
    assert wizard.validate_params({"ref_gpc": str(f)})["ref_protein"] == str(f)
    assert wizard.validate_params({"ref_gpc": "old.faa", "ref_protein": str(f)})["ref_protein"] == str(f)
    assert wizard.rename_deprecated({"ref_gpc": "x", "a": 1}) == {"ref_protein": "x", "a": 1}


def test_saved_defaults_in_the_old_name_still_apply():
    f = str(ROOT / "tests" / "data" / "ref_gpc.faa")
    assert wizard.defaults({"ref_gpc": f})["ref_protein"] == f


def test_the_command_line_gets_the_new_name_only():
    f = ROOT / "tests" / "data" / "ref_gpc.faa"
    args = wizard.nf_args(wizard.validate_params({"ref_gpc": str(f)}), W)
    assert "--ref_protein" in args and "--ref_gpc" not in args


def test_the_workflow_accepts_both_names():
    cfg = (ROOT / "workflows" / "nextflow.config").read_text(encoding="utf-8")
    main = (ROOT / "workflows" / "main.nf").read_text(encoding="utf-8")
    st = (ROOT / "workflows" / "lib" / "Stages.groovy").read_text(encoding="utf-8")
    assert "ref_protein = null" in cfg and "ref_gpc = null" in cfg and "deprecated" in cfg
    assert "params.ref_protein ?: params.ref_gpc" in main and "params.ref_protein ?: params.ref_gpc" in st
    assert "params.ref_gpc" not in main.replace("params.ref_protein ?: params.ref_gpc", "").replace("params.ref_gpc && !params.ref_protein", "")


def test_no_user_facing_text_calls_the_setting_gpc():
    for f in ("genosuv/wizard.py", "genosuv/setupcheck.py", "genosuv/pipeline_steps.py", "genosuv/studies.py"):
        t = (ROOT / f).read_text(encoding="utf-8")
        assert "ref_gpc" not in t.replace('"ref_gpc": "ref_protein"', ""), f
