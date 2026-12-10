"""Per-tool settings: each is valid, safe, wired to a step, and agrees with the workflow's own defaults."""
import re
from pathlib import Path

import pytest

from genosuv import pipeline_steps, setupcheck, tool_params, wizard

ROOT = Path(wizard.__file__).resolve().parent.parent
CONFIG = (ROOT / "workflows" / "nextflow.config").read_text(encoding="utf-8")
GROOVY = (ROOT / "workflows" / "lib" / "ToolArgs.groovy").read_text(encoding="utf-8")
TP = tool_params.TOOL_PARAMS


def test_every_tool_setting_is_in_the_schema_and_on_exactly_one_step():
    ids = [p["id"] for p in TP]
    assert len(ids) == len(set(ids))
    assert all(i in wizard.PARAM_BY_ID for i in ids)
    on = [i for st in pipeline_steps.STEPS for i in st["params"]]
    for i in ids:
        assert on.count(i) == 1, i


@pytest.mark.parametrize("p", TP, ids=lambda p: p["id"])
def test_defaults_and_presets_are_valid_values(p):
    wizard._coerce(p, p["default"])                                        # the default passes its own validation
    if p["kind"] == "choice":
        assert p["default"] in p["choices"]
    for v in p.get("presets", []):
        wizard._coerce(p, v)                                               # a suggestion the page offers must be accepted
    assert p.get("help") and p.get("tool")


@pytest.mark.parametrize("p", [p for p in TP if p["kind"] != "path"], ids=lambda p: p["id"])
def test_the_config_default_equals_the_schema_default(p):
    m = re.search(r"\b%s\s*=\s*([^\n;/]+)" % re.escape(p["id"]), CONFIG)
    assert m, f"{p['id']} has no default in nextflow.config"
    raw = m.group(1).strip().strip("'\"")
    want = p["default"]
    if p["kind"] == "bool":
        assert raw == str(want).lower()
    elif p["kind"] in ("int", "float"):
        assert float(raw) == float(want)
    else:
        assert raw == str(want)


def test_the_groovy_fallbacks_equal_the_schema_defaults():
    """ToolArgs falls back to a default when a setting is missing; it must be the same one."""
    for p in TP:
        if p["kind"] != "int" and p["kind"] != "float":
            continue
        m = re.search(r"\bp\.%s\b[^,]*,\s*([0-9.]+)" % re.escape(p["id"]), GROOVY)
        if m:
            assert float(m.group(1)) == float(p["default"]), p["id"]


def test_free_text_cannot_carry_shell_characters_or_pipeline_owned_options():
    fx = wizard.PARAM_BY_ID["fastp_extra"]
    assert wizard._coerce(fx, "--trim_poly_x") == "--trim_poly_x"
    for bad in ("; rm -rf /", "--x $(whoami)", "a | b", "x`y`", "a && b", "'quoted'", "a\nb"):
        with pytest.raises(ValueError):
            wizard._coerce(fx, bad)
    for owned in ("-o /tmp/x", "--thread 99", "--json=x.json", "-i other.fq"):
        with pytest.raises(ValueError):
            wizard._coerce(fx, owned)
    with pytest.raises(ValueError):
        wizard._coerce(wizard.PARAM_BY_ID["host_extra"], "-t 99")
    with pytest.raises(ValueError):
        wizard._coerce(wizard.PARAM_BY_ID["fastp_adapter_seq"], "ACGT;ls")
    with pytest.raises(ValueError):
        wizard._coerce(wizard.PARAM_BY_ID["iqtree_model"], "GTR+G; ls")


def test_numbers_and_lists_are_bounded():
    for pid, bad in (("fastp_qual", 99), ("fastp_min_len", 5), ("call_min_af", 0.2), ("kraken_confidence", 2), ("tree_min_samples", 1)):
        with pytest.raises(ValueError):
            wizard._coerce(wizard.PARAM_BY_ID[pid], bad)
    for pid, bad in (("fastp_poly_g", "maybe"), ("mafft_mode", "x"), ("iqtree_bootstrap", "500"), ("treetime_reroot", "random")):
        with pytest.raises(ValueError):
            wizard._coerce(wizard.PARAM_BY_ID[pid], bad)


def test_settings_reach_nextflow_as_explicit_arguments():
    P = wizard.validate_params({"fastp_qual": 25, "fastp_adapters": "custom", "fastp_adapter_seq": "AGATCGG", "iqtree_model": "GTR+G",
                                "kraken_memory_mapping": True}, None)
    args = wizard.nf_args(P, str)
    for flag, val in (("--fastp_qual", "25"), ("--fastp_adapters", "custom"), ("--fastp_adapter_seq", "AGATCGG"), ("--iqtree_model", "GTR+G"),
                      ("--kraken_memory_mapping", "true"), ("--call_min_af", "0.5"), ("--mafft_mode", "auto")):
        assert args[args.index(flag) + 1] == val, flag
    assert "--fastp_extra" not in args                                      # blank text is not passed


def test_the_pages_schema_carries_presets_and_tool_names():
    got = {p["id"]: p for p in wizard.PARAMS}
    assert got["fastp_qual"]["presets"] and got["fastp_qual"]["tool"] == tool_params.FASTP
    assert got["fastp_adapters"]["kind"] == "choice"


def test_inconsistent_combinations_are_reported_before_the_run():
    out = setupcheck._Findings()
    P = wizard.validate_params({"fastp_adapters": "custom"}, None)
    setupcheck._tool_settings({}, P, "fastq", "pilot", out)
    assert [f["code"] for f in out.items if f["level"] == "error"] == ["adapter_missing"]
    out = setupcheck._Findings()
    P = wizard.validate_params({"iqtree_bootstrap": "0", "iqtree_alrt": "0", "fastp_min_len": 200}, None)
    setupcheck._tool_settings({}, P, "fastq", "pilot", out)
    assert {f["code"] for f in out.items} == {"no_support", "min_len_high"}
    out = setupcheck._Findings()
    setupcheck._tool_settings({}, wizard.validate_params({}, None), "fastq", "pilot", out)
    assert out.items == []                                                  # the defaults raise nothing


def test_a_blank_switch_is_off_and_a_page_with_every_optional_step_off_sends_settings_that_validate():
    """The page used to blank the on/off switches of steps that were off (run_antigen, nextclade_auto), which the server refused: 'must be on or off',
    so a quick test would not start. A blank switch now means off, and the page turns switches off instead of blanking them."""
    from genosuv import wizard
    P = wizard.validate_params({"run_antigen": "", "nextclade_auto": "", "run_treetime": None, "ref_protein": "", "nextclade_s": "", "nextclade_l": "", "assays": ""})
    assert P["run_antigen"] is False and P["nextclade_auto"] is False and P["run_treetime"] is False
    with pytest.raises(ValueError, match="on or off"):
        wizard.validate_params({"run_antigen": "maybe"})
    page = (Path(wizard.__file__).parent / "data" / "wizard.html").read_text(encoding="utf-8")
    assert "d&&d.kind==='bool'?false:''" in page
