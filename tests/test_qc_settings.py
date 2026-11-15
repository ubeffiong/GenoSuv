"""Settings for the 'Genome QC & lineage' step: completeness cut-offs, the lineage gate and the k-mer size are user settings, validated before a run."""
import pytest

from genosuv import cli, genomes, pipeline_steps, setupcheck, tool_params
from genosuv.seqio import write_fasta

S400, L700 = "ACGT" * 850, "ACGT" * 1800            # 3400 and 7200 bases: the Lassa profile's expected S and L lengths


def _rows(frac_s, frac_l=1.0):
    def cut(seq, f):
        n = int(len(seq) * f)
        return seq[:n] + "N" * (len(seq) - n)
    return genomes.consensus_qc({"A|S": cut(S400, frac_s), "A|L": cut(L700, frac_l)})


def test_the_step_now_has_its_own_settings():
    st = next(s for s in pipeline_steps.STEPS if s["id"] == "qcgenome")
    assert {"qc_pass_frac", "qc_partial_frac", "lineage_min_completeness", "lineage_k"} <= set(st["params"])
    ids = {p["id"] for p in tool_params.TOOL_PARAMS}
    assert {"qc_pass_frac", "qc_partial_frac", "lineage_min_completeness", "lineage_k"} <= ids


def test_blank_cutoffs_keep_the_profile_values_and_overrides_move_the_status():
    base = {r["segment"]: r["status"] for r in _rows(0.80)}
    assert base["S"] == "PARTIAL"                                                   # 0.80 is between the Lassa 0.70 and 0.90
    eighty = {"A|S": S400[:2720] + "N" * 680}
    assert {r["segment"]: r["status"] for r in genomes.consensus_qc(eighty, pass_frac=0.75)}["S"] == "PASS"
    assert {r["segment"]: r["status"] for r in genomes.consensus_qc(eighty, partial_frac=0.85, pass_frac=0.9)}["S"] == "FAIL"      # below the raised PARTIAL cut-off


def test_partial_above_pass_is_refused():
    with pytest.raises(ValueError, match="cannot be higher"):
        genomes.consensus_qc({"A|S": S400}, pass_frac=0.8, partial_frac=0.9)


def test_the_command_accepts_the_cutoffs_and_rejects_nonsense(tmp_path):
    fa = tmp_path / "c.fasta"
    write_fasta({"A|S": S400[:2720] + "N" * 680}, str(fa))
    out = tmp_path / "qc.tsv"
    cli.main(["consensus-qc", str(fa), "--out", str(out), "--pass-frac", "0.75", "--partial-frac", "0.5"])
    assert "\tPASS\t" in out.read_text()                                               # 80% called is PASS once the cut-off is 0.75
    with pytest.raises(SystemExit, match="must be above 0"):
        cli.main(["consensus-qc", str(fa), "--out", str(out), "--pass-frac", "1.5"])
    with pytest.raises(SystemExit, match="cannot be higher"):
        cli.main(["consensus-qc", str(fa), "--out", str(out), "--pass-frac", "0.6", "--partial-frac", "0.8"])


class Out:
    def __init__(self):
        self.items = []

    def err(self, step, code, msg, fix="", field=""):
        self.items.append(("error", code))

    def warn(self, step, code, msg, fix="", field=""):
        self.items.append(("warn", code))

    def info(self, step, code, msg, fix="", field=""):
        self.items.append(("info", code))


def _check(**params):
    out = Out()
    setupcheck._tool_settings({}, dict(params), "fastq", "full", out)
    return out.items


def test_the_setup_check_catches_a_partial_cutoff_above_the_pass_cutoff():
    assert ("error", "qc_cutoffs_order") in _check(qc_pass_frac="0.8", qc_partial_frac="0.9")
    assert ("error", "qc_cutoffs_order") in _check(qc_partial_frac="0.95")          # above the profile's own 0.90 PASS
    assert ("error", "qc_cutoffs_order") not in _check()                            # blanks keep the profile values
    assert ("warn", "qc_pass_low") in _check(qc_pass_frac="0.4", qc_partial_frac="0.2")


def test_the_nextflow_side_passes_only_what_is_set():
    import pathlib
    g = (pathlib.Path(cli.__file__).parent.parent / "workflows" / "lib" / "ToolArgs.groovy").read_text(encoding="utf-8")
    assert "static String genomeQc" in g and "--pass-frac" in g and "--partial-frac" in g and "static String lineage" in g
    nf = (pathlib.Path(cli.__file__).parent.parent / "workflows" / "modules" / "processes.nf").read_text(encoding="utf-8")
    assert "ToolArgs.genomeQc(params)" in nf and "ToolArgs.lineage(params)" in nf and "${params.lineage_min_completeness}" not in nf
    cfg = (pathlib.Path(cli.__file__).parent.parent / "workflows" / "nextflow.config").read_text(encoding="utf-8")
    for k in ("qc_pass_frac", "qc_partial_frac", "lineage_k", "lineage_min_completeness"):
        assert any(line.strip().startswith(k + " =") for line in cfg.splitlines()), k
