"""run-yield: says whether a run had enough reads and enough virus to expect whole genomes, from counts only."""
import json

from genosuv import runyield


def _rows(spec):
    """spec: [(total, mapped, best_breadth10X_S)]"""
    return [{"sample": f"x{i}", "total_reads": str(t), "mapped_reads": str(m), "breadth_10X_REF|S": str(b), "breadth_10X_REF2|L": "0"} for i, (t, m, b) in enumerate(spec)]


def test_a_thin_run_is_called_thin_and_says_what_follows():
    out = runyield.assess(_rows([(8000, 0, 0.0)] * 9 + [(26000, 580, 0.5)]))
    assert out["status"] == "ok" and out["verdict"] == "low_yield_and_little_virus"
    assert out["samples_below_min_reads"] == 10 and out["samples_with_virus"] == 1 and out["samples_near_whole_genome"] == 0
    text = " ".join(out["sentences"])
    assert "reflects the data, not the pipeline" in text and "defaults" in out["defaults_note"]


def test_a_healthy_run_is_ok_and_adds_no_warning():
    out = runyield.assess(_rows([(2_000_000, 600_000, 0.97)] * 6))
    assert out["verdict"] == "ok" and out["samples_near_whole_genome"] == 6
    assert not any("not the pipeline" in s for s in out["sentences"])


def test_each_failure_mode_is_named_separately():
    assert runyield.assess(_rows([(5000, 4000, 0.2)] * 4))["verdict"] == "low_yield"          # few reads, but mostly virus
    assert runyield.assess(_rows([(5_000_000, 100, 0.0)] * 4))["verdict"] == "little_virus"  # many reads, no virus


def test_thresholds_are_arguments_not_constants():
    rows = _rows([(50_000, 40_000, 0.4)] * 4)
    assert runyield.assess(rows)["verdict"] == "low_yield"
    assert runyield.assess(rows, min_reads=10_000)["verdict"] == "ok"


def test_no_data_is_not_assessed_not_ok():
    assert runyield.assess([])["status"] == "not_assessed"


def test_output_carries_counts_only(tmp_path):
    d = tmp_path / "res" / "11_summary"
    d.mkdir(parents=True)
    rows = _rows([(1000, 0, 0.0)] * 3)
    cols = list(rows[0])
    (d / "mapstats_all.tsv").write_text("\t".join(cols) + "\n" + "\n".join("\t".join(r[c] for c in cols) for r in rows) + "\n", encoding="utf-8")
    out = runyield.run(tmp_path / "res")
    written = (d / "run_yield.json").read_text(encoding="utf-8")
    assert json.loads(written)["n_samples"] == 3 and "x0" not in written and "x0" not in json.dumps(out)


def test_cli_exit_codes_and_registration(tmp_path, capsys):
    from genosuv import cli
    assert cli.main(["run-yield", str(tmp_path)]) == 1          # nothing to read
    d = tmp_path / "11_summary"
    d.mkdir()
    rows = _rows([(1000, 0, 0.0)] * 3)
    cols = list(rows[0])
    (d / "mapstats_all.tsv").write_text("\t".join(cols) + "\n" + "\n".join("\t".join(r[c] for c in cols) for r in rows) + "\n", encoding="utf-8")
    assert cli.main(["run-yield", str(tmp_path), "--no-write"]) == 2   # thin run
    assert "samples" in capsys.readouterr().out
