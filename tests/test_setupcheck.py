"""Validation of a pipeline setup: what blocks a start, what only warns, and that the API enforces it.

Fixtures: the simulated BCL run from test_demux (a real run folder on disk), the repository's test data for
sheets, metadata, references and assay tables, and small files written per test.
"""
from __future__ import annotations

import json
import os
import threading
import urllib.error
import urllib.request
from http.server import ThreadingHTTPServer
from pathlib import Path

import pytest
from test_demux import _make_run

from genosuv import demo, setupcheck, web, wizard

DATA = Path(__file__).parent / "data"
OK_ENV = [{"id": "python", "label": "Python", "ok": True}, {"id": "numpy", "label": "numpy", "ok": True},
          {"id": "nextflow", "label": "Nextflow", "ok": True}]


def codes(findings, level=None):
    return {f["code"] for f in findings if level is None or f["level"] == level}


def errors(findings):
    return codes(findings, "error")


@pytest.fixture
def run(tmp_path):
    """A real (simulated) BCL run, a sheet and a metadata workbook whose IDs match."""
    root = tmp_path / "bcl"
    _make_run(root, False)
    demo.write_xlsx(tmp_path / "meta.xlsx", [["lab_id", "result", "state"]] + [[f"SYN/LF/24/S{i}", "POSITIVE", "Bauchi"] for i in range(5)])
    refs = tmp_path / "refs.fasta"
    refs.write_text(">A1|II|S\n" + "ACGT" * 200 + "\n>A2|II|L\n" + "ACGT" * 400 + "\n>A3|III|S\n" + "ACGT" * 200 + "\n>A4|III|L\n" + "ACGT" * 400 + "\n>A5|IV|S\n" + "ACGT" * 200 + "\n>A6|IV|L\n" + "ACGT" * 400 + "\n")
    (tmp_path / "runs").mkdir()
    return {"root": root, "sheet": root / "sheet.csv", "meta": tmp_path / "meta.xlsx", "refs": refs, "runs": tmp_path / "runs", "tmp": tmp_path}


def cfg_for(run, **kw):
    c = {"kind": "all", "mode": "full", "input_type": "bcl", "run_dir": str(run["root"]), "samplesheet": str(run["sheet"]),
         "metadata": str(run["meta"]), "refs": str(run["refs"]), "run_name": "r1", "params": {}}
    c.update(kw)
    return c


def check(run, cfg=None, **kw):
    kw.setdefault("env", OK_ENV)
    return setupcheck.check(cfg or cfg_for(run), run["runs"], **kw)


# ---------------------------------------------------------------- the baseline
def test_a_correct_setup_has_no_errors(run):
    f = check(run)
    assert not errors(f), [x for x in f if x["level"] == "error"]


def test_findings_are_ordered_errors_first_and_carry_a_step(run):
    f = check(run, cfg_for(run, refs="", run_dir=""))
    order = [x["level"] for x in f]
    assert order == sorted(order, key=["error", "warning", "info"].index)
    assert all(x["step"] and x["code"] and x["message"] for x in f)


# ---------------------------------------------------------------- settings
def test_each_bad_setting_is_reported_on_its_own_field(run):
    f = check(run, cfg_for(run, params={"min_depth": "abc", "isnv_min_af": 9, "lanes": "1;2", "nope": 1}))
    bad = {x["field"]: x for x in f if x["level"] == "error"}
    assert {"min_depth", "isnv_min_af", "lanes", "nope"} <= set(bad)
    assert bad["min_depth"]["step"] == "consensus" and bad["isnv_min_af"]["step"] == "isnv" and bad["lanes"]["step"] == "demux"


def test_a_path_setting_that_does_not_exist_is_an_error(run):
    f = check(run, cfg_for(run, params={"kraken_db": str(run["tmp"] / "nope")}))
    assert "bad_setting" in errors(f)


# ---------------------------------------------------------------- the run folder
def test_missing_run_folder_and_missing_path(run):
    assert "no_run_dir" in errors(check(run, cfg_for(run, run_dir="")))
    assert "run_dir_missing" in errors(check(run, cfg_for(run, run_dir=str(run["tmp"] / "gone"))))


def test_an_incomplete_run_copy_is_caught_before_the_split(run):
    """Was: a run copied or uploaded halfway failed hours into the split (or after the upload)."""
    cyc = sorted((run["root"] / "Data/Intensities/BaseCalls/L001").glob("*.bcl.bgzf"))
    cyc[7].unlink()
    f = check(run)
    assert "cycles_incomplete" in errors(f)
    msg = next(x["message"] for x in f if x["code"] == "cycles_incomplete")
    assert "51 of 52" in msg or "of 52" in msg
    # but the file check itself still runs: that is how you find out
    assert "cycles_incomplete" not in errors(check(run, cfg_for(run, kind="prepare", mode="check")))


def test_a_lane_without_its_index_files_is_an_error(run):
    (run["root"] / "Data/Intensities/BaseCalls/L001/s_1.filter").unlink()
    assert "lane_incomplete" in errors(check(run))


def test_a_run_not_marked_complete_is_a_warning(run):
    assert "run_not_marked_complete" in codes(check(run), "warning")
    (run["root"] / "RTAComplete.txt").write_text("done")
    assert "run_not_marked_complete" not in codes(check(run))


def test_a_folder_without_bcl_data_blocks_a_real_run_but_not_the_file_check(run):
    (run["root"] / "Data" / "Intensities" / "BaseCalls").rename(run["root"] / "Data" / "Intensities" / "elsewhere")
    assert "no_bcl" in errors(check(run))
    f = check(run, cfg_for(run, kind="prepare", mode="check"))
    assert "no_bcl" not in errors(f) and "no_bcl" in codes(f, "info")


# ---------------------------------------------------------------- sample sheet
def test_missing_or_unreadable_sheet(run):
    assert "no_samplesheet" in errors(check(run, cfg_for(run, samplesheet="")))
    assert "samplesheet_missing" in errors(check(run, cfg_for(run, samplesheet=str(run["tmp"] / "x.csv"))))


def test_duplicate_sample_ids_block_a_run_but_only_warn_in_check_mode(run):
    """Was: the second library overwrote the first one's FASTQ, silently dropping a sample."""
    run["sheet"].write_text(run["sheet"].read_text() + "S0,ACGTAC,TTGCAA\n")
    f = check(run)
    assert any(x["level"] == "error" and x["step"] == "sheet" and "duplicate" in x["message"].lower() for x in f), f
    c = check(run, cfg_for(run, kind="prepare", mode="check"))
    assert not errors(c) and "sheet_dup_sample_id" in codes(c, "warning")


def test_a_sheet_the_splitter_would_refuse_is_caught_here(run):
    """UMI cycles are refused by the open-source demultiplexer; find out now, not after the upload."""
    run["sheet"].write_text("[BCLConvert_Settings]\nOverrideCycles,U4Y16;I6;I6;Y20\n[BCLConvert_Data]\nSample_ID,Index,Index2\nS0,ACGTAC,TTGCAA\n")
    f = check(run)
    assert any(x["level"] == "error" and "UMI" in x["message"] for x in f), [x["message"] for x in f if x["level"] == "error"]


def test_a_cycle_mismatch_is_repaired_so_it_is_a_warning_unless_strict(run):
    run["sheet"].write_text("[BCLConvert_Settings]\nOverrideCycles,Y25;I6;I6;Y25\n[BCLConvert_Data]\nSample_ID,Index,Index2\nS0,ACGTAC,TTGCAA\n")
    assert "sheet_repaired" in codes(check(run), "warning")
    assert any(x["level"] == "error" and x["step"] == "sheet" for x in check(run, cfg_for(run, params={"strict_validation": True})))


def test_lanes_the_run_does_not_have(run):
    f = check(run, cfg_for(run, params={"lanes": "1,4"}))
    assert "lanes_missing" in errors(f)


# ---------------------------------------------------------------- metadata
def test_metadata_problems(run):
    assert "no_metadata" in errors(check(run, cfg_for(run, metadata="")))
    assert "metadata_missing" in errors(check(run, cfg_for(run, metadata=str(run["tmp"] / "no.xlsx"))))
    lock = run["tmp"] / "~$meta.xlsx"
    lock.write_bytes(b"x")
    assert "metadata_lock" in errors(check(run, cfg_for(run, metadata=str(lock))))
    demo.write_xlsx(run["tmp"] / "nocols.xlsx", [["foo", "bar"], ["1", "2"]])
    assert "metadata_columns" in errors(check(run, cfg_for(run, metadata=str(run["tmp"] / "nocols.xlsx"))))


def test_metadata_that_matches_no_sample_blocks_a_run_not_the_check(run):
    demo.write_xlsx(run["tmp"] / "other.xlsx", [["lab_id", "result"], ["SYN/LF/24/ZZ1", "POSITIVE"], ["SYN/LF/24/ZZ2", "NEGATIVE"]])
    c = cfg_for(run, metadata=str(run["tmp"] / "other.xlsx"))
    assert "no_id_match" in errors(check(run, c))
    assert "no_id_match" in codes(check(run, dict(c, kind="prepare", mode="check")), "warning")


def test_partial_id_overlap_is_a_warning_with_counts(run):
    demo.write_xlsx(run["tmp"] / "part.xlsx", [["lab_id", "result"], ["SYN/LF/24/S0", "POSITIVE"], ["SYN/LF/24/S1", "NEGATIVE"], ["SYN/LF/24/Q9", "NEGATIVE"]])
    f = check(run, cfg_for(run, metadata=str(run["tmp"] / "part.xlsx")))
    w = next(x for x in f if x["code"] == "id_mismatch")
    assert w["level"] == "warning" and "2 of 5 matched" in w["message"] and "have no metadata" in w["message"]


# ---------------------------------------------------------------- reference panel
def test_reference_panel_checks(run):
    assert "no_refs" in errors(check(run, cfg_for(run, refs="")))
    assert "refs_missing" in errors(check(run, cfg_for(run, refs=str(run["tmp"] / "nope.fa"))))
    assert "no_refs" not in errors(check(run, cfg_for(run, refs="", kind="prepare", mode="check")))
    empty = run["tmp"] / "e.fa"
    empty.write_text("")
    assert "refs_empty" in errors(check(run, cfg_for(run, refs=str(empty))))
    notfa = run["tmp"] / "n.fa"
    notfa.write_text("just some text\n")
    assert "refs_not_fasta" in errors(check(run, cfg_for(run, refs=str(notfa))))
    dup = run["tmp"] / "d.fa"
    dup.write_text(">A|II|S\nACGTACGTACGTACGTACGT\n>A|II|S\nACGTACGTACGTACGTACGT\n")
    assert "refs_duplicates" in errors(check(run, cfg_for(run, refs=str(dup))))
    prot = run["tmp"] / "p.fa"
    prot.write_text(">A|II|S\n" + "MKLVFFAEWDQPRSTVY" * 40 + "\n>B|II|L\n" + "MKLVFFAEWDQPRSTVY" * 40 + "\n")
    assert "refs_not_nucleotide" in errors(check(run, cfg_for(run, refs=str(prot))))


def test_reference_ids_must_carry_the_segment(run):
    plain = run["tmp"] / "plain.fa"
    plain.write_text(">one\n" + "ACGT" * 200 + "\n>two\n" + "ACGT" * 200 + "\n")
    assert "refs_ids" in errors(check(run, cfg_for(run, refs=str(plain))))
    only_s = run["tmp"] / "s.fa"
    only_s.write_text(">a|II|S\n" + "ACGT" * 200 + "\n>b|III|S\n" + "ACGT" * 200 + "\n")
    f = check(run, cfg_for(run, refs=str(only_s)))
    assert "refs_segment" in errors(f) and "no L" in next(x["message"] for x in f if x["code"] == "refs_segment")


# ---------------------------------------------------------------- splitting method
def test_basespace_needs_consent_and_the_cli(run, monkeypatch):
    c = cfg_for(run, params={"demux_method": "basespace"})
    assert "bs_consent" in errors(check(run, c))
    from genosuv import basespace
    monkeypatch.setattr(basespace, "find_bs", lambda *_: None)
    assert "bs_cli" in errors(check(run, cfg_for(run, params={"demux_method": "both", "bs_confirm": True})))
    monkeypatch.setattr(basespace, "find_bs", lambda *_: ["bs"])
    f = check(run, cfg_for(run, params={"demux_method": "basespace", "bs_confirm": True}))
    assert "bs_consent" not in errors(f) and "bs_cli" not in errors(f)
    assert "bs_sheet_location" not in errors(f)                    # the sheet is inside the run folder
    out_of = run["tmp"] / "sheet_elsewhere.csv"
    out_of.write_text(run["sheet"].read_text())
    assert "bs_sheet_location" in errors(check(run, cfg_for(run, samplesheet=str(out_of), params={"demux_method": "basespace", "bs_confirm": True})))


def test_workers_beyond_the_cpus_warn(run):
    f = check(run, cfg_for(run, params={"workers": 64}))
    assert "workers_cpu" in codes(f, "warning")


# ---------------------------------------------------------------- disk space
def test_not_enough_disk_space_blocks_a_full_run(run, monkeypatch):
    monkeypatch.setattr(wizard, "detect_run", lambda p: {"est_fastq_bytes": 160 * 10**9, "lanes": [1]})
    monkeypatch.setattr(wizard, "free_bytes", lambda p: 100 * 10**9)
    assert "disk_full" in errors(check(run))
    monkeypatch.setattr(wizard, "free_bytes", lambda p: 300 * 10**9)
    f = check(run)
    assert "disk_full" not in errors(f) and "disk_tight" in codes(f, "warning")
    monkeypatch.setattr(wizard, "free_bytes", lambda p: 900 * 10**9)
    assert not ({"disk_full", "disk_tight"} & codes(check(run)))
    # the quick test writes a fraction: no space finding
    assert not ({"disk_full", "disk_tight"} & codes(check(run, cfg_for(run, mode="pilot"))))


# ---------------------------------------------------------------- optional modules
def test_kraken_database_must_be_complete(run):
    d = run["tmp"] / "kdb"
    d.mkdir()
    (d / "hash.k2d").write_bytes(b"x")
    f = check(run, cfg_for(run, params={"kraken_db": str(d)}))
    assert "kraken_incomplete" in errors(f) and "opts.k2d" in next(x["message"] for x in f if x["code"] == "kraken_incomplete")
    for n in ("opts.k2d", "taxo.k2d"):
        (d / n).write_bytes(b"x")
    assert "kraken_incomplete" not in errors(check(run, cfg_for(run, params={"kraken_db": str(d)})))


def test_targets_and_negative_controls(run):
    t = run["tmp"] / "targets.txt"
    t.write_text("\n\n")
    d = run["tmp"] / "kdb"
    d.mkdir()
    for n in ("hash.k2d", "opts.k2d", "taxo.k2d"):
        (d / n).write_bytes(b"x")
    f = check(run, cfg_for(run, params={"kraken_db": str(d), "kraken_targets": str(t), "ntc_ids": "S0,NTC9"}))
    assert "targets_empty" in errors(f) and "ntc_unknown" in codes(f, "warning")
    assert "targets_no_db" in codes(check(run, cfg_for(run, params={"kraken_targets": str(t)})), "warning")


def test_host_reference_must_be_a_fasta(run):
    bad = run["tmp"] / "host.txt"
    bad.write_text("not fasta")
    assert "host_ref_not_fasta" in errors(check(run, cfg_for(run, params={"host_ref": str(bad)})))
    good = run["tmp"] / "host.fa"
    good.write_text(">chr1\nACGT\n")
    assert "host_ref_not_fasta" not in errors(check(run, cfg_for(run, params={"host_ref": str(good)})))


def test_assay_table_validation(run):
    ok = check(run, cfg_for(run, params={"assays": str(DATA / "assays.tsv")}))
    assert not {c for c in errors(ok) if c.startswith("assays")}
    bad = run["tmp"] / "bad.tsv"
    bad.write_text("assay\toligo\trole\tsegment\tsequence\nA\tF1\tX\tS\tACGTACGTACGTACGT\nA\tR1\tR\tS\tACGTXXXXACGTACGT\nA\tP1\tP\tS\tACG\n")
    f = check(run, cfg_for(run, params={"assays": str(bad)}))
    assert "assays_rows" in errors(f) and "3 oligo row(s)" in next(x["message"] for x in f if x["code"] == "assays_rows")
    nocol = run["tmp"] / "nocol.tsv"
    nocol.write_text("name\tseq\nA\tACGT\n")
    assert "assays_columns" in errors(check(run, cfg_for(run, params={"assays": str(nocol)})))


def test_reference_gpc_must_be_a_protein(run):
    dna = run["tmp"] / "gpc_dna.fa"
    dna.write_text(">gpc\n" + "ACGT" * 150 + "\n")
    assert "ref_protein_looks_dna" in codes(check(run, cfg_for(run, params={"ref_protein": str(dna)})), "warning")
    notprot = run["tmp"] / "gpc_bad.fa"
    notprot.write_text(">gpc\nMKLV123??\n")
    assert "ref_protein_not_protein" in errors(check(run, cfg_for(run, params={"ref_protein": str(notprot)})))
    assert not {c for c in errors(check(run, cfg_for(run, params={"ref_protein": str(DATA / "ref_gpc.faa")}))) if c.startswith("ref_protein")}


def test_nextclade_dataset_must_be_a_dataset(run):
    d = run["tmp"] / "nc"
    d.mkdir()
    assert "nextclade_s_incomplete" in errors(check(run, cfg_for(run, params={"nextclade_s": str(d)})))
    (d / "pathogen.json").write_text("{}")
    (d / "reference.fasta").write_text(">r\nACGT\n")
    assert "nextclade_s_incomplete" not in errors(check(run, cfg_for(run, params={"nextclade_s": str(d)})))


def test_treetime_without_dates_warns(run):
    f = check(run, cfg_for(run, params={"run_treetime": True}))
    assert "treetime_few_dates" in codes(f, "warning") or "treetime_no_dates" in codes(f, "warning")


def test_optional_settings_for_steps_that_do_not_apply_are_noted_not_failed(run):
    host = run["tmp"] / "host.fa"
    host.write_text(">chr1\nACGT\n")
    fa = run["tmp"] / "genomes"
    fa.mkdir()
    (fa / "g1.fasta").write_text(">g1|S\n" + "ACGT" * 100 + "\n")
    c = {"kind": "all", "mode": "full", "input_type": "fasta", "input_path": str(fa), "refs": str(run["refs"]), "run_name": "g", "params": {"host_ref": str(host)}}
    f = setupcheck.check(c, run["runs"], env=OK_ENV)
    assert "ignored_for_input" in codes(f, "info") and not errors(f)


# ---------------------------------------------------------------- FASTQ / FASTA input
def test_fastq_input_checks(run, tmp_path):
    base = {"kind": "all", "mode": "full", "input_type": "fastq", "refs": str(run["refs"]), "run_name": "q", "params": {}}
    assert "no_input_path" in errors(setupcheck.check(dict(base, input_path=""), run["runs"], env=OK_ENV))
    assert "input_missing" in errors(setupcheck.check(dict(base, input_path=str(tmp_path / "gone")), run["runs"], env=OK_ENV))
    nothing = tmp_path / "nothing"
    nothing.mkdir()
    assert "no_samples" in errors(setupcheck.check(dict(base, input_path=str(nothing)), run["runs"], env=OK_ENV))
    fq = tmp_path / "fq"
    fq.mkdir()
    (fq / "A_R1.fastq").write_text("@r\nACGT\n+\nIIII\n")
    (fq / "A_R2.fastq").write_text("")
    assert "empty_files" in errors(setupcheck.check(dict(base, input_path=str(fq)), run["runs"], env=OK_ENV))
    (fq / "A_R2.fastq").write_text("@r\nACGT\n+\nIIII\n")
    assert not errors(setupcheck.check(dict(base, input_path=str(fq)), run["runs"], env=OK_ENV))


def test_the_quick_test_does_not_apply_to_reads(run, tmp_path):
    fq = tmp_path / "fq"
    fq.mkdir()
    (fq / "A_R1.fastq").write_text("@r\nACGT\n+\nIIII\n")
    (fq / "A_R2.fastq").write_text("@r\nACGT\n+\nIIII\n")
    f = setupcheck.check({"kind": "all", "mode": "pilot", "input_type": "fastq", "input_path": str(fq), "refs": str(run["refs"]), "params": {}}, run["runs"], env=OK_ENV)
    assert "pilot_unused" in codes(f, "info") and not errors(f)


def test_data_type_auto_with_mixed_files(run, tmp_path):
    d = tmp_path / "mixed"
    d.mkdir()
    (d / "a.fastq").write_text("@r\nACGT\n+\nIIII\n")
    (d / "b.fasta").write_text(">b\nACGT\n")
    f = setupcheck.check({"kind": "prepare", "mode": "check", "input_type": "auto", "input_path": str(d), "params": {}}, run["runs"], env=OK_ENV)
    assert "data_type" in errors(f)


# ---------------------------------------------------------------- run name and the computer
def test_run_name_rules(run):
    assert "name_running" in errors(setupcheck.check(cfg_for(run, run_name="busy"), run["runs"], running=["busy"], env=OK_ENV))
    (run["runs"] / "r1").mkdir()
    (run["runs"] / "r1" / "x.txt").write_text("old")
    assert "name_exists" in codes(check(run), "warning")
    assert "name_adjusted" in codes(check(run, cfg_for(run, run_name="my run/1")), "info")
    assert "name_default" in codes(check(run, cfg_for(run, run_name="")), "info")


def test_missing_tools_block_a_real_run_but_not_the_file_check(run):
    env = OK_ENV[:2] + [{"id": "nextflow", "label": "Nextflow", "ok": False, "detail": "not installed", "fix": "setup_nextflow"},
                        {"id": "docker", "label": "Docker", "ok": False, "optional": True, "detail": "x"}]
    f = check(run, env=env)
    assert "env_nextflow" in errors(f) and "env_docker" not in errors(f)
    assert "env_nextflow" not in errors(check(run, cfg_for(run, kind="prepare", mode="check"), env=env))
    assert "env_python" in errors(check(run, cfg_for(run, kind="prepare", mode="check"), env=[{"id": "python", "label": "Python", "ok": False, "detail": "3.8"}]))


@pytest.mark.skipif(os.name != "nt", reason="network shares and WSL are Windows concerns")
def test_network_share_and_onedrive_paths(run):
    f = check(run, cfg_for(run, refs=r"\\server\share\refs.fasta"))
    assert "unc_path" in errors(f)
    f = check(run, cfg_for(run, params={}), )
    assert not {"unc_path"} & errors(f)


# ---------------------------------------------------------------- robustness
def test_a_check_that_crashes_is_reported_not_raised(run, monkeypatch):
    monkeypatch.setattr(setupcheck, "_refs", lambda *a, **k: (_ for _ in ()).throw(RuntimeError("boom")))
    f = check(run)                                           # must not raise
    assert "unchecked" in codes(f, "warning") and "boom" in next(x["message"] for x in f if x["code"] == "unchecked")
    assert not errors(f)


def test_garbage_input_never_raises(run):
    for bad in ({}, {"params": None}, {"mode": "zzz", "input_type": "??"}, {"input_type": "bcl", "run_dir": 5}, {"params": {"min_depth": [1]}}):
        setupcheck.check(bad, run["runs"], env=None)


def test_enforce_raises_with_the_findings(run):
    with pytest.raises(setupcheck.SetupError) as ei:
        setupcheck.enforce(cfg_for(run, refs=""), run["runs"], env=OK_ENV)
    assert any(f["code"] == "no_refs" for f in ei.value.findings)
    assert "reference" in str(ei.value).lower()
    assert setupcheck.enforce(cfg_for(run), run["runs"], env=OK_ENV) is not None
    assert setupcheck.summarise([{"level": "error"}, {"level": "warning"}, {"level": "info"}]) == {"errors": 1, "warnings": 1, "info": 1, "ok": False}


def test_expensive_parses_are_cached_by_mtime(run):
    import time
    setupcheck._CACHE.clear()
    t0 = time.time()
    check(run)
    n = len(setupcheck._CACHE)
    check(run)
    assert len(setupcheck._CACHE) == n and n > 0
    run["refs"].write_text(run["refs"].read_text() + ">A7|II|S\n" + "ACGT" * 200 + "\n")      # a changed file is read again
    check(run)
    assert len(setupcheck._CACHE) > n


# ---------------------------------------------------------------- the API enforces the same checks
def _server(tmp_path):
    srv = ThreadingHTTPServer(("127.0.0.1", 0), web.make_handler(tmp_path))
    srv.no_token = True
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    return srv, f"http://127.0.0.1:{srv.server_address[1]}"


def _post(base, path, body):
    req = urllib.request.Request(base + path, data=json.dumps(body).encode(), method="POST", headers={"Content-Type": "application/json"})
    try:
        r = urllib.request.urlopen(req)
        return r.status, json.loads(r.read())
    except urllib.error.HTTPError as e:
        return e.code, json.loads(e.read())


def test_validate_endpoint_and_start_refusal(run, tmp_path):
    srv, base = _server(tmp_path / "srv")
    try:
        code, j = _post(base, "/api/validate", dict(cfg_for(run, refs=""), env=False))
        assert code == 200 and j["errors"] >= 1 and not j["ok"]
        assert any(f["code"] == "no_refs" and f["step"] == "refs" for f in j["findings"])
        code, j = _post(base, "/api/start", cfg_for(run, refs=""))
        assert code == 400 and "reference" in j["error"].lower()
        assert any(f["code"] == "no_refs" for f in j["findings"]), "the refusal carries the findings"
        # a missing sample sheet cannot be started through the API either
        code, j = _post(base, "/api/start", cfg_for(run, samplesheet=""))
        assert code == 400 and any(f["code"] == "no_samplesheet" for f in j["findings"])
    finally:
        srv.shutdown()


def test_online_only_run_files_are_an_error_before_the_run(run, monkeypatch):
    """The OneDrive placeholder problem is caught when the run is chosen, not hours into the split."""
    from genosuv import paths
    monkeypatch.setattr(paths, "is_online_only", lambda p: str(p).endswith(".bcl.bgzf"))
    f = check(run)
    assert "online_only" in errors(f)
    msg = next(x for x in f if x["code"] == "online_only")
    assert "Always keep on this device" in msg["fix"] and msg["field"] == "run_dir"
    assert "online_only" not in errors(check(run, cfg_for(run, kind="prepare", mode="check")))


def test_a_check_that_timed_out_warns_and_does_not_block_the_start(tmp_path):
    """WSL waking up is not proof that Nextflow is missing: the start is not refused, the person is told to re-check."""
    from genosuv import setupcheck
    out = setupcheck._Findings()
    env = [{"id": "nextflow", "label": "Nextflow + Java (workflow engine)", "ok": False, "detail": "timed out after 25s: wsl", "fix": "setup_nextflow"},
           {"id": "docker", "label": "Docker", "ok": False, "detail": "not running", "fix": ""}]
    setupcheck._computer({}, "pilot", "bcl", env, [], out)
    by = {f["code"]: f["level"] for f in out.items}
    assert by["env_nextflow_slow"] == "warning" and "env_nextflow" not in by
    assert by["env_docker"] == "error"                                        # a tool that answered "not running" still blocks
