"""Pangolin and CLASV adapters (G12), optional and default off.

The fixtures are HAND-WRITTEN from the Pangolin output documentation (https://cov-lineages.org/resources/pangolin/output.html,
read 2026-12-10), not real tool output: they prove the parser follows the documented column names, not that a real Pangolin run
parses. CLASV's prediction table is undocumented, so the only thing tested for it is that it refuses.
"""
import csv
import re
from pathlib import Path

import pytest

from genosuv import lineage_tools as L, metadata, pipeline_steps, stepmap, wizard
from genosuv.cli import main

REPO = Path(__file__).resolve().parent.parent
HEAD = ",".join(L.PANGOLIN_COLUMNS)
REPORT = HEAD + "\n" + "\n".join([
    "S1,B.1.1.7,0,0.0,,,,,PUSHER-v1.0,v4.0,0.1,v0.1,True,pass,Ambiguous_content:0.01,",
    "S2,BA.5.2,0,0.01,Omicron (BA.5-like),0.9,0.0,scorpio call,PUSHER-v1.0,v4.0,0.1,v0.1,True,pass,Ambiguous_content:0.02,",
    "S3,None,,0.9,,,,,PANGO-v1.0,v4.0,0.1,v0.1,False,fail,Ambiguous_content:0.9,seq_len:100",
]) + "\n"


def _report(tmp_path, text=REPORT):
    p = tmp_path / "lineage_report.csv"
    p.write_text(text, encoding="utf-8")
    return p


def test_the_documented_columns_are_read_by_name(tmp_path):
    rows = L.read_pangolin(_report(tmp_path))
    assert list(rows) == ["S1", "S2", "S3"] and rows["S2"]["scorpio_call"].startswith("Omicron")
    # a report with fewer columns still parses; one without taxon or lineage is refused
    assert L.read_pangolin(_report(tmp_path, "taxon,lineage\nA,B.1\n"))["A"]["lineage"] == "B.1"
    with pytest.raises(ValueError):
        L.read_pangolin(_report(tmp_path, "name,lineage\nA,B.1\n"))


def test_calls_use_the_nextclade_table_shape_and_no_call_is_blank(tmp_path):
    calls = {r["seqName"]: r for r in L.pangolin_calls(L.read_pangolin(_report(tmp_path)))}
    assert calls["S1"]["clade"] == "B.1.1.7" and calls["S3"]["clade"] == ""
    assert calls["S1"]["qc.overallStatus"] == ""             # Pangolin's QC is not mapped onto good/mediocre/bad
    assert calls["S3"]["pangolin_qc_status"] == "fail" and calls["S2"]["scorpio_call"].startswith("Omicron")


def test_nextclade_calls_win_and_pangolin_fills_the_rest(tmp_path):
    pang = L.pangolin_calls(L.read_pangolin(_report(tmp_path)))
    base = [{"seqName": "S1", "clade": "21K", "qc.overallStatus": "good"}, {"seqName": "S2", "clade": "", "qc.overallStatus": "bad"}]
    out = {r["seqName"]: r for r in L.merge_calls(pang, base)}
    assert out["S1"]["clade"] == "21K" and out["S2"]["clade"] == "BA.5.2" and "S3" in out


def test_cli_writes_the_table_the_sample_table_reads(tmp_path):
    out = tmp_path / "calls.tsv"
    assert main(["lineage-merge", "--pangolin", str(_report(tmp_path)), "--out", str(out)]) in (0, None)
    rows = metadata.read_rows(out)
    assert {r["seqName"]: r["clade"] for r in rows} == {"S1": "B.1.1.7", "S2": "BA.5.2", "S3": ""}


def test_missing_report_gives_a_header_only_table(tmp_path):
    out = tmp_path / "calls.tsv"
    main(["lineage-merge", "--pangolin", str(tmp_path / "none.csv"), "--out", str(out)])
    assert out.read_text(encoding="utf-8").startswith("seqName\tclade")


def test_clasv_is_refused_with_an_explanation(tmp_path, capsys):
    with pytest.raises(L.ClasvFormatUndocumented):
        L.read_clasv(tmp_path / "predictions.csv")
    rc = main(["lineage-merge", "--clasv", str(tmp_path), "--out", str(tmp_path / "o.tsv")])
    assert rc == 2 and "no documented column layout" in capsys.readouterr().err


def test_default_off_gates_are_wired_everywhere():
    main_nf = (REPO / "workflows" / "main.nf").read_text(encoding="utf-8")
    cfg = (REPO / "workflows" / "nextflow.config").read_text(encoding="utf-8")
    steps = {s["gate"]["param"]: s for s in pipeline_steps.STEPS if s.get("gate")}
    for gate, proc in (("run_pangolin", "PANGOLIN"), ("run_clasv", "CLASV")):
        assert wizard.PARAM_BY_ID[gate]["default"] is False and gate in steps
        assert re.search(r"\b%s\(" % proc, main_nf) and f"'{gate}'" in main_nf
        assert re.search(r"\b%s\s*=\s*false" % gate, cfg)
        assert proc in stepmap.PROCESS_STEP
    assert "sars-cov-2" in main_nf and "'lassa'" in main_nf          # the pathogen refusal
