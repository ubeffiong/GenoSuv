"""Analysis readiness, compartment/longitudinal iSNV tracking, federated aggregates.

These exist because the landscape review found that most unbuilt analyses are blocked by
fields nobody recorded, not by missing code - and a field not recorded today cannot be
recovered later. The tests pin the two properties that make the output honest: a blocked
analysis names the field it needs, and an aggregate release suppresses cells too small to be
safe rather than rounding them.
"""
from __future__ import annotations

import pytest

from genosuv import export, isnv, readiness
from genosuv.cli import main
from genosuv.metadata import read_tsv, write_tsv


def _rows(n=10, **extra):
    out = []
    for i in range(n):
        r = {"sample_id": f"S{i}", "lab_id": f"ATBU/LF/24/{i}", "result": "POSITIVE",
             "outcome": "Dead" if i % 3 else "Alive", "ct_gpc": 22 + i % 7, "age": 30,
             "state": "Bauchi", "lga": "Toro", "collection_date": "2024-01-15",
             "genome_status": "PASS", "lineage": "II"}
        r.update(extra)
        out.append(r)
    return out


# ---------------------------------------------------------------- readiness
def test_a_blocked_analysis_names_the_field_it_needs():
    rep = {r["analysis"]: r for r in readiness.report(_rows())}
    comp = rep["compartment analysis (persistence)"]
    assert comp["status"] == "BLOCKED" and comp["missing_entirely"] == "specimen_type"
    assert "record the specimen type" in comp["what_to_do"]


def test_an_available_analysis_is_ready_and_needs_no_action():
    rep = {r["analysis"]: r for r in readiness.report(_rows())}
    assert rep["genome recovery and QC"]["status"] == "READY"
    assert rep["genome recovery and QC"]["what_to_do"] == ""


def test_partial_coverage_is_not_reported_as_ready():
    rows = _rows(10)
    for r in rows[:3]:
        r["specimen_type"] = "blood"
    rep = {r["analysis"]: r for r in readiness.report(rows)}
    assert rep["compartment analysis (persistence)"]["status"] == "PARTIAL"
    assert rep["compartment analysis (persistence)"]["lowest_coverage"] == 0.3


def test_unknown_counts_as_not_recorded():
    """'Unknown' in a cell is an absent value, not a value."""
    rows = _rows(4, specimen_type="Unknown")
    rep = {r["analysis"]: r for r in readiness.report(rows)}
    assert rep["compartment analysis (persistence)"]["status"] == "BLOCKED"


def test_turnaround_is_blocked_without_a_sequencing_date():
    rep = {r["analysis"]: r for r in readiness.report(_rows())}
    t = rep["turnaround audit"]
    assert t["status"] in ("BLOCKED", "PARTIAL") and "sequencing_date" in t["missing_entirely"]
    assert "not derivable afterwards" in t["what_to_do"]


def test_readiness_command_writes_both_outputs(tmp_path):
    t = tmp_path / "t.tsv"
    write_tsv(_rows(), t)
    out = tmp_path / "o"
    assert main(["readiness", str(t), "--outdir", str(out)]) == 0
    rep = read_tsv(out / "analysis_readiness.tsv")
    assert rep and (out / "analysis_readiness.json").exists()
    assert {"READY", "PARTIAL", "BLOCKED"} & {r["status"] for r in rep}


# ---------------------------------------------------------------- compartment / longitudinal
def _isnv(sample, sites):
    return [{"sample": sample, "chrom": "S", "pos": p, "ref": "A", "alt": "G", "depth": 500,
             "alt_reads": 50, "alt_freq": f, "status": "PASS", "reason": ""} for p, f in sites]


def test_compartment_comparison_needs_two_samples_from_one_case():
    rows = {"S0": _isnv("S0", [(10, 0.1)])}
    table = [{"sample_id": "S0", "lab_id": "L/1", "specimen_type": "blood"}]
    comp, traj = isnv.compartment_tracking(rows, table)
    assert comp == [] and traj == []


def test_compartments_are_compared_when_recorded():
    rows = {"S0_blood": _isnv("S0_blood", [(10, 0.2), (20, 0.1)]),
            "S0_csf": _isnv("S0_csf", [(10, 0.9), (30, 0.4)])}
    table = [{"sample_id": "S0_blood", "lab_id": "L/1_a", "specimen_type": "blood"},
             {"sample_id": "S0_csf", "lab_id": "L/1_b", "specimen_type": "CSF"}]
    comp, traj = isnv.compartment_tracking(rows, table)
    assert len(comp) == 1 and comp[0]["comparison"] == "compartments"
    assert comp[0]["shared_isnvs"] == 1 and comp[0]["only_in_a"] == 1 and comp[0]["only_in_b"] == 1
    assert "hypothesis" in comp[0]["note"]
    assert len(traj) == 4


def test_repeat_samples_without_metadata_say_what_is_missing():
    """Repeat samples exist but nobody recorded what they are: the output must say so rather
    than comparing them as if the compartments were known."""
    rows = {"S0_a": _isnv("S0_a", [(10, 0.2)]), "S0_b": _isnv("S0_b", [(10, 0.3)])}
    table = [{"sample_id": "S0_a", "lab_id": "L/1_a"}, {"sample_id": "S0_b", "lab_id": "L/1_b"}]
    comp, _ = isnv.compartment_tracking(rows, table)
    assert comp and "neither compartment nor timepoint" in comp[0]["comparison"]


def test_timepoints_are_compared_when_compartments_are_identical():
    rows = {"S0_d3": _isnv("S0_d3", [(10, 0.2)]), "S0_d9": _isnv("S0_d9", [(10, 0.6)])}
    table = [{"sample_id": "S0_d3", "lab_id": "L/1_a", "specimen_type": "blood", "timepoint": "3"},
             {"sample_id": "S0_d9", "lab_id": "L/1_b", "specimen_type": "blood", "timepoint": "9"}]
    comp, _ = isnv.compartment_tracking(rows, table)
    assert comp[0]["comparison"] == "timepoints" and "ribavirin" in comp[0]["note"]


# ---------------------------------------------------------------- federated aggregates
def test_small_cells_are_suppressed_not_rounded():
    rows = _rows(12) + [dict(_rows(1)[0], sample_id="X", state="Ondo", lga="Owo")]
    agg, issues = export.federated_summary(rows, k=5)
    assert all(r["genomes"] >= 5 for r in agg)
    assert not any(r["state"] == "Ondo" for r in agg)
    assert any("suppressed" in i["issue"] for i in issues)


def test_no_identifiers_or_fine_dates_leave():
    rows = _rows(10)
    agg, _ = export.federated_summary(rows, k=5)
    blob = str(agg)
    assert "ATBU" not in blob and "2024-01-15" not in blob
    assert all(set(r) <= {"state", "season", "lineage", "ref_group", "genome_status", "genomes"}
               for r in agg)


def test_everything_suppressed_is_reported_rather_than_an_empty_file():
    agg, issues = export.federated_summary(_rows(3), k=5)
    assert agg == []
    assert any("nothing can be released" in i["issue"] for i in issues)
    assert any("coarser stratum" in i["detail"] for i in issues)


def test_federated_command_writes_aggregates_and_issues(tmp_path):
    t = tmp_path / "t.tsv"
    write_tsv(_rows(12), t)
    out = tmp_path / "o"
    assert main(["federated-summary", str(t), "--outdir", str(out)]) == 0
    assert read_tsv(out / "federated_summary.tsv")
    assert read_tsv(out / "federated_summary_issues.tsv")


# ---------------------------------------------------------------- schema
def test_the_new_metadata_fields_are_recognised():
    from genosuv import metadata
    headers = ["Laboratory Assigned Specimen ID", "Date Sequenced", "Specimen Type",
               "Host Species", "Latitude", "Longitude", "Final Diagnosis", "Follow-up Day",
               "Audiology", "Vaccination Status", "Treatment Centre", "PCR Result"]
    mapped = metadata.guess_mapping(headers)["mapping"]
    assert set(mapped.values()) >= {"sequencing_date", "specimen_type", "host_species", "latitude",
                                   "longitude", "differential_diagnosis", "timepoint",
                                   "hearing_loss", "vaccination_status", "collection_site"}


def test_offline_profile_exists_for_laptop_deployment():
    from pathlib import Path
    cfg = (Path(__file__).resolve().parent.parent / "workflows" / "nextflow.config").read_text(encoding="utf-8")
    assert "offline {" in cfg and "queueSize = 1" in cfg
    assert "--network=none" in cfg, "an offline profile must not reach the network mid-outbreak"
