"""Gene-partitioned lineage calling, vaccine/antibody match surveillance, and FHIR export.

Each of these addresses a documented gap: a whole-segment lineage call is unreliable where the
segment recombines, there was no way to compare circulating GPC against a vaccine immunogen,
and genomic results had no route back into a patient record.

The tests concentrate on refusals and on what must not be claimed, because that is where these
tools can do harm: a lineage reported from an uncurated panel, an empty escape table read as
"no escape", or a bundle silently attached to the wrong patient.
"""
from __future__ import annotations

import json
import random

import pytest

from genosuv import fhir, lineagecall, vaccinematch
from genosuv.cli import main
from genosuv.metadata import read_tsv, write_tsv
from genosuv.seqio import read_fasta, write_fasta

AA = "ACDEFGHIKLMNPQRSTVWY"


# ---------------------------------------------------------------- panel curation
def test_nextclade_annotation_leaves_uncalled_references_out(tmp_path):
    """A reference with a guessed lineage poisons every comparison that uses the panel."""
    panel = {"AC1|SG1|S": "ACGT" * 800, "AC2|SG1|S": "ACGT" * 800, "AC3|SG2|S": "ACGT" * 800}
    nc = {"AC1|SG1|S": "II", "AC2|SG1|S": "II"}
    rows, report = lineagecall.annotation_from_nextclade(panel, nc)
    assert len(rows) == 2 and report["unannotated"] == 1
    assert report["missing"][0]["accession"] == "AC3"
    assert report["curated_labels"] == 2


def test_annotation_reports_when_labels_are_not_lineage_designations():
    panel = {"AC1|SG1|S": "ACGT" * 800}
    rows, report = lineagecall.annotation_from_nextclade(panel, {"AC1|SG1|S": "2g"})
    assert report["curated_labels"] == 0
    assert "must be checked" in report["note"]


def test_curate_panel_command_writes_an_annotation_and_a_coverage_summary(tmp_path):
    write_fasta({"AC1|SG1|S": "ACGT" * 800, "AC2|SG2|S": "ACGT" * 800}, tmp_path / "panel.fasta")
    (tmp_path / "nc.tsv").write_text("seqName\tclade\tqc.overallStatus\nAC1|SG1|S\tII\tgood\n",
                                     encoding="utf-8")
    out = tmp_path / "out"
    assert main(["curate-panel", str(tmp_path / "panel.fasta"), "--nextclade", str(tmp_path / "nc.tsv"),
                 "--outdir", str(out)]) == 0
    assert len(read_tsv(out / "panel_annotation.tsv")) == 1
    rep = json.loads((out / "panel_annotation_report.json").read_text(encoding="utf-8"))
    assert rep["unannotated"] == 1


def test_nextclade_rows_failing_qc_are_not_used():
    nc_file = "seqName\tclade\tqc.overallStatus\nA\tII\tbad\nB\tIII\tgood\n"
    import io as _io
    import csv
    rows = {r["seqName"]: r for r in csv.DictReader(_io.StringIO(nc_file), delimiter="\t")}
    assert set(rows) == {"A", "B"}
    # the reader drops the bad one
    import tempfile
    from pathlib import Path as P
    p = P(tempfile.mkdtemp()) / "nc.tsv"
    p.write_text(nc_file, encoding="utf-8")
    assert lineagecall.read_nextclade(p) == {"B": "III"}


# ---------------------------------------------------------------- region-wise calling
@pytest.fixture(scope="module")
def recombinant_set():
    rnd = random.Random(4)
    s2 = "".join(rnd.choice("ACGT") for _ in range(3400))
    s3 = "".join(rnd.choice("ACGT") if rnd.random() < 0.2 else c for c in s2)

    def mut(x, f):
        return "".join(rnd.choice("ACGT") if rnd.random() < f else c for c in x)

    refs = {"AC1|II|S": mut(s2, .01), "AC2|II|S": mut(s2, .01),
            "AC3|III|S": mut(s3, .01), "AC4|III|S": mut(s3, .01)}
    samples = {"PURE|S": mut(s2, .01), "RECOMB|S": mut(s2, .01)[:1700] + mut(s3, .01)[1700:]}
    regions = [("GPC", "S", 1, 1500), ("NP", "S", 1701, 3400)]
    return refs, samples, regions


def test_a_recombinant_is_flagged_and_its_whole_segment_label_withdrawn(recombinant_set):
    """The documented clinical problem: NP from one lineage and GPC from another, where a single
    S-segment label would be reported as the lineage."""
    refs, samples, regions = recombinant_set
    rows = lineagecall.gene_calls(samples, refs, regions)
    disc = {d["sample_id"]: d for d in lineagecall.discordance(rows)}
    assert disc["PURE"]["verdict"] == "concordant"
    assert disc["RECOMB"]["verdict"] == "putative_recombinant"
    act = {r["sample_id"]: r for r in lineagecall.actionable_call(rows, curated=True)}
    assert "GPC lineage = II" in act["RECOMB"]["clinical_call"]
    assert "withdrawn" in act["RECOMB"]["action"]
    assert "match antibody panels" in act["PURE"]["action"]


def test_window_profile_needs_no_gene_annotation(recombinant_set):
    """The panel has no annotation, so the discordance signal must be visible without one."""
    refs, samples, _ = recombinant_set
    win = lineagecall.window_profile(samples, refs, window=600, step=300)
    labels = {r["label"] for r in win if r["genome"] == "RECOMB|S" and r["label"]}
    assert labels == {"II", "III"}, labels
    pure = {r["label"] for r in win if r["genome"] == "PURE|S" and r["label"]}
    assert pure == {"II"}


def test_calls_from_an_uncurated_panel_are_not_presented_as_lineages(recombinant_set):
    refs, samples, regions = recombinant_set
    group_refs = {k.replace("|II|", "|SG1|").replace("|III|", "|SG2|"): v for k, v in refs.items()}
    rows = lineagecall.gene_calls(samples, group_refs, regions)
    act = lineagecall.actionable_call(rows, curated=False)
    assert all("NOT a lineage" in r["clinical_call"] for r in act)
    assert all(r["caveat"] for r in act)


def test_regions_with_too_few_called_bases_are_not_called(recombinant_set):
    refs, _, regions = recombinant_set
    masked = {"MASKED|S": "N" * 3400}
    rows = lineagecall.gene_calls(masked, refs, regions)
    assert rows and all(r["label"] == "" for r in rows)
    assert all(r["flag"] == "too_few_called_bases" for r in rows)


def test_read_regions_refuses_an_empty_table(tmp_path):
    (tmp_path / "r.tsv").write_text("name\tsegment\tstart\tend\n", encoding="utf-8")
    with pytest.raises(ValueError, match="no usable regions"):
        lineagecall.read_regions(tmp_path / "r.tsv")


# ---------------------------------------------------------------- vaccine match
@pytest.fixture
def immunogen():
    rnd = random.Random(9)
    return "".join(rnd.choice(AA) for _ in range(300))


def test_no_contact_table_means_escape_was_not_assessed(immunogen):
    """An empty escape table must read as 'not assessed', never as 'no escape found'."""
    rows = vaccinematch.match_report({"S1": immunogen}, {"imm": {"seq": immunogen, "source": "test"}}, [])
    assert rows[0]["contact_sites_changed"] == 0
    assert "NOT assessed" in rows[0]["interpretation"]


def test_a_changed_contact_residue_is_reported_with_the_antibody(immunogen):
    sample = list(immunogen)
    sample[75] = "W" if immunogen[75] != "W" else "Y"
    contacts = [{"antibody": "mAb_x", "position": 76, "wildtype": immunogen[75], "note": "", "source": "t"}]
    rows = vaccinematch.match_report({"S1": "".join(sample)},
                                     {"imm": {"seq": immunogen, "source": "t"}}, contacts)
    assert rows[0]["contact_sites_changed"] == 1
    assert rows[0]["antibodies_affected"] == "mAb_x"
    assert "flag for binding confirmation" in rows[0]["interpretation"]


def test_a_position_not_covered_by_the_genome_is_unknown_not_wildtype(immunogen):
    sample = immunogen[:50] + "X" * 10 + immunogen[60:]
    contacts = [{"antibody": "mAb_x", "position": 55, "wildtype": immunogen[54], "note": "", "source": "t"}]
    rows = vaccinematch.match_report({"S1": sample}, {"imm": {"seq": immunogen, "source": "t"}}, contacts)
    assert rows[0]["contact_sites_not_covered"] == 1 and rows[0]["contact_sites_changed"] == 0


def test_numbering_disagreement_between_table_and_immunogen_is_caught(immunogen):
    """If the table's wild-type residue is not what the immunogen has at that position, the
    numbering does not match and no call below it can be trusted."""
    wrong = "W" if immunogen[75] != "W" else "Y"
    contacts = [{"antibody": "mAb_x", "position": 76, "wildtype": wrong, "note": "", "source": "t"}]
    rows = vaccinematch.match_report({"S1": immunogen}, {"imm": {"seq": immunogen, "source": "t"}}, contacts)
    assert rows[0]["wildtype_disagreements"] == 1
    assert "same numbering" in rows[0]["interpretation"]


def test_alerts_need_enough_genomes_to_mean_anything(immunogen):
    idx = [{"immunogen": "imm", "state": "Ondo", "season": "2024/25", "genomes": 2,
            "share_with_a_changed_contact_residue": 1.0},
           {"immunogen": "imm", "state": "Bauchi", "season": "2024/25", "genomes": 10,
            "share_with_a_changed_contact_residue": 0.4}]
    al = vaccinematch.alerts([], idx, min_share=0.25, min_genomes=5)
    assert len(al) == 1 and al[0]["place"] == "Bauchi"


def test_match_rows_carry_the_immunogen_source_and_a_caveat(immunogen):
    rows = vaccinematch.match_report({"S1": immunogen}, {"imm": {"seq": immunogen, "source": "CEPI v2"}}, [])
    assert rows[0]["immunogen_source"] == "CEPI v2"
    assert "neutralisation" in rows[0]["caveat"]


def test_vaccine_match_command_refuses_without_immunogens(tmp_path, immunogen):
    write_fasta({"S1|S": immunogen}, tmp_path / "p.faa")
    (tmp_path / "empty.tsv").write_text("name\tprotein_sequence\n", encoding="utf-8")
    with pytest.raises(SystemExit, match="no immunogen"):
        main(["vaccine-match", str(tmp_path / "p.faa"), "--immunogens", str(tmp_path / "empty.tsv"),
              "--outdir", str(tmp_path / "o")])


# ---------------------------------------------------------------- FHIR
def _table(n=4):
    return [{"sample_id": f"S{i}", "lab_id": f"ATBU/LF/24/{i}", "genome_status": "PASS",
             "completeness_S": 0.95, "completeness_L": 0.88, "lineage": "II",
             "lineage_source": "nextclade", "cluster": "C001", "assay_risk": "NONE",
             "collection_date": "2024-01-15", "sequencing_date": "2024-02-01"} for i in range(n)]


def test_bundle_has_no_patient_resource_and_references_by_identifier():
    """Inventing demographics would create a second, divergent record of a person."""
    doc = fhir.bundle(_table())
    types = {e["resource"]["resourceType"] for e in doc["entry"]}
    assert "Patient" not in types
    assert {"Specimen", "Observation", "MolecularSequence"} <= types
    subj = doc["entry"][0]["resource"]["subject"]["reference"]
    assert subj.startswith("Patient?identifier=")


def test_patient_ids_are_used_when_supplied():
    doc = fhir.bundle(_table(1), patient_ids={"ATBU/LF/24/0": "pat-123"})
    assert doc["entry"][0]["resource"]["subject"]["reference"] == "Patient/pat-123"
    assert doc["_genosuv"]["subjects_without_a_patient_id"] == 0


def test_sequences_are_only_included_on_request():
    seqs = {"S0|S": "ACGT" * 10}
    doc = fhir.bundle(_table(1), sequences=seqs, include_sequences=False)
    ms = [e["resource"] for e in doc["entry"] if e["resource"]["resourceType"] == "MolecularSequence"]
    assert ms and all("observedSeq" not in m for m in ms)
    doc2 = fhir.bundle(_table(1), sequences=seqs, include_sequences=True)
    ms2 = [e["resource"] for e in doc2["entry"] if e["resource"]["resourceType"] == "MolecularSequence"]
    assert any(m.get("observedSeq") for m in ms2)


def test_cli_refuses_to_include_sequences_without_confirmation(tmp_path):
    t = tmp_path / "t.tsv"
    write_tsv(_table(2), t)
    with pytest.raises(SystemExit, match="data-governance"):
        main(["fhir-export", str(t), "--outdir", str(tmp_path / "o"), "--include-sequences",
              "--confirm-internal"])


def test_fhir_export_is_refused_without_the_internal_confirmation(tmp_path):
    """The bundle carries lab ids, exact dates and patient references: it is identifiable, so it
    needs the same explicit confirmation as the SORMAS and DHIS2 exports."""
    t = tmp_path / "t.tsv"
    write_tsv(_table(2), t)
    with pytest.raises(SystemExit, match="identifiable"):
        main(["fhir-export", str(t), "--outdir", str(tmp_path / "o")])
    assert not (tmp_path / "o" / "fhir_bundle.json").exists()


def test_s_and_l_completeness_observations_have_distinct_ids():
    """Was: both segments produced the same resource id, which a server rejects or resolves by
    overwriting the first."""
    rows = [dict(r, completeness_S="0.90", completeness_L="0.80") for r in _table(1)]
    doc = fhir.bundle(rows)
    ids = [e["resource"]["id"] for e in doc["entry"]]
    assert len(ids) == len(set(ids))
    assert not [i for i in fhir.validate_bundle(doc) if i["level"] == "error"]


def test_an_uncurated_group_is_not_written_as_a_lineage():
    rows = [dict(r, lineage="", ref_group="SG3") for r in _table(1)]
    doc = fhir.bundle(rows)
    lineage_obs = [e["resource"] for e in doc["entry"]
                   if e["resource"]["resourceType"] == "Observation"
                   and e["resource"]["code"]["coding"][0]["code"] == "lasv-lineage"]
    assert lineage_obs and "dataAbsentReason" in lineage_obs[0]
    assert "NOT a lineage" in lineage_obs[0]["note"][0]["text"]


def test_failed_genome_is_recorded_as_absent_not_negative():
    rows = [dict(r, genome_status="FAIL", completeness_S="", completeness_L="") for r in _table(1)]
    doc = fhir.bundle(rows)
    ident = [e["resource"] for e in doc["entry"]
             if e["resource"]["resourceType"] == "Observation"
             and e["resource"]["code"]["coding"][0]["code"] == "41852-5"]
    assert ident and "dataAbsentReason" in ident[0]


def test_resource_ids_are_stable_so_resending_updates_rather_than_duplicates():
    a = fhir.bundle(_table(2))
    b = fhir.bundle(_table(2))
    assert [e["resource"]["id"] for e in a["entry"]] == [e["resource"]["id"] for e in b["entry"]]
    assert all(e["request"]["method"] == "PUT" for e in a["entry"])


def test_validation_reports_local_codes_and_missing_patient_ids():
    issues = fhir.validate_bundle(fhir.bundle(_table(2)))
    kinds = " ".join(i["issue"] for i in issues)
    assert "local codes" in kinds and "laboratory id" in kinds
    assert all(i["level"] in ("warn", "error") for i in issues)
    assert all(i["fix"] for i in issues)


def test_empty_table_is_an_error_not_an_empty_bundle():
    issues = fhir.validate_bundle(fhir.bundle([]))
    assert any(i["level"] == "error" and "empty" in i["issue"] for i in issues)
