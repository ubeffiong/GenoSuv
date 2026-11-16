"""The overview, cohort and operations packs: recovery of planted truth, privacy, tiers and honest blocked states."""
import json

import pytest

import cohortrun as CF
import opsrun as OF
from genosuv import dashboard
from genosuv.dashboard import cohort as CO
from genosuv.dashboard import common as C
from genosuv.dashboard import operations as OP
from genosuv.dashboard import overview as OV


@pytest.fixture(scope="module")
def cohort(tmp_path_factory):
    fx = CF.make_cohort_run(tmp_path_factory.mktemp("cohort"))
    R = C.Results(fx["results"], fx["run"])
    return fx, R, CO.build(R)


@pytest.fixture(scope="module")
def ops(tmp_path_factory):
    fx = OF.make_ops_run(tmp_path_factory.mktemp("ops"))
    R = C.Results(fx["results"], fx["run"])
    return fx, R, OP.build(R)


def _panel_rows(panel, column):
    i = panel["table"]["columns"].index(column)
    return [r[i] for r in panel["table"]["rows"]]


# ---------------------------------------------------------------- cohort
def test_every_cohort_panel_builds_and_is_json_safe(cohort):
    _, _, pack = cohort
    ids = [p for t in pack["tabs"] for p in t["panels"]]
    assert len(ids) == len(set(ids)) == len(pack["panels"])
    json.dumps(pack, allow_nan=False)
    for p in pack["panels"].values():
        assert p["status"] in ("ok", "not_assessed", "insufficient")
        if p["status"] == "ok":
            assert p["table"]["columns"], p["id"]


def test_one_row_per_patient_even_with_extra_libraries(cohort):
    fx, R, pack = cohort
    assert len(R.raw_table) == len(fx["rows"]) + CF.N_DUP          # the table really does hold repeat libraries
    assert len(R.table) == len(fx["rows"])                          # ... and they are not counted twice
    assert pack["strip"][0]["v"] == len(fx["rows"])


def test_planted_delays_are_recovered_and_bad_dates_are_not_counted(cohort):
    _, R, pack = cohort
    for pid, planted in (("delay_collection", CF.DELAY_COLLECT), ("delay_admission", CF.DELAY_ADMIT)):
        st = pack["panels"][pid]["stats"]
        assert st["median"] == pytest.approx(planted, abs=0.5), pid
        assert st["q1"] <= planted <= st["q3"]
    assert CF.N_NEGATIVE_DELAY < R.k                                # the planted date-entry issues sit below k ...
    assert pack["panels"]["delay_collection"]["stats"]["negative"] == f"<{R.k}"      # ... so the count is masked, not spelled out
    assert pack["panels"]["delay_collection"]["stats"]["n"] == 240 - CF.N_NEGATIVE_DELAY


def test_planted_ct_bias_and_scale_are_recovered(cohort):
    _, _, pack = cohort
    st = pack["panels"]["ct_agreement"]["stats"]
    assert st["mean_diff"] == pytest.approx(CF.CT_BIAS, abs=0.15)
    assert st["loa_low"] < CF.CT_BIAS < st["loa_high"]
    assert st["slope"] == pytest.approx(1.0, abs=0.08)              # the two targets are on the same scale
    assert st["rho_ci"][0] < st["rho"] < st["rho_ci"][1]


def test_planted_positivity_is_recovered_with_wilson_intervals(cohort):
    _, R, pack = cohort
    panel = pack["panels"]["positivity_time"]
    for row in panel["rows"]:
        assert row["lo"] <= row["value"] <= row["hi"]
        assert row["n"] >= R.k
        assert abs(row["value"] - 100 * CF.POSITIVITY) < 12         # each period is drawn from the same planted share
    assert "Positivity %" in panel["table"]["columns"]


def test_a_fully_empty_field_is_named_and_small_patterns_are_pooled(cohort):
    _, R, pack = cohort
    panel = pack["panels"]["metadata_missingness"]
    assert panel["fully_empty"] == ["LGA"]
    for _, n in panel["patterns"]["rows"]:
        assert n >= R.k


def test_outcome_selection_only_compares_groups_that_pass_k_on_both_sides(cohort):
    _, R, pack = cohort
    panel = pack["panels"]["outcome_selection"]
    for row in panel["rows"]:
        assert row["n"] >= R.k and row["hits"] >= R.k and row["n"] - row["hits"] >= R.k
        assert row["lo"] <= row["value"] <= row["hi"]
    assert panel["ref"] is not None


def test_the_limits_panel_states_the_power_this_cohort_has(cohort):
    _, _, pack = cohort
    text = " ".join(" ".join(str(c) for c in row) for row in pack["panels"]["cohort_limits"]["table"]["rows"])
    assert "events per variable" in text and "not incidence" in text.replace("case fatality", "").lower() or "incidence" in text


def test_no_lab_identifier_or_small_place_reaches_the_cohort_payload(cohort):
    fx, R, pack = cohort
    blob = json.dumps(pack)
    assert "LAB/SECRET" not in blob
    assert CF.SUB_K_STATE not in blob                                # the state with fewer than k cases is pooled away
    for r in fx["rows"]:
        assert r["sample_id"] not in blob


# ---------------------------------------------------------------- operations
def test_operations_reads_the_trace_and_groups_by_process(ops):
    _, _, pack = ops
    panel = pack["panels"]["trace"]
    assert panel["status"] == "ok"
    assert panel["summary"]["tasks"] == OF.N_TASKS                   # the malformed line is skipped, not counted
    assert panel["summary"]["failed"] == 1 and panel["summary"]["retries"] == 1
    procs = _panel_rows(panel, "Process")
    assert sorted(procs) == ["CONSENSUS", "DASHBOARD", "MAP_READS"]  # per-sample suffixes are stripped
    assert all(isinstance(v, (int, float)) for v in _panel_rows(panel, "P90 duration (s)"))
    assert max(_panel_rows(panel, "Peak RSS (GB)")) < 10             # MB and GB both parsed into GB


def test_operations_hides_paths_and_summarises_the_stage_plan(ops):
    _, _, pack = ops
    panel = pack["panels"]["plan"]
    assert panel["status"] == "ok"
    assert panel["summary"].get("Skipped") and panel["summary"].get("Switched off")
    blob = json.dumps(panel)
    assert OF.SECRET_PATH not in blob and "C:\\\\Users" not in blob
    assert "contains a path" in blob


def test_demultiplexing_balance_recovers_the_planted_loading(ops):
    _, _, pack = ops
    s = pack["panels"]["demux"]["summary"]
    assert s["libraries"] == OF.N_LIB
    assert s["undetermined_pct"] == pytest.approx(100 * OF.UNDETERMINED, abs=0.1)
    assert s["undetermined_lo"] <= s["undetermined_pct"] <= s["undetermined_hi"]
    assert (s["under"], s["over"]) == (1, 1)                        # one starved and one over-loaded library were planted
    assert s["expected_pct"] == pytest.approx(100 / OF.N_LIB, abs=0.01)
    labels = [r["label"] for r in pack["panels"]["demux"]["rows"]]
    assert all(l.startswith("Library ") for l in labels)            # positions, never sample names


def test_read_quality_is_summarised_as_distributions_only(ops):
    _, _, pack = ops
    panel = pack["panels"]["readqc"]
    by = {d["label"]: d for d in panel["dists"]}
    assert by["Q30 bases"]["median"] == pytest.approx(OF.Q30, abs=0.1)
    assert by["GC content"]["median"] == pytest.approx(42.0, abs=0.1)
    assert by["Insert size peak"]["median"] == pytest.approx(240, abs=0.1)
    for d in panel["dists"]:
        assert d["p10"] <= d["q1"] <= d["median"] <= d["q3"] <= d["p90"]
        assert d["n"] == OF.N_LIB
    assert any("low quality" in str(r[0]) for r in panel["reasons_table"]["rows"])
    assert "LAB/SECRET" not in json.dumps(panel)


def test_qc_gates_count_each_sample_once_at_the_gate_it_fails(ops):
    _, _, pack = ops
    panel = pack["panels"]["gates"]
    counts = [s["n"] for s in panel["steps"]]
    assert counts == sorted(counts, reverse=True)
    assert counts[0] == OF.N_LIB and counts[-2] == OF.READY and counts[-1] == OF.CALLED
    assert sum(r["n"] for r in panel["reasons"]) == OF.N_LIB - OF.READY


def test_identifier_reconciliation_counts_repairs_and_unmatched(ops):
    _, _, pack = ops
    rows = dict((r[0], r[1]) for r in pack["panels"]["idmatch"]["table"]["rows"])
    assert rows["Repaired"] == OF.N_REPAIRED and rows["Unmatched"] == OF.N_UNMATCHED
    assert sum(rows.values()) == OF.N_LIB
    assert "LAB/SECRET" not in json.dumps(pack["panels"]["idmatch"])


def test_recorded_tool_versions_are_listed(ops):
    _, _, pack = ops
    tools = [r[0] for r in pack["panels"]["versions"]["table"]["rows"]]
    assert tools == [t.split()[0] for t in OF.TOOLS]


def test_operations_is_internal_and_degrades_without_its_files(tmp_path):
    fx = OF.make_ops_run(tmp_path, with_trace=False, with_plan=False, with_extras=False)
    R = C.Results(fx["results"], fx["run"])
    pack = OP.build(R)
    assert pack["tier"] == "internal"
    for pid in ("trace", "plan", "demux", "readqc", "idmatch", "versions"):
        assert pack["panels"][pid]["status"] == "not_assessed", pid
        assert pack["panels"][pid]["need"]                           # it says exactly what is missing
    assert pack["panels"]["gates"]["status"] == "ok"                 # the gate funnel needs only the sample table
    json.dumps(pack, allow_nan=False)


def test_operations_is_never_part_of_the_public_bundle():
    assert "operations" in dashboard.kinds()
    assert "operations" not in dashboard._selected("all")
    assert dashboard._selected("operations") == ["operations"]


# ---------------------------------------------------------------- overview
def test_overview_counts_every_panel_of_every_pack(cohort):
    _, R, pack = cohort
    ov = OV.build(R, packs=[pack])
    counts = {r["group"]: r for r in ov["panels"]["pack_status"]["rows"]}
    row = counts[pack["title"]]
    assert row["total"] == len(pack["panels"]) == sum(row["parts"].values())
    assert ov["tier"] == "public"
    json.dumps(ov, allow_nan=False)


def test_overview_funnel_never_grows_and_names_the_gates(cohort):
    _, R, _ = cohort
    ov = OV.build(R, packs=[])
    steps = ov["panels"]["genome_readiness"]["steps"]
    assert [s["n"] for s in steps] == sorted((s["n"] for s in steps), reverse=True)
    assert steps[0]["n"] == len(R.table)


def test_overview_ranks_the_missing_inputs_by_how_many_panels_they_block(cohort):
    _, R, pack = cohort
    blocked = C.not_assessed("x1", "X one", "needs the assay oligo table", "setting: assay_table")
    blocked2 = C.not_assessed("x2", "X two", "needs the assay oligo table", "setting: assay_table")
    lonely = C.not_assessed("y1", "Y one", "needs a Kraken2 database", "setting: kraken_db")
    fake = {"id": "fake", "title": "Fake pack", "panels": {"x1": blocked, "x2": blocked2, "y1": lonely}}
    ov = OV.build(R, packs=[pack, fake])
    rows = ov["panels"]["next_steps"]["table"]["rows"]
    assert rows[0][1] >= rows[-1][1]                                 # ranked by panels affected
    top = [r for r in rows if "assay_table" in str(r[0])]
    assert top and top[0][1] == 2


# ---------------------------------------------------------------- the frozen baseline (lineage pack)
def _lineage_with_window(tmp_path, window, extra_rows=0):
    """Build the lineage pack on the shared fixture with a baseline window set, optionally adding later samples."""
    import json

    import dashrun
    from genosuv import metadata
    from genosuv.dashboard import lineage as LIN

    fx = dashrun.make_results(tmp_path)
    params = json.loads((fx["run"] / "params_used.json").read_text())
    params["baseline_window"] = window
    (fx["run"] / "params_used.json").write_text(json.dumps(params))
    if extra_rows:
        muts = fx["results"] / "10_gpc" / "gpc_mutations.tsv"
        rows = metadata.read_tsv(muts)
        table = fx["results"] / "11_summary" / "sample_table.tsv"
        samples = metadata.read_tsv(table)
        later = [dict(r) for r in samples[:extra_rows]]
        for i, r in enumerate(later):
            r["sample_id"] = f"LATE{i}"
            r["collection_date"] = "2024-11-15"
            rows.append({"sample": r["sample_id"], "type": "sub", "ref": "Q", "pos": "999", "alt": "K"})
        metadata.write_tsv(samples + later, table)
        metadata.write_tsv(rows, muts)
    R = C.Results(fx["results"], fx["run"])
    return LIN.build(R)["panels"]["gpc_baseline"], R


def test_the_baseline_panel_says_what_it_needs_when_no_window_is_set(tmp_path):
    panel, _ = _lineage_with_window(tmp_path, "")
    assert panel["status"] == "not_assessed"
    assert "baseline_window" in panel["setting"]


def test_a_malformed_baseline_window_is_refused_rather_than_guessed(tmp_path):
    panel, _ = _lineage_with_window(tmp_path, "last year")
    assert panel["status"] == "not_assessed" and "two months" in panel["need"]


def test_a_substitution_added_after_the_window_is_reported_as_new(tmp_path):
    panel, R = _lineage_with_window(tmp_path, "2023-01:2023-06", extra_rows=8)
    assert panel["status"] == "ok"
    assert panel["baseline"] == {"start": "2023-01", "end": "2023-06", "n_baseline": panel["baseline"]["n_baseline"], "n_after": panel["baseline"]["n_after"]}
    new = [r[0] for r in panel["table"]["rows"]]
    assert "Q999K" in new                                           # planted only in samples collected after the window
    for row in panel["table"]["rows"]:
        assert row[1] >= R.k                                        # a substitution in fewer than k genomes is withheld
    assert "new to this data set" in panel["note"]


# ---------------------------------------------------------------- comparing runs (operations, opt-in)
@pytest.fixture(scope="module")
def runs(tmp_path_factory):
    fx = OF.make_runs_root(tmp_path_factory.mktemp("runs"))
    run = fx["runs"][0]["dir"]
    R = C.Results(run / "results", run)
    return fx, R, OP.build(R, runs_root=str(fx["root"]))


def test_comparing_runs_is_off_unless_a_folder_is_given(ops):
    _, _, pack = ops
    for pid in ("run_history", "run_interruptions", "run_latency", "run_drift"):
        panel = pack["panels"][pid]
        assert panel["status"] == "not_assessed", pid
        assert "runs_root" in panel["setting"]


def test_every_run_under_the_folder_is_listed_with_an_anonymous_label(runs):
    fx, _, pack = runs
    panel = pack["panels"]["run_history"]
    assert panel["status"] == "ok"
    labels = [r[0] for r in panel["table"]["rows"]]
    assert sorted(labels) == sorted(f"Run {i + 1}" for i in range(len(fx["runs"])))
    blob = json.dumps(pack)
    for r in fx["runs"]:
        assert r["name"] not in blob                                # folder names often name a site or a batch
    assert "C:\\\\" not in blob and "/Users/" not in blob


def test_a_run_without_a_record_is_reconstructed_and_said_to_be(runs):
    _, _, pack = runs
    kinds = [r[-1] for r in pack["panels"]["run_history"]["table"]["rows"]]
    assert "reconstructed" in kinds and "recorded" in kinds
    assert "lower bounds" in pack["panels"]["run_history"]["note"]


def test_the_planted_interruption_is_reported_with_its_step(runs):
    _, _, pack = runs
    panel = pack["panels"]["run_interruptions"]
    assert panel["status"] == "ok"
    rows = dict((r[0], r[1]) for r in panel["table"]["rows"])
    assert rows.get("consensus") == 1
    assert "not necessarily the step at fault" in panel["note"]


def test_the_planted_setting_change_is_shown_as_drift(runs):
    _, _, pack = runs
    panel = pack["panels"]["run_drift"]
    assert panel["status"] == "ok"
    assert "min_depth" in panel["changed"]
    row = next(r for r in panel["table"]["rows"] if r[0] == "min_depth")
    assert "30" in row and row[-1] == "changed"
    assert len(set(panel["hashes"].values())) > 1                   # a changed setting changes the fingerprint
    assert "can come from the settings as much as from the samples" in panel["note"]


def test_step_time_is_reported_per_run(runs):
    fx, _, pack = runs
    panel = pack["panels"]["run_latency"]
    assert panel["status"] == "ok"
    assert panel["cols"] == [f"Run {i + 1}" for i in range(len(fx["runs"]))][::-1] or len(panel["cols"]) == len(fx["runs"])
    assert all(len(r["vals"]) == len(panel["cols"]) for r in panel["rows"])
    assert "not wall clock" in panel["note"]


def test_a_record_holds_counts_only(runs):
    fx, _, _ = runs
    from genosuv import runrecord
    rec = runrecord.build(fx["runs"][0]["dir"])
    blob = json.dumps(rec)
    assert "LAB/SECRET" not in blob and "OP0" not in blob
    assert rec["counts"]["samples"] == OF.N_LIB and rec["counts"]["usable_genomes"] == OF.READY
    assert runrecord.scrub(r"C:\Users\someone\runs\x") == "(path withheld)"
    assert runrecord.scrub("plain text") == "plain text"
