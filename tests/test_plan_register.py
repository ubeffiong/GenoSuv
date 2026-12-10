"""The plan's panel register, encoded so it cannot drift away from the code.

The dashboard plan names the analytics this project committed to and the research question each one answers.
A plan in a document and a dashboard in a repository drift apart quietly: a panel gets renamed, a tab is
reshuffled, and the only record that something was promised is a paragraph nobody re-reads.

So the register lives here. Each row is a panel the plan asked for, with the pack it belongs to. The test
asserts the panel exists, is placed on a tab, and carries a research question. It deliberately does not assert
the panel is `ok`: whether a panel has data depends on the run, and a panel that honestly reports what it
needs is still delivered.

Adding a panel to the dashboard does not require adding it here. Removing one that the plan named does require
deciding, in the open, that the plan changed.
"""
from __future__ import annotations

import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).parent))

from genosuv import dashboard                                           # noqa: E402

# pack -> panel ids the plan names. Fixture module for building that pack is in FIXTURES below.
REGISTER = {
    "overview": ["genome_readiness", "pack_status", "next_steps", "gate_sensitivity"],
    "cohort": ["delay_collection", "delay_admission", "ct_agreement", "ct_time", "positivity_time",
               "outcome_selection", "sequencing_selection", "metadata_missingness", "cohort_limits",
               "recovery_curve"],
    "outcomes": ["o_sens", "o_tipping", "o_evalue", "o_survival", "o_power", "o_bias", "o_limits"],
    "evolution": ["isnv_capture", "isnv_load", "isnv_floor", "gate_bias", "val_status"],
    "operations": ["trace", "plan", "demux", "readqc", "gates", "qc_outliers", "idmatch", "versions",
                   "run_history", "run_interruptions", "run_latency", "run_drift"],
    "amr": ["amr_funnel", "amr_track", "amr_markers", "amr_grid", "amr_targets", "amr_novel", "amr_variant_rank", "amr_regions",
            "amr_minor", "amr_spread", "amr_spacetime", "amr_catalogue", "amr_treatment", "amr_bacterial",
            "amr_limits", "amr_selection", "amr_bacterial_genes", "amr_evidence", "amr_pooled", "amr_cooccur", "amr_signal"],
    "alignment": ["al_coverage", "al_usable", "al_ct_recovery", "al_result_usable", "al_neighbours",
                  "al_clusters", "al_within_between", "al_diversity", "al_limits",
                  "al_discordant", "al_segments", "al_batch", "al_mixed", "al_reference",
                  "al_oligo", "al_carriers", "al_callrisk"],
    "lineage": ["cases_vs_seq", "cases_by_place", "lineage_advantage", "forecast_skill", "gpc_baseline", "gpc_structure", "ct_scatter",
                "novelty", "rarefaction", "pairdist", "tanglegram", "segment_concordance",
                "seasonal_pattern", "case_clusters", "place_structure",
                "recurrent_sites", "tree_support", "reassortment_strength",
                "metadata_completeness", "quality_tiers", "cross_tool"],
    "phylodynamics": ["pg_introductions", "pg_dispersal", "pg_route_stability", "pg_cluster_cards", "pg_cluster_trend", "pg_onset_sensitivity", "pg_sampling_bias",
                      "skygrid", "season", "mantel"],
}
FIXTURES = {
    "overview": ("dashrun", "make_results", "results"),
    "outcomes": ("outrun", "make_outcomes_run", "results"),
    "evolution": ("evorun", "make_results", "results"),
    "cohort": ("cohortrun", "make_cohort_run", "results"),
    "operations": ("opsrun", "make_ops_run", "results"),
    "amr": ("amrrun", "make_amr_run", "results"),
    "alignment": ("dashrun", "make_results", "results"),
    "lineage": ("dashrun", "make_results", "results"),
    "phylodynamics": ("phyrun", "make_phylo_results", "results"),
}


def build(pack: str, tmp):
    import importlib
    module, fn, key = FIXTURES[pack]
    try:
        m = importlib.import_module(module)
    except (ImportError, ModuleNotFoundError) as e:
        pytest.skip(f"fixture for {pack} unavailable: {e}")
    maker = getattr(m, fn)
    fx = maker(tmp, "converged") if module == "phyrun" else maker(tmp)
    kind = "all" if pack == "overview" else pack
    page = dashboard.build(fx[key], kind=kind, generated="2026-01-01 00:00")
    return page


@pytest.fixture(scope="module", params=sorted(REGISTER), ids=sorted(REGISTER))
def built(request, tmp_path_factory):
    pack = request.param
    return pack, build(pack, tmp_path_factory.mktemp("reg_" + pack))


def test_every_panel_the_plan_named_exists(built):
    pack, page = built
    panels = {pid for pk in page["packs"] for pid in pk["panels"]}
    missing = sorted(set(REGISTER[pack]) - panels)
    assert not missing, f"{pack}: the plan names these panels and the dashboard does not build them: {missing}"


def test_every_panel_the_plan_named_is_on_a_tab(built):
    pack, page = built
    declared = {pid for pk in page["packs"] for t in pk["tabs"] for pid in t["panels"]}
    missing = sorted(set(REGISTER[pack]) - declared)
    assert not missing, f"{pack}: built but on no tab, so no reader can reach them: {missing}"


def test_every_panel_the_plan_named_states_its_question(built):
    """Appendix C's rule: no analytic ships without a stated question, and a question ends in a question mark."""
    pack, page = built
    panels = {pid: p for pk in page["packs"] for pid, p in pk["panels"].items()}
    bad = {}
    for pid in REGISTER[pack]:
        panel = panels.get(pid)
        if panel is None:
            continue                                                # the test above reports this
        q = str(panel.get("question") or "").strip()
        if not q.endswith("?") or len(q) < 15:
            bad[pid] = q
    assert not bad, f"{pack}: these panels carry no usable research question: {bad}"


def test_the_register_itself_is_not_quietly_empty():
    """A register that stopped listing anything would make every test above pass for the wrong reason."""
    assert len(REGISTER) >= 7
    assert sum(len(v) for v in REGISTER.values()) >= 70
    for pack, ids in REGISTER.items():
        assert len(ids) == len(set(ids)), f"{pack}: a panel is listed twice in the register"
