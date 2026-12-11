"""Schema 1.5.0: laboratory performance, lineage dating, introductions, the genome-level tree and One Health samples, with planted truth."""
import json
import random
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
from genosuv import metadata  # noqa: E402
from genosuv.davt import contract as C, export  # noqa: E402
from test_davt_tables import _rows, _write  # noqa: E402


def _env(r):
    return json.loads((Path(r["folder"]) / "envelope.json").read_text(encoding="utf-8"))


def _tree(groups, rnd, length=0.001):
    """Newick: each group (a list of tip names) is a random binary subtree; the subtrees are joined under one root."""
    def join(names):
        items = [f"{n}:{rnd.uniform(.5, 1.5) * length:.6f}" for n in names]
        while len(items) > 1:
            a, b = items.pop(rnd.randrange(len(items))), items.pop(rnd.randrange(len(items)))
            items.append(f"({a},{b}):{rnd.uniform(.5, 1.5) * length:.6f}")
        return items[0]
    return "(" + ",".join(join(g) for g in groups) + ");"


def _setup(tmp, tiny=3, k=5, one_health=False):
    rows = _rows(n=120)
    labs = ["Irrua", "Abuja", "Irrua", "Abuja"]
    for i, r in enumerate(rows):
        r["sequencing_lab"] = labs[i % 4]
        r["referral_lab"] = "Bauchi TH" if i % 8 == 0 else ""
        r["batch"] = f"EXB-{i % 5}"
        r["sequencing_run"] = f"RUN-{i % 3}"
        r["epid_number"] = f"NIG-BAU-BAU-23-{i:03d}"
        r["lab_number"] = f"LAB{i}"
    for i in range(tiny):
        rows[i]["state"] = "Tinyplace"                                  # a place with fewer than k genomes
    for i in range(tiny, tiny + 2):
        rows[i]["sequencing_lab"] = "Rarelab"                           # a laboratory with two results
    res = _write(tmp, rows, {"k_anonymity": k})
    by_state = {}
    for r in rows:
        by_state.setdefault(r["state"], []).append(r["sample_id"] + "|S")
    (res / "07_phylo").mkdir(exist_ok=True)
    (res / "07_phylo" / "S.treefile").write_text(_tree(list(by_state.values()) + [["REF_X|S", "REF_Y|S"]], random.Random(3)), encoding="utf-8")
    return res, rows


def test_new_tables_and_columns_are_marked_1_5():
    assert C.SCHEMA_VERSION == "1.8.0"
    for n in ("GenomicLabPerformance", "GenomicLineageTmrca", "GenomicIntroductionsByLineage", "GenomicTreeInfo", "GenomicTreeNodes", "GenomicOneHealthSamples", "GenomicOneHealthLineage"):
        assert C.TABLES[n].tier == C.PUBLIC and C.TABLES[n].version == "1.5.0"
    cr = C.TABLES["GenomicCaseResults"]
    assert cr.version == "1.5.0" and all(cr.column(x).nullable for x in ("SequencingLab", "ReferralLab", "ExtractionBatch", "SequencingRun", "TreeTipId"))
    assert {n for n, t in C.TABLES.items() if t.tier == C.RESTRICTED} == {"GenomicCaseResults", "GenomicContactLinkConcordance"}      # no third restricted table


def test_lab_performance_pools_small_labs_and_never_sends_a_small_count(tmp_path):
    res, rows = _setup(tmp_path)
    t = _env(export.export(res, tmp_path / "o"))["Tables"]["GenomicLabPerformance"]["Rows"]
    labs = {x["Lab"] for x in t}
    assert {"Irrua", "Abuja"} <= labs and "Rarelab" not in labs                   # two results: pooled or withheld, never named
    for x in t:
        for f in ("NResults", "NUsable", "NFail"):
            assert x[f] is None or x[f] >= 5 or x[f] == 0, x
        if x["NResults"] is not None and x["NUsable"] is not None:
            assert x["NUsable"] + x["NFail"] == x["NResults"]
        assert x["MedianTurnaroundMonths"] is None or isinstance(x["MedianTurnaroundMonths"], int)
    assert any(x["MedianTurnaroundMonths"] == 0 for x in t)                       # sequenced a week after collection: same month, mostly


def test_no_lab_column_means_a_skip_with_the_reason(tmp_path):
    rows = _rows(n=60)
    r = export.export(_write(tmp_path, rows), tmp_path / "o")
    assert "GenomicLabPerformance" not in r["tables"] and any(s["table"] == "GenomicLabPerformance" and "laboratory" in s["reason"] for s in r["skipped"])


def test_tree_collapses_small_places_hides_small_months_and_uses_opaque_ids(tmp_path):
    res, rows = _setup(tmp_path, tiny=3)
    env = _env(export.export(res, tmp_path / "o"))
    nodes = env["Tables"]["GenomicTreeNodes"]["Rows"]
    info = env["Tables"]["GenomicTreeInfo"]["Rows"][0]
    tips = [n for n in nodes if n["IsTip"]]
    assert "Tinyplace" not in {n["Place"] for n in tips}                          # fewer than k genomes: collapsed into the parent
    assert info["NCollapsedTips"] is None and info["NTips"] == 120 and info["NTipsShown"] == 117      # the two reference tips are not samples
    assert all(n["NCollapsedTips"] in (None, 0) or n["NCollapsedTips"] >= 5 for n in nodes)      # 1 to k-1 is withheld, never shown
    ids = {n["NodeId"] for n in nodes}
    roots = [n for n in nodes if n["ParentId"] is None]
    assert len(roots) == 1 and all(n["ParentId"] in ids for n in nodes if n["ParentId"])
    assert roots[0]["TipsBelow"] == 117
    blob = json.dumps(nodes)
    assert "S0001" not in blob and "REF_X" not in blob and "NIG-BAU" not in blob and "LAB1" not in blob
    shown_months = [n for n in tips if n["Month"]]
    counts = {}
    for r in rows:
        counts[(r["state"], r["collection_date"][:7])] = counts.get((r["state"], r["collection_date"][:7]), 0) + 1
    for n in shown_months:
        assert counts[(n["Place"], n["Month"])] >= 5                              # a month is shown only when the place and month hold k genomes
    assert info["MonthsWithheld"] == len([n for n in tips if n["Month"] is None]) and all(n["Suppressed"] for n in tips if n["Month"] is None)
    assert all(n["BranchLength"] is not None for n in nodes if n["ParentId"])


def test_restricted_case_results_carry_lab_columns_and_the_tip_mapping(tmp_path):
    res, rows = _setup(tmp_path)
    pub = _env(export.export(res, tmp_path / "p"))["Tables"]
    r = _env(export.export(res, tmp_path / "o", tier="restricted", confirm_restricted=True))
    assert set(r["Tables"]) <= {"GenomicCaseResults", "GenomicContactLinkConcordance"}
    cr = r["Tables"]["GenomicCaseResults"]["Rows"]
    by = {x["CaseKey"]: x for x in cr}
    row = by[rows[4]["epid_number"]]
    assert row["SequencingLab"] in ("Irrua", "Abuja", "Rarelab") and row["ExtractionBatch"].startswith("H") and "EXB" not in row["ExtractionBatch"]
    assert row["SequencingRun"] != row["ExtractionBatch"] and "RUN-" not in json.dumps(cr)
    assert by[rows[0]["epid_number"]]["ReferralLab"] == "Bauchi TH"
    same = [x["ExtractionBatch"] for x in cr if x["SequencingLab"] and x["CaseKey"].endswith(("-005", "-010", "-015"))]
    assert len(set(same)) == 1                                                     # equal sheet values give equal opaque ids
    tip_of = {x["CaseKey"]: x["TreeTipId"] for x in cr if x["TreeTipId"]}
    pub_tips = {n["NodeId"] for n in pub["GenomicTreeNodes"]["Rows"] if n["IsTip"]}
    assert set(tip_of.values()) == pub_tips and len(tip_of) == 117                # the mapping is exactly the public tips; collapsed ones have none
    assert all(x["TreeTipId"] is None for x in cr if x["State" if False else "CaseKey"] in {rows[i]["epid_number"] for i in range(3)})
    assert "SequencingLab" not in json.dumps(pub["GenomicTreeNodes"]) and "TreeTipId" not in json.dumps(pub)


def _timetree(res, rows):
    """A dated tree: lineage II descends from NODE_II (2021.50, 95% 2021.10 to 2021.90), lineage III from NODE_III (2019.95)."""
    ii = [r["sample_id"] for r in rows if r["lineage"] == "II"][:10]
    iii = [r["sample_id"] for r in rows if r["lineage"] == "III"][:10]
    nwk = f"(({','.join(s + '|S:0.1' for s in ii)})NODE_II:0.2,({','.join(s + '|S:0.1' for s in iii)})NODE_III:0.3)NODE_ROOT;"
    d = res / "20_treetime" / "treetime_S"
    d.mkdir(parents=True)
    (d / "timetree.nwk").write_text(nwk, encoding="utf-8")
    (d / "dates.tsv").write_text("#node\tdate\tnumeric date\tlower bound\tupper bound\n"
                                 "NODE_ROOT\t2018-01-01\t2018.00\t2017.50\t2018.40\nNODE_II\t2021-07-01\t2021.50\t2021.10\t2021.90\nNODE_III\t2019-12-01\t2019.95\t2019.60\t2020.20\n", encoding="utf-8")
    metadata.write_tsv([{"segment": "S", "analysis": "TreeTime", "rate_subs_per_site_per_year": 0.0006, "time_tree_root_year": 2018.0, "time_tree_root_ci_low": 2017.5,
                         "time_tree_root_ci_high": 2018.4}], res / "20_treetime" / "treetime_summary.tsv")
    (res / "22_phylo_signal" / "clock_S").mkdir(parents=True)
    (res / "22_phylo_signal" / "clock_S" / "clock_signal.json").write_text(json.dumps({"verdict": "TEMPORAL_SIGNAL", "n_tips": 20}), encoding="utf-8")


def test_lineage_tmrca_gives_the_ancestor_month_interval_rate_and_method(tmp_path):
    res, rows = _setup(tmp_path)
    _timetree(res, rows)
    t = _env(export.export(res, tmp_path / "o"))["Tables"]["GenomicLineageTmrca"]["Rows"]
    by = {x["Label"]: x for x in t}
    assert by["II"]["TmrcaMonth"] == "2021-07" and by["II"]["TmrcaLo95Month"] == "2021-02" and by["II"]["TmrcaHi95Month"] == "2021-11"
    assert by["III"]["TmrcaMonth"] == "2019-12" and by["II"]["NGenomes"] == 10
    assert by["II"]["ClockRate"] == 0.0006 and by["II"]["TemporalSignal"] is True and "TreeTime" in by["II"]["Method"] and "not fixed" in by["II"]["Method"]


def test_no_dated_tree_means_a_skip_with_the_reason(tmp_path):
    res, _ = _setup(tmp_path)
    r = export.export(res, tmp_path / "o")
    assert "GenomicLineageTmrca" not in r["tables"] and any(s["table"] == "GenomicLineageTmrca" and "dated tree" in s["reason"] for s in r["skipped"])


def test_introductions_count_planted_entries_and_withhold_small_counts(tmp_path):
    rnd = random.Random(5)
    rows = _rows(n=90, states=("Bauchi", "Gombe", "Abuja"))
    for r in rows:
        r["lineage"] = "II"
    b = [r["sample_id"] + "|S" for r in rows if r["state"] == "Bauchi"][:24]
    g = [r["sample_id"] + "|S" for r in rows if r["state"] == "Gombe"]
    a = [r["sample_id"] + "|S" for r in rows if r["state"] == "Abuja"]
    # Bauchi is the source. Gombe enters Bauchi twice as two separate clades of 5; Abuja is a separate clade of 30 (many local tips)
    def clade(names):
        items = [f"{n}:0.001" for n in names]
        while len(items) > 1:
            x, y = items.pop(rnd.randrange(len(items))), items.pop(rnd.randrange(len(items)))
            items.append(f"({x},{y}):0.001")
        return items[0]
    nwk = f"(({clade(b[:12])},({clade(g[:5])}):0.01,{clade(b[12:])},({clade(g[5:10])}):0.01):0.01,({clade(a)}):0.05,({clade(g[10:])}):0.02);"
    res = _write(tmp_path, rows, {"k_anonymity": 2})
    (res / "07_phylo").mkdir()
    (res / "07_phylo" / "S.treefile").write_text(nwk, encoding="utf-8")
    t = _env(export.export(res, tmp_path / "o", k=2))["Tables"].get("GenomicIntroductionsByLineage", {"Rows": []})["Rows"]
    assert t, "no introductions rows were built"
    assert all(x["Method"] and x["MinPosterior"] == 0.8 for x in t)
    assert all(x["NIntroductions"] is None or x["NIntroductions"] >= 2 for x in t)
    assert {x["ToPlace"] for x in t} <= {"Bauchi", "Gombe", "Abuja", "Other places"}
    res5 = _write(tmp_path, rows, {"k_anonymity": 5}, name="r5")
    (res5 / "07_phylo").mkdir()
    (res5 / "07_phylo" / "S.treefile").write_text(nwk, encoding="utf-8")
    t5 = _env(export.export(res5, tmp_path / "o5"))["Tables"].get("GenomicIntroductionsByLineage", {"Rows": []})["Rows"]
    for x in t5:
        assert x["NIntroductions"] is None or x["NIntroductions"] >= 5, x          # one to four introductions is never sent


def test_one_health_is_a_separate_table_and_never_enters_human_tables(tmp_path):
    rows = _rows(n=120)
    for i, r in enumerate(rows):
        if i % 3 == 0:
            r["host_species"] = "Mastomys natalensis"
            r["result"] = "POSITIVE" if i % 2 else "NEGATIVE"
        else:
            r["host_species"] = "Human" if i % 2 else ""
    rows[1]["host_species"] = "Rattus rattus"                                      # a single rat: must not be shown
    res = _write(tmp_path, rows)
    env = _env(export.export(res, tmp_path / "o"))
    n_human = sum(1 for r in rows if not r["host_species"] or r["host_species"] == "Human")
    run = env["Tables"]["GenomicRunSummary"]["Rows"][0]
    assert run["NSamples"] == n_human                                              # rodents are not counted as people
    oh = env["Tables"]["GenomicOneHealthSamples"]["Rows"]
    assert {x["HostGroup"] for x in oh} <= {"Mastomys", "Withheld"}                    # the lone Rattus is never named
    for x in oh:
        for f in ("NTested", "NPositive", "NSequenced"):
            assert x[f] is None or x[f] >= 5 or x[f] == 0, x
    assert "GenomicOneHealthLineage" in env["Tables"] and all(x["NGenomes"] is None or x["NGenomes"] >= 5 for x in env["Tables"]["GenomicOneHealthLineage"]["Rows"])


def test_envelopes_still_validate_and_stay_additive(tmp_path):
    res, _ = _setup(tmp_path)
    r = export.export(res, tmp_path / "o")
    assert r["schema_version"] == "1.8.0" and "GenomicTreeNodes" in r["tables"] and "GenomicLabPerformance" in r["tables"]
