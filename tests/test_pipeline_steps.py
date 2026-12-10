"""The pipeline description the setup window is drawn from must stay consistent with the settings schema."""
from __future__ import annotations

from collections import Counter

from genosuv import pipeline_steps, wizard


def test_every_setting_belongs_to_exactly_one_step():
    """A setting that no step lists would be unreachable in the window; one listed twice would be edited
    in two places."""
    owners = Counter(p for s in pipeline_steps.STEPS for p in s["params"])
    schema = {p["id"] for p in wizard.PARAMS}
    assert set(owners) <= schema, f"steps name unknown settings: {sorted(set(owners) - schema)}"
    assert not (schema - set(owners)), f"settings no step shows: {sorted(schema - set(owners))}"
    assert not {k for k, v in owners.items() if v > 1}, "a setting is listed in two steps"


def test_step_ids_are_unique_and_phases_exist():
    ids = [s["id"] for s in pipeline_steps.STEPS]
    assert len(ids) == len(set(ids))
    phases = {i for i, _ in pipeline_steps.PHASES}
    assert {s["phase"] for s in pipeline_steps.STEPS} <= phases
    order = [i for i, _ in pipeline_steps.PHASES]
    used = [s["phase"] for s in pipeline_steps.STEPS]
    assert used == sorted(used, key=order.index), "steps must be listed phase by phase"


def test_gates_point_at_real_settings_of_the_right_kind():
    by = {p["id"]: p for p in wizard.PARAMS}
    for s in pipeline_steps.STEPS:
        g = s.get("gate")
        assert bool(g) == bool(s["optional"]), f"{s['id']}: exactly the optional steps have a gate"
        if not g:
            continue
        assert g["param"] in s["params"], f"{s['id']}: the gate setting must belong to the step"
        assert by[g["param"]]["kind"] == g["kind"], f"{s['id']}: gate kind does not match the setting"
        for extra in g.get("also", []):
            assert extra in s["params"] and by[extra]["kind"] in ("path", "bool")      # a yes/no switch may open a file-gated step (it counts only when on)
        if g["kind"] == "path":
            assert by[g["param"]]["default"] == "", "a path-gated step must be off by default"


def test_every_step_explains_itself():
    for s in pipeline_steps.STEPS:
        for k in ("title", "short", "does", "needs", "makes"):
            assert s[k], f"{s['id']}: {k} is empty"
        assert s["applies"] and s["modes"]
        assert set(s["applies"]) <= {"bcl", "fastq", "fasta", "alignment", "tree"} and set(s["modes"]) <= {"check", "pilot", "full"}
        assert s["widget"] in (None, "pathogen", "data", "sheet", "demux", "refs", "review")


def test_the_check_only_mode_runs_only_the_checks():
    in_check = [s["id"] for s in pipeline_steps.STEPS if "check" in s["modes"]]
    assert in_check == ["pathogen", "data", "sheet", "run"]


def test_fasta_input_skips_everything_that_needs_reads():
    # amrfinder reads the de novo contigs, so it needs reads exactly as the assembly does
    reads_only = {"demux", "qc", "host", "screen", "refs", "consensus", "isnv", "haplotype_link", "denovo", "amrfinder"}
    for s in pipeline_steps.STEPS:
        assert (s["id"] in reads_only) == ("fasta" not in s["applies"]), s["id"]


def test_the_params_endpoint_carries_the_steps(tmp_path):
    import json
    import threading
    import urllib.request
    from http.server import ThreadingHTTPServer
    from genosuv import web
    srv = ThreadingHTTPServer(("127.0.0.1", 0), web.make_handler(tmp_path))
    srv.no_token = True
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    try:
        j = json.loads(urllib.request.urlopen(f"http://127.0.0.1:{srv.server_address[1]}/api/params").read())
        assert [s["id"] for s in j["steps"]] == [s["id"] for s in pipeline_steps.STEPS]
        assert j["phases"][0]["id"] == "input" and j["params"] and "saved" in j
    finally:
        srv.shutdown()
