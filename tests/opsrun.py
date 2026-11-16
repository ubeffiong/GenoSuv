"""TEST FIXTURE (synthetic, not real data): a run folder holding the workflow evidence the 'operations' pack reads.

Planted into pipeline_info/trace.txt:
    N_TASKS tasks over three processes, written with the sample suffixes Nextflow adds, so process grouping can be checked
    one FAILED task and one ABORTED task, plus CACHED tasks
    a second attempt of one task (so retries are counted)
    durations in both trace formats (HH:MM:SS and "2m 4s") and memory in GB/MB
    one malformed line with missing columns, which must not raise
Planted into stage_plan.tsv: a selected stage, an auto-added stage, a skipped stage, a switched-off stage,
and one whose reason text holds a local path (which must be withheld from the page).
"""
import json
from pathlib import Path

N_TASKS = 24
SECRET_PATH = r"C:\Users\someone\runs\batch7\work\ab\cd1234 failed"
N_LIB = 12                    # libraries in the demultiplexing report
UNDETERMINED = 0.04           # share of the run that matched no index
LOW_LIB, HIGH_LIB = 3, 7      # library positions planted below a quarter of, and above three times, the median
Q30 = 93.0                    # per-sample Q30 percentage after filtering
N_REPAIRED, N_UNMATCHED = 2, 1
TOOLS = ["mafft 7.525 h1", "iqtree 2.3.4 h3", "fastp 0.23.4 h2"]
# planted gate outcomes over the N_LIB samples: 0-5 ready and called, 6-7 ready but uncalled, 8-9 too incomplete, 10 below the depth gate, 11 never measured
READY, CALLED = 8, 6


def make_ops_run(tmp, k=5, with_trace=True, with_plan=True, with_extras=True):
    run = Path(tmp) / "run"
    res = run / "results"
    (res / "11_summary").mkdir(parents=True, exist_ok=True)
    (run / "pipeline_info").mkdir(parents=True, exist_ok=True)
    head = "sample_id\tlab_id\tis_primary_library\tresult\tcompleteness_S\tmean_depth_S\tcompleteness_L\tmean_depth_L\tlineage\n"
    body = ""
    for i in range(N_LIB):
        comp, depth, lineage = 0.96, 40, ("II" if i < CALLED else "")
        if i in (8, 9):
            comp = 0.4
        if i == 10:
            depth = 2
        if i == 11:
            comp, depth = "", ""
        body += f"OP{i}\tLAB/SECRET/{i}\t1\tPOSITIVE\t{comp}\t{depth}\t{comp}\t{depth}\t{lineage}\n"
    (res / "11_summary" / "sample_table.tsv").write_text(head + body, encoding="utf-8")
    (run / "params_used.json").write_text(json.dumps({"k_anonymity": k, "pathogen": "lassa", "geo_level": "state"}))
    if with_trace:
        head = "task_id\thash\tname\tstatus\texit\tduration\trealtime\t%cpu\tpeak_rss\tpeak_vmem\trchar\twchar\tattempt\n"
        lines = []
        for i in range(N_TASKS):
            proc = ["MAP_READS", "CONSENSUS", "DASHBOARD"][i % 3]
            status = "COMPLETED"
            exit_code = "0"
            if i == 5:
                status, exit_code = "FAILED", "137"
            elif i == 7:
                status, exit_code = "ABORTED", "-"
            elif i % 6 == 0:
                status = "CACHED"
            duration = f"00:0{i % 6}:{(i * 7) % 60:02d}" if i % 2 else f"{1 + i % 4}m {i % 60}s"
            mem = f"{1.5 + (i % 5) / 2:.1f} GB" if i % 3 else f"{600 + i} MB"
            lines.append(f"{i + 1}\tab/{i:06x}\t{proc} (sample S{i:03d})\t{status}\t{exit_code}\t{duration}\t{duration}\t{90 + i % 20}%\t{mem}\t{mem}\t{1000 * i}\t{500 * i}\t{2 if i == 5 else 1}\n")
        lines.append("99\tzz/000000\tBROKEN_LINE\n")                       # malformed: fewer columns than the header
        (run / "pipeline_info" / "trace.txt").write_text(head + "".join(lines), encoding="utf-8")
    if with_plan:
        rows = [("map_reads", "completed", ""), ("consensus", "completed", ""), ("isnv", "auto-added", "required by the evolution pack"),
                ("beast", "switched off", "run_beast is false"), ("transmission", "skipped", "needs dated genomes"),
                ("host_removal", "unavailable", f"reference not found at {SECRET_PATH}")]
        (run / "stage_plan.tsv").write_text("stage\tstatus\treason\n" + "".join(f"{a}\t{b}\t{c}\n" for a, b, c in rows), encoding="utf-8")
    if with_extras:
        base = 1_000_000
        reads = [base // 8 if i == LOW_LIB else base * 4 if i == HIGH_LIB else base for i in range(N_LIB)]
        named = sum(reads)
        undetermined = int(named * UNDETERMINED / (1 - UNDETERMINED))
        (res / "00_prepare").mkdir(parents=True, exist_ok=True)
        (res / "00_prepare" / "demux_stats.tsv").write_text(
            "sample\tindex\treads\n" + "".join(f"OP{i}\tIDX{i:02d}\t{n}\n" for i, n in enumerate(reads)) + f"Undetermined\t-\t{undetermined}\n", encoding="utf-8")
        qc = res / "02_qc" / "fastp"
        qc.mkdir(parents=True, exist_ok=True)
        for i, n in enumerate(reads):
            report = {"summary": {"before_filtering": {"total_reads": n, "q30_rate": Q30 / 100 - 0.02, "q20_rate": 0.97, "gc_content": 0.42},
                                  "after_filtering": {"total_reads": int(n * 0.95), "q30_rate": Q30 / 100, "q20_rate": 0.98, "gc_content": 0.42}},
                      "duplication": {"rate": 0.08}, "insert_size": {"peak": 240},
                      "filtering_result": {"passed_filter_reads": int(n * 0.95), "low_quality_reads": int(n * 0.03), "too_short_reads": int(n * 0.02)}}
            (qc / f"OP{i}.fastp.json").write_text(json.dumps(report), encoding="utf-8")
        cw = "sample_id\tlab_id\tmatch\n"
        for i in range(N_LIB):
            state = "repaired" if i < N_REPAIRED else ("unmatched" if i < N_REPAIRED + N_UNMATCHED else "matched")
            cw += f"OP{i}\tLAB/SECRET/{i}\t{state}\n"
        (res / "00_prepare" / "crosswalk.tsv").write_text(cw, encoding="utf-8")
        (res / "pipeline_info").mkdir(parents=True, exist_ok=True)
        (res / "pipeline_info" / "VERSIONS.txt").write_text("# packages\n" + "\n".join(TOOLS) + "\n", encoding="utf-8")
    return {"run": run, "results": res, "k": k}


def make_runs_root(tmp, n=4, k=5):
    """Several runs under one folder, for the cross-run panels.

    Planted: run 2 is interrupted at the consensus step, run 3 changes min_depth (a drift the page must show),
    run 4 has no record file so it must be reconstructed, and every folder is named after a place so the test
    can check that folder names never reach the page.
    """
    import json
    from pathlib import Path

    from genosuv import runrecord

    root = Path(tmp) / "runs"
    root.mkdir(parents=True, exist_ok=True)
    made = []
    for i in range(n):
        name = f"{PLACES[i % len(PLACES)]}_batch{i}"
        staging = Path(tmp) / f"_staging{i}"
        make_ops_run(staging, k=k)                                  # writes staging/run; the run folder itself is what sits under the root
        run = root / name
        (staging / "run").replace(run)
        state = {"kind": "full", "cfg": {"mode": "full"}, "state": "finished",
                 "started": 1.7e9 + i * 86400, "finished": 1.7e9 + i * 86400 + 3600,
                 "history": [{"job": f"j{i}", "state": "finished", "started": 1.7e9 + i * 86400,
                              "finished": 1.7e9 + i * 86400 + 3600, "step": "dashboard", "steps": ["qc", "consensus", "dashboard"]}]}
        if i == 1:                                                  # planted interruption
            state.update(state="failed", finished=None, step="consensus")
            state["history"][0].update(state="failed", finished=None, step="consensus")
        (run / "run_state.json").write_text(json.dumps(state), encoding="utf-8")
        params = json.loads((run / "params_used.json").read_text())
        params["min_depth"] = 30 if i == 2 else 10                  # planted drift
        (run / "params_used.json").write_text(json.dumps(params))
        if i != n - 1:                                              # the last run has no record: it must be reconstructed
            runrecord.write(run)
        made.append({"dir": run, "name": name})
    return {"root": root, "runs": made, "k": k, "drift_run": 2, "interrupted_run": 1}


PLACES = ["Bauchi", "Taraba", "Gombe", "Plateau"]
