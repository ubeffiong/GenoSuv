"""A readiness drill: run a synthetic outbreak through the parts of GenoSuv that decide whether a lab can rely on it, and say pass or fail.

Everything is synthetic and nothing leaves the machine. The drill checks, in order:

  simulate   a synthetic outbreak with planted truth is generated (genosuv.simulate)
  score      the analyses are run on it and scored against the planted truth (genosuv.benchmark): slow, can be skipped
  sharing    a policy and records with planted consent and embargo gaps: exactly the planted records are released, restricted fields stay
             out, the ledger verifies, and tampering with it is detected
  repro      a run record is written, matches itself, and a changed setting is reported as drift
  diagnose   planted failure logs (out of memory, disk full, Windows line endings, a lock) get the right cause
  preflight  the setup judge passes a healthy synthetic machine and fails a broken one for the right reasons

What it does not do: it does not run Nextflow, Docker or real reads. A pass means these parts work on synthetic data; it is not a validation
on real data (see `genosuv validation`).
"""
from __future__ import annotations

import tempfile
import time
from datetime import date
from pathlib import Path

STAGES = ("simulate", "score", "sharing", "repro", "diagnose", "preflight")
TODAY = date(2026, 1, 15)


def _simulate(work: Path, ctx: dict) -> tuple:
    from . import simulate
    res = simulate.simulate(work / "sim", 40, 12, 7)
    ctx["sim"] = work / "sim"
    files = {p.name for p in (work / "sim").iterdir()}
    need = {"consensus.fasta", "metadata.xlsx", "truth.tsv", "SampleSheet.csv"}
    return need <= files, f"{res['n_pos']} positive and {res['n_neg']} negative samples with planted truth" + ("" if need <= files else f"; missing {sorted(need - files)}")


def _score(work: Path, ctx: dict) -> tuple:
    from . import benchmark
    sim = ctx.get("sim")
    if not sim:
        return False, "no simulated outbreak (the simulate stage did not run)"
    rows = benchmark.run(sim, work / "score")
    bad = [r.get("analysis") for r in rows if not r["pass"]]
    return not bad, f"{len(rows) - len(bad)} of {len(rows)} checks pass" + (f"; failed: {', '.join(map(str, bad))}" if bad else "")


def _records(n=30) -> list:
    """Synthetic records: 5 without consent, 3 with unknown consent, 4 embargoed. Nothing resembles a real person."""
    out = []
    for i in range(n):
        out.append({"sample_id": f"SYN{i:03d}", "state": ("A", "B", "C")[i % 3], "collection_date": "2025-11-02", "sequence": "ACGT" * 3, "host": "human",
                    "consent": "no" if i < 5 else ("" if i < 8 else "yes"), "embargo_until": "2027-01-01" if 8 <= i < 12 else "", "private_note": "x"})
    return out


def _sharing(work: Path, ctx: dict) -> tuple:
    import copy
    from . import sharing
    pol = copy.deepcopy(sharing.TEMPLATE)
    pol.update(owner="Drill authority", terms="Drill terms.", origin_country="XX")
    pol["field_tiers"]["private_note"] = "national_only"
    recs = _records()
    pl = sharing.plan(recs, pol, "public_repository", TODAY)
    expect = 30 - 5 - 3 - 4
    problems = []
    if pl["records_released"] != expect:
        problems.append(f"released {pl['records_released']}, expected {expect}")
    led, out = work / "ledger.jsonl", work / "release.tsv"
    sharing.apply(recs, pol, "public_repository", out, led, "drill", TODAY)
    head = out.read_text(encoding="utf-8").splitlines()[0].split("\t")
    if {"sample_id", "state", "private_note"} & set(head):
        problems.append("a restricted field reached the release file")
    if not sharing.verify_ledger(led)["ok"]:
        problems.append("a fresh ledger did not verify")
    text = led.read_text(encoding="utf-8").replace('"records_released": 18', '"records_released": 19')
    led.write_text(text, encoding="utf-8")
    if sharing.verify_ledger(led)["ok"]:
        problems.append("an edited ledger was not detected")
    return not problems, f"{expect} of 30 released; restricted fields withheld; ledger tamper check" + ("; " + "; ".join(problems) if problems else "")


def _repro(work: Path, ctx: dict) -> tuple:
    import json
    from . import repro
    run = work / "run"
    res = run / "results"
    (res / "pipeline_info").mkdir(parents=True)
    (res / "pipeline_info" / "VERSIONS.txt").write_text("samtools 1.20\n", encoding="utf-8")
    (run / "params_used.json").write_text(json.dumps({"min_depth": 10}), encoding="utf-8")
    rec = repro.collect(res, run, lock=work / "none.lock", digests=work / "none.json")
    same = repro.drift(rec, repro.collect(res, run, lock=work / "none.lock", digests=work / "none.json"))
    (run / "params_used.json").write_text(json.dumps({"min_depth": 20}), encoding="utf-8")
    changed = {d["component"] for d in repro.drift(rec, repro.collect(res, run, lock=work / "none.lock", digests=work / "none.json"))}
    ok = not same and changed == {"settings"}
    return ok, "no drift on an unchanged run; a changed setting is reported" if ok else f"unexpected: same={same} changed={sorted(changed)}"


def _diagnose(work: Path, ctx: dict) -> tuple:
    from . import diagnose
    cases = {"oom": "Command exit status: 137", "disk_full": "No space left on device", "crlf": "run.sh: line 2: $'" + chr(92) + "r': command not found",
             "lock": "Unable to acquire lock on session with ID x"}
    wrong = {k: (diagnose.diagnose_text(v)["headline"] or {}).get("id") for k, v in cases.items() if (diagnose.diagnose_text(v)["headline"] or {}).get("id") != k}
    return not wrong, f"{len(cases) - len(wrong)} of {len(cases)} planted failures diagnosed" + (f"; wrong: {wrong}" if wrong else "")


def _preflight(work: Path, ctx: dict) -> tuple:
    from . import preflight
    lx = {"mem_total_mb": "8000", "mem_avail_mb": "5000", "swap_mb": "4000", "home_free_gb": "120", "home_writable": "1", "home_fs": "ext4",
          "has_curl": "1", "has_tar": "1", "has_bzip2": "1", "has_bash": "1", "has_git": "1", "java": 'openjdk version "17.0.21"',
          "nextflow": "nextflow version 26.10.5", "tools_env": "1", "procs": "0", "kernel": "5.15"}
    good = preflight.evaluate({"os": "linux", "arch": "x86_64", "python": "3.12", "linux": lx, "linux_ok": True}, "conda")
    bad = preflight.evaluate({"os": "linux", "arch": "x86_64", "python": "3.12", "linux_ok": True,
                              "linux": {**lx, "java": 'openjdk version "11.0.2"', "home_free_gb": "3", "tools_env": "0"}}, "conda")
    failed = {c["id"] for c in bad if c["level"] == "fail"}
    ok = not [c for c in good if c["level"] == "fail"] and {"java", "home_free", "tools_env"} <= failed
    return ok, "a healthy machine passes; a broken one fails on Java, disk and the tools environment" if ok else f"unexpected failures: good={[c['id'] for c in good if c['level'] == 'fail']} bad={sorted(failed)}"


RUNNERS = {"simulate": _simulate, "score": _score, "sharing": _sharing, "repro": _repro, "diagnose": _diagnose, "preflight": _preflight}


def run(stages=None, workdir=None) -> dict:
    """Run the chosen stages (default all). A stage that raises counts as failed, with the error as its detail."""
    chosen = [s for s in (stages or STAGES)]
    unknown = [s for s in chosen if s not in RUNNERS]
    if unknown:
        raise ValueError(f"unknown stage(s): {', '.join(unknown)} (use {', '.join(STAGES)})")
    base = Path(workdir) if workdir else Path(tempfile.mkdtemp(prefix="genosuv-drill-"))
    ctx, rows = {}, []
    for name in chosen:
        w = base / name
        w.mkdir(parents=True, exist_ok=True)
        t0 = time.time()
        try:
            ok, detail = RUNNERS[name](w, ctx)
        except Exception as e:                                                   # a drill reports a broken part, it does not stop at it
            ok, detail = False, f"{type(e).__name__}: {e}"
        rows.append({"stage": name, "pass": bool(ok), "seconds": round(time.time() - t0, 1), "detail": detail})
    return {"ok": all(r["pass"] for r in rows), "stages": rows, "workdir": str(base),
            "note": "synthetic data only; no Nextflow, Docker or real reads were run, so this is not a validation"}


def render(res: dict) -> str:
    L = [f"[{'PASS' if r['pass'] else 'FAIL'}] {r['stage']:<9} {r['seconds']:>6.1f} s  {r['detail']}" for r in res["stages"]]
    return "\n".join(L + ["", "DRILL PASSED" if res["ok"] else "DRILL FAILED", res["note"]])
