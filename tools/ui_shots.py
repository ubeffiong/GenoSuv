"""Screenshots of every page, panel and dialog of the GenoSuv page in a headless browser, for design review (a developer tool, like ui_smoke).

    python tools/ui_shots.py OUTDIR [--width 1500] [--height 900] [--dark]

It builds a throwaway working folder with a few realistic runs (outputs, a dashboard from the test fixture, a git record), starts a server on it, drives the
page by script and saves one PNG per view. Needs Edge, Chrome or Chromium and the `websockets` package. Nothing real is touched.
"""
import argparse
import asyncio
import base64
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
import time
import urllib.request
from pathlib import Path

import websockets

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "tests"))


def _browser():
    for c in (os.environ.get("BROWSER_EXE"), shutil.which("msedge"), shutil.which("google-chrome"), shutil.which("chromium"),
              r"C:\Program Files (x86)\Microsoft\Edge\Application\msedge.exe", r"C:\Program Files\Google\Chrome\Application\chrome.exe"):
        if c and Path(c).exists():
            return c
    raise SystemExit("no Chromium-family browser found (set BROWSER_EXE)")


ap = argparse.ArgumentParser()
ap.add_argument("out")
ap.add_argument("--width", type=int, default=1500)
ap.add_argument("--height", type=int, default=900)
ap.add_argument("--dark", action="store_true")
ap.add_argument("--port", type=int, default=8793)
A = ap.parse_args()
OUT = Path(A.out)
OUT.mkdir(parents=True, exist_ok=True)

tmp = Path(tempfile.mkdtemp(prefix="gs_shots_"))
runs = tmp / "runs"
runs.mkdir()


def fixtures():
    import dashrun
    from genosuv import dashboard, wizard
    fx = dashrun.make_results(tmp / "fx")
    res = Path(fx["res"]) if "res" in fx else Path(fx["results"])
    reads = (ROOT / "tests" / "data" / "fastq").resolve()
    # a finished run with a dashboard and outputs
    r1 = runs / "fastq_20261114-131009"
    shutil.copytree(res, r1 / "results")
    for rel, text in {"results/07_phylo/S.aln.fasta": ">a\nACGT\n", "results/07_phylo/S.treefile": "(a:1,b:1);\n", "results/04_consensus/S1.bam": "BAM",
                      "prepare/prepare_report.html": "<html><body>prepare</body></html>", "run_state.json": "{}"}.items():
        (r1 / rel).parent.mkdir(parents=True, exist_ok=True)
        (r1 / rel).write_text(text)
    cfg = {"kind": "all", "mode": "pilot", "input_type": "fastq", "input_path": str(reads), "metadata": "", "samplesheet": "", "run_name": "fastq", "params": {"pathogen": "lassa"}}
    wizard.write_state(r1, {"state": "done", "kind": "all", "cfg": cfg, "created": time.time() - 90000})
    try:
        dashboard.write(r1 / "results", out=r1 / "results" / "dashboard.html", kind="lineage")
    except Exception as e:  # noqa: BLE001
        print("dashboard not built:", e)
    # a run that was created but not started, one that failed, and a repeat of the finished one
    r2 = runs / "fastq_20261115-063314"
    r2.mkdir()
    wizard.write_state(r2, {"state": "created", "kind": "all", "cfg": cfg, "created": time.time() - 3000})
    r3 = runs / "fastq_20261115-004005"
    r3.mkdir()
    wizard.write_state(r3, {"state": "interrupted", "kind": "all", "step": "Run the analysis pipeline (Nextflow)", "cfg": dict(cfg, mode="full"), "started": time.time() - 40000})
    r4 = runs / "fastq_20261114-131010"
    r4.mkdir()
    wizard.write_state(r4, {"state": "done", "kind": "all", "cfg": cfg, "created": time.time() - 90001})


fixtures()
EDGE = _browser()
env = dict(os.environ, GENOSUV_HOME=str(tmp / "home"), PYTHONUNBUFFERED="1", GENOSUV_WORKDIR=str(runs))
srv = subprocess.Popen([sys.executable, "-m", "genosuv", "serve", "--port", str(A.port), "--no-window", "--root", str(tmp)], cwd=str(ROOT), env=env,
                       stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
url = None
t0 = time.time()
while time.time() - t0 < 40:
    line = srv.stdout.readline()
    m = re.search(r"(http://127\.0\.0\.1:\d+/\?t=\S+)", line)
    if m:
        url = m.group(1)
        break
assert url, "server did not start"
edge = subprocess.Popen([EDGE, "--headless=new", f"--window-size={A.width},{A.height}", "--disable-gpu", "--remote-debugging-port=9334", f"--user-data-dir={tmp / 'edge'}",
                         "--no-first-run", *(["--force-dark-mode", "--enable-features=WebContentsForceDark"] if A.dark else []), url], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)

SHOTS = [
    # (file name, script to run first, seconds to wait)
    ("01_overview", "showView('overview');1", 3),
    ("02_runs_page", "showView('runs');loadRuns();1", 4),
    ("03_dashboard_tab", "DS.manual=false;showView('dash');1", 7),
    ("04_new_run_popup_pathogen", "S.runName='';S.lockedRun='';nrOpen();1", 3),
    ("05_new_run_popup_data", "nrGo(1);1", 2),
    ("06_new_run_popup_sheet", "nrGo(2);1", 2),
    ("07_step_page_locked", "nrClose(false);S.runName='';gotoStep('pathogen');1", 2),
    ("08_confirm_delete", "nrClose(false);showView('runs');window.__d=deleteRun(RR.runs[0].name);1", 2),
    ("09_setup_page", "document.getElementById('cfdlg')&&document.getElementById('cf_no').click();showView('setup');1", 4),
    ("10_basespace", "showView('bs');1", 3),
    ("11_panel_study", "showView('overview');dwOpen('folder',true);1", 4),
    ("12_panel_run", "RN.run=RR.runs[0].name;dwOpen('run',true);1", 4),
    ("13_panel_git_untracked", "dwOpen('git',true);1", 4),
    ("14_tidy_dialog", "dwClose();showView('runs');tidyUp();1", 4),
]


async def main():
    ws_url = None
    for _ in range(40):
        try:
            tabs = json.loads(urllib.request.urlopen("http://127.0.0.1:9334/json").read())
            ws_url = next(t["webSocketDebuggerUrl"] for t in tabs if t["type"] == "page")
            break
        except Exception:  # noqa: BLE001
            await asyncio.sleep(0.5)
    assert ws_url, "no page"
    async with websockets.connect(ws_url, max_size=80_000_000) as ws:
        nid = [0]
        pending = {}

        async def reader():
            async for msg in ws:
                d = json.loads(msg)
                if "id" in d and d["id"] in pending:
                    pending[d["id"]].set_result(d)

        asyncio.get_event_loop().create_task(reader())

        async def call(method, **params):
            nid[0] += 1
            fut = asyncio.get_event_loop().create_future()
            pending[nid[0]] = fut
            await ws.send(json.dumps({"id": nid[0], "method": method, "params": params}))
            return (await asyncio.wait_for(fut, 90)).get("result", {})

        async def js(expr):
            r = await call("Runtime.evaluate", expression=expr, awaitPromise=True, returnByValue=True)
            return r.get("result", {}).get("value") if "exceptionDetails" not in r else "EXC " + str(r["exceptionDetails"].get("exception", {}).get("description", ""))[:200]

        await call("Runtime.enable")
        await call("Page.enable")
        await asyncio.sleep(5)
        if A.dark:
            await js("document.documentElement.setAttribute('data-theme','dark');1")
        for name, script, wait in SHOTS:
            r = await js(script)
            if isinstance(r, str) and r.startswith("EXC"):
                print(name, r)
            await asyncio.sleep(wait)
            if name.startswith("03_"):
                ft = await call("Page.getFrameTree")
                kids = ft.get("frameTree", {}).get("childFrames", [])
                print("frames under the page:", [(k["frame"].get("url", "")[:90], k["frame"].get("unreachableUrl", "")[:90], k["frame"].get("loaderId") and "loaded", k["frame"].get("securityOrigin")) for k in kids])
            shot = await call("Page.captureScreenshot", format="png")
            (OUT / f"{name}.png").write_bytes(base64.b64decode(shot["data"]))
            print("saved", name)


try:
    asyncio.run(main())
finally:
    for p in (edge, srv):
        try:
            p.terminate()
        except Exception:  # noqa: BLE001
            pass
    time.sleep(1)
    shutil.rmtree(tmp, ignore_errors=True)
