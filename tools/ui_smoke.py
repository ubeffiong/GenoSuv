"""Drive the real page in a headless Chromium-family browser (Edge, Chrome or Chromium): open the git panel on a throwaway repo, open commit / diff / file
tabs, and report any script error. A developer check, not a test: it needs a browser and the `websockets` package.

    python tools/ui_smoke.py
"""
import asyncio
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
def _browser():
    for c in (os.environ.get("BROWSER_EXE"), shutil.which("msedge"), shutil.which("google-chrome"), shutil.which("chromium"), shutil.which("chromium-browser"),
              r"C:\Program Files (x86)\Microsoft\Edge\Application\msedge.exe", r"C:\Program Files\Google\Chrome\Application\chrome.exe"):
        if c and Path(c).exists():
            return c
    sys.exit("no Edge, Chrome or Chromium found (set BROWSER_EXE)")


EDGE = _browser()
tmp = Path(tempfile.mkdtemp(prefix="gs_cdp_"))
runs = tmp / "runs"
repo = runs / "proj"
repo.mkdir(parents=True)


def git(*a):
    subprocess.run(["git", "-C", str(repo), *a], check=True, capture_output=True)


git("init", "-b", "main")
git("config", "user.name", "T")
git("config", "user.email", "t@example.org")
(repo / "a.py").write_text("print(1)\n")
(repo / "t.tsv").write_text("x\ty\n1\t2\n3\t4\n")
git("add", "-A")
git("commit", "-m", "first commit")
(repo / "a.py").write_text("print(1)\nprint(2)\n")
git("add", "a.py")
git("commit", "-m", "second change")
(repo / "a.py").write_text("print(1)\nprint(2)\nprint(3)\n")      # an unstaged change
(runs / "r1" / "results").mkdir(parents=True)
(runs / "r1" / "results" / "genosuv_report.html").write_text("<html><body>report body</body></html>")
r2 = runs / "r2"
for rel, text in {"params_used.json": "{}", "run_state.json": "{}", "results/stage_plan.tsv": "stage",
                  "consensus/S1.consensus.fasta": ">S1|G", "prepare/metadata.clean.tsv": "lab_id", "results/11_summary/sample_table.tsv": "sample_id",
                  "reads/S1_R1.fastq.gz": "x", "results/genosuv_report.html": "<html>names</html>"}.items():
    (r2 / rel).parent.mkdir(parents=True, exist_ok=True)
    (r2 / rel).write_text(text)
(repo / "new.txt").write_text("hello\n")

env = dict(os.environ, GENOSUV_HOME=str(tmp / "home"), PYTHONUNBUFFERED="1", GENOSUV_WORKDIR=str(runs))
srv = subprocess.Popen([sys.executable, "-m", "genosuv", "serve", "--port", "8791", "--no-window", "--root", str(tmp)], cwd=str(ROOT), env=env,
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
edge = subprocess.Popen([EDGE, "--headless=new", "--disable-gpu", "--remote-debugging-port=9333", f"--user-data-dir={tmp / 'edge'}", "--no-first-run", url],
                        stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
errors = []


async def main():
    ws_url = None
    for _ in range(60):
        try:
            tabs = json.load(urllib.request.urlopen("http://127.0.0.1:9333/json"))
            pages = [t for t in tabs if t.get("type") == "page" and "127.0.0.1:8791" in t.get("url", "")]
            if pages:
                ws_url = pages[0]["webSocketDebuggerUrl"]
                break
        except Exception:
            pass
        await asyncio.sleep(0.5)
    assert ws_url, "no page"
    async with websockets.connect(ws_url, max_size=50_000_000) as ws:
        nid = [0]
        pending = {}

        async def reader():
            async for msg in ws:
                d = json.loads(msg)
                if "id" in d and d["id"] in pending:
                    pending[d["id"]].set_result(d)
                elif d.get("method") == "Runtime.exceptionThrown":
                    errors.append(d["params"]["exceptionDetails"].get("exception", {}).get("description", "?")[:300])
                elif d.get("method") == "Runtime.consoleAPICalled" and d["params"]["type"] == "error":
                    errors.append("console.error: " + " ".join(str(a.get("value", a.get("description", ""))) for a in d["params"]["args"])[:300])

        asyncio.get_event_loop().create_task(reader())

        async def call(method, **params):
            nid[0] += 1
            fut = asyncio.get_event_loop().create_future()
            pending[nid[0]] = fut
            await ws.send(json.dumps({"id": nid[0], "method": method, "params": params}))
            return (await asyncio.wait_for(fut, 60)).get("result", {})

        async def js(expr):
            r = await call("Runtime.evaluate", expression=expr, awaitPromise=True, returnByValue=True)
            if "exceptionDetails" in r:
                return "EXC: " + str(r["exceptionDetails"].get("exception", {}).get("description", r["exceptionDetails"]))[:400]
            return r.get("result", {}).get("value")

        await call("Runtime.enable")
        await asyncio.sleep(4)                       # let the page start
        out = {}
        await js("window.__fails=[];const of=window.fetch;window.fetch=async(...a)=>{const r=await of(...a);if(!r.ok)window.__fails.push(r.status+' '+String(a[0]).replace(/[?&]t=[^&]*/,''));return r};1")
        out["has_openDoc"] = await js("typeof openDoc")
        out["tabs_hidden_at_start"] = await js("document.getElementById('mtabs').hidden")
        await js(f"G.repo={json.dumps(str(repo))};panelOpen('p_git');1")
        await js("gitLoad()")
        await asyncio.sleep(2)
        out["git_tabs"] = await js("[...document.querySelectorAll('#pg_body [data-tab]')].map(b=>b.dataset.tab).join(',')")
        await js("G.tab='history';gitRender();1")
        await asyncio.sleep(2.5)
        out["history_rows"] = await js("document.querySelectorAll('#g_hist .fl').length")
        out["legend"] = await js("!!document.querySelector('#g_hist .hleg')")
        out["dots"] = await js("[...document.querySelectorAll('#g_hist .hdot')].map(d=>d.className).join('|')")
        await js("document.querySelector('[data-ct]').click();1")
        await asyncio.sleep(2.5)
        out["tab_count_after_commit"] = await js("document.querySelectorAll('#mtabs .mtab').length")
        out["doc_visible"] = await js("!document.getElementById('v_doc').hidden")
        out["commit_title"] = await js("(document.querySelector('#v_doc .docbar h2')||{}).textContent")
        out["commit_files"] = await js("[...document.querySelectorAll('#v_doc .cfiles li')].map(l=>l.textContent.trim()).join(',')")
        out["patch_has_add"] = await js("!!document.querySelector('#v_doc .diffv tr.ad')")
        # a changed file in a tab
        await js("openDoc({kind:'diff',path:'a.py',staged:false,repo:G.repo});1")
        await asyncio.sleep(2.5)
        out["diff_tag"] = await js("(document.querySelector('#v_doc .docbar .tag')||{}).textContent")
        out["diff_added_lines"] = await js("document.querySelectorAll('#v_doc .diffv tr.ad').length")
        # a tracked table file
        await js("openDoc({kind:'file',path:'t.tsv',repo:G.repo});1")
        await asyncio.sleep(2)
        out["table_cells"] = await js("document.querySelectorAll('#v_doc .tabtable td').length")
        # a secret-looking file is refused
        (repo / ".env").write_text("A=1\n")
        await js("openDoc({kind:'file',path:'.env',repo:G.repo});1")
        await asyncio.sleep(2)
        out["env_refused"] = await js("document.getElementById('v_doc').textContent.slice(0,120)")
        out["tabs_total"] = await js("document.querySelectorAll('#mtabs .mtab').length")
        # back to the page and close a tab
        await js("mtActivate('page');1")
        await asyncio.sleep(1)
        out["page_view_back"] = await js("S.view")
        out["doc_hidden_again"] = await js("document.getElementById('v_doc').hidden")
        await js("mtClose(MT.tabs[0].id);1")
        out["tabs_after_close"] = await js("MT.tabs.length")
        # Files tab
        await js("G.tab='files';gitRender();1")
        await asyncio.sleep(2)
        out["files_listed"] = await js("document.querySelectorAll('#g_files [data-ft]').length")
        # a file in the working-folder tree opens as a tab, and its content really loads
        await js("showView('runs');var a=document.createElement('a');a.href='/files/r1/results/genosuv_report.html';document.querySelector('#tree').appendChild(a);a.click();1")
        await asyncio.sleep(2.5)
        out["report_tab_active"] = await js("MT.tabs.some(t=>t.kind==='report')&&!document.getElementById('v_doc').hidden")
        out["report_iframe_text"] = await js("(document.getElementById('rp_frame').contentDocument||{body:{}}).body.innerText")
        # a run: Version control from the run list tracks the record and never patient data
        await js("showView('runs');loadRuns();1")
        await asyncio.sleep(3)
        out["run_has_vc_button"] = await js("!!document.querySelector('[data-vc=\"r2\"]')")
        await js("document.querySelector('[data-vc=\"r2\"]').click();1")
        await asyncio.sleep(3)
        out["run_card_explains"] = await js("document.getElementById('pg_body').textContent.includes('A run is tracked as a record')")
        out["run_kind"] = await js("G.info.kind")
        out["run_repo"] = await js("G.repo")
        out["run_is_repo_before"] = await js("G.info.is_repo")
        out["g_init_exists"] = await js("!!document.getElementById('g_init')")
        await js("document.getElementById('g_init').click();1")
        await asyncio.sleep(3)
        out["toast_after_init"] = await js("document.getElementById('toast').textContent")
        out["run_repo_after"] = await js("G.repo+' | '+G.info.is_repo+' | '+G.info.kind")
        await js("gop('stage').then(()=>gitLoad());1")
        await asyncio.sleep(3)
        out["run_staged"] = await js("G.info.files.filter(f=>f.staged).map(f=>f.path).sort().join(',')")
        out["run_summary"] = await js("document.getElementById('gc_sum').textContent")
        # the Ignore rules tab: edit, save, check a path
        await js("G.tab='ignore';gitRender();1")
        await asyncio.sleep(2.5)
        out["ignore_tab_text_box"] = await js("!!document.getElementById('g_ign_t')")
        out["ignore_managed_shown"] = await js("document.getElementById('g_ign').textContent.includes('GenoSuv runs block')")
        await js("document.getElementById('g_ign_t').value='!results/12_surveillance/counts_state.tsv'+String.fromCharCode(10)+'!*.fasta';document.getElementById('g_ign_s').click();1")
        await asyncio.sleep(2.5)
        out["ignore_warning_shown"] = await js("document.getElementById('g_ign_w').textContent.includes('still blocked')")
        out["ignore_saved_on_disk"] = (r2 / ".gitignore").read_text().count("!*.fasta") == 1 and "# >>> your rules" in (r2 / ".gitignore").read_text()
        await js("document.getElementById('g_ign_p').value='reads/S1_R1.fastq.gz';document.getElementById('g_ign_c').click();1")
        await asyncio.sleep(2)
        out["ignore_check_text"] = await js("document.getElementById('g_ign_res').textContent")
        # the rest of the page still works: the pipeline view and the stage multi-select
        await js("gotoStep('pathogen');1")
        await asyncio.sleep(1.5)
        out["pathogen_step_renders"] = await js("document.getElementById('stepbody').innerHTML.length>200")
        out["failed_requests"] = await js("window.__fails.join(' ; ')")
        print(json.dumps(out, indent=1))
        print("SCRIPT ERRORS:", errors if errors else "none")


try:
    asyncio.run(main())
finally:
    edge.terminate()
    srv.terminate()
    time.sleep(1)
    shutil.rmtree(tmp, ignore_errors=True)
