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
for rel, text in {"results/07_phylo/S.aln.fasta": ">a\nACGT\n", "results/07_phylo/S.treefile": "(a:1,b:1);\n", "results/04_consensus/S1.bam": "BAM",
                  "results/05_genome_qc/consensus_qc.tsv": "genome\tstatus\na\tPASS\n"}.items():
    (runs / "r1" / rel).parent.mkdir(parents=True, exist_ok=True)
    (runs / "r1" / rel).write_text(text)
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
edge = subprocess.Popen([EDGE, "--headless=new", "--window-size=1500,900", "--disable-gpu", "--remote-debugging-port=9333", f"--user-data-dir={tmp / 'edge'}", "--no-first-run", url],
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
        # the Git tabs and stage buttons are icons: an svg, no visible words (the changed-file count is allowed), and a name for hover and screen readers
        out["git_tabs_are_icons"] = await js("[...document.querySelectorAll('#pg_body [data-tab]')].every(b=>b.querySelector('svg')&&!b.textContent.trim().replace(/\\d+/g,'')&&b.getAttribute('aria-label')&&b.title)")
        # two containers: tabs above (History is not one of them), History below with the colour key fixed at its foot: dots only, the name on hover
        out["git_two_containers"] = await js("!!document.querySelector('#pg_body .gtop .tabs')&&!!document.querySelector('#pg_body .gbot #g_hist')&&!document.querySelector('#pg_body [data-tab=history]')")
        out["git_key_is_dots_with_hover_names"] = await js("(()=>{const k=document.querySelector('#pg_body .gbot .hleg');if(!k)return 'no key';const d=[...k.querySelectorAll('.hdot')];const last=k.parentElement.lastElementChild===k;d[0].dispatchEvent(new MouseEvent('mouseover',{bubbles:true}));const t=document.getElementById('ntip');return JSON.stringify({dots:d.length,noText:!k.textContent.trim(),fixedAtFoot:last,names:d.map(x=>x.dataset.tip).join('|'),hover:!t.hidden&&t.textContent===d[0].dataset.tip})})()")
        await js("dwOpen('git',true);1")                  # the project panel is closed in a small window: open it on the Git tab before measuring
        await asyncio.sleep(2)
        out["panel_has_no_header_or_close"] = await js("(()=>{const o=document.getElementById('dw_open');return JSON.stringify({noHeader:!document.querySelector('#dw .rp-h'),noCloseButton:!document.getElementById('dw_x'),topButtonIsIcon:!!o.querySelector('svg')&&!o.textContent.trim(),toggles:true,gitHeaderHidden:getComputedStyle(document.querySelector('#dw .ph')).display==='none'})})()")
        await js("document.getElementById('dw_open').click();1"); await asyncio.sleep(0.5)
        out["top_button_closes_panel"] = await js("!document.body.classList.contains('dw-open')")
        await js("document.getElementById('dw_open').click();1"); await asyncio.sleep(2)
        # wide window: the page does not scroll; the workspace has its own scroll bar and the right panel sits outside it, side by side
        out["workspace_scrolls_inside"] = await js("(()=>{const R=id=>document.getElementById(id).getBoundingClientRect(),m=R('main'),d=R('dw'),c=R('cons'),sd=document.querySelector('.side').getBoundingClientRect(),de=document.scrollingElement;return JSON.stringify({width:innerWidth,pageScrolls:de.scrollHeight>innerHeight+2,mainOverflow:getComputedStyle(document.getElementById('main')).overflowY,panelBesideNotInside:!document.getElementById('main').contains(document.getElementById('dw'))&&d.left>=m.right-1,consSameWidthAsWorkspace:Math.abs(c.left-m.left)<2&&Math.abs(c.right-m.right)<2,leftPanelToBottom:Math.abs(sd.bottom-innerHeight)<2,rightPanelToBottom:Math.abs(d.bottom-innerHeight)<2,consAboveNothingElse:c.bottom>=innerHeight-1})})()")
        # each section scrolls on its own and the panel itself does not scroll; the divider between them moves (keyboard here, the pointer is the same code)
        out["git_sections_scroll_separately"] = await js("(()=>{const top=document.getElementById('g_top'),hist=document.querySelector('#pg_body .gscroll'),dwb=document.querySelector('#dw .dw-b');const cs=e=>getComputedStyle(e).overflowY;return JSON.stringify({top:cs(top),history:cs(hist),panelScrolls:cs(dwb)==='auto'&&dwb.scrollHeight>dwb.clientHeight+2})})()")
        out["git_divider_moves"] = await js("(()=>{const d=document.getElementById('g_div'),t=document.getElementById('g_top');if(!d)return 'no divider';const h0=t.getBoundingClientRect().height;d.focus();d.dispatchEvent(new KeyboardEvent('keydown',{key:'ArrowDown',bubbles:true}));const h1=t.getBoundingClientRect().height;d.dispatchEvent(new KeyboardEvent('keydown',{key:'ArrowUp',bubbles:true}));const h2=t.getBoundingClientRect().height;d.dispatchEvent(new MouseEvent('dblclick',{bubbles:true}));const bx=document.getElementById('g_split').getBoundingClientRect().height,fl=getComputedStyle(t).flex;return JSON.stringify({h0:Math.round(h0),h1:Math.round(h1),box:Math.round(bx),flex:fl,grew:h1>h0,backAgain:Math.abs(h2-h0)<2,resetTo:document.getElementById('g_div').getAttribute('aria-valuenow'),role:d.getAttribute('role')})})()")
        # history rows: no contributor name or time on the row; they are the row's hover tooltip
        await js(f"G.repo={json.dumps(str(repo))};G.sel.clear();G.info=null;dwOpen('git',true);gitLoad();1")      # the repository that has commits
        await asyncio.sleep(3)
        out["history_rows_hide_author_and_time"] = await js("(()=>{const r=document.querySelector('#pg_body #g_hist .fl');if(!r)return 'no rows';const tip=r.dataset.tip||'';r.dispatchEvent(new MouseEvent('mouseover',{bubbles:true}));const t=document.getElementById('ntip');return JSON.stringify({tip,onRow:!!r.querySelector('.mut'),shown:!t.hidden&&t.textContent===tip})})()")
        out["git_stage_buttons_are_icons"] = await js("['g_stall','g_stsel','g_unsel','g_ref'].every(id=>{const b=document.getElementById(id);return !!b&&!!b.querySelector('svg')&&!b.textContent.trim()&&!!b.title&&!!b.getAttribute('aria-label')})")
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
        # the long note about what a run record keeps is an info icon: gone from the page text, shown as a tooltip on hover
        out["run_note_is_a_tooltip"] = await js("(()=>{const b=document.querySelector('#pg_body .ninfo');if(!b)return 'no info icon';const inTip=b.dataset.tip.includes('never keeps heavy files'),onPage=document.getElementById('pg_body').textContent.includes('never keeps heavy files');b.dispatchEvent(new MouseEvent('mouseover',{bubbles:true}));const t=document.getElementById('ntip');return JSON.stringify({inTip,onPage,shownOnHover:!t.hidden&&t.textContent.includes('never keeps heavy files')})})()")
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
        for _ in range(40):                                       # saving re-renders the panel: wait for the warning to be drawn rather than for a fixed time
            if await js("!!(document.getElementById('g_ign_w')&&document.getElementById('g_ign_w').textContent.includes('still blocked'))"):
                break
            await asyncio.sleep(0.5)
        out["ignore_warning_shown"] = await js("!!(document.getElementById('g_ign_w')&&document.getElementById('g_ign_w').textContent.includes('still blocked'))")
        out["ignore_saved_on_disk"] = (r2 / ".gitignore").read_text().count("!*.fasta") == 1 and "# >>> your rules" in (r2 / ".gitignore").read_text()
        await js("document.getElementById('g_ign_p').value='reads/S1_R1.fastq.gz';document.getElementById('g_ign_c').click();1")
        await asyncio.sleep(2)
        out["ignore_check_text"] = await js("document.getElementById('g_ign_res').textContent")
        # find an isolate without knowing its accession, pick one, and see its details
        await js("nrOpen();nrGo(1);1")                      # the Data step is inside the New run pop-up
        await asyncio.sleep(2)
        await js("document.getElementById('facc').open=true;document.getElementById('fs_kind').value='genome';document.getElementById('fs_country').value='Nigeria';document.getElementById('fs_go').click();1")
        await asyncio.sleep(8)
        out["find_rows"] = await js("document.querySelectorAll('#fs_res [data-fsr]').length")
        out["find_note"] = await js("(document.querySelector('#fs_res .mut')||{}).textContent")
        await js("document.querySelector('#fs_res [data-fsr]').click();1")
        await asyncio.sleep(6)
        out["picked_accession"] = await js("document.getElementById('fa').value")
        out["lookup_shown"] = await js("document.getElementById('fapv').textContent.slice(0,120)")
        # colours in the console
        await js("document.getElementById('cb').innerHTML=logHtml(['=== step ===','WARN: slow','ERROR: boom','0 errors','fine'].join(String.fromCharCode(10)));1")
        out["console_colours"] = await js("[...document.querySelectorAll('#cb span')].map(s=>s.className).join(',')")
        # the rest of the page still works: the pipeline view and the stage multi-select
        await js("gotoStep('pathogen');1")
        await asyncio.sleep(1.5)
        await js("nrClose(false);1")
        await asyncio.sleep(1)
        out["pathogen_step_renders"] = await js("document.getElementById('stepbody').innerHTML.length>200")
        # Study folder tab: the current study on top (its contents shown), the earlier studies below, each closed; a divider between
        await js("dwOpen('folder',true);1")
        await asyncio.sleep(3)
        out["study_tab_layout"] = await js("""(()=>{const top=document.getElementById('st_top'),prev=document.getElementById('st_prev'),cur=document.getElementById('st_cur');if(!top)return 'no study tab';
          const name=top.querySelector('.stname').textContent,curRows=[...cur.querySelectorAll(':scope > .tn')].length,prevRows=[...prev.querySelectorAll(':scope > .tn')],
          closed=prevRows.every(n=>{const k=n.querySelector(':scope > .tk');return !k||k.style.display==='none'}),dupe=prevRows.some(n=>(n.querySelector('.tg[data-rel]')||{dataset:{}}).dataset.rel===name);
          const d=document.getElementById('st_div'),h0=top.getBoundingClientRect().height;d.focus();d.dispatchEvent(new KeyboardEvent('keydown',{key:'ArrowDown',bubbles:true}));const h1=top.getBoundingClientRect().height;d.dispatchEvent(new MouseEvent('dblclick',{bubbles:true}));
          return JSON.stringify({current:name,currentContentsShown:curRows>0,previousStudies:prevRows.length,allClosed:closed,currentNotRepeated:!dupe,dividerMoves:h1>h0,eachOwnScroll:getComputedStyle(top).overflowY+'/'+getComputedStyle(document.querySelector('#st_bot .gscroll')).overflowY})})()""")
        # Dashboard tab: always next to Overview, cannot be closed, lists the runs that have results
        await js("document.querySelector('[data-mt=\"page|dash\"]').click();1")
        await asyncio.sleep(2)
        out["dashboard_tab"] = await js("""(()=>{const tab=document.querySelector('#mtabs [data-mt="page|dash"]'),tabs=[...document.querySelectorAll('#mtabs [data-mt]')].map(x=>x.dataset.mt);
          return JSON.stringify({pinnedSecond:tabs[1]==='page|dash',noCloseButton:!tab.querySelector('.x'),active:tab.getAttribute('aria-selected'),viewShown:!document.getElementById('v_dash').hidden,
            runsListed:document.getElementById('ds_run').options.length,buildButton:!document.getElementById('ds_build').hidden,menuItem:!!document.getElementById('nv_dash')})})()""")
        # Run tab: compact, one row per step; a step's Report opens as a tab in the workspace; a file opens with an outside program (install offered when missing)
        await js("RN.run='r1';RN.open.clear();dwOpen('run',true);1")
        await asyncio.sleep(3)
        out["run_tab_steps"] = await js("""(()=>{const rows=[...document.querySelectorAll('#rn_list .rnstep')];if(!rows.length)return 'no steps';
          const titles=rows.map(r=>r.querySelector('.rnt b').textContent);return JSON.stringify({run:document.getElementById('rn_run').value,steps:titles,withReport:rows.filter(r=>r.querySelector('.rnrep')).length,
            collapsedByDefault:rows.every(r=>!r.classList.contains('open')),compactRowHeight:Math.round(rows[0].getBoundingClientRect().height)})})()""")
        await js("document.querySelector('#rn_list .rnstep[data-id=\"05_genome_qc\"] .rnrep').click();1")
        await asyncio.sleep(2)
        out["run_tab_report_opens_in_workspace"] = await js("JSON.stringify({tab:MT.tabs.some(t=>t.kind==='report'&&t.path==='r1/results/05_genome_qc/consensus_qc.tsv'),active:MT.active===mtKey({kind:'report',path:'r1/results/05_genome_qc/consensus_qc.tsv'}),viewShown:!document.getElementById('v_doc').hidden})")
        await js("document.querySelector('#rn_list .rnstep[data-id=\"07_phylo\"] .rnh').click();1")
        await asyncio.sleep(1)
        out["run_tab_open_with_menu"] = await js("""(()=>{const rows=[...document.querySelectorAll('#rn_list .rnf')];const tree=rows.find(r=>r.dataset.path.endsWith('.treefile')),aln=rows.find(r=>r.dataset.path.endsWith('.aln.fasta'));
          tree.querySelector('[data-act=with]').click();const m1=document.getElementById('vmenu');const t1=m1?m1.textContent:'';
          aln.querySelector('[data-act=with]').click();const m2=document.getElementById('vmenu');const t2=m2?m2.textContent:'';
          return JSON.stringify({treeOffers:['FigTree','TreeViewer'].filter(x=>t1.includes(x)),alignmentOffers:['AliView'].filter(x=>t2.includes(x)),installOrOpenButtons:m2?m2.querySelectorAll('[data-vm]').length:0,noteNoAdmin:t2.includes('No administrator rights')||t2.includes('Open in AliView')})})()""")
        await js("vmClose();1")
        # Runs & results: compact rows with icon actions, a New run button, and a real confirmation dialog for deleting
        await js("showView('runs');loadRuns();1")
        await asyncio.sleep(3)
        out["runs_page_compact"] = await js("""(()=>{const rows=[...document.querySelectorAll('#runs .rrow')];if(!rows.length)return 'no rows';const r=rows[0],btns=[...r.querySelectorAll('.racts .ib')];
          return JSON.stringify({rows:rows.length,rowHeight:Math.round(r.getBoundingClientRect().height),actionsAreIcons:btns.length>=4&&btns.every(b=>b.querySelector('svg')&&!b.textContent.trim()&&b.title&&b.getAttribute('aria-label')),newRunButton:!!document.getElementById('rn_new'),
            introIsATooltip:!!document.querySelector('#v_runs .viewhd .ninfo[data-tip]')})})()""")
        await js("document.getElementById('rn_new').click();1")
        await asyncio.sleep(1.5)
        out["new_run_button_opens_the_popup"] = await js("JSON.stringify({popup:document.getElementById('nrdlg').open,step:S.step})")
        await js("nrClose(false);1")
        await asyncio.sleep(0.5)
        await js("window.__del=deleteRun('r2');1")
        await asyncio.sleep(1.5)
        out["delete_dialog"] = await js("""(()=>{const d=document.getElementById('cfdlg');if(!d)return 'no dialog';const ok=d.querySelector('#cf_ok'),inp=d.querySelector('#cf_in');
          const before=ok.disabled;inp.value='wrong';inp.dispatchEvent(new Event('input'));const wrong=ok.disabled;inp.value='r2';inp.dispatchEvent(new Event('input'));const right=!ok.disabled;
          return JSON.stringify({title:d.querySelector('h3').textContent,names:d.querySelector('#cf_b').textContent.includes('r2'),dangerStyle:d.classList.contains('danger'),
            disabledUntilNameTyped:before&&wrong&&right,cancelFocusedFirst:document.activeElement===inp||document.activeElement.id==='cf_no',modal:d.open})})()""")
        await js("document.getElementById('cf_no').click();1")
        await asyncio.sleep(1)
        out["delete_cancel_keeps_the_run"] = await js("JSON.stringify({dialogGone:!document.getElementById('cfdlg'),runStillListed:[...document.querySelectorAll('#runs .rrow')].some(r=>r.textContent.includes('r2'))})")
        # Esc also cancels
        await js("window.__del=deleteRun('r2');1")
        await asyncio.sleep(1)
        await call("Input.dispatchKeyEvent", type="keyDown", key="Escape", code="Escape", windowsVirtualKeyCode=27)
        await call("Input.dispatchKeyEvent", type="keyUp", key="Escape", code="Escape", windowsVirtualKeyCode=27)
        await asyncio.sleep(1)
        out["delete_escape_cancels"] = await js("!document.getElementById('cfdlg')")
        # Dashboard follows the current directory's run and says which one it shows
        await js("DS.manual=false;DS.sel='';showView('dash');1")
        await asyncio.sleep(4)
        out["dashboard_follows_current_run"] = await js("JSON.stringify({picked:DS.sel,why:DS.why,hasResults:(DS.runs.find(r=>r.name===DS.sel)||{}).has_results,message:document.getElementById('ds_msg').textContent.slice(0,80)})")
        # workspace tab bar: with many tabs open it scrolls left-right only; its height fits the tabs (no vertical scroll)
        await js("for(let i=0;i<14;i++)MT.tabs.push({kind:'report',id:'report|r1/x'+i,path:'r1/x'+i,name:'a-long-report-name-number-'+i+'.html'});renderTabs();1")
        out["tab_bar_scrolls_sideways_only"] = await js("""(()=>{const b=document.getElementById('mtabs'),cs=getComputedStyle(b),tab=b.querySelector('.mtab');
          return JSON.stringify({overflowY:cs.overflowY,overflowX:cs.overflowX,verticalScroll:b.scrollHeight>b.clientHeight+1,horizontalScroll:b.scrollWidth>b.clientWidth,barHeight:Math.round(b.getBoundingClientRect().height),tabHeight:Math.round(tab.getBoundingClientRect().height)})})()""")
        await js("MT.tabs=MT.tabs.filter(t=>!String(t.id).startsWith('report|r1/x'));renderTabs();1")
        # Git history hover: the message, who and when, and how much it changed
        await js("dwOpen('git',true);1")
        await asyncio.sleep(3)
        await js(f"G.repo={json.dumps(str(repo))};G.sel.clear();G.info=null;dwOpen('git',true);gitLoad();1")      # the repository that has commits
        await asyncio.sleep(3)
        out["history_tooltip_details"] = await js("""(()=>{const rows=[...document.querySelectorAll('#pg_body #g_hist .fl')];if(!rows.length)return JSON.stringify({noRows:true,repo:G.repo,info:G.info&&{is_repo:G.info.is_repo,kind:G.info.kind},body:document.getElementById('pg_body').textContent.slice(0,120)});
          const r=rows.find(x=>/changed/.test(x.dataset.tip||''))||rows[0];r.dispatchEvent(new MouseEvent('mouseover',{bubbles:true}));const t=document.getElementById('ntip');
          return JSON.stringify({tip:r.dataset.tip,shown:!t.hidden&&t.textContent===r.dataset.tip,keepsLineBreaks:getComputedStyle(t).whiteSpace==='pre-line',hasAuthorAndEmail:/<[^>]+@[^>]+>/.test(r.dataset.tip),
            hasLines:/\+\d+ added · −\d+ removed/.test(r.dataset.tip),hasFiles:/\d+ files? changed/.test(r.dataset.tip),rows:rows.length,repo:G.repo,isRepo:G.info&&G.info.is_repo})})()""")
        out["debug_git_state"] = await js("""(async()=>{const st=await fetch('/api/git/status?repo='+encodeURIComponent(G.repo)).then(r=>r.json());const lg=await fetch('/api/git/log?repo='+encodeURIComponent(G.repo)+'&n=5').then(r=>r.json());
          return JSON.stringify({repo:G.repo,is_repo:st.is_repo,project:st.project,wsPath:S.ws&&S.ws.path,logError:lg.error||null,logRows:(lg.log||[]).length,tab:DW.tab,dockOpen:dwIsOpen()})})()""")
        # a server older than the page is caught on load, with a Restart button
        await js("""window.__of=window.fetch;window.fetch=(u,o)=>String(u).includes('/api/runs')?Promise.resolve(new Response(JSON.stringify({version:'x',api_level:1,runs:[]}))):window.__of(u,o);loadRuns();1""")
        await asyncio.sleep(1.5)
        out["stale_server_is_caught_with_restart"] = await js("""(()=>{const s=document.getElementById('stale'),b=document.getElementById('stale_b');return JSON.stringify({banner:s.style.display==='block',title:document.getElementById('stale_t').textContent,restartButton:b.style.display!=='none',says:document.getElementById('stale_p').textContent.includes('Press Restart'),text:document.getElementById('stale_p').textContent.slice(0,200)})})()""")
        await js("window.fetch=window.__of;document.getElementById('stale').style.display='none';1")
        # New run, end to end: the pop-up asks for pathogen, data and sample sheet/metadata; finishing creates the run; the pop-up goes; the left panel carries on
        reads = (ROOT / "tests" / "data" / "fastq").resolve()
        meta = (ROOT / "tests" / "data" / "metadata.xlsx").resolve()

        async def wait_for(expr, secs=45):
            t0 = time.time()
            while time.time() - t0 < secs:
                if await js(expr):
                    return round(time.time() - t0, 1)
                await asyncio.sleep(0.4)
            return None
        await js("S.runName='';S.lockedRun='';showView('runs');nrOpen();1")
        await asyncio.sleep(2)
        out["new_run_popup_opens"] = await js("""JSON.stringify({open:document.getElementById('nrdlg').open,step:S.step,chips:[...document.querySelectorAll('#nr_steps li')].map(x=>x.textContent.trim()),
          hostsTheStepPage:document.getElementById('nr_body').contains(document.getElementById('v_pipeline')),nextLabel:document.getElementById('nr_next').textContent,backDisabled:document.getElementById('nr_back').disabled})""")
        await js("document.getElementById('nr_next').click();1")
        out["secs_next_from_pathogen"] = await wait_for("S.step==='data'")
        await js("document.getElementById('nr_next').click();1")                       # no data chosen yet
        await wait_for("document.getElementById('nr_msg').className==='err'", 45)
        out["new_run_blocked_without_data"] = await js("""JSON.stringify({stillOnData:S.step==='data',message:document.getElementById('nr_msg').textContent.slice(0,80),noRunYet:!hasRun()})""")
        await js("document.getElementById('rd').value=" + json.dumps(str(reads)) + ";detect();1")
        await wait_for("S.det&&S.det.n_samples>0", 30)
        await js("document.getElementById('nr_next').click();1")
        out["secs_next_from_data"] = await wait_for("S.step==='sheet'")
        await js("(()=>{const m=document.getElementById('md');if(m){m.value=" + json.dumps(str(meta)) + ";m.dispatchEvent(new Event('change',{bubbles:true}))}})();1")
        await asyncio.sleep(1)
        out["new_run_last_step"] = await js("JSON.stringify({step:S.step,button:document.getElementById('nr_next').textContent,samplesFound:S.det&&S.det.n_samples})")
        await js("document.getElementById('nr_next').click();1")
        out["secs_create"] = await wait_for("hasRun()", 60)
        await wait_for("[...document.querySelectorAll('#runs .rmain[data-cur]')].some(r=>r.dataset.cur===S.runName)", 20)
        out["new_run_created"] = await js("""JSON.stringify({popupGone:!document.getElementById('nrdlg').open,pageBack:!document.getElementById('nr_body').contains(document.getElementById('v_pipeline')),hasRun:hasRun(),run:S.runName,
          state:S.runState,nowOn:S.step,leftPanelContinues:S.view==='pipeline'&&!NR.open,runListed:[...document.querySelectorAll('#runs .rmain[data-cur]')].some(r=>r.dataset.cur===S.runName)})""")
        await js("gotoStep('data');1")
        await asyncio.sleep(1.5)
        out["inputs_are_fixed_after_creation"] = await js("""JSON.stringify({summary:!!document.querySelector('#stepbody .lockcard'),says:(document.querySelector('#stepbody .lockh')||{}).textContent,noInputField:!document.getElementById('rd'),folderShownByNameOnly:(document.querySelector('#stepbody .lkr:nth-child(2) dd')||{}).textContent})""")
        await js("gotoStep('qc');1")
        await asyncio.sleep(1)
        out["workflow_continues_for_the_run"] = await js("JSON.stringify({step:S.step,popup:document.getElementById('nrdlg').open})")
        await js("S.runName='';S.lockedRun='';gotoStep('qc');1")
        await asyncio.sleep(1.5)
        out["no_run_means_the_pop_up_opens_instead"] = await js("JSON.stringify({popup:document.getElementById('nrdlg').open,onPathogen:S.step==='pathogen'})")
        await js("nrClose(false);1")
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
