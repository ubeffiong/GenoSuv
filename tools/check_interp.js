// Browser check for the interpretation pop-ups of a generated dashboard (headless Edge via the Chrome DevTools Protocol; node 22 has a global WebSocket).
//   node tools/check_interp.js <dashboard.html> [screenshot prefix] [--dark] [--width 1400] [--shots N]
// For EVERY panel's interpretation button: it opens a dialog with all sections and some text, Esc closes it, and focus returns to the button.
// Also: no console errors or exceptions, no network requests, the live reading line is short, the page-level help offers the markdown download, and the print
// blocks appear for the visible tab and are removed afterwards. Screenshots of the first N dialogs are written to <prefix>_dialog_<n>.png and of each tab.
const {spawn} = require('child_process');
const fs = require('fs');
const os = require('os');
const path = require('path');
const args = process.argv.slice(2);
const file = path.resolve(args[0] || 'dashboard.html');
const prefix = args[1] && !args[1].startsWith('--') ? args[1] : path.join(os.tmpdir(), 'interp');
const dark = args.includes('--dark');
const wi = args.indexOf('--width');
const width = wi >= 0 ? +args[wi + 1] : 1400;
const si = args.indexOf('--shots');
const shots = si >= 0 ? +args[si + 1] : 3;
const edge = process.env.EDGE || 'C:\\Program Files (x86)\\Microsoft\\Edge\\Application\\msedge.exe';
const port = 9800 + Math.floor(Math.random() * 150);
const profile = fs.mkdtempSync(path.join(os.tmpdir(), 'edge_interp_'));
const proc = spawn(edge, ['--headless=new', `--remote-debugging-port=${port}`, `--user-data-dir=${profile}`, `--window-size=${width},1000`, '--no-first-run', '--disable-gpu', 'about:blank'], {stdio: 'ignore'});
const sleep = ms => new Promise(r => setTimeout(r, ms));
const problems = [];
const report = {file, panels: 0, opened: 0, dialogs: []};
(async () => {
  let tabs;
  for (let i = 0; i < 40; i++) { try { tabs = await (await fetch(`http://127.0.0.1:${port}/json`)).json(); if (tabs.find(t => t.type === 'page')) break; } catch (e) {} await sleep(250); }
  const ws = new WebSocket(tabs.find(t => t.type === 'page').webSocketDebuggerUrl);
  await new Promise(r => ws.onopen = r);
  let id = 0; const pend = {}; const net = [];
  ws.onmessage = e => {
    const m = JSON.parse(e.data);
    if (m.id && pend[m.id]) pend[m.id](m.result || m.error);
    if (m.method === 'Runtime.exceptionThrown') problems.push('exception: ' + ((m.params.exceptionDetails.exception && m.params.exceptionDetails.exception.description) || m.params.exceptionDetails.text));
    if (m.method === 'Runtime.consoleAPICalled' && (m.params.type === 'error' || m.params.type === 'assert')) problems.push('console.' + m.params.type + ': ' + m.params.args.map(a => a.value || a.description || '').join(' '));
    if (m.method === 'Network.requestWillBeSent' && !/^(file|data|blob):/.test(m.params.request.url)) net.push(m.params.request.url);
  };
  const send = (method, params = {}) => new Promise(r => { const i = ++id; pend[i] = r; ws.send(JSON.stringify({id: i, method, params})); });
  const ev = async x => { const r = await send('Runtime.evaluate', {expression: x, awaitPromise: true, returnByValue: true}); if (r.exceptionDetails) problems.push('eval: ' + (r.exceptionDetails.exception && r.exceptionDetails.exception.description || r.exceptionDetails.text)); return r.result && r.result.value; };
  const key = async k => { await send('Input.dispatchKeyEvent', {type: 'keyDown', key: k, code: k, windowsVirtualKeyCode: k === 'Escape' ? 27 : 0}); await send('Input.dispatchKeyEvent', {type: 'keyUp', key: k, code: k, windowsVirtualKeyCode: k === 'Escape' ? 27 : 0}); };
  await send('Runtime.enable'); await send('Page.enable'); await send('Network.enable');
  await send('Emulation.setDeviceMetricsOverride', {width, height: 1000, deviceScaleFactor: 1, mobile: width < 700});
  if (dark) await send('Emulation.setEmulatedMedia', {features: [{name: 'prefers-color-scheme', value: 'dark'}]});
  await send('Page.navigate', {url: 'file:///' + file.replace(/\\/g, '/')});
  await sleep(1800);
  const packs = JSON.parse(await ev(`JSON.stringify(GS.data.packs.map(p=>({id:p.id,tabs:p.tabs.map(t=>t.id)})))`));
  let shotN = 0;
  for (const pk of packs) {
    if (packs.length > 1) { await ev(`document.getElementById('packSel').value='${pk.id}';document.getElementById('packSel').dispatchEvent(new Event('change'))`); await sleep(400); }
    for (const t of pk.tabs) {
      await ev(`document.getElementById('tb-${t}').click()`); await sleep(350);
      const btns = JSON.parse(await ev(`JSON.stringify([...document.querySelectorAll('#tab-${t} section.panel .ibtn')].map((b,i)=>({i:i,label:b.getAttribute('aria-label')})))`));
      const nPanels = await ev(`document.querySelectorAll('#tab-${t} section.panel[id]').length`);
      const rules = await ev(`document.querySelectorAll('#tab-${t} section.panel:not([aria-labelledby])').length`);
      report.panels += btns.length;
      if (btns.length !== nPanels) problems.push(`tab ${pk.id}/${t}: ${nPanels} panels but ${btns.length} interpretation buttons`);
      for (const b of btns) {
        const sel = `document.querySelectorAll('#tab-${t} section.panel .ibtn')[${b.i}]`;
        await ev(`${sel}.scrollIntoView({block:'center'});${sel}.focus();${sel}.click()`);
        await sleep(60);
        const d = JSON.parse(await ev(`(()=>{const d=document.getElementById('gs-help');if(!d||!d.open)return JSON.stringify({open:false});const h=[...d.querySelectorAll('.hlp-body h3')].map(x=>x.textContent);return JSON.stringify({open:true,title:d.querySelector('#gs-help-title').textContent,h:h,chars:d.querySelector('.hlp-body').textContent.length,label:document.activeElement&&document.activeElement.closest('dialog')?'in-dialog':'outside'})})()`));
        if (!d.open) { problems.push(`${pk.id}/${t}: dialog did not open for ${b.label}`); continue; }
        report.opened++;
        const need = ['What it shows', 'Why this analysis', 'How it is computed', 'Where the data come from', 'What the values say now', 'Significance', 'What it can inform', 'Cautions'];
        for (const n of need) if (!d.h.some(x => x.startsWith(n))) problems.push(`${pk.id}/${t}: ${b.label}: section "${n}" missing`);
        if (d.chars < 400) problems.push(`${pk.id}/${t}: ${b.label}: card is almost empty (${d.chars} chars)`);
        if (!/^Interpretation: /.test(d.title)) problems.push(`${pk.id}/${t}: unexpected dialog title ${d.title}`);
        if (shotN < shots) { const s = await send('Page.captureScreenshot', {format: 'png'}); const out = `${prefix}_dialog_${shotN}${dark ? '_dark' : ''}${width < 700 ? '_narrow' : ''}.png`; fs.writeFileSync(out, Buffer.from(s.data, 'base64')); report.dialogs.push(out); shotN++; }
        await key('Escape'); await sleep(40);
        const back = JSON.parse(await ev(`JSON.stringify({closed:!document.getElementById('gs-help').open,focus:document.activeElement===${sel}})`));
        if (!back.closed) { problems.push(`${pk.id}/${t}: Esc did not close ${b.label}`); await ev(`document.getElementById('gs-help').close()`); }
        if (!back.focus) problems.push(`${pk.id}/${t}: focus did not return to ${b.label}`);
      }
      const longLive = await ev(`[...document.querySelectorAll('#tab-${t} .live')].filter(x=>x.textContent.length>330).length`);
      if (longLive) problems.push(`${pk.id}/${t}: ${longLive} live reading lines are longer than 330 characters`);
    }
  }
  // print blocks appear for the visible tab and go away again
  const pb = JSON.parse(await ev(`(()=>{window.dispatchEvent(new Event('beforeprint'));const a=document.querySelectorAll('.tab.on .iprint').length;window.dispatchEvent(new Event('afterprint'));const b=document.querySelectorAll('.iprint').length;return JSON.stringify({a:a,b:b})})()`));
  report.print = pb;
  if (!(pb.a > 0) || pb.b !== 0) problems.push(`print blocks: ${JSON.stringify(pb)}`);
  // page-level help offers the download
  await ev(`document.getElementById('helpBtn').click()`); await sleep(100);
  const act = await ev(`!![...document.querySelectorAll('#gs-help .hlp-act')].find(b=>/Download interpretation/.test(b.textContent))`);
  if (!act) problems.push('page-level help has no "Download interpretation" button');
  const md = await ev(`(()=>{try{return GS.interpMarkdown().length}catch(e){return -1}})()`);
  report.markdown_chars = md;
  await ev(`document.getElementById('gs-help').close()`);
  if (net.length) problems.push('network requests: ' + net.slice(0, 3).join(', '));
  report.problems = problems;
  console.log(JSON.stringify(report, null, 1));
  ws.close(); proc.kill();
  process.exit(problems.length ? 1 : 0);
})().catch(e => { console.error('check failed', e); try { proc.kill(); } catch (x) {} process.exit(2); });
