// Browser check for a generated dashboard (headless Edge via the Chrome DevTools Protocol; node 22 has a global WebSocket).
//   node tools/check_dashboard.js <dashboard.html> [screenshot prefix] [--dark] [--width 1400]
// Asserts: no console errors or exceptions, no network requests, every tab opens, every 'ok' panel drew at least one SVG element (or a table), the table toggle works,
// the theme button works. Screenshots of each tab are written to <prefix>_<pack>_<tab>.png (full page height).
const {spawn} = require('child_process');
const fs = require('fs');
const os = require('os');
const path = require('path');
const args = process.argv.slice(2);
const file = path.resolve(args[0] || 'dashboard.html');
const prefix = args[1] && !args[1].startsWith('--') ? args[1] : path.join(os.tmpdir(), 'dash');
const dark = args.includes('--dark');
const wi = args.indexOf('--width');
const width = wi >= 0 ? +args[wi + 1] : 1400;
const edge = process.env.EDGE || 'C:\\Program Files (x86)\\Microsoft\\Edge\\Application\\msedge.exe';
const port = 9300 + Math.floor(Math.random() * 500);
const profile = fs.mkdtempSync(path.join(os.tmpdir(), 'edge_dash_'));
const proc = spawn(edge, ['--headless=new', `--remote-debugging-port=${port}`, `--user-data-dir=${profile}`, `--window-size=${width},1000`, '--no-first-run', '--disable-gpu', 'about:blank'], {stdio: 'ignore'});
const sleep = ms => new Promise(r => setTimeout(r, ms));
const problems = [];
const report = {file, tabs: [], panels: {}};
(async () => {
  let tabs;
  for (let i = 0; i < 40; i++) { try { tabs = await (await fetch(`http://127.0.0.1:${port}/json`)).json(); if (tabs.find(t => t.type === 'page')) break; } catch (e) {} await sleep(250); }
  const ws = new WebSocket(tabs.find(t => t.type === 'page').webSocketDebuggerUrl);
  await new Promise(r => ws.onopen = r);
  let id = 0; const pend = {}; const net = [];
  ws.onmessage = e => {
    const m = JSON.parse(e.data);
    if (m.id && pend[m.id]) pend[m.id](m.result || m.error);
    if (m.method === 'Runtime.exceptionThrown') problems.push('exception: ' + (m.params.exceptionDetails.exception && m.params.exceptionDetails.exception.description || m.params.exceptionDetails.text));
    if (m.method === 'Runtime.consoleAPICalled' && (m.params.type === 'error' || m.params.type === 'assert')) problems.push('console.' + m.params.type + ': ' + m.params.args.map(a => a.value || a.description).join(' '));
    if (m.method === 'Log.entryAdded' && m.params.entry.level === 'error') problems.push('log: ' + m.params.entry.text + ' ' + (m.params.entry.url || ''));
    if (m.method === 'Network.requestWillBeSent' && !/^(file|data|blob):/.test(m.params.request.url)) net.push(m.params.request.url);
  };
  const send = (method, params = {}) => new Promise(r => { const i = ++id; pend[i] = r; ws.send(JSON.stringify({id: i, method, params})); });
  const ev = async x => { const r = await send('Runtime.evaluate', {expression: x, awaitPromise: true, returnByValue: true}); if (r.exceptionDetails) problems.push('eval: ' + r.exceptionDetails.text); return r.result && r.result.value; };
  await send('Runtime.enable'); await send('Page.enable'); await send('Log.enable'); await send('Network.enable');
  await send('Emulation.setDeviceMetricsOverride', {width, height: 1000, deviceScaleFactor: 1, mobile: width < 700});
  if (dark) await send('Emulation.setEmulatedMedia', {features: [{name: 'prefers-color-scheme', value: 'dark'}]});
  await send('Page.navigate', {url: 'file:///' + file.replace(/\\/g, '/')});
  await sleep(1800);
  const info = await ev(`JSON.stringify({packs:GS.data.packs.map(p=>({id:p.id,tabs:p.tabs.map(t=>t.id)}))})`);
  const packs = JSON.parse(info).packs;
  for (const pk of packs) {
    if (packs.length > 1) { await ev(`document.getElementById('packSel').value='${pk.id}';document.getElementById('packSel').dispatchEvent(new Event('change'))`); await sleep(400); }
    for (const t of pk.tabs) {
      await ev(`document.getElementById('tb-${t}').click()`); await sleep(500);
      const st = JSON.parse(await ev(`(()=>{const tab=document.getElementById('tab-${t}');const out=[];tab.querySelectorAll('section.panel[id]').forEach(s=>{const n=s.querySelector('.na');out.push({id:s.id,na:!!n,svg:s.querySelectorAll('.chart svg *').length,table:s.querySelectorAll('.chart table').length,txt:(s.querySelector('.chart')||{}).textContent?.length||0});});return JSON.stringify(out)})()`));
      report.tabs.push(pk.id + '/' + t);
      for (const p of st) {
        report.panels[p.id] = p;
        if (!p.na && p.svg === 0 && p.table === 0 && p.txt < 5) problems.push(`panel ${p.id} is 'ok' but drew nothing`);
      }
      const m = await send('Page.getLayoutMetrics');
      const h = Math.ceil((m.cssContentSize || m.contentSize).height);
      const shot = await send('Page.captureScreenshot', {format: 'png', captureBeyondViewport: true, clip: {x: 0, y: 0, width, height: Math.min(h, 16000), scale: 1}});
      const out = `${prefix}_${pk.id}_${t}${dark ? '_dark' : ''}.png`;
      fs.writeFileSync(out, Buffer.from(shot.data, 'base64'));
      report.tabs[report.tabs.length - 1] += ` (${out})`;
    }
  }
  // table toggle and theme on the first panel that has one
  const tog = await ev(`(()=>{const b=document.querySelector('.tools button[aria-pressed]');if(!b)return 'none';b.click();const s=b.closest('section');const shown=!s.querySelector('.tabular').hidden&&s.querySelector('.chart').hidden;b.click();return shown?'ok':'fail';})()`);
  if (tog === 'fail') problems.push('table toggle did not switch the view');
  report.tableToggle = tog;
  const th = await ev(`(()=>{const b=document.getElementById('themeBtn');b.click();const a=document.documentElement.getAttribute('data-theme');b.click();const c=document.documentElement.getAttribute('data-theme');b.click();return a+'|'+c+'|'+document.documentElement.getAttribute('data-theme');})()`);
  report.theme = th; if (!/light/.test(th) || !/dark/.test(th)) problems.push('theme button did not cycle: ' + th);
  const bad = await ev(`document.documentElement.outerHTML.match(/https?:\\/\\/[^"'\\s<>)]+/g)||[]`);
  const urls = (bad || []).filter(u => !/^https?:\/\/(www\.w3\.org)/.test(u));
  if (urls.length) problems.push('external URLs in the page: ' + urls.slice(0, 3).join(', '));
  if (net.length) problems.push('network requests: ' + net.slice(0, 3).join(', '));
  report.problems = problems;
  console.log(JSON.stringify(report, null, 1));
  ws.close(); proc.kill();
  try { fs.rmSync(profile, {recursive: true, force: true}); } catch (e) {}
  process.exit(problems.length ? 1 : 0);
})().catch(e => { console.log('FAIL', e); try { proc.kill(); } catch (x) {} process.exit(2); });
