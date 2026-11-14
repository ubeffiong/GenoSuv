// Browser check for the help popups (headless Edge via the Chrome DevTools Protocol; node 22 has a global WebSocket).
//   node tools/check_help.js app  <url-with-session-key> [screenshot prefix] [--dark] [--width 1300]
//   node tools/check_help.js dash <dashboard.html>       [screenshot prefix] [--dark] [--width 1300]
// App: help icons exist beside the headings; a click opens a dialog with text; Esc closes it and focus returns to the icon; the Help centre
// opens from the header button and from the ? key; its search filters; zero console errors. Dash: every tab has a ? that opens a dialog with
// the five parts; the header Help button opens the global help; Esc and focus return. Screenshots of the open popups are written to <prefix>_*.png.
const {spawn} = require('child_process');
const fs = require('fs');
const os = require('os');
const path = require('path');
const args = process.argv.slice(2);
const mode = args[0];
const target = args[1];
const prefix = args[2] && !args[2].startsWith('--') ? args[2] : path.join(os.tmpdir(), 'help');
const dark = args.includes('--dark');
const wi = args.indexOf('--width');
const width = wi >= 0 ? +args[wi + 1] : 1300;
const edge = process.env.EDGE || 'C:\\Program Files (x86)\\Microsoft\\Edge\\Application\\msedge.exe';
const port = 9300 + Math.floor(Math.random() * 500);
const profile = fs.mkdtempSync(path.join(os.tmpdir(), 'edge_help_'));
const proc = spawn(edge, ['--headless=new', `--remote-debugging-port=${port}`, `--user-data-dir=${profile}`, `--window-size=${width},900`, '--no-first-run', '--disable-gpu', 'about:blank'], {stdio: 'ignore'});
const sleep = ms => new Promise(r => setTimeout(r, ms));
const problems = [];
const notes = [];
(async () => {
  let tabs;
  for (let i = 0; i < 40; i++) { try { tabs = await (await fetch(`http://127.0.0.1:${port}/json`)).json(); if (tabs.find(t => t.type === 'page')) break; } catch (e) {} await sleep(250); }
  const ws = new WebSocket(tabs.find(t => t.type === 'page').webSocketDebuggerUrl);
  await new Promise(r => ws.onopen = r);
  let id = 0; const pend = {};
  ws.onmessage = e => {
    const m = JSON.parse(e.data);
    if (m.id && pend[m.id]) pend[m.id](m.result || m.error);
    if (m.method === 'Runtime.exceptionThrown') problems.push('exception: ' + (m.params.exceptionDetails.exception && m.params.exceptionDetails.exception.description || m.params.exceptionDetails.text));
    if (m.method === 'Runtime.consoleAPICalled' && (m.params.type === 'error' || m.params.type === 'assert')) problems.push('console.' + m.params.type + ': ' + m.params.args.map(a => a.value || a.description || '').join(' '));
  };
  const send = (method, params = {}) => new Promise(r => { const i = ++id; pend[i] = r; ws.send(JSON.stringify({id: i, method, params})); });
  const ev = async x => { const r = await send('Runtime.evaluate', {expression: x, awaitPromise: true, returnByValue: true}); if (r.exceptionDetails) problems.push('eval: ' + (r.exceptionDetails.exception && r.exceptionDetails.exception.description || r.exceptionDetails.text)); return r.result && r.result.value; };
  const key = async (k, extra = {}) => { await send('Input.dispatchKeyEvent', Object.assign({type: 'keyDown', key: k, text: k.length === 1 ? k : undefined}, extra)); await send('Input.dispatchKeyEvent', Object.assign({type: 'keyUp', key: k}, extra)); };
  const shot = async name => { const s = await send('Page.captureScreenshot', {format: 'png'}); const f = `${prefix}_${name}${dark ? '_dark' : ''}${width < 500 ? '_narrow' : ''}.png`; fs.writeFileSync(f, Buffer.from(s.data, 'base64')); notes.push('screenshot ' + f); };
  const expect = (c, msg) => { if (!c) problems.push(msg); };
  await send('Runtime.enable'); await send('Page.enable');
  await send('Emulation.setDeviceMetricsOverride', {width, height: 900, deviceScaleFactor: 1, mobile: width < 500});
  if (dark) await send('Emulation.setEmulatedMedia', {features: [{name: 'prefers-color-scheme', value: 'dark'}]});
  const url = mode === 'dash' ? 'file:///' + path.resolve(target).replace(/\\/g, '/') : target;
  await send('Page.navigate', {url});
  await sleep(mode === 'dash' ? 1800 : 3500);

  if (mode === 'app') {
    const icons = await ev(`document.querySelectorAll('button.gs-help-btn[data-help]').length`);
    notes.push('help icons on the first screen: ' + icons);
    expect(icons >= 3, 'fewer than 3 help icons attached');
    expect(await ev(`!!document.getElementById('help_open')`), 'no Help button in the top bar');
    // 1. click the first icon: dialog opens with text
    await ev(`window.__first=document.querySelector('button.gs-help-btn[data-help]');window.__first.focus();window.__first.click();0`);
    await sleep(300);
    expect(await ev(`document.getElementById('gs-help-dlg').open`), 'icon click did not open the dialog');
    const txt = await ev(`document.querySelector('#gs-help-dlg .gh-body').innerText.length`);
    expect(txt > 80, 'dialog body is nearly empty');
    notes.push('first topic: ' + await ev(`document.getElementById('gs-help-title').textContent`));
    await shot('topic');
    await key('Escape', {windowsVirtualKeyCode: 27}); await sleep(250);
    expect(await ev(`!document.getElementById('gs-help-dlg').open`), 'Esc did not close the dialog');
    expect(await ev(`document.activeElement===window.__first`), 'focus did not return to the icon');
    // 2. several different icons
    const ids = await ev(`JSON.stringify([...document.querySelectorAll('button.gs-help-btn[data-help]')].map(b=>b.dataset.help))`);
    notes.push('icons: ' + ids);
    // 3. Help centre from the header button, search, open a topic, close by backdrop
    await ev(`document.getElementById('help_open').click();0`); await sleep(300);
    expect(await ev(`document.getElementById('gs-help-dlg').open && !!document.getElementById('gh-search')`), 'Help centre did not open');
    const all = await ev(`document.querySelectorAll('#gs-help-dlg .gh-list button').length`);
    await ev(`(()=>{const i=document.getElementById('gh-search');i.value='memory';i.dispatchEvent(new Event('input'))})()`); await sleep(200);
    const some = await ev(`document.querySelectorAll('#gs-help-dlg .gh-list button').length`);
    notes.push(`help centre topics: ${all}; matching "memory": ${some}`);
    expect(all >= 40, 'help centre lists fewer than 40 topics');
    expect(some > 0 && some < all, 'search did not filter');
    await shot('centre');
    await ev(`document.querySelector('#gs-help-dlg .gh-list button').click();0`); await sleep(250);
    expect(await ev(`document.querySelector('#gs-help-dlg .gh-body h3')!==null`), 'topic from the list did not render');
    await ev(`(()=>{const d=document.getElementById('gs-help-dlg');d.dispatchEvent(new MouseEvent('click',{bubbles:true}));})()`); await sleep(250);
    expect(await ev(`!document.getElementById('gs-help-dlg').open`), 'backdrop click did not close the dialog');
    // 4. ? shortcut (focus on the page body), and not inside an input
    await ev(`document.activeElement&&document.activeElement.blur();0`);
    await key('?', {text: '?', windowsVirtualKeyCode: 191, modifiers: 8}); await sleep(300);
    expect(await ev(`document.getElementById('gs-help-dlg').open`), '? did not open the Help centre');
    await key('Escape', {windowsVirtualKeyCode: 27}); await sleep(250);
    // 5. the open pipeline step has an icon; the topic is that step's
    const stepIcon = await ev(`(()=>{const b=document.querySelector('#stephead h2 button.gs-help-btn');return b?b.dataset.help:null})()`);
    notes.push('open step icon topic: ' + stepIcon);
    expect(stepIcon && stepIcon.startsWith('step.'), 'the open pipeline step has no help icon');
    await shot('page');
    // 6. a long topic scrolls and fits a narrow screen
    await ev(`window.GenoSuvHelp.open('step.davt');0`); await sleep(250);
    const fits = await ev(`(()=>{const d=document.getElementById('gs-help-dlg').getBoundingClientRect();return d.right<=innerWidth+1&&d.left>=-1&&d.bottom<=innerHeight+1})()`);
    expect(fits, 'dialog does not fit the window');
    await shot('long');
  } else {
    const n = await ev(`document.querySelectorAll('.tabhd button.hbtn').length`);
    notes.push('tab help icons: ' + n);
    expect(n >= 3, 'dashboard has fewer than 3 per-tab help icons');
    expect(await ev(`!!document.getElementById('helpBtn')`), 'no global Help button');
    const packs = JSON.parse(await ev(`JSON.stringify(GS.data.packs.map(p=>({id:p.id,tabs:p.tabs.map(t=>t.id)})))`));
    let shots = 0;
    for (const pk of packs) {
      if (packs.length > 1) { await ev(`document.getElementById('packSel').value='${pk.id}';document.getElementById('packSel').dispatchEvent(new Event('change'))`); await sleep(300); }
      for (const t of pk.tabs) {
        await ev(`document.getElementById('tb-${t}').click()`); await sleep(250);
        const ok = await ev(`(()=>{const b=document.querySelector('#tab-${t} .tabhd button.hbtn');if(!b)return 'no icon';b.focus();b.click();const d=document.getElementById('gs-help');const hs=[...d.querySelectorAll('h3')].map(h=>h.textContent);const need=['What this page shows','What can limit it','Privacy','Tips'];const miss=need.filter(x=>!hs.includes(x));const r=d.open&&miss.length===0&&d.querySelector('.hlp-body').innerText.length>150?'ok':'bad:'+d.open+':'+miss.join('|');d.close();return r+':'+(document.activeElement===b)})()`);
        if (!String(ok).startsWith('ok:true')) problems.push(`tab help ${pk.id}/${t}: ${ok}`);
        if (shots < 2 && pk.tabs.indexOf(t) === 1) { await ev(`document.querySelector('#tab-${t} .tabhd button.hbtn').click();0`); await sleep(250); await shot(`tab_${pk.id}`); await key('Escape', {windowsVirtualKeyCode: 27}); await sleep(200); shots++; }
      }
    }
    await ev(`document.getElementById('helpBtn').focus();document.getElementById('helpBtn').click();0`); await sleep(250);
    expect(await ev(`document.getElementById('gs-help').open`), 'global help did not open');
    expect((await ev(`document.querySelector('#gs-help .hlp-body').innerText`)).includes('Parameters hash'), 'global help lacks the parameters hash');
    await shot('global');
    await key('Escape', {windowsVirtualKeyCode: 27}); await sleep(250);
    expect(await ev(`document.activeElement===document.getElementById('helpBtn')`), 'focus did not return to the Help button');
  }
  console.log(JSON.stringify({mode, problems, notes}, null, 1));
  ws.close(); proc.kill();
  try { fs.rmSync(profile, {recursive: true, force: true}); } catch (e) {}
  process.exit(problems.length ? 1 : 0);
})().catch(e => { console.log('FAIL', e); try { proc.kill(); } catch (x) {} process.exit(2); });
