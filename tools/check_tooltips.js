// Browser check for the hover tooltips (headless Edge via the Chrome DevTools Protocol; node 22 has a global WebSocket).
//   node tools/check_tooltips.js <url-with-session-key> [screenshot prefix] [--dark] [--width 1300]
// Checks: hovering a ? icon shows a tooltip with the topic text; a step page shows no explanatory note on the page (every note is an (i) icon or
// folded into the step's ? icon); hovering a settings (i) shows its note; leaving hides it; Escape hides it; the tooltip stays inside the window.
const {spawn} = require('child_process'), fs = require('fs'), os = require('os'), path = require('path');
const args = process.argv.slice(2), target = args[0];
const prefix = args[1] && !args[1].startsWith('--') ? args[1] : path.join(os.tmpdir(), 'tips');
const dark = args.includes('--dark'), wi = args.indexOf('--width'), width = wi >= 0 ? +args[wi + 1] : 1300;
const edge = process.env.EDGE || 'C:\\Program Files (x86)\\Microsoft\\Edge\\Application\\msedge.exe';
const port = 9300 + Math.floor(Math.random() * 500), profile = fs.mkdtempSync(path.join(os.tmpdir(), 'edge_tip_'));
const proc = spawn(edge, ['--headless=new', `--remote-debugging-port=${port}`, `--user-data-dir=${profile}`, `--window-size=${width},900`, '--no-first-run', '--disable-gpu', 'about:blank'], {stdio: 'ignore'});
const sleep = ms => new Promise(r => setTimeout(r, ms)), problems = [], notes = [];
(async () => {
  let tabs;
  for (let i = 0; i < 40; i++) { try { tabs = await (await fetch(`http://127.0.0.1:${port}/json`)).json(); if (tabs.find(t => t.type === 'page')) break; } catch (e) {} await sleep(250); }
  const ws = new WebSocket(tabs.find(t => t.type === 'page').webSocketDebuggerUrl);
  await new Promise(r => ws.onopen = r);
  let id = 0; const pend = {};
  ws.onmessage = e => { const m = JSON.parse(e.data); if (m.id && pend[m.id]) pend[m.id](m.result || m.error);
    if (m.method === 'Runtime.exceptionThrown') problems.push('exception: ' + (m.params.exceptionDetails.exception && m.params.exceptionDetails.exception.description || m.params.exceptionDetails.text)); };
  const send = (method, params = {}) => new Promise(r => { const i = ++id; pend[i] = r; ws.send(JSON.stringify({id: i, method, params})); });
  const ev = async x => { const r = await send('Runtime.evaluate', {expression: x, awaitPromise: true, returnByValue: true}); if (r.exceptionDetails) problems.push('eval: ' + (r.exceptionDetails.text || '') + ' ' + x.slice(0, 60)); return r.result && r.result.value; };
  const shot = async name => { const s = await send('Page.captureScreenshot', {format: 'png'}); const f = `${prefix}_${name}${dark ? '_dark' : ''}.png`; fs.writeFileSync(f, Buffer.from(s.data, 'base64')); notes.push('screenshot ' + f); };
  const expect = (c, msg) => { if (!c) problems.push(msg); };
  const hover = async sel => {
    const r = JSON.parse(await ev(`(()=>{const e=document.querySelector(${JSON.stringify(sel)});if(!e)return 'null';e.scrollIntoView({block:'center'});const b=e.getBoundingClientRect();return JSON.stringify({x:b.x+b.width/2,y:b.y+b.height/2})})()`));
    if (!r) return false;
    await send('Input.dispatchMouseEvent', {type: 'mouseMoved', x: 5, y: 5}); await sleep(80);
    await send('Input.dispatchMouseEvent', {type: 'mouseMoved', x: r.x, y: r.y}); await sleep(250); return true;
  };
  const tip = () => ev(`(()=>{const t=document.getElementById('gs-tip');if(!t||!t.hasAttribute('data-open'))return null;const b=t.getBoundingClientRect();return JSON.stringify({text:t.innerText,l:b.left,t:b.top,r:b.right,b:b.bottom,w:innerWidth,h:innerHeight})})()`);
  const ntip = () => ev(`(()=>{const t=document.getElementById('ntip');if(!t||t.hidden)return null;const b=t.getBoundingClientRect();return JSON.stringify({text:t.innerText,l:b.left,t:b.top,r:b.right,b:b.bottom,w:innerWidth,h:innerHeight})})()`);
  await send('Runtime.enable'); await send('Page.enable');
  await send('Emulation.setDeviceMetricsOverride', {width, height: 900, deviceScaleFactor: 1, mobile: false});
  if (dark) await send('Emulation.setEmulatedMedia', {features: [{name: 'prefers-color-scheme', value: 'dark'}]});
  await send('Page.navigate', {url: target}); await sleep(3500);

  // 1. a ? icon shows its topic on hover
  expect(await hover('button.gs-help-btn[data-help]'), 'no ? icon found');
  let t = await tip(); expect(t, 'hovering a ? icon showed no tooltip');
  if (t) { t = JSON.parse(t); notes.push('? tooltip: ' + t.text.replace(/\s+/g, ' ').slice(0, 90)); expect(t.text.length > 60, '? tooltip is nearly empty'); expect(t.l >= 0 && t.r <= t.w && t.t >= 0 && t.b <= t.h, '? tooltip leaves the window'); }
  await shot('help_hover');
  await send('Input.dispatchMouseEvent', {type: 'mouseMoved', x: 5, y: 5}); await sleep(200);
  expect(!(await tip()), 'tooltip stayed after the pointer left');

  // 2. a step page: no note left on the page, every one is an icon
  await ev(`(()=>{const b=[...document.querySelectorAll('button')].find(x=>x.textContent.trim()==='New run'&&x.offsetParent);if(b)b.click();return 0})()`); await sleep(1500);
  const info = JSON.parse(await ev(`JSON.stringify({visible:[...document.querySelectorAll('.hnote')].filter(n=>n.offsetParent!==null&&!n.hidden).map(n=>n.textContent.trim().slice(0,50)),icons:document.querySelectorAll('.ninfo').length,notes:document.querySelectorAll('.hnote').length,aboutVisible:!!document.querySelector('.about:not([hidden])')})`));
  notes.push(`step page: ${info.notes} notes, ${info.icons} (i) icons, visible notes: ${info.visible.length}, step card visible: ${info.aboutVisible}`);
  expect(info.visible.length === 0, 'notes still showing on the page: ' + JSON.stringify(info.visible));
  expect(!info.aboutVisible, 'the what-it-does card is still showing');
  await shot('step_page');
  // 3. an (i) shows its note, Escape hides it
  if (info.icons > 0) {
    expect(await hover('#stepbody .ninfo'), 'no (i) icon in the step page');
    let u = await ntip(); expect(u, 'hovering an (i) icon showed no tooltip');
    if (u) { u = JSON.parse(u); notes.push('(i) tooltip: ' + u.text.replace(/\s+/g, ' ').slice(0, 90)); expect(u.text.trim().length > 10, '(i) tooltip is empty'); expect(u.l >= 0 && u.r <= u.w && u.t >= 0 && u.b <= u.h, '(i) tooltip leaves the window'); }
    await shot('info_hover');
    await send('Input.dispatchKeyEvent', {type: 'keyDown', key: 'Escape', windowsVirtualKeyCode: 27}); await send('Input.dispatchKeyEvent', {type: 'keyUp', key: 'Escape', windowsVirtualKeyCode: 27}); await sleep(150);
    expect(!(await ntip()), 'Escape did not hide the tooltip');
  }
  // not exercised here: the step's own ? tooltip that carries the what-it-does text (the page state changes between runs); the card is checked as hidden above
  console.log(JSON.stringify({ok: problems.length === 0, problems, notes}, null, 1));
  proc.kill(); try { fs.rmSync(profile, {recursive: true, force: true}); } catch (e) {} process.exit(problems.length ? 1 : 0);
})().catch(e => { console.log('FAIL', e); proc.kill(); process.exit(1); });
