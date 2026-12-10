'use strict';
/* Help for every page of the GenoSuv app: a ? icon beside each heading opens a popup; the Help button (or the ? key) opens a searchable Help centre.
   The text comes from genosuv/data/help.json (inlined by the server as #gs-help-data). Everything is built with textContent, never HTML strings,
   so help text cannot inject markup. Icons are attached at run time from the ATTACH table below: the page's own markup is not rewritten. */
(function () {
  var dataEl = document.getElementById('gs-help-data');
  if (!dataEl) return;
  var REG;
  try { REG = JSON.parse(dataEl.textContent); } catch (e) { return; }
  var byId = {};
  REG.topics.forEach(function (t) { byId[t.id] = t; });
  var NS = 'http://www.w3.org/2000/svg';

  function el(tag, attrs, parent, text) {
    var e = document.createElement(tag);
    if (attrs) for (var k in attrs) e.setAttribute(k, attrs[k]);
    if (text !== undefined && text !== null) e.textContent = text;
    if (parent) parent.appendChild(e);
    return e;
  }
  function qmark(size) {
    var s = document.createElementNS(NS, 'svg');
    s.setAttribute('viewBox', '0 0 24 24'); s.setAttribute('aria-hidden', 'true'); s.setAttribute('focusable', 'false');
    var c = document.createElementNS(NS, 'circle'); c.setAttribute('cx', '12'); c.setAttribute('cy', '12'); c.setAttribute('r', '10'); s.appendChild(c);
    var p = document.createElementNS(NS, 'path'); p.setAttribute('d', 'M9.1 9a3 3 0 0 1 5.8 1c0 2-3 2.5-3 4.5'); s.appendChild(p);
    var d = document.createElementNS(NS, 'line'); d.setAttribute('x1', '12'); d.setAttribute('y1', '17.5'); d.setAttribute('x2', '12.01'); d.setAttribute('y2', '17.5'); s.appendChild(d);
    return s;
  }

  /* ---- tiny inline markup: **bold**, `code`, [text](help:topic.id). Anything else stays plain text. ---- */
  var TOKEN = /(\*\*[^*]+\*\*|`[^`]+`|\[[^\]]+\]\(help:[A-Za-z0-9_.\-]+\))/;
  function rich(parent, text) {
    String(text == null ? '' : text).split(TOKEN).forEach(function (part) {
      if (!part) return;
      var m;
      if ((m = /^\*\*([^*]+)\*\*$/.exec(part))) el('strong', null, parent, m[1]);
      else if ((m = /^`([^`]+)`$/.exec(part))) el('code', null, parent, m[1]);
      else if ((m = /^\[([^\]]+)\]\(help:([A-Za-z0-9_.\-]+)\)$/.exec(part))) {
        var b = el('button', { type: 'button', 'class': 'gh-link', 'data-topic': m[2] }, parent, m[1]);
        if (!byId[m[2]]) b.disabled = true;
      } else parent.appendChild(document.createTextNode(part));
    });
  }

  /* ---- the popup (one native <dialog>, reused) ---- */
  var dlg, hd, titleEl, grpEl, body, ft, status, opener = null, view = null, searchBox = null;
  function build() {
    if (dlg) return;
    dlg = el('dialog', { id: 'gs-help-dlg', 'aria-labelledby': 'gs-help-title' }, document.body);
    hd = el('div', { 'class': 'gh-hd' }, dlg);
    var tw = el('div', { style: 'flex:1;min-width:0' }, hd);
    grpEl = el('div', { 'class': 'gh-grp' }, tw);
    titleEl = el('h2', { id: 'gs-help-title' }, tw);
    titleEl.style.margin = '2px 0 0';
    var x = el('button', { type: 'button', 'class': 'gh-x', 'aria-label': 'Close help' }, hd, 'Close');
    x.addEventListener('click', function () { dlg.close(); });
    body = el('div', { 'class': 'gh-body', tabindex: '0' }, dlg);
    ft = el('div', { 'class': 'gh-ft' }, dlg);
    var cp = el('button', { type: 'button', id: 'gh-copy' }, ft, 'Copy as text');
    cp.addEventListener('click', copyTopic);
    var all = el('button', { type: 'button', id: 'gh-all' }, ft, 'All help topics');
    all.addEventListener('click', function () { openCentre(); });
    status = el('span', { 'class': 'gh-st', role: 'status', 'aria-live': 'polite' }, ft);
    /* a click on the backdrop lands on the dialog element itself */
    dlg.addEventListener('click', function (e) { if (e.target === dlg) dlg.close(); });
    /* buttons inside the body (related topics, topic list, inline links) */
    body.addEventListener('click', function (e) {
      var b = e.target.closest ? e.target.closest('button[data-topic]') : null;
      if (b) openTopic(b.getAttribute('data-topic'), null, true);
    });
    dlg.addEventListener('close', function () {
      view = null;
      var o = opener; opener = null;
      if (o && o.isConnected) { try { o.focus(); } catch (e) { /* ignore */ } }
    });
  }
  function reset() { while (body.firstChild) body.removeChild(body.firstChild); status.textContent = ''; }
  function show() { if (!dlg.open) dlg.showModal(); }
  function section(label, parent) { return el('h3', null, parent, label); }

  function openTopic(id, from, keepOpener) {
    var t = byId[id];
    if (!t) return;
    build();
    if (!keepOpener) opener = from || document.activeElement;
    view = { kind: 'topic', id: id };
    reset();
    grpEl.textContent = t.group;
    titleEl.textContent = t.title;
    el('p', { 'class': 'gh-sum' }, body).appendChild(document.createTextNode(t.summary));
    if (t.whatYouDo.length) {
      section('What you do', body);
      var ol = el('ol', null, body);
      t.whatYouDo.forEach(function (s) { rich(el('li', null, ol), s); });
    }
    if (t.whatYouGet) { section('What you get', body); rich(el('p', { style: 'margin:4px 0' }, body), t.whatYouGet); }
    if (t.needs.length) {
      section('What you need', body);
      var ul = el('ul', null, body);
      t.needs.forEach(function (s) { rich(el('li', null, ul), s); });
    }
    if (t.watchOutFor.length) {
      section('Watch out for', body);
      var w = el('div', { 'class': 'gh-warn' }, body);
      var wl = el('ul', null, w);
      t.watchOutFor.forEach(function (s) { rich(el('li', null, wl), s); });
    }
    var rel = t.relatedIds.filter(function (r) { return byId[r]; });
    if (rel.length) {
      section('Related', body);
      var rr = el('div', { 'class': 'gh-rel' }, body);
      rel.forEach(function (r) { el('button', { type: 'button', 'data-topic': r }, rr, byId[r].title); });
    }
    if (t.learnMore) {
      section('More detail', body);
      var p = el('p', { style: 'margin:4px 0' }, body);
      p.appendChild(document.createTextNode('In the GenoSuv folder: '));
      el('code', null, p, t.learnMore);
    }
    body.scrollTop = 0;
    show();
  }

  function openCentre(from) {
    build();
    if (!dlg.open) opener = from || document.activeElement;
    view = { kind: 'centre' };
    reset();
    grpEl.textContent = 'Help';
    titleEl.textContent = 'Help centre';
    searchBox = el('input', { type: 'search', id: 'gh-search', placeholder: 'Search help: a word such as "memory", "BaseSpace" or "dashboard"', 'aria-label': 'Search help topics', autocomplete: 'off' }, body);
    var count = el('div', { 'class': 'mut', role: 'status', 'aria-live': 'polite', style: 'font-size:12.5px;margin:6px 0 0;color:var(--mut,#5a6577)' }, body);
    var holder = el('div', null, body);
    function haystack(t) { return (t.title + ' ' + t.summary + ' ' + t.whatYouDo.join(' ') + ' ' + t.whatYouGet + ' ' + t.watchOutFor.join(' ') + ' ' + t.group).toLowerCase(); }
    function render() {
      var q = searchBox.value.trim().toLowerCase().split(/\s+/).filter(Boolean);
      while (holder.firstChild) holder.removeChild(holder.firstChild);
      var n = 0;
      REG.groups.forEach(function (g) {
        var items = REG.topics.filter(function (t) { return t.group === g && q.every(function (w) { return haystack(t).indexOf(w) >= 0; }); });
        if (!items.length) return;
        n += items.length;
        el('h3', null, holder, g);
        var ul = el('ul', { 'class': 'gh-list' }, holder);
        items.forEach(function (t) {
          var b = el('button', { type: 'button', 'data-topic': t.id }, el('li', null, ul));
          el('b', null, b, t.title);
          el('span', null, b, t.summary.length > 140 ? t.summary.slice(0, 137) + '...' : t.summary);
        });
      });
      if (!n) el('div', { 'class': 'gh-none' }, holder, 'No help topic matches that. Try a shorter word.');
      count.textContent = n + (n === 1 ? ' topic' : ' topics') + (q.length ? ' match' : '');
    }
    searchBox.addEventListener('input', render);
    render();
    show();
    searchBox.focus();
  }

  function plainText(t) {
    var L = [t.title, t.summary, ''];
    if (t.whatYouDo.length) { L.push('What you do:'); t.whatYouDo.forEach(function (s, i) { L.push((i + 1) + '. ' + s.replace(/\*\*|`/g, '')); }); L.push(''); }
    if (t.whatYouGet) L.push('What you get: ' + t.whatYouGet.replace(/\*\*|`/g, ''), '');
    if (t.needs.length) { L.push('What you need:'); t.needs.forEach(function (s) { L.push('- ' + s); }); L.push(''); }
    if (t.watchOutFor.length) { L.push('Watch out for:'); t.watchOutFor.forEach(function (s) { L.push('- ' + s.replace(/\*\*|`/g, '')); }); L.push(''); }
    L.push('(GenoSuv help topic ' + t.id + ')');
    return L.join('\n');
  }
  function copyTopic() {
    var t = view && view.kind === 'topic' ? byId[view.id] : null;
    var text = t ? plainText(t) : 'GenoSuv Help centre: ' + REG.topics.length + ' topics';
    function done(ok) { status.textContent = ok ? 'Copied.' : 'Could not copy: select the text and copy it by hand.'; }
    if (navigator.clipboard && navigator.clipboard.writeText) navigator.clipboard.writeText(text).then(function () { done(true); }, function () { fallback(); });
    else fallback();
    function fallback() {
      var ta = el('textarea', { 'aria-hidden': 'true', style: 'position:fixed;left:-9999px;top:0' }, document.body); ta.value = text; ta.select();
      var ok = false; try { ok = document.execCommand('copy'); } catch (e) { ok = false; }
      ta.remove(); done(ok);
    }
  }

  /* ---- icons ---- */
  function helpButton(id, cls) {
    var t = byId[id];
    var b = el('button', { type: 'button', 'class': 'gs-help-btn' + (cls ? ' ' + cls : ''), 'data-help': id, 'aria-haspopup': 'dialog', 'aria-label': 'Help: ' + t.title });
    b.appendChild(qmark());
    return b;
  }
  document.addEventListener('click', function (e) {
    var b = e.target.closest ? e.target.closest('button[data-help]') : null;
    if (b) { e.preventDefault(); e.stopPropagation(); openTopic(b.getAttribute('data-help'), b); }
  }, true);

  /* Where the icons go. [css selector, topic id, how]. 'in' = at the end of the heading; 'after' = right after the element. */
  var ATTACH = [
    ['.brand h1', 'app.overview', 'in'],
    ['#v_runs .viewhd h2', 'page.runs', 'in'],
    ['#v_dash .dshead > b', 'page.dashboard', 'after'],
    ['#nrdlg .nrh h3', 'dlg.newrun', 'after'],
    ['#dwt_git', 'panel.project', 'after'],
    ['#rescard .rgrp', 'page.runs.resume', 'in'],
    ['#p_setup .ph > b', 'page.setup', 'after'],
    ['#ncbicard h3', 'page.ncbi', 'in'],
    ['#p_bs .ph > b', 'page.bs', 'after'],
    ['#p_git .ph > b', 'page.git', 'after'],
    ['#pr_title', 'page.report', 'after'],
    ['#wdlg .dh b', 'dlg.workingfolder', 'after'],
    ['#pick .dh b', 'dlg.picker', 'after'],
    ['#rp_t', 'dlg.reports', 'after'],
    ['#stale_t', 'app.banner_stale', 'after'],
    ['#wsbanner > b', 'app.banner_workspace', 'after'],
    ['#pipe .navhd span', 'app.modes', 'after'],
    ['.footnote', 'app.session_key', 'prepend']
  ];
  /* Headings that appear later (set-up panel sections) are matched by their text. */
  var BY_TEXT = [
    ['#ps_body .gh2', /memory and cpus/i, 'page.setup.wsl', 'after'],
    ['#ps_body .gh2', /optional extras/i, 'page.setup.tools', 'after']
  ];
  /* Tab strips: one icon at the end that explains the tab that is open. */
  var TABSETS = [
    ['#pb_tabs', 'button[data-bt]', 'data-bt', 'page.bs.', { check: 'check', run: 'run', apps: 'apps', acct: 'acct' }],
    ['#pg_body .tabs', 'button[data-tab]', 'data-tab', 'page.git.', { changes: 'changes', history: 'history', files: 'files', branches: 'branches', remote: 'remote' }]
  ];

  function hasIcon(anchor, how, id) {
    var nb = how === 'in' ? anchor.lastElementChild : how === 'prepend' ? anchor.firstElementChild : anchor.nextElementSibling;
    return !!(nb && nb.classList && nb.classList.contains('gs-help-btn') && nb.getAttribute('data-help') === id);
  }
  function place(anchor, how, id, cls) {
    if (!byId[id] || hasIcon(anchor, how, id)) return;
    var stale = how === 'in' ? anchor.lastElementChild : how === 'prepend' ? anchor.firstElementChild : anchor.nextElementSibling;
    if (stale && stale.classList && stale.classList.contains('gs-help-btn')) stale.remove();     /* the topic changed: replace the icon */
    var b = helpButton(id, cls);
    if (how === 'in') anchor.appendChild(b);
    else if (how === 'prepend') anchor.insertBefore(b, anchor.firstChild);
    else anchor.insertAdjacentElement('afterend', b);
  }
  function attachAll() {
    convertNotes();
    ATTACH.forEach(function (a) { document.querySelectorAll(a[0]).forEach(function (n) { place(n, a[2], a[1]); }); });
    BY_TEXT.forEach(function (a) { document.querySelectorAll(a[0]).forEach(function (n) { if (a[1].test(n.textContent)) place(n, a[3], a[2]); }); });
    /* the heading of the open pipeline step (or the running-job screen) */
    var h = document.querySelector('#stephead h2');
    if (h) {
      var act = document.querySelector('#steps .step.active');
      var id = act && byId['step.' + act.getAttribute('data-id')] ? 'step.' + act.getAttribute('data-id') : 'page.job';
      place(h, 'in', id);
    }
    TABSETS.forEach(function (ts) {
      var box = document.querySelector(ts[0]);
      if (!box) return;
      var on = box.querySelector(ts[1] + '.on');
      var key = on ? ts[4][on.getAttribute(ts[2])] : null;
      var id = key ? ts[3] + key : null;
      var cur = box.querySelector(':scope > .gs-help-tab');
      if (!id || !byId[id]) { if (cur) cur.remove(); return; }
      if (cur && cur.getAttribute('data-help') === id) return;
      if (cur) cur.remove();
      box.appendChild(helpButton(id, 'gs-help-tab'));
    });
    var chtabs = document.querySelector('#ch .tabs');
    if (chtabs && !chtabs.parentNode.querySelector(':scope > .gs-help-btn')) {
      var cb = helpButton('console', 'gs-help-tab');
      cb.style.marginLeft = '6px'; cb.style.color = '#9fb0c6'; cb.style.borderColor = '#3a4a5e';
      chtabs.insertAdjacentElement('afterend', cb);
    }
    /* the Help button in the top bar */
    if (!document.getElementById('help_open')) {
      var top = document.querySelector('header.top');
      if (top) {
        var hb = el('button', { type: 'button', id: 'help_open', 'class': 'gs-help-open', 'aria-haspopup': 'dialog', title: 'Help centre (press ?)', 'aria-label': 'Help centre' });
        hb.appendChild(qmark());
        el('span', { 'class': 'gs-help-lbl' }, hb, 'Help');
        hb.addEventListener('click', function () { openCentre(hb); });
        var before = document.getElementById('hreload') || document.getElementById('ver');
        if (before) top.insertBefore(hb, before); else top.appendChild(hb);
      }
    }
    convertNotes();
  }

  /* ---- hover tooltips: the explanatory notes live here, not on the page. Built with DOM calls only (no HTML strings). ----
     A ? icon shows its topic (and, on a step page, the step's own "what it does" card). A page note marked class="hnote" becomes the page's own
     (i) button (class ninfo, data-tip) whose tooltip the page draws; the note is hidden only after its icon exists, so with no help data it stays. */
  var tipEl = null, tipFor = null, tipExtra = new WeakMap();
  function ensureTip() {
    if (!tipEl) tipEl = el('div', { id: 'gs-tip', role: 'tooltip' });
    var host = document.querySelector('dialog[open]') || document.body;      /* inside an open dialog so it shows above it */
    if (tipEl.parentNode !== host) host.appendChild(tipEl);
    return tipEl;
  }
  function fillTopicTip(box, t) {
    el('div', { 'class': 'gt-t' }, box, t.title);
    el('p', { 'class': 'gt-s' }, box, t.summary);
    function list(label, items, tag, n) {
      if (!items.length) return;
      el('div', { 'class': 'gt-h' }, box, label);
      var l = el(tag, null, box);
      items.slice(0, n).forEach(function (s) { rich(el('li', null, l), s); });
    }
    list('What you do', t.whatYouDo, 'ol', 4);
    list('What you need', t.needs, 'ul', 4);
    list('Watch out for', t.watchOutFor, 'ul', 3);
    el('div', { 'class': 'gt-f' }, box, 'Click the icon for the full help.');
  }
  function hideTip() {
    if (tipEl) tipEl.removeAttribute('data-open');
    if (tipFor && tipFor.removeAttribute) tipFor.removeAttribute('aria-describedby');
    tipFor = null;
  }
  function showTip(anchor) {
    var box = ensureTip(), id = anchor.getAttribute('data-help');
    while (box.firstChild) box.removeChild(box.firstChild);
    if (id && byId[id] && tipExtra.has(anchor)) {
      el('div', { 'class': 'gt-t' }, box, byId[id].title);
      box.appendChild(tipExtra.get(anchor).cloneNode(true));
      if (byId[id].watchOutFor.length) {
        el('div', { 'class': 'gt-h' }, box, 'Watch out for');
        var wl = el('ul', null, box);
        byId[id].watchOutFor.slice(0, 3).forEach(function (w) { rich(el('li', null, wl), w); });
      }
      el('div', { 'class': 'gt-f' }, box, 'Click the icon for the full help.');
    }
    else if (id && byId[id]) fillTopicTip(box, byId[id]);
    else { hideTip(); return; }
    tipFor = anchor;
    anchor.setAttribute('aria-describedby', 'gs-tip');
    box.setAttribute('data-open', '1');                                       /* shown first so it can be measured */
    var r = anchor.getBoundingClientRect(), w = box.offsetWidth, h = box.offsetHeight;
    var left = Math.max(8, Math.min(r.left + r.width / 2 - w / 2, window.innerWidth - w - 8));
    var top = r.bottom + 8;
    if (top + h > window.innerHeight - 8) top = Math.max(8, r.top - h - 8);
    box.style.left = left + 'px'; box.style.top = top + 'px';
  }
  function tipAnchor(t) { return t && t.closest ? t.closest('.gs-help-btn') : null; }
  document.addEventListener('mouseover', function (e) { var a = tipAnchor(e.target); if (a && a !== tipFor) showTip(a); });
  document.addEventListener('mouseout', function (e) {
    var a = tipAnchor(e.target);
    if (a && a === tipFor && !(e.relatedTarget && a.contains(e.relatedTarget))) hideTip();
  });
  document.addEventListener('focusin', function (e) { var a = tipAnchor(e.target); if (a) showTip(a); });
  document.addEventListener('focusout', function (e) { if (tipAnchor(e.target)) hideTip(); });
  document.addEventListener('keydown', function (e) { if (e.key === 'Escape') hideTip(); });
  window.addEventListener('scroll', hideTip, true);
  document.addEventListener('click', function () { if (tipFor) hideTip(); });
  /* Every element marked class="hnote" becomes an (i) icon: beside the field's label, or after the heading just above it, or where it stood.
     data-tip-drop hides a note whose text is already in the heading's ? tooltip; data-tip-into="selector" puts the note into that ? icon's tooltip. */
  function convertNotes() {
    document.querySelectorAll('.hnote:not([data-tipped])').forEach(function (n) {
      var into = n.getAttribute('data-tip-into'), tgt = into ? document.querySelector(into) : null;
      if (into && !(tgt && tgt.getAttribute('data-help'))) return;       /* its icon is not there (yet): the note stays visible */
      n.setAttribute('data-tipped', '1');
      if (n.hasAttribute('data-tip-drop')) { n.hidden = true; return; }
      var text = (n.textContent || '').replace(/\s+/g, ' ').trim();
      if (!text) return;
      if (tgt) {                                                           /* the note joins that ? icon's tooltip */
        var frag = document.createDocumentFragment();
        Array.prototype.forEach.call(n.childNodes, function (c) { frag.appendChild(c.cloneNode(true)); });
        tipExtra.set(tgt, frag); n.hidden = true; return;
      }
      var fld = n.closest('.fld'), host = fld ? fld.querySelector('label') : null, p = n.previousElementSibling;
      if (!host && p && (/^(H[1-6]|LABEL|B|LEGEND)$/.test(p.tagName) || (p.matches && p.matches('.cap, .gh2, .ph, .rgrp')))) host = p;
      var btn = el('button', { type: 'button', 'class': 'ninfo', 'aria-label': 'More information', 'data-tip': text }, null, '\u24d8');
      if (host) host.appendChild(btn); else n.parentNode.insertBefore(btn, n);
      n.hidden = true;
    });
  }

  var pending = false;
  function schedule() { if (pending) return; pending = true; setTimeout(function () { pending = false; attachAll(); }, 60); }
  function start() {
    attachAll();
    var mo = new MutationObserver(function (list) {
      for (var i = 0; i < list.length; i++) {
        var t = list[i].target;
        var tn = t.nodeType === 1 ? t : t.parentNode;
        if (tn && tn.closest && tn.closest('#cb, #gs-help-dlg, #gs-tip')) continue;      /* console output and the help popup itself */
        schedule(); return;
      }
    });
    mo.observe(document.body, { childList: true, subtree: true });
  }
  document.addEventListener('keydown', function (e) {
    if (e.key !== '?' || e.ctrlKey || e.metaKey || e.altKey) return;
    var t = e.target, tag = t && t.tagName ? t.tagName.toLowerCase() : '';
    if (tag === 'input' || tag === 'textarea' || tag === 'select' || (t && t.isContentEditable)) return;
    e.preventDefault();
    if (dlg && dlg.open) { if (!view || view.kind !== 'centre') openCentre(); return; }
    openCentre();
  });
  window.GenoSuvHelp = { open: openTopic, centre: openCentre, topics: byId, attach: attachAll };
  if (document.readyState === 'loading') document.addEventListener('DOMContentLoaded', start); else start();
})();
