/* Pack 'assays' (workstream B: in-silico assay evaluation): layout and renderers. Python computed every number; nothing here makes data up (no random generator),
   and a panel that is not 'ok' never reaches these functions (the framework shows the 'not assessed' card). Renderer types are prefixed 'as_' so they cannot collide with the
   lineage pack's. Colour tokens come from style.css: --c1 blue (internal / first target), --c2 orange (3′ terminal / emphasis), --c3 green, --c4 amber, --s100..--s700 one-hue ramp.
   The 3′ window is never colour alone: it also has a text label in the legend, a '3′' mark on heat-map cells, and its own column in the table view. */
(function () {
'use strict';
const WIDE = {oligo_map: 12, oligo_table: 12, oligo_summary: 6, assay_summary: 6, heatmap: 12, three_vs_mid: 6, positions: 6, detail: 12, pair_bars: 5, pair_scatter: 7, assay_target: 12,
  burden_by_group: 12, pair_by_group: 6, matrix: 6, regression_table: 12, ct_summary: 12, lod_whatif: 12, dct_hist: 6, dct_vs_burden: 6, explained: 12, flagged: 12, fn_table: 12,
  fn_profile: 6, fn_decomp: 6, na: 12, howto: 12};
const def = {id: 'assays', title: 'In-silico assay evaluation'};
// layout is computed from the payload (the per-assay panels have names that depend on the user's assay table)
Object.defineProperty(def, 'tabs', {get() {
  const pk = ((GS.data && GS.data.packs) || []).find(p => p.id === 'assays');
  if (!pk) return [];
  return pk.tabs.map(t => ({id: t.id, panels: t.panels.map(id => ({id: id, wide: WIDE[id] || (/^(ct|adj)_/.test(id) ? 6 : 12)}))}));
}});
GS.pack(def);

const THREE = 'var(--c2)', MID = 'var(--c1)';
const RAMP = ['var(--s250)', 'var(--s400)', 'var(--s550)'];
const num = (v, d) => v == null || isNaN(v) ? '' : Number(v).toFixed(d == null ? 2 : d);
const fmtAny = v => v == null ? '' : (Number.isInteger(v) ? String(v) : Number(v).toFixed(2));
const cut = (s, n) => (s = String(s), s.length > n ? s.slice(0, n - 1) + '…' : s);
let uid = 0;
// deterministic, spread-out offsets in (-0.5, 0.5): overlapping integer points are shown side by side, never randomly
const spread = i => ((i * 0.7548776662466927) % 1) - 0.5;
const minGap = vals => { const s = [...new Set(vals)].sort((a, b) => a - b); let g = Infinity; for (let i = 1; i < s.length; i++) g = Math.min(g, s[i] - s[i - 1]); return isFinite(g) ? g : 1; };
const sub = (el, c, text) => c.H('div', {class: 'mut', style: 'font-weight:700;margin:8px 0 2px'}, el, text);
const note = (el, c, text) => c.H('div', {class: 'mut', style: 'font-size:12px;margin-top:6px'}, el, text);

/* ---------------------------------------------------------------- oligo map */
GS.renderer('as_oligomap', (el, d, c) => {
  const {H, S, linear, axisX, hover, fmt} = c;
  const order = (((GS.data || {}).meta || {}).pathogen || {}).segments || [];
  const rank = id => { const i = order.findIndex(x => x.id === id); return i < 0 ? 99 : i; };
  const segs = [...new Set(d.oligos.map(o => o.segment))].sort((a, b) => rank(a) - rank(b) || String(a).localeCompare(String(b)));
  const lg = H('div', {class: 'legend'}, el);
  [['▶', 'forward primer'], ['◀', 'reverse primer'], ['▭', 'probe']].forEach(([g, t]) => H('span', null, lg, g + ' ' + t));
  segs.forEach((seg, si) => {
    const os = d.oligos.filter(o => o.segment === seg && o.start);
    sub(el, c, 'Segment ' + (seg || '?'));
    if (!os.length) { H('div', {class: 'empty'}, el, 'No oligo could be placed on this segment.'); return; }
    const span = Math.max(((d.segments || {})[seg] || {}).span || 0, ...os.map(o => o.end || 0)) * 1.03;
    const assays = [...new Set(os.map(o => o.assay))];
    const W = 900, lm = 130, rm = 24, laneH = 58, top = 14, ax = top + assays.length * laneH + 6, Ht = ax + 40;
    const svg = c.svg(el, W, Ht, 'oligo positions on segment ' + seg);
    const x = linear(0, span, lm, W - rm);
    const col = ['var(--c1)', 'var(--c3)', 'var(--c4)'][si % 3];
    assays.forEach((a, ai) => {
      const yc = top + ai * laneH + laneH / 2;
      S('text', {x: lm - 10, y: yc + 4, 'text-anchor': 'end', class: 'lbl'}, svg, cut(a, 20));
      S('line', {x1: x(0), x2: x(span), y1: yc, y2: yc, style: 'stroke:var(--line);stroke-width:3'}, svg);
      const mine = os.filter(o => o.assay === a).sort((p, q) => p.start - q.start);
      const lastEnd = [-1e9, -1e9, -1e9];
      mine.forEach(o => {
        const x1 = x(o.start), x2 = Math.max(x(o.end), x1 + 7), h = 14, my = yc;
        let node;
        if (o.role === 'P') node = S('rect', {x: x1, y: my - h / 2, width: x2 - x1, height: h, rx: 2, style: 'fill:' + col + ';fill-opacity:.35;stroke:' + col + ';stroke-width:1.6'}, svg);
        else {
          const ah = Math.min(9, (x2 - x1) * .6), r = o.role === 'R';
          const pts = r ? [[x2, my - h / 2], [x1 + ah, my - h / 2], [x1, my], [x1 + ah, my + h / 2], [x2, my + h / 2]] : [[x1, my - h / 2], [x2 - ah, my - h / 2], [x2, my], [x2 - ah, my + h / 2], [x1, my + h / 2]];
          node = S('polygon', {points: pts.map(p => p.join(',')).join(' '), style: 'fill:' + col + ';stroke:var(--panel);stroke-width:1'}, svg);
        }
        node.setAttribute('tabindex', '0');
        hover(node, () => '<b>' + c.esc(o.assay + ' · ' + o.oligo) + '</b><br>' + ({F: 'forward primer', R: 'reverse primer', P: 'probe'}[o.role] || o.role) + ' · strand ' + c.esc(o.strand || '?') +
          '<br>position ' + o.start + '–' + o.end + ' (' + o.len + ' nt)' + (o.spread ? '<br>start varies by ' + o.spread + ' nt across samples' : '') + '<br>placed on ' + o.n + ' samples');
        // labels in up to three staggered rows so neighbouring oligos do not overprint
        const lx = (x1 + x2) / 2, w = o.oligo.length * 6.2 + 8;
        let row = 0; while (row < 2 && lx - w / 2 < lastEnd[row] + 4) row++;
        lastEnd[row] = lx + w / 2;
        S('text', {x: lx, y: yc - 15 - row * 12, 'text-anchor': 'middle', class: 'lbl', style: 'font-size:10.5px'}, svg, o.oligo);
      });
    });
    axisX(svg, x, ax, {x2: W - rm, cx: (lm + W - rm) / 2, label: 'position on the sample consensus (nt); median over samples'});
  });
  note(el, c, 'Positions are where each oligo was placed on the sample consensus sequences, not on a reference. Names and sequences are the ones in your assay table.');
});


/* whole-number bars (counts): ticks only at integers */
function countBars(el, c, rows, unit) {
  const {S, linear, axisX, hover} = c;
  const W = 640, lm = 210, rm = 50, rh = 26, Ht = rows.length * rh + 40, mx = Math.max(1, ...rows.map(r => r.value || 0));
  const svg = c.svg(el, W, Ht, unit), x = linear(0, mx * 1.1, lm, W - rm);
  const ticks = []; const step = Math.max(1, Math.ceil(mx / 6)); for (let v = 0; v <= mx; v += step) ticks.push(v);
  const g = S('g', {class: 'grid'}, svg); ticks.forEach(v => S('line', {x1: x(v), x2: x(v), y1: 0, y2: rows.length * rh}, g));
  rows.forEach((r, i) => {
    const y = i * rh + 4, bh = rh - 10;
    S('text', {x: lm - 8, y: y + bh / 2 + 4, 'text-anchor': 'end', class: 'lbl'}, svg, cut(r.label, 30));
    if (r.value == null) return;
    const bar = S('rect', {x: x(0), y: y, width: Math.max(2, x(r.value) - x(0)), height: bh, rx: 3, style: 'fill:' + MID}, svg); bar.setAttribute('tabindex', '0');
    hover(bar, () => '<b>' + c.esc(r.label) + '</b><br>' + c.esc(unit) + ': ' + r.value);
    S('text', {x: x(r.value) + 6, y: y + bh / 2 + 4, class: 'mut'}, svg, String(r.value));
  });
  axisX(svg, x, rows.length * rh + 2, {x2: W - rm, ticks: ticks, cx: (lm + W - rm) / 2, label: unit});
}

/* ---------------------------------------------------------------- bars (one chart per series) and position columns */
GS.renderer('as_bars', (el, d, c) => {
  const {H, S, linear, axisX, axisY, gridY, hover, legend} = c;
  if (d.highlight) {                                    // columns by distance from the 3′ end, with the 3′ window shaded
    const cats = d.categories.map(Number), W = 640, Ht = 280, lm = 52, rm = 14, tm = 14, bm = 44;
    const ymax = Math.max(1e-9, ...d.series.flatMap(s => s.values.filter(v => v != null))) * 1.12;
    const svg = c.svg(el, W, Ht, 'mismatch rate by distance from the 3′ end');
    const x = linear(0.5, cats.length + 0.5, lm, W - rm), y = linear(0, ymax, Ht - bm, tm);
    gridY(svg, y, lm, W - rm, 5);
    S('rect', {x: x(d.highlight[0] - 0.5), y: tm, width: x(d.highlight[1] + 0.5) - x(d.highlight[0] - 0.5), height: Ht - bm - tm, style: 'fill:' + THREE + ';fill-opacity:.10'}, svg);
    S('text', {x: (x(d.highlight[0] - 0.5) + x(d.highlight[1] + 0.5)) / 2, y: tm + 11, 'text-anchor': 'middle', style: 'fill:' + THREE + ';font-weight:700'}, svg, '3′ window');
    const n = d.series.length, bw = Math.max(2, (x(2) - x(1)) / (n + 0.6) - 2), cols = ['var(--c1)', 'var(--c3)'];
    d.series.forEach((s, si) => s.values.forEach((v, i) => {
      if (v == null) return;
      const bx = x(cats[i]) - (n * (bw + 2)) / 2 + si * (bw + 2);
      const r = S('rect', {x: bx, y: y(v), width: bw, height: Math.max(1, y(0) - y(v)), rx: 2, style: 'fill:' + cols[si % 2]}, svg);
      hover(r, () => '<b>' + c.esc(s.name) + '</b><br>' + cats[i] + ' nt from the 3′ end<br>' + num(v, 4) + ' mismatches per placement');
    }));
    axisY(svg, y, lm, {label: 'mismatches per placement', cy: (Ht - bm + tm) / 2, format: v => num(v, 3)});
    axisX(svg, x, Ht - bm, {x2: W - rm, ticks: cats.filter((v, i) => i === 0 || v % 5 === 0), cx: (lm + W - rm) / 2, label: 'nucleotides from the oligo’s 3′ end (1 = terminal)'});
    if (n > 1) legend(el, d.series.map((s, i) => ({color: cols[i % 2], label: s.name})));
    return;
  }
  d.series.forEach(s => {
    if (d.series.length > 1) sub(el, c, s.name);
    const rows = d.categories.map((cat, i) => ({label: String(cat), value: s.values[i]}));
    if (!rows.some(r => r.value != null)) { H('div', {class: 'empty'}, el, 'No values for ' + s.name + '.'); return; }
    if (rows.every(r => r.value == null || Number.isInteger(r.value))) { countBars(el, c, rows, s.name); return; }
    GS.draw.hbars(el, c, rows, {unit: s.name, fmt: fmtAny, lm: 210, color: () => MID});
  });
});

/* ---------------------------------------------------------------- stacked horizontal bars */
GS.renderer('as_stacked', (el, d, c) => {
  const {S, linear, axisX, hover, legend} = c;
  const cols = d.series.map((s, i) => s.kind === 'three' ? THREE : s.kind === 'mid' ? MID : ['var(--c1)', 'var(--c3)', 'var(--c4)', 'var(--c5)'][i % 4]);
  const tot = d.categories.map((_, i) => d.series.reduce((a, s) => a + (s.values[i] || 0), 0));
  const W = 640, lm = 210, rm = 56, rh = 26, Ht = d.categories.length * rh + 40;
  const svg = c.svg(el, W, Ht, 'stacked bars');
  const x = linear(0, Math.max(1e-9, ...tot) * 1.08, lm, W - rm);
  const g = S('g', {class: 'grid'}, svg); x.ticks(5).forEach(v => S('line', {x1: x(v), x2: x(v), y1: 0, y2: d.categories.length * rh}, g));
  d.categories.forEach((cat, i) => {
    const y = i * rh + 4, bh = rh - 10; let acc = 0;
    S('text', {x: lm - 8, y: y + bh / 2 + 4, 'text-anchor': 'end', class: 'lbl'}, svg, cat.length > 30 ? cat.slice(0, 29) + '…' : cat);
    d.series.forEach((s, si) => {
      const v = s.values[i]; if (!v) return;
      const x0 = x(acc), x1 = x(acc + v); acc += v;
      const r = S('rect', {x: x0, y: y, width: Math.max(1, x1 - x0 - 2), height: bh, rx: 3, style: 'fill:' + cols[si]}, svg);   // 2px surface gap between segments
      r.setAttribute('tabindex', '0');
      hover(r, () => '<b>' + c.esc(cat) + '</b><br>' + c.esc(s.name) + ': ' + num(v, 3));
    });
    S('text', {x: x(acc) + 6, y: y + bh / 2 + 4, class: 'mut'}, svg, num(tot[i], 2));
  });
  axisX(svg, x, d.categories.length * rh + 2, {x2: W - rm, cx: (lm + W - rm) / 2, label: d.unit || 'mean mismatches per placement'});
  legend(el, d.series.map((s, i) => ({color: cols[i], label: s.name})));
});

/* ---------------------------------------------------------------- per-sample heat map (3′ border + '3′' mark, hatch = N under the oligo) */
GS.renderer('as_heat', (el, d, c) => {
  const {H, S, hover, legend} = c;
  if (!d.rows.length) { H('div', {class: 'empty'}, el, 'No samples with placed oligos.'); return; }
  const cw = Math.max(26, Math.min(56, 560 / d.cols.length)), rh = 19, lm = 70, tm = 96, W = lm + cw * d.cols.length + 70, Ht = tm + rh * d.rows.length + 12;
  const svg = c.svg(el, W, Ht, 'per-sample mismatch heat map');
  const pid = 'hatch' + (++uid);
  const defs = S('defs', null, svg), pat = S('pattern', {id: pid, width: 5, height: 5, patternUnits: 'userSpaceOnUse', patternTransform: 'rotate(45)'}, defs);
  S('line', {x1: 0, y1: 0, x2: 0, y2: 5, style: 'stroke:var(--ink2);stroke-width:1.4'}, pat);
  d.cols.forEach((cl, j) => S('text', {x: lm + cw * j + cw / 2 + 3, y: tm - 6, transform: 'rotate(-50 ' + (lm + cw * j + cw / 2 + 3) + ' ' + (tm - 6) + ')', 'text-anchor': 'start', class: 'lbl', style: 'font-size:10.5px'}, svg, cut(cl, 18)));
  S('text', {x: lm + cw * d.cols.length + 8, y: tm - 6, class: 'mut'}, svg, 'burden');
  d.rows.forEach((r, i) => {
    S('text', {x: lm - 8, y: tm + rh * i + rh / 2 + 4, 'text-anchor': 'end', class: 'lbl'}, svg, r.label);
    r.cells.forEach((cell, j) => {
      const x0 = lm + cw * j + 1, y0 = tm + rh * i + 1, v = cell.v;
      const fill = v == null ? 'var(--c-none)' : v === 0 ? 'var(--panel)' : RAMP[Math.min(v, 3) - 1];
      const rect = S('rect', {x: x0, y: y0, width: cw - 2, height: rh - 2, rx: 3, style: 'fill:' + fill + ';stroke:' + (cell.h ? THREE : 'var(--line)') + ';stroke-width:' + (cell.h ? 2.4 : 0.6)}, svg);
      if (cell.s === 'uncertain') S('rect', {x: x0, y: y0, width: cw - 2, height: rh - 2, rx: 3, style: 'fill:url(#' + pid + ');opacity:.5'}, svg);
      if (v) S('text', {x: x0 + (cw - 2) / 2, y: y0 + rh / 2 + 2, 'text-anchor': 'middle', style: 'font-size:10.5px;fill:' + (v >= 2 ? '#fff' : 'var(--ink)')}, svg, v >= 3 ? '3+' : String(v));
      if (cell.h) S('text', {x: x0 + cw - 5, y: y0 + rh - 5, 'text-anchor': 'end', style: 'font-size:8px;font-weight:700;fill:' + THREE}, svg, '3′');
      hover(rect, () => '<b>' + c.esc(r.label) + ' · ' + c.esc(d.cols[j]) + '</b><br>' + (v == null ? 'not placed' + (cell.s ? ' (' + c.esc(cell.s.replace(/_/g, ' ')) + ')' : '') : v + ' mismatch' + (v === 1 ? '' : 'es') + (cell.h ? '<br>includes a mismatch in the 3′ terminal 5 nt' : '') + (cell.s === 'uncertain' ? '<br>N under the oligo: count is a lower bound' : '')));
    });
    S('text', {x: lm + cw * d.cols.length + 8, y: tm + rh * i + rh / 2 + 4, class: 'mut'}, svg, num(r.burden, 1));
  });
  legend(el, [{color: RAMP[0], label: '1 mismatch'}, {color: RAMP[1], label: '2'}, {color: RAMP[2], label: '3 or more'}, {color: 'var(--panel)', label: '0', stroke: 1}, {color: 'var(--c-none)', label: 'not placed', stroke: 1}]);
  H('div', {class: 'mut', style: 'font-size:12px;margin-top:2px'}, el, 'Orange border and “3′” = a mismatch in the 3′ terminal 5 nt. Hatched = N under the oligo (count is a lower bound).');
});

/* ---------------------------------------------------------------- scatter (jittered integers, fit with band, diagonal, reference lines) */
GS.renderer('as_scatter', (el, d, c) => {
  const {H, S, linear, extent, axisX, axisY, gridY, hover, legend} = c;
  const P = d.points;
  if (!P.length) { H('div', {class: 'empty'}, el, 'No samples.'); return; }
  const W = 640, Ht = 320, lm = 56, rm = 18, tm = 14, bm = 46;
  const xs = P.map(p => p.x), ys = P.map(p => p.y);
  const intX = xs.every(v => Number.isInteger(v));
  let xe = extent(xs, 0.06), ye = extent(ys.concat((d.hlines || []).map(v => v)).concat(d.band ? d.band.flatMap(b => [b.lo, b.hi]) : []), 0.08);
  if (intX) xe = [Math.min(...xs) - 0.6, Math.max(...xs) + 0.6];
  if (d.diagonal) { const lo = Math.min(xe[0], ye[0]), hi = Math.max(xe[1], ye[1]); xe = [lo, hi]; ye = [lo, hi]; }
  const x = linear(xe[0], xe[1], lm, W - rm), y = linear(ye[0], ye[1], Ht - bm, tm);
  const svg = c.svg(el, W, Ht, d.ylabel + ' against ' + d.xlabel);
  gridY(svg, y, lm, W - rm, 5);
  axisY(svg, y, lm, {label: d.ylabel, cy: (Ht - bm + tm) / 2, format: v => num(v, Number.isInteger(v) ? 0 : 1)});
  axisX(svg, x, Ht - bm, {x2: W - rm, ticks: intX ? [...new Set(xs)].sort((a, b) => a - b) : undefined, label: d.xlabel, cx: (lm + W - rm) / 2, format: v => num(v, Number.isInteger(v) ? 0 : 1)});
  if (d.diagonal) S('line', {x1: x(xe[0]), y1: y(xe[0]), x2: x(xe[1]), y2: y(xe[1]), style: 'stroke:var(--muted);stroke-dasharray:5 4;stroke-width:1.2'}, svg);
  (d.hlines || []).forEach(v => { S('line', {x1: lm, x2: W - rm, y1: y(v), y2: y(v), style: 'stroke:' + THREE + ';stroke-dasharray:4 3;stroke-width:1.3'}, svg); S('text', {x: W - rm - 2, y: y(v) - 4, 'text-anchor': 'end', style: 'fill:' + THREE}, svg, (v > 0 ? '+' : '') + v); });
  if (d.band && d.band.length > 1) {
    const up = d.band.map(b => x(b.x) + ',' + y(b.hi)), dn = d.band.slice().reverse().map(b => x(b.x) + ',' + y(b.lo));
    S('polygon', {points: up.concat(dn).join(' '), style: 'fill:var(--c1);fill-opacity:.16;stroke:none'}, svg);
    S('polyline', {points: d.band.map(b => x(b.x) + ',' + y(b.fit)).join(' '), style: 'fill:none;stroke:var(--ink);stroke-width:2'}, svg);
  }
  const unitX = intX ? 1 : minGap(xs), unitY = d.diagonal ? minGap(ys) : 0;
  const hl = d.hlines && d.hlines.length ? Math.max(...d.hlines) : null;
  P.forEach((p, i) => {
    const jx = d.jitter ? spread(i) * 0.5 * unitX : 0, jy = d.jitter && d.diagonal ? spread(i * 7 + 3) * 0.5 * unitY : 0;
    const out = hl != null && Math.abs(p.y) > hl;
    const r = S('circle', {cx: x(p.x + jx), cy: y(p.y + jy), r: 3.6, style: 'fill:' + (out ? THREE : 'var(--c1)') + ';stroke:var(--panel);stroke-width:1.2;opacity:.82'}, svg);
    hover(r, () => '<b>' + c.esc(p.label || '') + '</b><br>' + c.esc(d.xlabel) + ': ' + num(p.x, Number.isInteger(p.x) ? 0 : 2) + '<br>' + c.esc(d.ylabel) + ': ' + num(p.y, 2));
  });
  const items = [{color: 'var(--c1)', label: 'sample'}];
  if (hl != null) items.push({color: THREE, label: 'beyond ±' + hl + ' cycles'});
  if (d.band) items.push({color: 'var(--c1)', label: 'fit and 95% band'});
  if (items.length > 1) legend(el, items);
  if (d.jitter) note(el, c, 'Points sharing a value are shifted sideways by a fixed pattern so they can be seen; the numbers are not changed.');
});

/* ---------------------------------------------------------------- quantile bars by group */
GS.renderer('as_quant', (el, d, c) => {
  const {H, S, linear, axisX, hover} = c;
  const live = d.rows.filter(r => !r.suppressed);
  const assays = [...new Set(d.rows.map(r => r.assay))];
  const hi = Math.max(1e-9, ...live.map(r => r.q95)) * 1.06, W = 700, lm = 190, rm = 24, rh = 24;
  const x = linear(0, hi, lm, W - rm);
  assays.forEach(a => {
    const rows = d.rows.filter(r => r.assay === a);
    sub(el, c, a + (d.design && d.design[a] ? '   (designed on ' + d.design[a] + ')' : ''));
    const Ht = rows.length * rh + 40, svg = c.svg(el, W, Ht, 'burden by group for ' + a);
    const g = S('g', {class: 'grid'}, svg); x.ticks(5).forEach(v => S('line', {x1: x(v), x2: x(v), y1: 0, y2: rows.length * rh}, g));
    rows.forEach((r, i) => {
      const yc = i * rh + rh / 2, star = d.design && d.design[a] === r.group ? ' ★' : '';
      S('text', {x: lm - 8, y: yc + 4, 'text-anchor': 'end', class: r.suppressed ? 'mut' : 'lbl'}, svg, cut(r.group, 22) + star + (r.suppressed ? ' · hidden (<' + d.k + ')' : ' · n=' + r.n));
      if (r.suppressed) return;
      S('line', {x1: x(r.q05), x2: x(r.q95), y1: yc, y2: yc, style: 'stroke:var(--ink2);stroke-width:1.5'}, svg);
      const box = S('rect', {x: x(r.q25), y: yc - 6, width: Math.max(2, x(r.q75) - x(r.q25)), height: 12, rx: 2, style: 'fill:var(--c1);fill-opacity:.4;stroke:var(--c1);stroke-width:1.4'}, svg);
      S('line', {x1: x(r.q50), x2: x(r.q50), y1: yc - 8, y2: yc + 8, style: 'stroke:var(--ink);stroke-width:2.2'}, svg);
      box.setAttribute('tabindex', '0');
      hover(box, () => '<b>' + c.esc(r.group) + '</b> · ' + c.esc(a) + '<br>n = ' + r.n + '<br>median ' + num(r.q50) + ' (IQR ' + num(r.q25) + '–' + num(r.q75) + ')<br>5–95%: ' + num(r.q05) + '–' + num(r.q95));
    });
    axisX(svg, x, rows.length * rh + 2, {x2: W - rm, cx: (lm + W - rm) / 2, label: '3′-weighted burden per sample'});
  });
  note(el, c, 'Box = 25–75%, line = median, whiskers = 5–95%. Groups with fewer than ' + d.k + ' samples are hidden. ' + (d.group_kind === 'lineage' ? '' : 'Groups are nearest-reference groups, not lineages. ') + (Object.keys(d.design || {}).length ? '★ = the lineage the assay was designed on (from your assay table).' : ''));
});

/* ---------------------------------------------------------------- paired medians by group (dumbbell) */
GS.renderer('as_pairs', (el, d, c) => {
  const {S, linear, axisX, hover, legend} = c;
  const live = d.groups.filter(g => !g.suppressed);
  const hi = Math.max(1e-9, ...live.flatMap(g => [g.m1, g.m2])) * 1.15, W = 640, lm = 190, rm = 30, rh = 28;
  const svg = c.svg(el, W, d.groups.length * rh + 42, 'burden by group for two targets'), x = linear(0, hi, lm, W - rm);
  const gg = S('g', {class: 'grid'}, svg); x.ticks(5).forEach(v => S('line', {x1: x(v), x2: x(v), y1: 0, y2: d.groups.length * rh}, gg));
  d.groups.forEach((g, i) => {
    const yc = i * rh + rh / 2;
    S('text', {x: lm - 8, y: yc + 4, 'text-anchor': 'end', class: g.suppressed ? 'mut' : 'lbl'}, svg, cut(g.group, 20) + (g.suppressed ? ' · hidden' : ' · n=' + g.n1 + '/' + g.n2));
    if (g.suppressed) return;
    S('line', {x1: x(g.m1), x2: x(g.m2), y1: yc, y2: yc, style: 'stroke:var(--muted);stroke-width:2'}, svg);
    [[g.m1, 'var(--c1)', d.labels[0]], [g.m2, 'var(--c2)', d.labels[1]]].forEach(([v, col, name]) => {
      const dot = S('circle', {cx: x(v), cy: yc, r: 6, style: 'fill:' + col + ';stroke:var(--panel);stroke-width:2'}, svg);
      dot.setAttribute('tabindex', '0');
      hover(dot, () => '<b>' + c.esc(g.group) + '</b><br>' + c.esc(name) + ': median ' + num(v) + '<br>n = ' + (name === d.labels[0] ? g.n1 : g.n2));
    });
  });
  axisX(svg, x, d.groups.length * rh + 2, {x2: W - rm, cx: (lm + W - rm) / 2, label: 'median 3′-weighted burden'});
  legend(el, [{color: 'var(--c1)', label: d.labels[0]}, {color: 'var(--c2)', label: d.labels[1]}]);
});

/* ---------------------------------------------------------------- group × oligo matrix */
GS.renderer('as_matrix', (el, d, c) => {
  const {H, S, hover, legend} = c;
  const vals = [].concat(...d.values).filter(v => v != null), mx = Math.max(1e-9, ...vals);
  const cw = Math.max(36, Math.min(64, 480 / d.cols.length)), rh = 24, lm = 110, tm = 84, W = lm + cw * d.cols.length + 20, Ht = tm + rh * d.rows.length + 10;
  const svg = c.svg(el, W, Ht, 'mean mismatches per oligo by group');
  d.cols.forEach((cl, j) => S('text', {x: lm + cw * j + cw / 2, y: tm - 6, transform: 'rotate(-50 ' + (lm + cw * j + cw / 2) + ' ' + (tm - 6) + ')', 'text-anchor': 'start', class: 'lbl', style: 'font-size:10.5px'}, svg, cut(cl, 18)));
  d.rows.forEach((g, i) => {
    S('text', {x: lm - 8, y: tm + rh * i + rh / 2 + 4, 'text-anchor': 'end', class: 'lbl'}, svg, cut(g, 16));
    d.cols.forEach((cl, j) => {
      const v = d.values[i][j], t = v == null ? 0 : Math.max(0, Math.min(1, v / mx));
      const r = S('rect', {x: lm + cw * j + 1, y: tm + rh * i + 1, width: cw - 2, height: rh - 2, rx: 3, style: 'fill:' + (v == null ? 'var(--c-none)' : 'color-mix(in srgb, var(--s550) ' + Math.round(8 + t * 92) + '%, var(--panel))') + ';stroke:var(--line);stroke-width:.6'}, svg);
      S('text', {x: lm + cw * j + cw / 2, y: tm + rh * i + rh / 2 + 4, 'text-anchor': 'middle', style: 'font-size:10.5px;fill:' + (t > 0.55 ? '#fff' : 'var(--ink)')}, svg, v == null ? '–' : num(v, 2));
      hover(r, () => '<b>' + c.esc(g) + ' · ' + c.esc(cl) + '</b><br>' + (v == null ? 'hidden: fewer than ' + d.k + ' samples' : 'mean ' + num(v, 2) + ' mismatches<br>n = ' + d.n[i][j]));
    });
  });
  H('div', {class: 'mut', style: 'font-size:12px;margin-top:4px'}, el, '“–” = fewer than ' + d.k + ' samples (hidden). Darker = more mismatches on average.');
});

/* ---------------------------------------------------------------- effect sizes with intervals */
GS.renderer('as_forest', (el, d, c) => {
  const {S, linear, axisX, hover} = c;
  const rows = d.rows, W = 640, lm = 190, rm = 150, rh = 30, Ht = rows.length * rh + 44;
  const lo = Math.min(0, ...rows.map(r => r.lo)), hi = Math.max(0, ...rows.map(r => r.hi)), pad = (hi - lo) * 0.08 || 1;
  const svg = c.svg(el, W, Ht, 'effect of a 3′ mismatch on Ct'), x = linear(lo - pad, hi + pad, lm, W - rm);
  const gg = S('g', {class: 'grid'}, svg); x.ticks(6).forEach(v => S('line', {x1: x(v), x2: x(v), y1: 0, y2: rows.length * rh}, gg));
  S('line', {x1: x(0), x2: x(0), y1: -2, y2: rows.length * rh, style: 'stroke:var(--muted);stroke-dasharray:4 3;stroke-width:1.3'}, svg);
  rows.forEach((r, i) => {
    const yc = i * rh + rh / 2;
    S('text', {x: lm - 8, y: yc + 4, 'text-anchor': 'end', class: 'lbl'}, svg, cut(r.name, 28));
    S('line', {x1: x(r.lo), x2: x(r.hi), y1: yc, y2: yc, style: 'stroke:var(--ink2);stroke-width:2'}, svg);
    const dot = S('circle', {cx: x(r.effect), cy: yc, r: 5, style: 'fill:var(--c1);stroke:var(--panel);stroke-width:2'}, svg); dot.setAttribute('tabindex', '0');
    hover(dot, () => '<b>' + c.esc(r.name) + '</b><br>' + num(r.effect, 2) + ' cycles per 3′ mismatch<br>95% CI ' + num(r.lo, 2) + ' to ' + num(r.hi, 2) + '<br>n = ' + r.n);
    S('text', {x: W - rm + 8, y: yc + 4, class: 'mut'}, svg, (r.effect > 0 ? '+' : '') + num(r.effect, 2) + '  (' + num(r.lo, 2) + ' to ' + num(r.hi, 2) + ')');
  });
  axisX(svg, x, rows.length * rh + 2, {x2: W - rm, cx: (lm + W - rm) / 2, label: d.unit || 'cycles per 3′ mismatch (positive = later amplification)'});
});

/* ---------------------------------------------------------------- ΔCt histogram */
GS.renderer('as_hist', (el, d, c) => {
  const {S, linear, axisX, axisY, gridY, hover, legend} = c;
  const B = d.bins, W = 640, Ht = 280, lm = 52, rm = 14, tm = 14, bm = 46;
  const x = linear(B[0].lo, B[B.length - 1].hi, lm, W - rm), y = linear(0, Math.max(1, ...B.map(b => b.n)) * 1.1, Ht - bm, tm);
  const svg = c.svg(el, W, Ht, 'distribution of ΔCt');
  gridY(svg, y, lm, W - rm, 5);
  B.forEach(b => {
    if (!b.n) return;
    const r = S('rect', {x: x(b.lo) + 1, y: y(b.n), width: Math.max(1, x(b.hi) - x(b.lo) - 2), height: y(0) - y(b.n), rx: 2, style: 'fill:' + (b.flag ? THREE : MID)}, svg);
    r.setAttribute('tabindex', '0');
    hover(r, () => '<b>ΔCt ' + b.lo + ' to ' + b.hi + '</b><br>' + b.n + ' sample' + (b.n === 1 ? '' : 's') + (b.flag ? '<br>beyond the threshold' : ''));
  });
  d.thresholds.forEach(t => { S('line', {x1: x(t), x2: x(t), y1: tm, y2: Ht - bm, style: 'stroke:' + THREE + ';stroke-dasharray:4 3;stroke-width:1.4'}, svg); S('text', {x: x(t) + (t > 0 ? 4 : -4), y: tm + 10, 'text-anchor': t > 0 ? 'start' : 'end', style: 'fill:' + THREE}, svg, (t > 0 ? '+' : '') + t); });
  if (x(0) > lm && x(0) < W - rm) S('line', {x1: x(0), x2: x(0), y1: tm, y2: Ht - bm, style: 'stroke:var(--muted);stroke-width:1'}, svg);
  axisY(svg, y, lm, {label: 'samples', cy: (Ht - bm + tm) / 2, format: v => String(Math.round(v))});
  axisX(svg, x, Ht - bm, {x2: W - rm, label: d.xlabel, cx: (lm + W - rm) / 2, format: v => String(v)});
  legend(el, [{color: MID, label: 'within the threshold'}, {color: THREE, label: 'beyond the threshold (flagged)'}]);
});

/* ---------------------------------------------------------------- explained fraction */
GS.renderer('as_counts', (el, d, c) => {
  const {H, S, linear, axisX, hover, legend} = c;
  const W = 640, segs = [['probable mismatch case', d.probable, THREE], ['discordant, not explained by mismatch', d.not_explained, MID], ['undeterminable', d.undeterminable, 'var(--c-none)']];
  const x = linear(0, Math.max(1, d.flagged), 10, W - 10);
  const svg = c.svg(el, W, 70, 'flagged samples by classification');
  let acc = 0;
  segs.forEach(([name, n, col]) => {
    if (!n) return;
    const x0 = x(acc), x1 = x(acc + n); acc += n;
    const r = S('rect', {x: x0, y: 8, width: Math.max(2, x1 - x0 - 2), height: 26, rx: 4, style: 'fill:' + col + (col === 'var(--c-none)' ? ';stroke:var(--line)' : '')}, svg);
    r.setAttribute('tabindex', '0');
    hover(r, () => '<b>' + c.esc(name) + '</b><br>' + n + ' of ' + d.flagged + ' flagged');
    if (x1 - x0 > 24) S('text', {x: (x0 + x1) / 2 - 1, y: 26, 'text-anchor': 'middle', style: 'font-weight:700;fill:' + (col === 'var(--c-none)' ? 'var(--ink)' : '#fff')}, svg, String(n));
  });
  S('text', {x: 10, y: 56, class: 'mut'}, svg, d.flagged + ' samples with |ΔCt| beyond the threshold');
  legend(el, segs.filter(s => s[1]).map(s => ({color: s[2], label: s[0] + ' (' + s[1] + ')', stroke: s[2] === 'var(--c-none)'})));
  if (d.fraction == null) { note(el, c, 'No flagged sample has a determinable lagging target, so no fraction is given.'); return; }
  sub(el, c, 'Share carrying a 3′ primer mismatch in the lagging target');
  const rows = [['flagged (determinable)', d.fraction, d.ci, d.probable + ' of ' + (d.probable + d.not_explained), THREE]];
  if (d.background_fraction != null) rows.push(['other positives (background)', d.background_fraction, d.background_ci, d.background_with + ' of ' + d.background_n, 'var(--c1)']);
  const lm = 190, rm = 150, rh = 30, W2 = 640, s2 = c.svg(el, W2, rows.length * rh + 44, 'share with a 3′ mismatch'), x2 = linear(0, 1, lm, W2 - rm);
  const gg = S('g', {class: 'grid'}, s2); [0, .25, .5, .75, 1].forEach(v => S('line', {x1: x2(v), x2: x2(v), y1: 0, y2: rows.length * rh}, gg));
  rows.forEach(([lab, f, ci, cnt, col], i) => {
    const yc = i * rh + rh / 2;
    S('text', {x: lm - 8, y: yc + 4, 'text-anchor': 'end', class: 'lbl'}, s2, lab);
    if (ci) S('line', {x1: x2(ci[0]), x2: x2(ci[1]), y1: yc, y2: yc, style: 'stroke:var(--ink2);stroke-width:2'}, s2);
    const dot = S('circle', {cx: x2(f), cy: yc, r: 5.5, style: 'fill:' + col + ';stroke:var(--panel);stroke-width:2'}, s2); dot.setAttribute('tabindex', '0');
    hover(dot, () => '<b>' + c.esc(lab) + '</b><br>' + num(100 * f, 0) + '% (' + cnt + ')' + (ci ? '<br>95% CI ' + num(100 * ci[0], 0) + '–' + num(100 * ci[1], 0) + '%' : ''));
    S('text', {x: W2 - rm + 8, y: yc + 4, class: 'mut'}, s2, num(100 * f, 0) + '%  (' + cnt + ')');
  });
  axisX(s2, x2, rows.length * rh + 2, {x2: W2 - rm, cx: (lm + W2 - rm) / 2, label: 'share of samples', format: v => Math.round(v * 100) + '%'});
  if (d.fisher_p != null) note(el, c, 'Flagged versus background: odds ratio ' + (d.odds_ratio == null ? '–' : d.odds_ratio) + ', Fisher exact p = ' + num(d.fisher_p, 3) + '. Background = unflagged positives, taking the higher-Ct target as the lagging one.');
});

/* ---------------------------------------------------------------- how to switch the pack on */
GS.renderer('as_howto', (el, d, c) => {
  const ol = c.H('ol', {style: 'margin:0;padding-left:20px;line-height:1.55;font-size:13px'}, el);
  d.steps.forEach(s => c.H('li', null, ol, s));
});
})();
