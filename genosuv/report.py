"""Self-contained HTML report (no external assets): tables + inline SVG charts."""
from __future__ import annotations

import html
import datetime as dt

CSS = """
body{font:15px/1.5 system-ui,Segoe UI,sans-serif;margin:0 auto;max-width:1100px;padding:24px 16px;color:#1b1f23;background:#fff}
h1{font-size:1.6rem} h2{margin-top:2rem;border-bottom:1px solid #d0d7de;padding-bottom:4px}
table{border-collapse:collapse;margin:8px 0;font-size:13px} th,td{border:1px solid #d0d7de;padding:3px 8px;text-align:left}
th{background:#f3f4f6} .warn{background:#fff4ce;border-left:4px solid #d9a400;padding:8px 12px;margin:8px 0}
.err{background:#fde7e9;border-left:4px solid #c62828;padding:8px 12px;margin:8px 0}
.ok{background:#e6f4ea;border-left:4px solid #2e7d32;padding:8px 12px;margin:8px 0}
.small{color:#57606a;font-size:12px}
@media(prefers-color-scheme:dark){body{background:#0d1117;color:#e6edf3}th{background:#161b22}th,td{border-color:#30363d}
h2{border-color:#30363d}.warn{background:#3b2f00}.err{background:#4a1519}.ok{background:#12301a}.small{color:#8b949e}}
"""

PALETTE = ["#2a6fdb", "#e07b00", "#2e9e5b", "#b33a8c", "#6b6f76", "#8a5cf5"]


def esc(x) -> str:
    return html.escape(str(x))


def table(rows: list, cols: list | None = None, limit: int = 200) -> str:
    if not rows:
        return "<p class='small'>No data.</p>"
    cols = cols or list(rows[0])
    h = "<table><tr>" + "".join(f"<th>{esc(c)}</th>" for c in cols) + "</tr>"
    for r in rows[:limit]:
        h += "<tr>" + "".join(f"<td>{esc(r.get(c, ''))}</td>" for c in cols) + "</tr>"
    h += "</table>"
    if len(rows) > limit:
        h += f"<p class='small'>Showing {limit} of {len(rows)} rows.</p>"
    return h


def bar_svg(items: list, width=560, bar_h=18, color=PALETTE[0], title="") -> str:
    """items: [(label, value)]"""
    if not items:
        return ""
    mx = max(v for _, v in items) or 1
    lab_w = 150
    h = len(items) * (bar_h + 4) + 24
    s = [f"<svg role='img' aria-label='{esc(title)}' width='{width}' height='{h}' xmlns='http://www.w3.org/2000/svg'>"]
    if title:
        s.append(f"<text x='0' y='12' font-size='12' fill='currentColor'>{esc(title)}</text>")
    for i, (lab, v) in enumerate(items):
        y = 20 + i * (bar_h + 4)
        w = (width - lab_w - 50) * v / mx
        s.append(f"<text x='{lab_w - 6}' y='{y + bar_h - 5}' font-size='12' text-anchor='end' fill='currentColor'>{esc(lab)}</text>")
        s.append(f"<rect x='{lab_w}' y='{y}' width='{w:.1f}' height='{bar_h}' fill='{color}' rx='2'/>")
        s.append(f"<text x='{lab_w + w + 4:.1f}' y='{y + bar_h - 5}' font-size='12' fill='currentColor'>{v}</text>")
    s.append("</svg>")
    return "".join(s)


def scatter_svg(points: list, xlabel: str, ylabel: str, width=520, height=320, title="") -> str:
    pts = [(x, y, c) for x, y, c in points if x is not None and y is not None]
    if not pts:
        return "<p class='small'>No paired data.</p>"
    xs, ys = [p[0] for p in pts], [p[1] for p in pts]
    x0, x1, y0, y1 = min(xs), max(xs), min(ys), max(ys)
    x1 = x1 if x1 > x0 else x0 + 1
    y1 = y1 if y1 > y0 else y0 + 1
    L, B, T, R = 52, 42, 20, 12
    sx = lambda v: L + (v - x0) / (x1 - x0) * (width - L - R)
    sy = lambda v: height - B - (v - y0) / (y1 - y0) * (height - B - T)
    s = [f"<svg role='img' aria-label='{esc(title)}' width='{width}' height='{height}' xmlns='http://www.w3.org/2000/svg'>",
         f"<line x1='{L}' y1='{height - B}' x2='{width - R}' y2='{height - B}' stroke='currentColor'/>",
         f"<line x1='{L}' y1='{T}' x2='{L}' y2='{height - B}' stroke='currentColor'/>",
         f"<text x='{(L + width) / 2}' y='{height - 8}' font-size='12' text-anchor='middle' fill='currentColor'>{esc(xlabel)}</text>",
         f"<text x='12' y='{height / 2}' font-size='12' transform='rotate(-90 12 {height / 2})' text-anchor='middle' fill='currentColor'>{esc(ylabel)}</text>",
         f"<text x='{L}' y='{height - B + 14}' font-size='11' fill='currentColor'>{x0:.3g}</text>",
         f"<text x='{width - R}' y='{height - B + 14}' font-size='11' text-anchor='end' fill='currentColor'>{x1:.3g}</text>",
         f"<text x='{L - 4}' y='{height - B}' font-size='11' text-anchor='end' fill='currentColor'>{y0:.3g}</text>",
         f"<text x='{L - 4}' y='{T + 8}' font-size='11' text-anchor='end' fill='currentColor'>{y1:.3g}</text>"]
    for x, y, c in pts:
        s.append(f"<circle cx='{sx(x):.1f}' cy='{sy(y):.1f}' r='3.5' fill='{c}' fill-opacity='.75'/>")
    s.append("</svg>")
    return "".join(s)


def page(title: str, sections: list, meta: dict | None = None) -> str:
    """sections: [(heading, html_body)]"""
    body = f"<h1>{esc(title)}</h1><p class='small'>Generated {dt.datetime.now():%Y-%m-%d %H:%M} by GenoSuv"
    if meta:
        body += " &middot; " + " &middot; ".join(f"{esc(k)}: {esc(v)}" for k, v in meta.items())
    body += "</p>"
    for h, b in sections:
        body += f"<h2>{esc(h)}</h2>{b}"
    return (f"<!doctype html><html lang='en'><head><meta charset='utf-8'><meta name='viewport' "
            f"content='width=device-width,initial-scale=1'><title>{esc(title)}</title><style>{CSS}</style></head>"
            f"<body>{body}</body></html>")


def callout(kind: str, text: str) -> str:
    return f"<div class='{kind}'>{esc(text)}</div>"
