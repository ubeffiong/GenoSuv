"""Parsers for HyPhy site-level selection output (FEL, MEME) and a per-gene dN/dS summary.

HyPhy writes rich JSON; nothing downstream consumed it before, so a run could 'do selection
analysis' and report nothing. These parsers turn the JSON into flat per-site tables with the
test's own p-values, and refuse to invent a result when a fit failed."""
from __future__ import annotations

import json
from pathlib import Path


def _rows(doc: dict) -> tuple:
    """(headers, rows) of the MLE content block, whichever key HyPhy used."""
    mle = doc.get("MLE") or {}
    headers = [h[0] if isinstance(h, list) else str(h) for h in mle.get("headers", [])]
    content = mle.get("content") or {}
    rows = content.get("0") or next(iter(content.values()), [])
    return headers, rows


def parse_fel(path, p_threshold: float = 0.05) -> list:
    """FEL: per-site alpha/beta with a likelihood-ratio p-value."""
    doc = json.loads(Path(path).read_text(encoding="utf-8", errors="replace"))
    headers, rows = _rows(doc)
    idx = {h: i for i, h in enumerate(headers)}
    out = []
    for site, r in enumerate(rows, 1):
        def g(name):
            i = idx.get(name)
            return r[i] if i is not None and i < len(r) else None
        alpha, beta, p = g("alpha"), g("beta"), g("p-value")
        if p is None:
            continue
        verdict = "not_significant"
        if p <= p_threshold and alpha is not None and beta is not None:
            verdict = "positive_selection" if beta > alpha else "purifying_selection"
        out.append({"method": "FEL", "site": site, "alpha_dS": alpha, "beta_dN": beta,
                    "dn_ds": (beta / alpha) if alpha else "", "p": p, "verdict": verdict,
                    "threshold": p_threshold})
    return out


def parse_meme(path, p_threshold: float = 0.05) -> list:
    """MEME: episodic diversifying selection per site."""
    doc = json.loads(Path(path).read_text(encoding="utf-8", errors="replace"))
    headers, rows = _rows(doc)
    idx = {h: i for i, h in enumerate(headers)}
    out = []
    for site, r in enumerate(rows, 1):
        def g(*names):
            for n in names:
                i = idx.get(n)
                if i is not None and i < len(r):
                    return r[i]
            return None
        p = g("p-value", "p_value")
        if p is None:
            continue
        out.append({"method": "MEME", "site": site, "beta_plus": g("&beta;<sup>+</sup>", "beta+"),
                    "weight_plus": g("p<sup>+</sup>", "weight+"), "p": p,
                    "verdict": "episodic_diversifying_selection" if p <= p_threshold else "not_significant",
                    "threshold": p_threshold})
    return out


def gene_dnds(fel_rows: list) -> dict:
    """Gene-wide dN/dS from FEL site estimates (sum of beta over sum of alpha).

    This is a descriptive summary of the site fits, not a separate model fit; it is not a
    substitute for BUSTED/aBSREL, and it says nothing about branches."""
    a = sum(float(r["alpha_dS"]) for r in fel_rows if isinstance(r["alpha_dS"], (int, float)))
    b = sum(float(r["beta_dN"]) for r in fel_rows if isinstance(r["beta_dN"], (int, float)))
    pos = sum(1 for r in fel_rows if r["verdict"] == "positive_selection")
    pur = sum(1 for r in fel_rows if r["verdict"] == "purifying_selection")
    return {"sites": len(fel_rows), "sum_dS": round(a, 4), "sum_dN": round(b, 4),
            "gene_dn_ds": round(b / a, 4) if a else "", "sites_positive": pos, "sites_purifying": pur,
            "caveat": "site-wise FEL summary; not a branch-site test and not a BUSTED gene-wide test"}


def summarise(outdir, fel: str = "selection_fel.json", meme: str = "selection_meme.json",
              p_threshold: float = 0.05) -> tuple:
    """(site_rows, summary_rows) from whichever HyPhy outputs exist in outdir."""
    outdir = Path(outdir)
    sites, summary = [], []
    f, m = outdir / fel, outdir / meme
    if f.exists() and f.stat().st_size:
        rows = parse_fel(f, p_threshold)
        sites += rows
        summary.append({"analysis": "FEL", **gene_dnds(rows)})
    else:
        summary.append({"analysis": "FEL", "sites": 0, "caveat": "no FEL output: the fit did not run or failed"})
    if m.exists() and m.stat().st_size:
        rows = parse_meme(m, p_threshold)
        sites += rows
        summary.append({"analysis": "MEME", "sites": len(rows),
                        "sites_positive": sum(1 for r in rows if r["verdict"].startswith("episodic")),
                        "caveat": "episodic diversifying selection; interpret with the tree"})
    else:
        summary.append({"analysis": "MEME", "sites": 0, "caveat": "no MEME output: the fit did not run or failed"})
    return sites, summary
