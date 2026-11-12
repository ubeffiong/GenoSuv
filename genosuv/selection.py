"""Parsers for HyPhy site-level selection output (FEL, MEME) and a per-gene dN/dS summary.

HyPhy writes rich JSON; nothing downstream consumed it before, so a run could 'do selection
analysis' and report nothing. These parsers turn the JSON into flat per-site tables with the
test's own p-values, and refuse to invent a result when a fit failed."""
from __future__ import annotations

import json
from pathlib import Path

from .modeling import bh


def _norm_header(h) -> str:
    """'&alpha;' / 'α' / 'alpha' -> 'alpha', so a HyPhy version that spells a column differently
    is recognised instead of silently yielding 'not_significant' for every site."""
    t = str(h).lower().replace("&alpha;", "alpha").replace("&beta;", "beta").replace("α", "alpha").replace("β", "beta")
    for a, b in (("<sup>", ""), ("</sup>", ""), ("&", ""), (";", "")):
        t = t.replace(a, b)
    return t.strip()


def _rows(doc: dict) -> tuple:
    """(headers, rows) of the MLE content block, whichever key HyPhy used."""
    mle = doc.get("MLE") or {}
    headers = [h[0] if isinstance(h, list) else str(h) for h in mle.get("headers", [])]
    content = mle.get("content") or {}
    rows = content.get("0") or next(iter(content.values()), [])
    return headers, rows


def parse_fel(path, p_threshold: float = 0.05) -> list:
    """FEL: per-site alpha/beta with a likelihood-ratio p-value.

    Every site is tested, so the verdict uses the Benjamini-Hochberg q-value across the gene
    (threshold = FDR), not the raw p: at p <= 0.05 about 5% of ~490 GPC codons (~25) would be
    called 'positive' under pure neutrality. The raw p is reported beside q."""
    doc = json.loads(Path(path).read_text(encoding="utf-8", errors="replace"))
    headers, rows = _rows(doc)
    idx = {_norm_header(h): i for i, h in enumerate(headers)}
    if rows and not ({"alpha", "beta"} <= set(idx) and ("p-value" in idx or "p_value" in idx)):
        raise ValueError(f"FEL output has unrecognised columns {headers!r}: expected alpha, beta and p-value. "
                         "Refusing to report every site as not significant.")
    pcol = idx.get("p-value", idx.get("p_value"))
    out = []
    for site, r in enumerate(rows, 1):
        def g(i):
            return r[i] if i is not None and i < len(r) else None
        alpha, beta, p = g(idx.get("alpha")), g(idx.get("beta")), g(pcol)
        if p is None:
            continue
        out.append({"method": "FEL", "site": site, "alpha_dS": alpha, "beta_dN": beta,
                    "dn_ds": (beta / alpha) if alpha else "", "p": p})
    qs = bh([r["p"] for r in out])
    for r, q in zip(out, qs):
        verdict = "not_significant"
        if q is not None and q <= p_threshold and r["alpha_dS"] is not None and r["beta_dN"] is not None:
            verdict = "positive_selection" if r["beta_dN"] > r["alpha_dS"] else "purifying_selection"
        r.update(q=q, verdict=verdict, threshold=p_threshold, threshold_applies_to="BH q-value (FDR)")
    return out


def parse_meme(path, p_threshold: float = 0.05) -> list:
    """MEME: episodic diversifying selection per site (verdict on the BH q-value, as for FEL)."""
    doc = json.loads(Path(path).read_text(encoding="utf-8", errors="replace"))
    headers, rows = _rows(doc)
    idx = {_norm_header(h): i for i, h in enumerate(headers)}
    if rows and "p-value" not in idx and "p_value" not in idx:
        raise ValueError(f"MEME output has unrecognised columns {headers!r}: no p-value column.")
    pcol = idx.get("p-value", idx.get("p_value"))
    out = []
    for site, r in enumerate(rows, 1):
        def g(*names):
            for n in names:
                i = idx.get(n)
                if i is not None and i < len(r):
                    return r[i]
            return None
        p = r[pcol] if pcol is not None and pcol < len(r) else None
        if p is None:
            continue
        out.append({"method": "MEME", "site": site, "beta_plus": g("beta+", "beta"),
                    "weight_plus": g("p+", "weight+"), "p": p})
    qs = bh([r["p"] for r in out])
    for r, q in zip(out, qs):
        r.update(q=q, verdict="episodic_diversifying_selection" if (q is not None and q <= p_threshold) else "not_significant",
                 threshold=p_threshold, threshold_applies_to="BH q-value (FDR)")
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
        try:
            rows = parse_fel(f, p_threshold)
        except ValueError as e:           # an unreadable result must say so, not read as "no selection"
            rows = []
            summary.append({"analysis": "FEL", "sites": 0, "caveat": f"FEL output could not be parsed: {e}"})
        else:
            sites += rows
            summary.append({"analysis": "FEL", **gene_dnds(rows)})
    else:
        summary.append({"analysis": "FEL", "sites": 0, "caveat": "no FEL output: the fit did not run or failed"})
    if m.exists() and m.stat().st_size:
        try:
            rows = parse_meme(m, p_threshold)
        except ValueError as e:
            summary.append({"analysis": "MEME", "sites": 0, "caveat": f"MEME output could not be parsed: {e}"})
        else:
            sites += rows
            summary.append({"analysis": "MEME", "sites": len(rows),
                            "sites_positive": sum(1 for r in rows if r["verdict"].startswith("episodic")),
                            "caveat": "episodic diversifying selection (BH q-value across sites); interpret with the tree"})
    else:
        summary.append({"analysis": "MEME", "sites": 0, "caveat": "no MEME output: the fit did not run or failed"})
    return sites, summary
