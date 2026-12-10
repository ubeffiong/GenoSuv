"""Parsers for HyPhy site-level selection output (FEL, MEME), a per-gene dN/dS summary, and (further down) gene-wide / branch tests
(BUSTED, aBSREL, RELAX) and recombination (GARD), whose field names are UNVERIFIED against a real HyPhy run: read the notes below.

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


# ====================================================================================================================================
# Gene-wide and branch tests: BUSTED, aBSREL, RELAX and recombination (GARD).
#
# Field names. Everything below reads HyPhy 2.5-style JSON. NONE of these parsers has been checked against output from a real HyPhy
# run (HyPhy is not installed where this was written); they are tested only against small hand-written fixtures that use the names
# below. UNVERIFIED against a real HyPhy run:
#   BUSTED   doc["test results"]["LRT"], doc["test results"]["p"]            (also accepted: "p-value")
#   aBSREL   doc["branch attributes"]["0"][<branch>]["Corrected P-value"] and ["Uncorrected P-value"] and ["LRT"] and ["Rate classes"];
#            doc["test results"]["P-value threshold"], ["tested"], ["positive test results"]   (all optional)
#   RELAX    doc["test results"]["LRT"], ["p-value"] (or "p"), ["relaxation or intensification parameter"]
#   GARD     doc["trees"] (one tree per non-recombinant fragment, so breakpoints = len - 1), else doc["improvements"] (one entry per
#            breakpoint added), optionally doc["improvements"][<n>]["breakpoints"] / ["deltaAICc"]; doc["breakpointData"] is not read.
# A missing field is reported as such ("unparsed"), never read as "no signal": an unrecognised file must not look like a clean result.
#
# What the results mean, and what they do not.
#   * Short outbreak data inflate omega: most differences between sequences sampled weeks apart are young and not yet purged, so a
#     dN/dS above 1 within an outbreak is not evidence of positive selection on its own. Every test here is exploratory.
#   * Recombination invalidates the tests (they assume one tree for the whole alignment). A GARD result with breakpoints therefore
#     GATES every other test in the table: their verdicts are withheld (verdict 'withheld_recombination') until the alignment is
#     split and re-tested. If GARD was not run the others carry the note 'recombination not checked'.
#   * Where several branches are tested (aBSREL) the table adds a Benjamini-Hochberg q-value across the branches beside the p-values
#     HyPhy reports; single gene-wide tests (BUSTED, RELAX, GARD) have no q because nothing is being adjusted across.
# ====================================================================================================================================
TEST_FILES = {"BUSTED": "selection_busted.json", "aBSREL": "selection_absrel.json", "RELAX": "selection_relax.json", "GARD": "selection_gard.json"}
TEST_COLUMNS = ["test", "scope", "name", "statistic", "p", "p_hyphy_corrected", "q_fdr", "verdict", "verdict_before_gate", "status",
                "recombination_gate", "exploratory", "note"]
EXPLORATORY_NOTE = ("exploratory: short outbreaks inflate omega, and the tests assume no recombination")


def _num(x):
    try:
        v = float(x)
    except (TypeError, ValueError):
        return None
    return v if v == v else None


def _load(path):
    return json.loads(Path(path).read_text(encoding="utf-8", errors="replace"))


def _tr(doc: dict) -> dict:
    t = doc.get("test results")
    return t if isinstance(t, dict) else {}


def parse_busted(path, p_threshold: float = 0.05) -> dict:
    """BUSTED: one gene-wide test for episodic diversifying selection on at least one site on at least one branch."""
    t = _tr(_load(path))
    p = _num(t.get("p", t.get("p-value")))
    if p is None:
        raise ValueError(f"BUSTED output has no recognisable p-value (looked for test results: p / p-value; keys: {sorted(t)!r})")
    return {"test": "BUSTED", "scope": "gene", "name": "gene-wide", "statistic": _num(t.get("LRT")), "p": p,
            "verdict": "episodic_diversifying_selection" if p <= p_threshold else "not_significant"}


def parse_absrel(path, p_threshold: float = 0.05) -> list:
    """aBSREL: one test per branch. Returns one row per branch with HyPhy's corrected p (as reported) and the uncorrected p."""
    doc = _load(path)
    ba = doc.get("branch attributes")
    attrs = None
    if isinstance(ba, dict):
        attrs = ba.get("0") if isinstance(ba.get("0"), dict) else next((v for v in ba.values() if isinstance(v, dict)), None)
    if not attrs:
        raise ValueError("aBSREL output has no 'branch attributes' block")
    rows = []
    for name, b in attrs.items():
        if not isinstance(b, dict):
            continue
        pu, pc = _num(b.get("Uncorrected P-value")), _num(b.get("Corrected P-value"))
        if pu is None and pc is None:
            continue
        rows.append({"test": "aBSREL", "scope": "branch", "name": name, "statistic": _num(b.get("LRT")), "p": pu,
                     "p_hyphy_corrected": pc, "rate_classes": b.get("Rate classes")})
    if not rows:
        raise ValueError("aBSREL output has branches but no 'Uncorrected P-value' / 'Corrected P-value' fields")
    qs = bh([r["p"] for r in rows])                                     # across the tested branches
    for r, q in zip(rows, qs):
        r["q_fdr"] = q
        use = q if q is not None else r["p_hyphy_corrected"]
        r["verdict"] = "episodic_diversifying_selection" if (use is not None and use <= p_threshold) else "not_significant"
    return rows


def parse_relax(path, p_threshold: float = 0.05) -> dict:
    """RELAX: test branches vs reference branches. k < 1 = relaxed selection, k > 1 = intensified, when the test is significant."""
    t = _tr(_load(path))
    p = _num(t.get("p-value", t.get("p")))
    k = _num(t.get("relaxation or intensification parameter"))
    if p is None:
        raise ValueError(f"RELAX output has no recognisable p-value (keys: {sorted(t)!r})")
    verdict = "not_significant"
    if p <= p_threshold:
        verdict = "no_direction_reported" if k is None else ("selection_relaxed" if k < 1 else "selection_intensified")
    return {"test": "RELAX", "scope": "branch_set", "name": "test vs reference", "statistic": _num(t.get("LRT")), "p": p, "verdict": verdict,
            "k": k}


def parse_gard(path) -> dict:
    """GARD: recombination breakpoints. Returns {"n_breakpoints": int | None, "source": ..., "delta_aicc": ..., "breakpoints": [...]}.
    n_breakpoints None means the file was not understood: that is NOT 'no recombination'."""
    doc = _load(path)
    trees, imp = doc.get("trees"), doc.get("improvements")
    n, src, bps, delta = None, "", [], None
    if isinstance(imp, dict) and imp:
        best = imp.get(str(max((int(k) for k in imp if str(k).lstrip("-").isdigit()), default=-1))) or next(iter(imp.values()))
        if isinstance(best, dict):
            raw = best.get("breakpoints")
            bps = [int(x) for x in raw if isinstance(x, (int, float))] if isinstance(raw, list) else []
            delta = _num(best.get("deltaAICc"))
    if isinstance(trees, dict) and trees:
        n, src = max(len(trees) - 1, 0), "trees (fragments - 1)"
    elif isinstance(imp, dict):
        n, src = len(imp), "improvements (one per breakpoint added)"
    return {"n_breakpoints": n, "source": src, "delta_aicc": delta, "breakpoints": bps}


def _fmt_p(v):
    return "" if v is None else float(f"{v:.4g}")


def summarise_tests(outdir, p_threshold: float = 0.05) -> list:
    """Rows for selection_tests.tsv from whichever of selection_{busted,absrel,relax,gard}.json exist in outdir.

    A test whose file is missing is silent when it was never requested; a `selection_<test>.FAILED.log` or an empty/unparsable file
    gives a row with status 'failed' / 'unparsed'. GARD breakpoints withhold the verdicts of every other test (see the module notes)."""
    outdir = Path(outdir)
    rows, gard = [], {"state": "not_run"}
    for test, fname in TEST_FILES.items():
        f = outdir / fname
        failed_log = outdir / fname.replace(".json", ".FAILED.log")
        if not f.exists() or not f.stat().st_size:
            if failed_log.exists() or f.exists():
                rows.append({"test": test, "scope": "", "name": "", "status": "failed", "verdict": "no_result",
                             "note": f"HyPhy {test} did not finish; see {failed_log.name if failed_log.exists() else fname}"})
                if test == "GARD":
                    gard = {"state": "failed"}
            continue
        try:
            if test == "GARD":
                g = parse_gard(f)
                if g["n_breakpoints"] is None:
                    raise ValueError("GARD output has neither 'trees' nor 'improvements': breakpoints could not be counted")
                gard = {"state": "breakpoints" if g["n_breakpoints"] else "none", **g}
                rows.append({"test": "GARD", "scope": "alignment", "name": "recombination breakpoints", "statistic": g["n_breakpoints"],
                             "verdict": "recombination_detected" if g["n_breakpoints"] else "no_breakpoints_found", "status": "ok",
                             "note": (f"{g['n_breakpoints']} breakpoint(s), counted from {g['source']}" + (f"; positions {g['breakpoints']}" if g["breakpoints"] else "")
                                      + (f"; delta AICc {g['delta_aicc']}" if g["delta_aicc"] is not None else ""))})
                continue
            got = {"BUSTED": parse_busted, "aBSREL": parse_absrel, "RELAX": parse_relax}[test](f, p_threshold)
            for r in (got if isinstance(got, list) else [got]):
                rows.append({**r, "status": "ok"})
        except (ValueError, KeyError, TypeError, OSError) as e:             # json.JSONDecodeError is a ValueError
            rows.append({"test": test, "scope": "", "name": "", "status": "unparsed", "verdict": "no_result", "note": f"{test} output could not be read: {e}"})
    if not rows:
        return [{"test": "none", "status": "not_run", "verdict": "no_result", "exploratory": "yes", "recombination_gate": "",
                 "note": "no HyPhy test output found (BUSTED, aBSREL, RELAX, GARD)"}]
    for r in rows:
        r["exploratory"] = "yes"
        r["note"] = (r.get("note") + "; " if r.get("note") else "") + EXPLORATORY_NOTE
        if r["test"] == "GARD" or r["status"] != "ok":
            r["recombination_gate"] = ""
            continue
        if gard["state"] == "breakpoints":
            r["verdict_before_gate"] = r["verdict"]
            r["verdict"] = "withheld_recombination"
            r["recombination_gate"] = f"GARD found {gard['n_breakpoints']} breakpoint(s): these tests assume one tree and are not valid until the alignment is split"
        elif gard["state"] == "none":
            r["recombination_gate"] = "GARD found no breakpoints (that is not evidence that there is none)"
        else:
            r["recombination_gate"] = "recombination not checked (GARD " + ("failed" if gard["state"] == "failed" else "was not run") + ")"
    out = []
    for r in rows:
        rr = {c: r.get(c, "") for c in TEST_COLUMNS}
        for c in ("p", "p_hyphy_corrected", "q_fdr"):
            rr[c] = _fmt_p(r.get(c))
        if rr["statistic"] != "" and isinstance(rr["statistic"], float):
            rr["statistic"] = float(f"{rr['statistic']:.4g}")
        out.append(rr)
    return out
