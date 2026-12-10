"""Compound prioritisation for a target, from measured activity: a shortlist to test, never evidence of efficacy.

Input is a table the user exports from a public activity database (ChEMBL, BindingDB, PubChem) or their own
assays. GenoSuv does not ship compound data and does not fetch it. Columns:

    compound_id, activity_value, unit, relation, source           (required)
    smiles and/or fingerprint                                     (one is required)
    target, assay_type, note                                      (kept as provenance)

`fingerprint` is a comma-separated list of on-bit indices (so the module works without RDKit); when it is
absent and RDKit is installed the Morgan fingerprint is computed from `smiles`. With neither, rows are
reported as unusable, never given an invented fingerprint.

What the module refuses to do:
* rank unless there are enough measured actives AND measured inactives (a model without negatives learns
  nothing about what fails);
* call a compound active or inactive from an ambiguous measurement ('<' above the cut-off, '>' below it);
* show a ranking before it has been scored on compounds from clusters it was not fitted on, next to a
  baseline, with a leakage count. If the model does not beat the base rate, no ranking is returned.

The score is a similarity-weighted share of active neighbours: simple on purpose, because the point is an
honest, checkable shortlist. Every ranked row carries `max_similarity` (how close the nearest measured
compound is, an applicability-domain signal) and the provenance of the neighbours it leans on.
"""
from __future__ import annotations

import csv

import numpy as np

from . import mlvalidate as mv

UNITS_TO_NM = {"nm": 1.0, "um": 1000.0, "µm": 1000.0, "μm": 1000.0, "mm": 1e6, "pm": 1e-3}
MIN_ACTIVE = 30
MIN_INACTIVE = 30


def _bits(s):
    try:
        return frozenset(int(x) for x in str(s).replace(";", ",").split(",") if str(x).strip() != "")
    except ValueError:
        return None


def _rdkit_bits(smiles, radius=2, n_bits=2048):
    try:
        from rdkit import Chem
        from rdkit.Chem import AllChem
    except ImportError:
        return None
    m = Chem.MolFromSmiles(smiles or "")
    if m is None:
        return None
    return frozenset(AllChem.GetMorganFingerprintAsBitVect(m, radius, nBits=n_bits).GetOnBits())


def read_activities(path, cutoff_nm=1000.0):
    """Returns (rows, problems). Each row has `label` 1 / 0 / None (None = ambiguous or unusable, kept and counted)."""
    rows, problems = [], []
    with open(path, newline="", encoding="utf-8-sig", errors="replace") as fh:
        for n, r in enumerate(csv.DictReader((ln for ln in fh if not ln.lstrip().startswith("#")), delimiter="\t"), start=2):
            r = {(k or "").strip().lower(): (v or "").strip() for k, v in r.items() if k}
            cid = r.get("compound_id", "")
            if not cid or not r.get("source"):
                problems.append({"line": n, "code": "missing_id_or_source", "message": "a row needs compound_id and source"})
                continue
            unit = r.get("unit", "").lower()
            try:
                val = float(r.get("activity_value", ""))
            except ValueError:
                problems.append({"line": n, "code": "bad_value", "message": "activity_value is not a number"})
                continue
            if unit not in UNITS_TO_NM:
                problems.append({"line": n, "code": "bad_unit", "message": f"unit '{r.get('unit', '')}' is not nM, uM, mM or pM"})
                continue
            rel = r.get("relation", "=") or "="
            nm = val * UNITS_TO_NM[unit]
            if rel in ("=", "~"):
                label = int(nm <= cutoff_nm)
            elif rel in ("<", "<="):
                label = 1 if nm <= cutoff_nm else None
            elif rel in (">", ">="):
                label = 0 if nm >= cutoff_nm else None
            else:
                problems.append({"line": n, "code": "bad_relation", "message": f"relation '{rel}' is not =, <, <=, > or >="})
                continue
            fp = _bits(r["fingerprint"]) if r.get("fingerprint") else (_rdkit_bits(r.get("smiles")) if r.get("smiles") else None)
            rows.append({"compound_id": cid, "value_nm": nm, "label": label, "fp": fp, "source": r["source"],
                         "target": r.get("target", ""), "assay_type": r.get("assay_type", "")})
    return rows, problems


def tanimoto(a, b):
    if not a or not b:
        return 0.0
    u = len(a | b)
    return len(a & b) / u if u else 0.0


def _sim_matrix(fps_a, fps_b):
    return np.array([[tanimoto(a, b) for b in fps_b] for a in fps_a], dtype=float).reshape(len(fps_a), len(fps_b))


def score(train, query_fps, k=5):
    """Similarity-weighted share of active neighbours for each query. Returns (scores, max_similarity, neighbour_index)."""
    if not train:
        return [], [], []
    sim = _sim_matrix(query_fps, [t["fp"] for t in train])
    labels = np.array([t["label"] for t in train], float)
    scores, maxsim, nn = [], [], []
    for row in sim:
        idx = np.argsort(-row)[:k]
        w = row[idx] ** 2
        s = float((w * labels[idx]).sum() / w.sum()) if w.sum() > 0 else float(labels.mean())
        scores.append(s), maxsim.append(float(row[idx[0]])), nn.append([int(i) for i in idx])
    return scores, maxsim, nn


def auc(scores, labels):
    """Rank-based area under the ROC curve; ties get half credit."""
    s, y = np.asarray(scores, float), np.asarray(labels, int)
    pos, neg = s[y == 1], s[y == 0]
    if not len(pos) or not len(neg):
        return float("nan")
    gt = (pos[:, None] > neg[None, :]).sum() + 0.5 * (pos[:, None] == neg[None, :]).sum()
    return float(gt / (len(pos) * len(neg)))


def evaluate(train, folds=5, cluster_similarity=0.4, k=5, seed=0):
    """Score every labelled compound from folds that never contain its own cluster. Returns the honest report."""
    lab = [t for t in train if t["label"] is not None and t["fp"]]
    n_act = sum(t["label"] for t in lab)
    report = {"n": len(lab), "actives": int(n_act), "inactives": int(len(lab) - n_act)}
    if n_act < MIN_ACTIVE or len(lab) - n_act < MIN_INACTIVE:
        report.update(status="insufficient", reason=f"needs at least {MIN_ACTIVE} measured actives and {MIN_INACTIVE} measured inactives")
        return report
    sim = _sim_matrix([t["fp"] for t in lab], [t["fp"] for t in lab])
    clusters = mv.clusters_from_distance(1 - sim, 1 - cluster_similarity)
    pred = np.full(len(lab), np.nan)
    twins = 0
    for tr, te in mv.leakage_free_folds(clusters, k=folds, seed=seed):
        sc, _, _ = score([lab[i] for i in tr], [lab[i].get("fp") for i in te], k=k)
        pred[te] = sc
        twins += mv.leakage_report(1 - sim, tr, te, 1 - cluster_similarity)["twins"]
    y = np.array([t["label"] for t in lab])
    m = ~np.isnan(pred)
    a = auc(pred[m], y[m])
    cmp = mv.compare_to_baseline(pred[m], y[m])
    report.update(status="ok", auc=round(a, 3), auc_ci=mv.bootstrap_ci(auc, pred[m], y[m]), baseline=cmp,
                  clusters=len(set(clusters)), leaked_test_items=int(twins), held_out_by="structural cluster")
    lo = report["auc_ci"][0] if report["auc_ci"] else 0
    report["useful"] = bool(cmp["beats_baseline"] and a > 0.5 and lo > 0.5)
    return report


def rank(train, candidates, k=5, top=20):
    """Evaluate first; rank only when the model has beaten the baseline on held-out clusters. Candidates need `fp`."""
    rep = evaluate(train, k=k)
    out = {"evaluation": rep, "ranking": [], "note": "A computational shortlist to test. It is not evidence that any compound works."}
    if rep["status"] != "ok" or not rep.get("useful"):
        out["withheld"] = rep.get("reason") or "the model did not beat the base rate on held-out clusters"
        return out
    lab = [t for t in train if t["label"] is not None and t["fp"]]
    usable = [c for c in candidates if c.get("fp")]
    sc, ms, nn = score(lab, [c["fp"] for c in usable], k=k)
    rows = sorted(zip(usable, sc, ms, nn), key=lambda x: -x[1])[:top]
    out["ranking"] = [{"compound_id": c["compound_id"], "score": round(s, 3), "max_similarity": round(m, 3),
                       "in_domain": m >= 0.4, "neighbour_sources": sorted({lab[i]["source"] for i in idx})} for c, s, m, idx in rows]
    out["skipped_no_fingerprint"] = len(candidates) - len(usable)
    return out
