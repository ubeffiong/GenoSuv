"""Lineage abundance deconvolution from a mixed (wastewater-type) sample: allele counts in, estimated abundances out.

What it does. A mixed sample holds many people's virus. At every site where lineages differ, the alternative-allele frequency in the
reads is the abundance-weighted share of the lineages that carry that allele:  y_j = sum_l p_l * X[j, l]  (X is the signature matrix, 1 where
lineage l carries the signature's alternative allele). The abundances p are estimated by non-negative least squares (Lawson-Hanson,
written here, no SciPy) with the constraint sum(p) = 1, rows weighted by read depth. One extra column of all zeros, "unassigned", stands
for virus that looks like the reference at every signature site (a lineage the signature does not contain and that carries none of
its alleles); because the abundances sum to one, its share is the part of the sample the signature cannot explain. A novel lineage
that DOES carry signature alleles is absorbed by the closest signature lineage; the fit-quality flag (`poor_fit`) is the only hint of it.

Gates. Fewer than `min_sites` usable signature sites (depth at least `min_depth`, reference allele agreeing), or no estimable lineage,
returns status "insufficient" with a sentence saying what to add. A lineage with fewer than `min_lineage_sites` sites separating it from
its nearest other lineage is "not_estimable". An estimate under that lineage's detection limit is never reported as a number
("below_detection_limit"). The detection limit is a function of depth and of the number of informative sites:
    DL = max(floor, z * sqrt(e (1 - e) / (depth * n_sites)))        (see `detection_limit`)
with e the assumed sequencing-error rate. Intervals are a seeded bootstrap whose method (`INTERVAL_METHOD`) is chosen as described under "REVISION 3" below.

Gate revision, made AFTER a failed validation. The first validation (seed 2026, recorded in the "history" of the record) failed criterion C3:
absent signature lineages were reported in 5.4% of gated replicates (limit 5%). The failure analysis showed the false positives tracked total
informative reads (mean depth x usable sites), not depth or sites alone: 0.12-0.27 at 25,000 reads (500 x 50), 0.12-0.38 at 10,000-20,000, but
0.02-0.03 at 100,000 (2000 x 50) and 0.00 at 100,000 (500 x 200). The existing gates (50 reads, 10 sites) admitted those thin cells, so a third
gate, `min_reads` = 100,000 (a round number at the point where the false positives vanish, not searched for), was added. Criteria C1-C7 are
unchanged, and the validation was re-run with a new base seed.

REVISION 3 (development / hold-out protocol; reasoning written before anything was run). Revision 2 (error-corrected parametric bootstrap, seed 777) was
worse (0.667): the point estimate keeps a small bias that a read-noise-only interval is too narrow to cover (A 0.10-0.30 and E 0.22-0.40 at 200 sites x
2000 reads), and the error-rate estimate it relies on is noisy. Revision 1 (site bootstrap, 0.893) was closest. The plan: develop and compare five interval
methods ONLY on development seeds 100-199 (base seed 100, 100 replicates), where the methods are `site_bootstrap` (revision 1), `parametric_corrected`
(revision 2), `two_stage` (resample sites, then redraw the reads within each resampled site, adding the read-level noise that a site bootstrap sees only
once), `site_basic` and `two_stage_basic` (the same, as basic/reflected bootstrap intervals, which correct the bootstrap's own bias around the point
estimate). Selection rule, fixed in advance: among the methods whose development run meets C1, C3, C4, C5, C6 and C7, take the highest pooled development
coverage (ties within 0.005: the earlier in the list above); if none meets them, the highest coverage regardless. The chosen method is then run ONCE on the
fresh hold-out base seed 31337 (never used before and not in the development range) with C1-C7 unchanged, and whatever comes out is recorded; there is no
second hold-out run. The earlier failed records stay in `history`. The development numbers are stored in the new record under "development".

Interval revision, made AFTER a second failed validation (stated here before the re-run). With the gates revised, the re-run (seed 4242) met every
criterion except C2: pooled coverage 0.893 against 0.90, with the dominant lineage A the worst (0.68-0.89 at 200 sites). Two reasons, both from the
method and not from the criterion. (1) The old interval resampled SITES. The truth in this problem is conditional on the signature, so the only
random thing is the read sampling; resampling sites mixes in design variability the estimate does not have, and changes which lineages are
identifiable in each draw. (2) At depth the standard error is a few 0.0001, smaller than the bias that sequencing error puts on the point
estimate (an alt allele read as ref at sites where a lineage carries it, and the reverse), so even a correct width misses. The revision is: estimate
the error rate e_hat from the data (sites where the first-pass fit predicts alt frequency under 2% or over 98%; zero when fewer than 3 such
sites; capped at 2%), correct the allele frequencies, y' = (y - e_hat) / (1 - 2 e_hat), before the final fit, and form the interval by a
PARAMETRIC bootstrap conditional on the sites: draw alt counts from Binomial(depth, f(1 - e_hat) + (1 - f) e_hat) at the fitted frequencies f, correct and
refit, take percentiles. This is a bias correction plus a variance that comes from read sampling, the one noise source in the model. C1-C7 are
unchanged and the re-run uses a new base seed (777). The caveat stays: the error model is symmetric and is the one the simulation uses, so passing
says little about real error profiles. The sites-bootstrap record is kept in the validation `history`.

What it does NOT do. It does not model sample-level covariates (flow, population served, concentration, PMMoV), amplicon dropout or
primer-site mutations, mixed alleles at more than two states per site (a third base is ignored), insertions or deletions, or the
shedding differences between lineages. The numbers are "estimated abundance in the sample"; they are NOT prevalence, NOT an infection
rate, and not comparable between sites or weeks without normalisation. Validated on simulation only (genosuv/wastewater_check.py); not on
real wastewater data.
"""
from __future__ import annotations

import csv
import gzip
import math
from pathlib import Path

import numpy as np

# --------------------------------------------------------------------------- defaults (also recorded in wastewater_status.json)
MIN_DEPTH = 50            # a signature site with fewer reads is not used
MIN_SITES = 10            # fewer usable informative sites than this -> insufficient
MIN_READS = 100000        # mean depth x usable sites must reach this; added 2026-12-10 after a failed validation (see below)
MIN_LINEAGE_SITES = 3     # a lineage needs this many sites separating it from its nearest other lineage
ERROR_RATE = 0.005        # assumed per-base error rate used only in the detection limit (deliberately above a typical 0.1-0.3%)
Z = 3.0
FLOOR = 0.005             # no lineage is reported below 0.5% abundance whatever the depth
N_BOOT = 200
INTERVAL_METHODS = ("site_bootstrap", "parametric_corrected", "two_stage", "site_basic", "two_stage_basic")
INTERVAL_METHOD = "two_stage"   # chosen by the pre-stated rule on development seeds 100-199 (coverage 0.973; two_stage_basic 0.977 was within the 0.005 tie band)
POOR_FIT_DISPERSION = 3.0
UNASSIGNED = "unassigned"
LANGUAGE_NOTE = ("Values are estimated abundance of each lineage in the sequenced sample. They are not prevalence, not an infection rate "
                 "and not a count of people; they are not comparable between sites or dates without flow, concentration and "
                 "normalisation data that this tool does not use.")


# --------------------------------------------------------------------------- NNLS
def nnls(a: np.ndarray, b: np.ndarray, max_iter: int | None = None, tol: float = 1e-10) -> np.ndarray:
    """Lawson-Hanson active-set non-negative least squares: argmin ||a x - b||_2 subject to x >= 0."""
    a = np.asarray(a, dtype=float)
    b = np.asarray(b, dtype=float)
    n = a.shape[1]
    x = np.zeros(n)
    passive = np.zeros(n, dtype=bool)
    max_iter = max_iter or 30 * n
    w = a.T @ (b - a @ x)
    it = 0
    while (~passive).any() and w[~passive].max() > tol and it < max_iter:
        it += 1
        cand = np.where(~passive)[0]
        passive[cand[np.argmax(w[cand])]] = True
        inner = 0
        while True:
            inner += 1
            idx = np.where(passive)[0]
            s = np.zeros(n)
            s[idx] = np.linalg.lstsq(a[:, idx], b, rcond=None)[0]
            if s[idx].min() > tol or inner > 10 * n:
                x = s
                break
            neg = idx[s[idx] <= tol]
            alpha = np.min(x[neg] / np.maximum(x[neg] - s[neg], 1e-300))
            x = x + alpha * (s - x)
            passive &= x > tol
            x[~passive] = 0.0
        w = a.T @ (b - a @ x)
    return x


def nnls_sum_to_one(x_mat: np.ndarray, y: np.ndarray, weights: np.ndarray | None = None) -> np.ndarray:
    """Weighted NNLS of y on the columns of x_mat with sum(p) = 1: a heavily weighted row [1 .. 1 | 1] enforces the sum, and the result is
    renormalised so it sums to one exactly."""
    x_mat = np.asarray(x_mat, dtype=float)
    y = np.asarray(y, dtype=float)
    w = np.ones(len(y)) if weights is None else np.asarray(weights, dtype=float)
    sw = np.sqrt(np.maximum(w, 0.0))
    a = x_mat * sw[:, None]
    b = y * sw
    big = 1e4 * max(1.0, float(np.abs(a).max()))
    p = nnls(np.vstack([a, np.full((1, x_mat.shape[1]), big)]), np.append(b, big))
    s = p.sum()
    return p / s if s > 0 else np.full(x_mat.shape[1], 1.0 / x_mat.shape[1])


# --------------------------------------------------------------------------- detection limit
def detection_limit(depth: float, n_sites: float, error_rate: float = ERROR_RATE, z: float = Z, floor: float = FLOOR) -> float:
    """Smallest abundance this sample can support: the larger of `floor` and z standard errors of the abundance at zero true abundance,
    where `n_sites` informative sites of mean read depth `depth` each contribute depth*n_sites reads with error rate `error_rate`."""
    reads = float(depth) * float(n_sites)
    if reads <= 0:
        return 1.0
    return float(max(floor, z * math.sqrt(error_rate * (1.0 - error_rate) / reads)))


# --------------------------------------------------------------------------- reading inputs
def _open(path):
    p = str(path)
    return gzip.open(p, "rt", encoding="utf-8") if p.endswith(".gz") else open(p, "r", encoding="utf-8", newline="")


def pileup_base_counts(bases: str, ref: str) -> dict:
    """Base counts from an mpileup bases string ('.' ',' = reference; ACGT = that base; '^x', '$', '+n..' and '-n..' handled)."""
    counts = {"A": 0, "C": 0, "G": 0, "T": 0}
    ref = ref.upper()
    i, n = 0, len(bases)
    while i < n:
        c = bases[i]
        if c == "^":
            i += 2
            continue
        if c in "+-":
            j = i + 1
            k = j
            while k < n and bases[k].isdigit():
                k += 1
            i = k + (int(bases[j:k]) if k > j else 0)
            continue
        if c in ".,":
            if ref in counts:
                counts[ref] += 1
        elif c.upper() in counts:
            counts[c.upper()] += 1
        i += 1
    return counts


def read_counts(path, fmt: str = "auto") -> dict:
    """Per-position base counts: {pos: {"ref": base or None, "counts": {base: n}}}. Formats: 'tsv' (header with position, ref, alt and
    either ref_count+alt_count or depth+alt_count), 'vcf' (AD per sample, else INFO DP and AF), 'mpileup' (chrom pos ref depth bases [quals]).
    A VCF lists only variant sites unless made with all sites; positions that are absent are treated as NO DATA, never as zero reads."""
    with _open(path) as fh:
        lines = [ln.rstrip("\r\n") for ln in fh if ln.strip()]
    if not lines:
        return {}
    if fmt == "auto":
        if lines[0].startswith("##fileformat") or str(path).lower().rstrip(".gz").endswith(".vcf"):
            fmt = "vcf"
        else:
            parts = lines[0].split("\t")
            fmt = "mpileup" if len(parts) >= 5 and parts[1].strip().isdigit() else "tsv"
    out: dict = {}
    if fmt == "vcf":
        for ln in lines:
            if ln.startswith("#"):
                continue
            f = ln.split("\t")
            if len(f) < 8 or len(f[3]) != 1:
                continue
            pos, ref, alts = int(f[1]), f[3].upper(), f[4].split(",")
            cnt = None
            if len(f) >= 10 and "AD" in f[8].split(":"):
                try:
                    ad = [int(v) for v in f[9].split(":")[f[8].split(":").index("AD")].split(",")]
                    cnt = {ref: ad[0]}
                    for a_, n_ in zip(alts, ad[1:]):
                        if len(a_) == 1:
                            cnt[a_.upper()] = n_
                except (ValueError, IndexError):
                    cnt = None
            if cnt is None:
                info = dict(kv.split("=", 1) for kv in f[7].split(";") if "=" in kv)
                try:
                    dp = int(info["DP"])
                    af = float(info["AF"].split(",")[0])
                    n_alt = int(round(dp * af))
                    cnt = {ref: dp - n_alt, alts[0].upper(): n_alt}
                except (KeyError, ValueError):
                    continue
            out[pos] = {"ref": ref, "counts": cnt}
        return out
    if fmt == "mpileup":
        for ln in lines:
            f = ln.split("\t")
            if len(f) < 5 or not f[1].strip().isdigit():
                continue
            out[int(f[1])] = {"ref": f[2].upper(), "counts": pileup_base_counts(f[4], f[2])}
        return out
    rd = csv.DictReader(lines, delimiter="\t")
    for r in rd:
        low = {k.strip().lower(): (v or "").strip() for k, v in r.items() if k}
        pos = low.get("position") or low.get("pos")
        if not pos:
            continue
        ref = (low.get("ref") or "").upper() or None
        alt = (low.get("alt") or "").upper()
        try:
            alt_n = int(float(low.get("alt_count") or low.get("alt_reads") or 0))
            if low.get("ref_count") or low.get("ref_reads"):
                ref_n = int(float(low.get("ref_count") or low.get("ref_reads")))
            else:
                ref_n = int(float(low.get("depth") or low.get("dp"))) - alt_n
        except (TypeError, ValueError):
            continue
        cnt = {}
        if ref:
            cnt[ref] = ref_n
        if alt:
            cnt[alt] = alt_n
        out[int(float(pos))] = {"ref": ref, "counts": cnt}
    return out


def read_signature(path) -> dict:
    """Signature TSV: columns position, ref, alt, then one column per lineage. A lineage cell is 1 / 0, or the base the lineage carries
    (equal to alt -> 1, equal to ref -> 0). Returns {"lineages": [...], "pos": [...], "ref": [...], "alt": [...], "X": ndarray(S, L)}."""
    with _open(path) as fh:
        rd = csv.reader((ln for ln in fh if ln.strip() and not ln.startswith("#")), delimiter="\t")
        head = [h.strip() for h in next(rd)]
        low = [h.lower() for h in head]
        try:
            ip, ir, ia = low.index("position") if "position" in low else low.index("pos"), low.index("ref"), low.index("alt")
        except ValueError as e:
            raise ValueError("signature needs columns position, ref, alt and one column per lineage") from e
        lcols = [i for i in range(len(head)) if i not in (ip, ir, ia)]
        pos, ref, alt, rows = [], [], [], []
        for r in rd:
            ref_b, alt_b = r[ir].strip().upper(), r[ia].strip().upper()
            row = []
            for i in lcols:
                v = r[i].strip().upper()
                row.append(1.0 if v in ("1", alt_b) else 0.0 if v in ("0", ref_b) else math.nan)
            if any(math.isnan(v) for v in row):
                continue                      # a lineage call missing at this site: the site is unusable for the signature
            pos.append(int(float(r[ip])))
            ref.append(ref_b)
            alt.append(alt_b)
            rows.append(row)
    return {"lineages": [head[i] for i in lcols], "pos": pos, "ref": ref, "alt": alt, "X": np.array(rows, dtype=float).reshape(len(pos), len(lcols))}


def build_signature(alignment: dict, labels: dict, ref_id: str | None = None, min_members: int = 1) -> dict:
    """Signature from a lineage-labelled alignment (equal-length sequences; labels {sequence id: lineage}). Each lineage's allele at a
    column is its majority base among members with an unambiguous call; a column is kept when every lineage has a call and exactly two
    alleles occur across lineages. `ref_id` (an aligned sequence) fixes coordinates (ungapped, 1-based) and the reference allele;
    otherwise positions are alignment columns and the reference is the allele carried by most lineages."""
    seqs = {k: v.upper() for k, v in alignment.items()}
    length = {len(s) for s in seqs.values()}
    if len(length) != 1:
        raise ValueError("alignment sequences differ in length")
    n = length.pop()
    groups: dict = {}
    for sid, lin in labels.items():
        if sid in seqs:
            groups.setdefault(lin, []).append(sid)
    lineages = sorted(l for l, m in groups.items() if len(m) >= min_members)
    if len(lineages) < 2:
        raise ValueError("need at least two lineages with labelled members")
    coord = {}
    if ref_id:
        k = 0
        for c in range(n):
            if seqs[ref_id][c] != "-":
                k += 1
                coord[c] = k
    pos, ref, alt, rows = [], [], [], []
    for c in range(n):
        if ref_id and c not in coord:
            continue
        alle = []
        for lin in lineages:
            col = [seqs[s][c] for s in groups[lin] if seqs[s][c] in "ACGT"]
            if not col:
                alle = None
                break
            alle.append(max(sorted(set(col)), key=col.count))
        if alle is None or len(set(alle)) != 2:
            continue
        if ref_id:
            rb = seqs[ref_id][c]
            if rb not in alle:
                continue
        else:
            rb = max(sorted(set(alle)), key=alle.count)
        ab = next(b for b in set(alle) if b != rb)
        pos.append(coord[c] if ref_id else c + 1)
        ref.append(rb)
        alt.append(ab)
        rows.append([1.0 if a == ab else 0.0 for a in alle])
    return {"lineages": lineages, "pos": pos, "ref": ref, "alt": alt, "X": np.array(rows, dtype=float).reshape(len(pos), len(lineages))}


def write_signature(sig: dict, path) -> None:
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["position", "ref", "alt"] + list(sig["lineages"]))
        for i, p in enumerate(sig["pos"]):
            w.writerow([p, sig["ref"][i], sig["alt"][i]] + [int(v) for v in sig["X"][i]])


# --------------------------------------------------------------------------- the estimate
def _nearest(x: np.ndarray, depth: np.ndarray) -> tuple:
    """For each column of x (columns = lineages + unassigned), the number of sites and total depth at the sites where it differs from the
    most similar other column (the hardest pair to tell apart)."""
    n_col = x.shape[1]
    n_inf, d_inf = np.zeros(n_col, dtype=int), np.zeros(n_col)
    for l in range(n_col):
        best = None
        for k in range(n_col):
            if k == l:
                continue
            diff = x[:, l] != x[:, k]
            c = int(diff.sum())
            if best is None or c < best[0]:
                best = (c, float(depth[diff].sum()))
        n_inf[l], d_inf[l] = best
    return n_inf, d_inf


def _fit(x_full: np.ndarray, alt: np.ndarray, depth: np.ndarray) -> np.ndarray:
    return nnls_sum_to_one(x_full, alt / depth, depth)


def _estimate_error(x_full: np.ndarray, alt: np.ndarray, dep: np.ndarray) -> float:
    """Sequencing-error rate from the sites a first-pass fit says should be all-reference or all-alternative (predicted alt frequency under
    2% or over 98%): the observed minority-allele fraction there. 0 when fewer than 3 such sites; capped at 0.02."""
    f0 = x_full @ _fit(x_full, alt, dep)
    lo, hi = f0 < 0.02, f0 > 0.98
    if lo.sum() + hi.sum() < 3:
        return 0.0
    tot = dep[lo].sum() + dep[hi].sum()
    return float(min(0.02, (alt[lo].sum() + (dep[hi] - alt[hi]).sum()) / tot)) if tot > 0 else 0.0


def _fit_corrected(x_full: np.ndarray, alt: np.ndarray, dep: np.ndarray, e: float) -> np.ndarray:
    """Fit on error-corrected frequencies y' = (y - e) / (1 - 2e), clipped to [0, 1]."""
    y = np.clip((alt / dep - e) / (1.0 - 2.0 * e), 0.0, 1.0)
    return nnls_sum_to_one(x_full, y, dep)


def deconvolve(counts: dict, signature: dict, min_depth: int = MIN_DEPTH, min_sites: int = MIN_SITES, min_reads: int = MIN_READS,
               min_lineage_sites: int = MIN_LINEAGE_SITES, n_boot: int = N_BOOT, interval_method: str | None = None, seed: int = 1, error_rate: float = ERROR_RATE,
               z: float = Z, floor: float = FLOOR, ci: float = 0.95) -> dict:
    """Estimate lineage abundances. Returns {status, what_to_add, rows, raw, diagnostics, params}. `rows` is what may be reported (each
    with status estimated / below_detection_limit / not_estimable); `raw` holds the unthresholded estimates for validation only."""
    lineages = list(signature["lineages"])
    params = {"min_depth": min_depth, "min_sites": min_sites, "min_reads": min_reads, "min_lineage_sites": min_lineage_sites, "n_boot": n_boot, "interval_method": interval_method or INTERVAL_METHOD, "seed": seed,
              "error_rate": error_rate, "z": z, "floor": floor, "ci": ci}
    n_sig = len(signature["pos"])
    keep, ref_mismatch, no_data, shallow = [], 0, 0, 0
    alt_n, dep_n = [], []
    for i, p in enumerate(signature["pos"]):
        c = counts.get(p)
        if c is None:
            no_data += 1
            continue
        if c.get("ref") and c["ref"] != signature["ref"][i]:
            ref_mismatch += 1
            continue
        cc = c["counts"]
        r_n, a_n = cc.get(signature["ref"][i], 0), cc.get(signature["alt"][i], 0)
        if r_n + a_n < min_depth:
            shallow += 1
            continue
        keep.append(i)
        alt_n.append(a_n)
        dep_n.append(r_n + a_n)
    out = {"status": "insufficient", "what_to_add": "", "rows": [], "raw": {}, "params": params,
           "diagnostics": {"signature_sites": n_sig, "usable_sites": 0, "sites_without_data": no_data, "sites_below_min_depth": shallow,
                           "sites_reference_mismatch": ref_mismatch, "median_depth": None, "mean_depth": None, "dispersion": None,
                           "poor_fit": False, "unassigned_note": None}}
    if keep:
        xs = signature["X"][keep]
        informative = xs.any(axis=1)             # a site where no lineage carries the alt allele says nothing about abundance
        keep = [k for k, f in zip(keep, informative) if f]
        alt = np.array(alt_n, dtype=float)[informative]
        dep = np.array(dep_n, dtype=float)[informative]
        xs = xs[informative]
    else:
        alt = dep = np.zeros(0)
        xs = np.zeros((0, len(lineages)))
    s_use = len(keep)
    out["diagnostics"]["usable_sites"] = s_use
    if s_use:
        out["diagnostics"]["median_depth"] = float(np.median(dep))
        out["diagnostics"]["mean_depth"] = float(dep.mean())
    if s_use < min_sites:
        out["what_to_add"] = (f"Only {s_use} of {n_sig} signature sites are usable (need at least {min_sites}; a site needs at least {min_depth} "
                              f"reads, a matching reference base and a lineage carrying the alternative allele). Add deeper sequencing or "
                              f"coverage of the lineage-defining sites ({no_data} had no data, {shallow} were under {min_depth} reads, "
                              f"{ref_mismatch} had a different reference base), or use a signature with more defining sites.")
        return out
    if float(dep.sum()) < min_reads:
        out["what_to_add"] = (f"{s_use} usable sites carry {int(dep.sum())} reads in total (need at least {min_reads}: below that, lineages absent "
                              f"from the sample were reported too often in simulation). Add sequencing depth (about {int(math.ceil(min_reads / s_use))} "
                              f"reads per site at {s_use} sites) or a signature with more defining sites.")
        return out
    x_full = np.hstack([xs, np.zeros((s_use, 1))])          # last column: unassigned (reference-like at every signature site)
    names = lineages + [UNASSIGNED]
    n_inf, d_inf = _nearest(x_full, dep)
    method = interval_method or INTERVAL_METHOD
    if method not in INTERVAL_METHODS:
        raise ValueError(f"interval_method must be one of {INTERVAL_METHODS}")
    e_hat = _estimate_error(x_full, alt, dep)
    out["diagnostics"]["estimated_error_rate"] = round(e_hat, 5)
    p_hat = _fit_corrected(x_full, alt, dep, e_hat) if method == "parametric_corrected" else _fit(x_full, alt, dep)
    estimable = [(n_inf[l] >= min_lineage_sites) for l in range(len(lineages))]
    if not any(estimable):
        out["what_to_add"] = (f"No lineage has at least {min_lineage_sites} usable sites separating it from its nearest other lineage. Add "
                              f"lineage-defining sites that distinguish the lineages, or merge lineages the signature cannot tell apart.")
        out["diagnostics"]["usable_sites"] = s_use
        return out
    rng = np.random.default_rng(seed)
    boots = np.zeros((n_boot, len(names)))
    dep_i = dep.astype(np.int64)
    if method == "parametric_corrected":
        f_hat = x_full @ p_hat
        p_obs = np.clip(f_hat * (1 - e_hat) + (1 - f_hat) * e_hat, 0.0, 1.0)
        for b in range(n_boot):
            boots[b] = _fit_corrected(x_full, rng.binomial(dep_i, p_obs).astype(float), dep, e_hat)
    else:
        y_obs = alt / dep
        two_stage = method.startswith("two_stage")
        for b in range(n_boot):
            idx = rng.integers(0, s_use, s_use)
            a_b = rng.binomial(dep_i[idx], y_obs[idx]).astype(float) if two_stage else alt[idx]
            boots[b] = _fit(x_full[idx], a_b, dep[idx])
    lo_q, hi_q = (1 - ci) / 2 * 100, (1 + ci) / 2 * 100
    lo, hi = (np.percentile(boots, lo_q, axis=0), np.percentile(boots, hi_q, axis=0)) if n_boot > 0 else (p_hat, p_hat)
    if method.endswith("_basic") and n_boot > 0:            # basic (reflected) bootstrap interval: corrects the bootstrap's own bias
        lo, hi = np.clip(2 * p_hat - hi, 0.0, 1.0), np.clip(2 * p_hat - lo, 0.0, 1.0)
    mean_depth = float(dep.mean())
    rows = []
    for l, name in enumerate(names):
        is_un = name == UNASSIGNED
        dl = detection_limit(mean_depth, s_use, error_rate, z, floor) if is_un else detection_limit(
            d_inf[l] / max(1, n_inf[l]), n_inf[l], error_rate, z, floor)
        row = {"lineage": name, "informative_sites": None if is_un else int(n_inf[l]), "detection_limit": round(dl, 6),
               "estimated_abundance": None, "ci_low": None, "ci_high": None}
        if not is_un and not estimable[l]:
            row["status"] = "not_estimable"
        elif p_hat[l] < dl:
            row["status"] = "below_detection_limit"
        else:
            row["status"] = "estimated"
            row["estimated_abundance"] = round(float(p_hat[l]), 6)
            row["ci_low"], row["ci_high"] = round(float(lo[l]), 6), round(float(hi[l]), 6)
        rows.append(row)
    fitted = np.clip(x_full @ p_hat, error_rate, 1 - error_rate)
    disp = float((((alt / dep - fitted) ** 2) * dep / (fitted * (1 - fitted))).sum() / max(1, s_use - (np.count_nonzero(p_hat > 1e-9) - 1) - 1))
    out.update(status="ok", rows=rows,
               raw={n: {"estimate": float(p_hat[i]), "ci_low": float(lo[i]), "ci_high": float(hi[i])} for i, n in enumerate(names)})
    out["diagnostics"].update(dispersion=round(disp, 3), poor_fit=bool(disp > POOR_FIT_DISPERSION),
                              unassigned_note="'unassigned' is the share that looks like the reference at every signature site; a novel "
                                              "lineage that carries signature alleles is absorbed by the nearest signature lineage")
    if out["diagnostics"]["poor_fit"]:
        out["what_to_add"] = ("The fit leaves more variation than sampling noise explains (dispersion "
                              f"{disp:.1f} > {POOR_FIT_DISPERSION}): a lineage outside the signature may be present. Extend the signature panel "
                              "or inspect the sites with the largest residuals before relying on the split between lineages.")
    return out


def global_detection_limit_table(depths=(100, 500, 2000), sites=(10, 20, 50, 200), error_rate: float = ERROR_RATE, z: float = Z,
                                 floor: float = FLOOR) -> list:
    """The detection limit by depth and number of informative sites, for the docs and the status file."""
    return [{"depth": d, "informative_sites": s, "detection_limit": round(detection_limit(d, s, error_rate, z, floor), 5)}
            for d in depths for s in sites]


# --------------------------------------------------------------------------- outputs
def write_abundance(result: dict, path) -> None:
    cols = ["lineage", "estimated_abundance", "ci_low", "ci_high", "detection_limit", "informative_sites", "status"]
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(cols)
        for r in result["rows"]:
            w.writerow(["" if r.get(c) is None else r.get(c) for c in cols])
