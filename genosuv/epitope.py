"""Predicted T-cell epitope changes and N-glycosylation changes in the gene of interest (Lassa GPC, or the profile's own antigen).

For every substitution, insertion or deletion in a sample's protein against the reference, take each 8-11 residue window of the
reference that spans the change, predict MHC class I binding for the reference peptide and the sample's peptide, and call the change
a binder loss, a binder gain, or no change. Separately, scan N-X-S/T sequons (X not P) and report each reference sequon as
retained, lost, uncertain, plus sequons the sample gained.

What this is and is not
  * Predicted binding is not immunogenicity, not T-cell recognition, and not immune escape. It says whether a peptide would be
    presented by a given HLA molecule, according to a model trained on laboratory binding and mass-spectrometry data.
  * The default HLA list is a few widely used reference alleles. It is NOT matched to the allele frequencies of any population:
    choose alleles for the population you study (setting `epitope_alleles`).
  * A sequon is a necessary, not a sufficient, condition for glycosylation. The optional NetNGlyc parser reads a predicted
    potential; neither says the site is occupied in the virus particle.

Backends (the predictor is a small interface; `Predictor.predict(peptides, alleles)`):
  mhcflurry   open source (pip install mhcflurry; models fetched once with `mhcflurry-downloads fetch`)
  netmhcpan   DTU Health Tech's NetMHCpan, which is licensed software: GenoSuv does not ship or install it. The user sets the path
              of their own installation. The runner and the output parser here were written against the documented output layout
              and tested on fixtures; they have NOT been run against the real licensed program.
NetNGlyc (also DTU, licensed) is handled the same way: a parser for its output, tested on a fixture, never run against the real tool.
"""
from __future__ import annotations

import csv
import re
import subprocess
from pathlib import Path

from . import gpc

# Widely used reference alleles (all covered by MHCflurry's training data). Not population-frequency matched.
DEFAULT_ALLELES = ["HLA-A*01:01", "HLA-A*02:01", "HLA-A*03:01", "HLA-A*24:02", "HLA-B*07:02",
                   "HLA-B*08:01", "HLA-B*15:01", "HLA-B*35:01", "HLA-B*44:02", "HLA-B*58:01"]
AA = set("ACDEFGHIKLMNPQRSTVWY")
CAVEATS = (
    "Predicted binding is not immunogenicity and not immune escape.\n"
    "A 'binder loss' means the model predicts the changed peptide is no longer presented by that HLA allele at the chosen thresholds;\n"
    "whether T cells ever recognised the original peptide, or whether other alleles still present the region, is not known from this table.\n"
    "The HLA alleles are the ones you chose (default: a short list of widely used reference alleles, not matched to any population's\n"
    "allele frequencies). Percentile ranks are the predictor's own, so thresholds are only comparable within one backend.\n"
    "Glycosylation: a sequon (N-X-S/T, X not P) is necessary but not sufficient for N-glycosylation; 'lost' and 'gained' are changes in\n"
    "sequons, not measurements of the virus particle. Residues that are unknown (X) in the sample are reported as 'uncertain', never 'lost'.\n"
    "These are leads for laboratory follow-up, not findings.\n")
PRED_COLUMNS = ["sample", "ref_start", "length", "ref_peptide", "var_peptide", "variants", "allele", "ref_affinity_nm", "var_affinity_nm",
                "ref_rank", "var_rank", "ref_binder", "var_binder", "change", "backend"]
GLYCO_COLUMNS = ["sample", "ref_pos", "sample_pos", "ref_sequon", "sample_sequon", "state", "cause", "netnglyc_potential", "netnglyc_jury", "netnglyc_result"]


# ------------------------------------------------------------------ small parsers
def parse_lengths(text) -> list:
    """'8-11' or '9' or '8,9,10' -> [8, 9, 10, 11]; the range is 8-15 (what the predictors accept)."""
    out: set = set()
    for tok in str(text).replace(" ", "").split(","):
        if not tok:
            continue
        m = re.fullmatch(r"(\d+)-(\d+)", tok)
        if m:
            out.update(range(int(m.group(1)), int(m.group(2)) + 1))
        elif tok.isdigit():
            out.add(int(tok))
        else:
            raise ValueError(f"peptide lengths: '{tok}' is not a number or a range")
    if not out or min(out) < 8 or max(out) > 15:
        raise ValueError("peptide lengths must be between 8 and 15")
    return sorted(out)


def canon_allele(a: str) -> str:
    """HLA-A02:01, A*02:01, HLA-A*02:01, hla-a0201 -> HLA-A*02:01."""
    s = a.strip().upper().replace("HLA-", "").replace("*", "").replace(":", "")
    m = re.fullmatch(r"([ABC])(\d{2})(\d{2,3})", s)
    if not m:
        raise ValueError(f"'{a}' is not an HLA class I allele such as HLA-A*02:01")
    return f"HLA-{m.group(1)}*{m.group(2)}:{m.group(3)}"


def parse_alleles(text) -> list:
    items = text if isinstance(text, (list, tuple)) else re.split(r"[,\s;]+", str(text or "").strip())
    out = []
    for a in items:
        if a and canon_allele(a) not in out:
            out.append(canon_allele(a))
    if not out:
        raise ValueError("no HLA alleles given")
    return out


# ------------------------------------------------------------------ windows over variants
def align(ref: str, prot: str) -> tuple:
    return (ref, prot) if len(ref) == len(prot) else gpc.align_global(ref, prot)


def variant_windows(ref: str, prot: str, lengths=(8, 9, 10, 11)) -> tuple:
    """Windows of the reference (8-11 long) that contain a change, with the sample's peptide for the same stretch.

    Returns (windows, notes). A window is {start (1-based, reference numbering), length (reference residues), ref_peptide, var_peptide,
    variants ['N45S', ...]}. Windows whose sample peptide has unknown residues, or is shorter than 8 or longer than 15 because of an
    indel, are skipped and counted in notes (an unknown residue is missing data, not a mutation)."""
    ar, aq = align(ref, prot)
    # per reference position: the sample's residues in that column (with insertions after it attached)
    cols: list = []                       # list of (ref_pos or 0 for an insertion before residue 1, residue string)
    pos = 0
    for r, q in zip(ar, aq):
        if r != "-":
            pos += 1
            cols.append([pos, "" if q == "-" else q, r, q])
        else:
            if cols:
                cols[-1][1] += q
                cols[-1].append("ins")
            else:
                cols.append([0, q, "", q, "ins"])
    if cols and cols[0][0] == 0:
        cols = cols[1:]
    by_pos = {c[0]: c for c in cols}
    changed: dict = {}                    # ref pos -> label
    for c in cols:
        p, sres, r, q = c[0], c[1], c[2], c[3]
        if r != q and "X" not in sres and q != "X":
            changed[p] = f"{r}{p}{sres or 'del'}" if q == "-" or len(sres) <= 1 else f"{r}{p}{sres}"
        elif len(sres) > 1 and r == q:
            changed[p] = f"{r}{p}{sres}"          # insertion after p
    wins, skipped_unknown, skipped_len = [], 0, 0
    n = len(ref)
    seen = set()
    for L in lengths:
        for s in range(1, n - L + 2):
            inside = [p for p in range(s, s + L) if p in changed]
            if not inside:
                continue
            vp = "".join(by_pos[p][1] for p in range(s, s + L))
            if any(ch not in AA for ch in vp):
                skipped_unknown += 1
                continue
            if not 8 <= len(vp) <= 15:
                skipped_len += 1
                continue
            key = (s, L)
            if key in seen:
                continue
            seen.add(key)
            wins.append({"start": s, "length": L, "ref_peptide": ref[s - 1:s - 1 + L], "var_peptide": vp, "variants": [changed[p] for p in inside]})
    notes = []
    unknown = sorted(p for p, c in by_pos.items() if c[1] and any(ch not in AA for ch in c[1]))
    if unknown:
        notes.append(f"{len(unknown)} reference position(s) unknown in the sample (first: {unknown[0]}): windows over them were not tested, "
                     "because missing data is not a mutation" + (f" ({skipped_unknown} window(s) with a change were skipped)" if skipped_unknown else ""))
    if skipped_len:
        notes.append(f"{skipped_len} window(s) skipped: an indel made the peptide shorter than 8 or longer than 15")
    return wins, notes


# ------------------------------------------------------------------ predictors
class Predictor:
    name = "none"

    def predict(self, peptides: list, alleles: list) -> dict:
        """{(peptide, allele): {'affinity_nm': float|None, 'rank': float|None}}"""
        raise NotImplementedError


class MhcflurryPredictor(Predictor):
    """MHCflurry's affinity predictor (open source). Models must have been fetched: `mhcflurry-downloads fetch models_class1_pan`."""
    name = "mhcflurry"

    def __init__(self):
        try:
            from mhcflurry import Class1AffinityPredictor
        except ImportError as e:
            raise RuntimeError("mhcflurry is not installed (pip install mhcflurry; then mhcflurry-downloads fetch models_class1_pan)") from e
        try:
            self.p = Class1AffinityPredictor.load()
        except Exception as e:          # models not downloaded
            raise RuntimeError(f"mhcflurry could not load its models ({e}); run: mhcflurry-downloads fetch models_class1_pan") from e

    def predict(self, peptides, alleles):
        out = {}
        for a in alleles:
            df = self.p.predict_to_dataframe(peptides=list(peptides), allele=a)         # percentile ranks are on by default
            col = "prediction_percentile" if "prediction_percentile" in df.columns else None
            for pep, aff, rk in zip(df["peptide"], df["prediction"], df[col] if col else [None] * len(df)):
                out[(pep, a)] = {"affinity_nm": float(aff), "rank": None if rk is None else float(rk)}
        return out


def parse_netmhcpan(text: str) -> list:
    """Rows from NetMHCpan's text output. Header-driven (the columns present depend on -BA), tolerant of the trailing BindLevel marker.
    Returns [{allele, peptide, affinity_nm (None without -BA), rank (the %Rank_BA when present, else %Rank_EL), rank_type}]."""
    rows, hdr = [], None
    for line in text.splitlines():
        t = line.strip()
        if not t or t.startswith(("#", "-")):
            continue
        f = t.split()
        if "Peptide" in f and any(x.startswith("%Rank") for x in f):
            hdr = f
            continue
        if hdr is None or not f[0].isdigit():
            continue
        ix = {name: i for i, name in enumerate(hdr)}
        need = max(ix[k] for k in ("MHC", "Peptide") if k in ix)
        if len(f) <= need:
            continue
        try:
            aff = float(f[ix["Aff(nM)"]]) if "Aff(nM)" in ix and len(f) > ix["Aff(nM)"] else None
            if "%Rank_BA" in ix and len(f) > ix["%Rank_BA"]:
                rank, rt = float(f[ix["%Rank_BA"]]), "BA"
            elif "%Rank_EL" in ix and len(f) > ix["%Rank_EL"]:
                rank, rt = float(f[ix["%Rank_EL"]]), "EL"
            else:
                continue
        except ValueError:
            continue
        try:
            allele = canon_allele(f[ix["MHC"]])
        except ValueError:
            continue
        rows.append({"allele": allele, "peptide": f[ix["Peptide"]], "affinity_nm": aff, "rank": rank, "rank_type": rt})
    return rows


class NetMHCpanPredictor(Predictor):
    """Runs the user's own NetMHCpan installation. Not run against the real licensed program by GenoSuv's tests."""
    name = "netmhcpan"

    def __init__(self, path: str, runner=subprocess.run, workdir=None):
        if not path:
            raise RuntimeError("netmhcpan needs the path of your NetMHCpan installation (setting epitope_netmhcpan)")
        self.path, self.runner, self.workdir = path, runner, Path(workdir or ".")

    def predict(self, peptides, alleles):
        pf = self.workdir / "netmhcpan_peptides.txt"
        pf.write_text("\n".join(peptides) + "\n", encoding="utf-8")
        out = {}
        for a in alleles:
            arg = a.replace("*", "")                         # NetMHCpan writes HLA-A02:01
            p = self.runner([self.path, "-p", str(pf), "-a", arg, "-BA"], capture_output=True, text=True)
            if p.returncode:
                raise RuntimeError(f"NetMHCpan failed for {a} (exit {p.returncode}): {(p.stderr or p.stdout)[-300:]}")
            for r in parse_netmhcpan(p.stdout):
                out[(r["peptide"], a)] = {"affinity_nm": r["affinity_nm"], "rank": r["rank"]}
        return out


def get_predictor(backend: str, netmhcpan: str = "", workdir=None, runner=subprocess.run) -> Predictor:
    """backend: auto (mhcflurry if usable, else netmhcpan if a path is set) | mhcflurry | netmhcpan."""
    if backend == "mhcflurry":
        return MhcflurryPredictor()
    if backend == "netmhcpan":
        return NetMHCpanPredictor(netmhcpan, runner, workdir)
    if backend != "auto":
        raise ValueError("epitope_backend must be auto, mhcflurry or netmhcpan")
    errs = []
    try:
        return MhcflurryPredictor()
    except RuntimeError as e:
        errs.append(str(e))
    if netmhcpan:
        return NetMHCpanPredictor(netmhcpan, runner, workdir)
    raise RuntimeError("no epitope predictor available: " + "; ".join(errs) + "; or set the path of your own NetMHCpan")


# ------------------------------------------------------------------ calling
def is_binder(aff, rank, aff_nm: float = 500.0, rank_pct: float = 2.0):
    """Binder when every available measure is within its threshold (affinity <= aff_nm AND percentile rank <= rank_pct).
    None when the predictor gave neither."""
    checks = []
    if aff is not None:
        checks.append(aff <= aff_nm)
    if rank is not None:
        checks.append(rank <= rank_pct)
    return all(checks) if checks else None


def change_label(ref_b, var_b) -> str:
    if ref_b is None or var_b is None:
        return "not_predicted"
    if ref_b and not var_b:
        return "binder_loss"
    if var_b and not ref_b:
        return "binder_gain"
    return "both_bind" if ref_b else "both_nonbinders"


def predict_samples(ref: str, proteins: dict, predictor: Predictor, alleles: list, lengths=(8, 9, 10, 11), aff_nm: float = 500.0,
                    rank_pct: float = 2.0) -> tuple:
    """(rows, notes {sample: [..]}) - one row per sample x window x allele."""
    windows, notes, peps = {}, {}, set()
    for sid, prot in proteins.items():
        w, n = variant_windows(ref, prot, lengths)
        windows[sid], notes[sid] = w, n
        for x in w:
            peps.update((x["ref_peptide"], x["var_peptide"]))
    pred = predictor.predict(sorted(peps), alleles) if peps else {}
    rows = []
    for sid, ws in windows.items():
        for x in ws:
            for a in alleles:
                r, v = pred.get((x["ref_peptide"], a)) or {}, pred.get((x["var_peptide"], a)) or {}
                rb = is_binder(r.get("affinity_nm"), r.get("rank"), aff_nm, rank_pct)
                vb = is_binder(v.get("affinity_nm"), v.get("rank"), aff_nm, rank_pct)
                rows.append({"sample": sid, "ref_start": x["start"], "length": x["length"], "ref_peptide": x["ref_peptide"],
                             "var_peptide": x["var_peptide"], "variants": ";".join(x["variants"]), "allele": a,
                             "ref_affinity_nm": _r(r.get("affinity_nm")), "var_affinity_nm": _r(v.get("affinity_nm")),
                             "ref_rank": _r(r.get("rank")), "var_rank": _r(v.get("rank")), "ref_binder": _yn(rb), "var_binder": _yn(vb),
                             "change": change_label(rb, vb), "backend": predictor.name})
    return rows, notes


def _r(x):
    return "" if x is None else round(float(x), 3)


def _yn(b):
    return "" if b is None else ("yes" if b else "no")


def summarise(rows: list, samples: list | None = None) -> tuple:
    """(per-sample rows, per-variant rows). A 'loss' counts alleles for which the peptide stopped binding."""
    per: dict = {}
    sites: dict = {}
    for r in rows:
        s = per.setdefault(r["sample"], {"sample": r["sample"], "windows": set(), "alleles_loss": set(), "alleles_gain": set(), "n_loss": 0, "n_gain": 0})
        s["windows"].add((r["ref_start"], r["length"]))
        if r["change"] == "binder_loss":
            s["n_loss"] += 1
            s["alleles_loss"].add(r["allele"])
        if r["change"] == "binder_gain":
            s["n_gain"] += 1
            s["alleles_gain"].add(r["allele"])
        for v in r["variants"].split(";"):
            if not v:
                continue
            st = sites.setdefault(v, {"variant": v, "samples": set(), "loss_pairs": set(), "gain_pairs": set()})
            st["samples"].add(r["sample"])
            if r["change"] == "binder_loss":
                st["loss_pairs"].add((r["ref_start"], r["length"], r["allele"]))
            if r["change"] == "binder_gain":
                st["gain_pairs"].add((r["ref_start"], r["length"], r["allele"]))
    out = [{"sample": s["sample"], "windows_tested": len(s["windows"]), "binder_loss_calls": s["n_loss"], "binder_gain_calls": s["n_gain"],
            "alleles_with_loss": ",".join(sorted(s["alleles_loss"])), "alleles_with_gain": ",".join(sorted(s["alleles_gain"]))}
           for s in per.values()]
    for sid in (samples or []):
        if sid not in per:
            out.append({"sample": sid, "windows_tested": 0, "binder_loss_calls": 0, "binder_gain_calls": 0, "alleles_with_loss": "", "alleles_with_gain": ""})
    vrows = [{"variant": v["variant"], "n_samples": len(v["samples"]), "loss_calls": len(v["loss_pairs"]), "gain_calls": len(v["gain_pairs"])}
             for v in sorted(sites.values(), key=lambda x: (-len(x["samples"]), x["variant"]))]
    return sorted(out, key=lambda r: r["sample"]), vrows


# ------------------------------------------------------------------ glycosylation
def parse_netnglyc(text: str) -> dict:
    """{(sequence name, position): {'potential', 'jury', 'result'}} from NetNGlyc's summary lines. Written against the documented layout and
    tested on a fixture; not run against the real (licensed) program."""
    out = {}
    rx = re.compile(r"^(\S+)\s+(\d+)\s+(?:([A-Z]{3,4})\s+)?([01]?\.\d+)\s+\((\d+)/(\d+)\)\s+(\+\+\+|\+\+|\+|-)\s*$")
    for line in text.splitlines():
        m = rx.match(line.strip())
        if m:
            out[(m.group(1), int(m.group(2)))] = {"potential": float(m.group(4)), "jury": f"{m.group(5)}/{m.group(6)}", "result": m.group(7)}
    return out


def run_netnglyc(path: str, fasta: str, runner=subprocess.run) -> str:
    p = runner([path, fasta], capture_output=True, text=True)
    if p.returncode:
        raise RuntimeError(f"NetNGlyc failed (exit {p.returncode}): {(p.stderr or p.stdout)[-300:]}")
    return p.stdout


def glyco_scan(ref: str, proteins: dict, netnglyc: dict | None = None) -> list:
    """One row per reference sequon per sample (retained | lost | uncertain) plus one per sequon the sample gained."""
    ref_conf, _ = gpc.glycosites(ref)
    rows = []
    for sid, prot in proteins.items():
        ar, aq = align(ref, prot)
        ref_of: dict = {}                 # sample index (1-based) -> ref pos
        sample_of: dict = {}              # ref pos -> sample index
        rp = sp = 0
        for r, q in zip(ar, aq):
            if r != "-":
                rp += 1
            if q != "-":
                sp += 1
            if r != "-" and q != "-":
                ref_of[sp], sample_of[rp] = rp, sp
        conf, unc = gpc.glycosites(prot)
        nn = netnglyc or {}

        def ng(pos):
            d = nn.get((sid, pos)) or {}
            return d.get("potential", ""), d.get("jury", ""), d.get("result", "")

        for p in sorted(ref_conf):
            sidx = sample_of.get(p)
            seq_ref = ref[p - 1:p + 2]
            if sidx is None:
                state, cause, seq_s = "lost", f"{ref[p - 1]}{p} deleted", ""
            else:
                seq_s = prot[sidx - 1:sidx + 2]
                if sidx in conf:
                    state, cause = "retained", ""
                elif sidx in unc or any(ch in "X*" for ch in seq_s):
                    state, cause = "uncertain", "unknown residue in the sample's sequon"
                else:
                    state = "lost"
                    cause = ";".join(f"{ref[p - 1 + k]}{p + k}{seq_s[k] if k < len(seq_s) else '-'}" for k in range(3)
                                     if k < len(seq_s) and p - 1 + k < len(ref) and ref[p - 1 + k] != seq_s[k])
            pot = ng(sidx) if sidx else ("", "", "")
            rows.append({"sample": sid, "ref_pos": p, "sample_pos": sidx or "", "ref_sequon": seq_ref, "sample_sequon": seq_s, "state": state, "cause": cause,
                         "netnglyc_potential": pot[0], "netnglyc_jury": pot[1], "netnglyc_result": pot[2]})
        for sidx in sorted(conf):
            rp = ref_of.get(sidx)
            if rp is not None and rp in ref_conf:
                continue
            seq_s = prot[sidx - 1:sidx + 2]
            cause = (";".join(f"{ref[rp - 1 + k]}{rp + k}{seq_s[k]}" for k in range(3)
                              if rp is not None and rp - 1 + k < len(ref) and k < len(seq_s) and ref[rp - 1 + k] != seq_s[k])
                     if rp is not None else "inserted residues")
            pot = ng(sidx)
            rows.append({"sample": sid, "ref_pos": rp or "", "sample_pos": sidx, "ref_sequon": ref[rp - 1:rp + 2] if rp else "", "sample_sequon": seq_s,
                         "state": "gained", "cause": cause, "netnglyc_potential": pot[0], "netnglyc_jury": pot[1], "netnglyc_result": pot[2]})
    return rows


# ------------------------------------------------------------------ files
def write_tsv(rows: list, path, columns: list) -> None:
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=columns, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def read_tsv(path) -> list:
    p = Path(path)
    if not p.exists() or p.stat().st_size == 0:
        return []
    with open(p, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))
