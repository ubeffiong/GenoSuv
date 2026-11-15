"""Pack 'coverage': immunoinformatics and vaccine / antibody coverage baseline (workstream E) for the gene of interest (GPC for Lassa virus).

What this pack is: a SEQUENCE-LEVEL comparison of the genomes sequenced here with the vaccine inserts and antibody contact residues the user supplies,
plus the glycosylation and T-cell-binding predictions the pipeline already made. It is a pre-rollout baseline: where the circulating sequences differ
from what a product was built on. It is NOT a prediction of neutralisation, protection or vaccine efficacy, and it never says 'protected'.

Decisions that shape it (also shown under 'Reading rules'):
* GenoSuv ships no insert sequences, no antibody contact residues and no epitope positions: writing them from memory could put a wrong residue into a
  clinical-looking figure. They come ONLY from the user's own tables (settings vaccine_immunogens, mab_contacts, epitopes, hla_frequencies). Without them the
  panels that need them say which file to supply; antibody names, classes and insert names are never constants here.
* No composite risk score. The last tab lists transparent, rule-based flags (thresholds are settings, operational defaults, not validated) and what is missing.
* The T-cell layer reads only the pipeline's own predictions (26_epitopes); the HLA list is the user's, not matched to any population. Population coverage by
  HLA is shown only if the user supplies allele frequencies.
* A group is a lineage only when the labels are curated (R.lineage_field); otherwise it is the nearest-reference group and is called that.
* Every number is aggregated: groups and places with fewer than k genomes are pooled, rows are never single genomes.

Inputs: 10_gpc/{gpc_proteins.faa,gpc_summary.tsv,gpc_mutations.tsv}, 26_epitopes/{epitope_predictions,epitope_variants,glyco_scan,epitope_status,epitope_caveats},
optionally 10_gpc/vaccine_match.tsv (the output of `genosuv vaccine-match`), the user's tables named above, and the sample table.
"""
from __future__ import annotations

import csv
import re
from collections import Counter, defaultdict
from pathlib import Path

from .. import gpc, vaccinematch
from ..seqio import read_fasta
from . import common as C
from .common import insufficient, kpi, mask, not_assessed, num, ok, pool_small, table_of
from .lineage import _S, _safe

TITLE = "Vaccine and antibody coverage baseline"
POOLED = "Groups with fewer than k genomes (pooled)"
RULES = [
    ("Sequence match, not protection", "Everything here compares amino-acid sequences. A match or mismatch with an insert or an antibody contact residue is a lead for binding or neutralisation testing. It does not show that anyone is, or is not, protected, and the page never says 'protected'."),
    ("Your tables, your sources", "GenoSuv bundles no insert sequences, contact residues or epitope positions. They are the ones in your own tables, with the source you recorded. Without them the related panels are 'not assessed', which is different from 'no escape found'."),
    ("In silico is not wet lab", "Predicted MHC binding is not immunogenicity, and a predicted glycan change is not a measured one. Escape from an antibody needs experiments (binding, neutralisation, structure)."),
    ("Flags are rules, not a score", "The last tab applies short, visible rules with operational thresholds (settings, not validated). There is deliberately no composite risk score: a single number would hide which rule fired and which data were missing."),
    ("A baseline, before rollout", "This describes what circulates now, so that a later comparison is possible. It cannot say how the virus will change under vaccine or antibody pressure."),
    ("Numbering", "Contact positions are used exactly as numbered in your table. If it uses a different numbering from the insert, the wild-type residue check below will disagree and the panels warn you; nothing is renumbered silently."),
    ("Small numbers are hidden", "Groups and places with fewer than k genomes are pooled, and counts between 1 and k-1 are shown as '<k'."),
    ("Groups", "Groups are lineages only when the pathogen profile says the labels are curated; otherwise they are nearest-reference groups, which are clustering labels and must not be reported as lineages."),
]
DEFAULTS = {"coverage_flag_contact_subs": 2, "coverage_flag_min_identity": 0.95, "coverage_flag_group_share": 0.25, "coverage_window": 25}
ANTIBODY_RX = re.compile(r"^(.+?):([A-Z*-])(\d+)([A-Z*-])$")


# ================================================================= inputs
def _path(R, key: str):
    v = str(R.params.get(key) or "").strip()
    if not v:
        return None
    p = Path(v)
    return p if p.is_file() else None


def _read_tsv_plain(p: Path) -> list:
    with open(p, newline="", encoding="utf-8", errors="replace") as fh:
        lines = [l for l in fh if not l.lstrip().startswith("#")]
    out = []
    for r in csv.DictReader(lines, delimiter="\t"):
        out.append({(k or "").strip().lower(): (v or "").strip() for k, v in r.items() if k})
    return out


def _expand_positions(text: str) -> list:
    pos = []
    for tok in re.split(r"[,;\s]+", text or ""):
        if not tok:
            continue
        try:
            if "-" in tok:
                a, b = tok.split("-", 1)
                pos += list(range(int(a), int(b) + 1))
            else:
                pos.append(int(tok))
        except ValueError:
            continue
    return pos


class _Cov:
    """Lazily computed, shared inputs. Everything degrades: a missing input leaves its attribute empty and the panels say what is missing."""

    def __init__(self, R):
        self.R = R
        self.S = _S(R)
        self.k = R.k
        P = R.params
        self.t = {"contact_subs": int(num(P.get("coverage_flag_contact_subs")) or DEFAULTS["coverage_flag_contact_subs"]),
                  "min_identity": num(P.get("coverage_flag_min_identity")) or DEFAULTS["coverage_flag_min_identity"],
                  "group_share": num(P.get("coverage_flag_group_share")) or DEFAULTS["coverage_flag_group_share"],
                  "window": int(num(P.get("coverage_window")) or DEFAULTS["coverage_window"])}
        self.proteins = self._proteins()
        self.immunogens, self.imm_lineage = self._immunogens()
        self.contacts, self.contact_src = self._contacts()
        self.cls = {}                                         # antibody -> class label (from the user's table)
        for c in self.contacts:
            if c.get("class"):
                self.cls.setdefault(c["antibody"], c["class"])
        self.matches, self.mutpos, self.match_src = self._matches()
        self.groups, self.group_order = self._groups()
        self._pred = None
        self._glyco = None

    # --- reading
    def _proteins(self) -> dict:
        p = self.R.path("10_gpc/gpc_proteins.faa")
        if not (p.is_file() and p.stat().st_size):
            return {}
        return {k.split("|")[0]: v for k, v in read_fasta(str(p)).items() if k.split("|")[0] in self.S.by_sample}

    def _immunogens(self):
        p = _path(self.R, "vaccine_immunogens")
        if not p:
            return {}, {}
        imm = vaccinematch.read_immunogens(p)
        lin = {}
        if not p.read_text(encoding="utf-8", errors="replace").lstrip().startswith(">"):
            for r in _read_tsv_plain(p):
                nm = r.get("name") or r.get("immunogen")
                if nm and r.get("lineage"):
                    lin[nm] = r["lineage"]
        return imm, lin

    def _contacts(self):
        p = _path(self.R, "mab_contacts")
        if p:
            rows = vaccinematch.read_contacts(p)
            cl = {}
            for r in _read_tsv_plain(p):
                if r.get("antibody") and r.get("class"):
                    cl[r["antibody"]] = r["class"]
            for r in rows:
                if r["antibody"] in cl:
                    r["class"] = cl[r["antibody"]]
            return rows, "your contact table"
        p = _path(self.R, "epitopes")
        if p:
            rows = []
            for r in _read_tsv_plain(p):
                for pos in _expand_positions(r.get("positions", "")):
                    rows.append({"antibody": r.get("name", "?"), "position": pos, "wildtype": "", "note": "", "source": r.get("source", ""), "class": r.get("class", "")})
            return rows, "your epitope table (no wild-type residues: the numbering check cannot run)"
        return [], ""

    def _matches(self):
        """rows of vaccinematch.match_report (+ per-sample substitution positions vs each insert), from the files if readable, else from vaccine_match.tsv."""
        if self.proteins and self.immunogens:
            rows = vaccinematch.match_report(self.proteins, self.immunogens, self.contacts)
            mp: dict = {}
            for sid, prot in self.proteins.items():
                for name, imm in self.immunogens.items():
                    mp[(sid, name)] = [m["pos"] for m in gpc.mutations(imm["seq"], prot) if m["type"] == "sub"]
            return rows, mp, "computed here from your insert table and 10_gpc/gpc_proteins.faa"
        rows = self.R.tsv("10_gpc/vaccine_match.tsv")
        rows = [r for r in rows if r.get("sample_id") in self.S.by_sample]
        if rows:
            for r in rows:
                for key in ("aa_compared", "aa_substitutions", "identity", "contact_sites_examined", "contact_sites_changed", "contact_sites_not_covered", "wildtype_disagreements"):
                    r[key] = num(r.get(key))
            return rows, {}, "the file 10_gpc/vaccine_match.tsv (from `genosuv vaccine-match`)"
        return [], {}, ""

    # --- groups (lineage or reference group), pooled below k
    def _groups(self):
        samples = list(self.proteins) or [r["sample_id"] for r in self.S.rows if r.get("sample_id")]
        cnt = Counter(self.S.cat(self.S.by_sample[s]) for s in samples)
        kept, pooled, hidden = pool_small(dict(cnt), self.k)
        gmap = {}
        for s in samples:
            g = self.S.cat(self.S.by_sample[s])
            gmap[s] = POOLED if g in hidden else g
        order = [g for g, _ in sorted(kept.items(), key=lambda t: -t[1])]
        if pooled >= self.k:
            order.append(POOLED)
        else:
            gmap = {s: g for s, g in gmap.items() if g != POOLED}
        return gmap, order

    def members(self, g) -> list:
        return [s for s, x in self.groups.items() if x == g]

    # --- per-genome facts against the nearest insert
    def best(self) -> dict:
        """sample -> the comparison row with the highest identity (nearest insert)."""
        if getattr(self, "_best", None) is not None:
            return self._best
        b: dict = {}
        for r in self.matches:
            sid, idn = r["sample_id"], r.get("identity")
            if not isinstance(idn, (int, float)):
                continue
            if sid not in b or idn > b[sid]["identity"]:
                b[sid] = r
        self._best = b
        return b

    def changed(self, r) -> list:
        out = []
        for tok in [t for t in str(r.get("changed_sites") or "").split(";") if t]:
            m = ANTIBODY_RX.match(tok)
            if m:
                out.append({"antibody": m.group(1), "ref": m.group(2), "pos": int(m.group(3)), "alt": m.group(4)})
        return out

    def predictions(self) -> list:
        if self._pred is None:
            self._pred = [r for r in self.R.tsv("26_epitopes/epitope_predictions.tsv") if r.get("sample") in self.S.by_sample]
        return self._pred

    def glyco(self) -> list:
        if self._glyco is None:
            self._glyco = [r for r in self.R.tsv("26_epitopes/glyco_scan.tsv") if r.get("sample") in self.S.by_sample]
        return self._glyco


def _need_tables(pid, title, cap, what="insert", need_setting="vaccine_immunogens"):
    tmpl = {"insert": ("a table of vaccine insert GPC protein sequences (FASTA, or TSV with columns name, protein_sequence, source) in the setting vaccine_immunogens; GenoSuv ships none, because a wrong sequence would give a wrong figure", "vaccine_immunogens"),
            "contacts": ("an antibody contact-residue table (TSV: antibody, position, wildtype, note, source; optional column class) in the setting mab_contacts, or your epitope table (setting epitopes); GenoSuv ships none", "mab_contacts")}[what]
    return not_assessed(pid, title, "needs " + tmpl[0], "setting: " + tmpl[1], cap)


def _share(num_, den):
    return round(num_ / den, 3) if den else None


# ================================================================= tab 1: coverage summary
def p_mix(Cv):
    pid, title = "cov_mix", "Genomes by group in this study"
    cap = "Genomes with a gene-of-interest sequence, by lineage (or nearest-reference group when labels are not curated). Groups below k are pooled."
    if not Cv.proteins:
        return not_assessed(pid, title, "needs the gene-of-interest step (10_gpc/gpc_proteins.faa)", "step: gene of interest", cap)
    cnt = Counter(Cv.groups.values())
    rows = [{"label": g, "value": cnt[g], "n": cnt[g]} for g in Cv.group_order if cnt.get(g)]
    return ok(pid, title, cap, type="barsn", rows=rows, table=table_of([Cv.S.cat_name, "Genomes"], [[r["label"], r["n"]] for r in rows]),
              note=("Pooled groups each have fewer than k genomes." if POOLED in cnt else ""))


def p_identity_heat(Cv):
    pid, title = "cov_identity", "Sequence identity to each insert, by group"
    cap = "Mean amino-acid identity of each group's gene-of-interest sequences to each insert you supplied (1.00 = identical). A sequence match, not neutralisation or efficacy."
    if not Cv.matches:
        return _need_tables(pid, title, cap)
    ims = sorted({r["immunogen"] for r in Cv.matches})
    vals: dict = defaultdict(lambda: defaultdict(list))
    for r in Cv.matches:
        g = Cv.groups.get(r["sample_id"])
        if g and isinstance(r.get("identity"), (int, float)):
            vals[g][r["immunogen"]].append(r["identity"])
    rows = [{"label": g, "vals": [round(sum(vals[g][i]) / len(vals[g][i]), 3) if vals[g][i] else None for i in ims]} for g in Cv.group_order if g in vals]
    allv = [v for r in rows for v in r["vals"] if v is not None]
    if not allv:
        return insufficient(pid, title, 0, 1, "no sequence could be compared with an insert", cap)
    lo = max(0.0, min(allv) - 0.02)
    return ok(pid, title, cap, type="heat", rows=rows, cols=ims, domain=[lo, 1.0], unit="mean identity", table=table_of([Cv.S.cat_name] + ims, [[r["label"]] + r["vals"] for r in rows]),
              note="Colour runs from the lowest value shown to 1.00; it is not a scale of efficacy. Source of the comparison: " + Cv.match_src + ".")


def p_contact_heat(Cv):
    pid, title = "cov_contacts", "Antibody contact residues that differ from the insert, by group"
    cap = "Share of each group's genomes with at least one contact residue of an antibody that differs from the nearest insert. Sequence-level only: it predicts neither neutralisation nor escape."
    if not Cv.contacts:
        return _need_tables(pid, title, cap, "contacts")
    if not Cv.matches:
        return _need_tables(pid, title, cap)
    ab = sorted({c["antibody"] for c in Cv.contacts})
    best = Cv.best()
    hit: dict = defaultdict(lambda: defaultdict(int))
    cover: dict = defaultdict(lambda: defaultdict(int))
    for sid, r in best.items():
        g = Cv.groups.get(sid)
        if not g:
            continue
        ch = {c["antibody"] for c in Cv.changed(r)}
        for a in ab:
            cover[g][a] += 1
            hit[g][a] += 1 if a in ch else 0
    rows = [{"label": g, "vals": [_share(hit[g][a], cover[g][a]) for a in ab]} for g in Cv.group_order if g in cover]
    return ok(pid, title, cap, type="heat", rows=rows, cols=ab, domain=[0, 1], unit="share of genomes", table=table_of([Cv.S.cat_name] + ab, [[r["label"]] + r["vals"] for r in rows]),
              note="Contact residues come from " + Cv.contact_src + ". A residue not covered by a genome is 'unknown', never counted as unchanged. An empty table would not mean 'no escape', which is why none is assumed.")


def p_flag_summary(Cv):
    pid, title = "cov_flags_summary", "Summary of flags (neutral)"
    cap = "How many groups raise at least one of the rules on the last tab. Counts of rules, not a verdict."
    fl = _flags(Cv)
    if fl is None:
        return not_assessed(pid, title, "needs at least one of: insert table (vaccine_immunogens), contact table (mab_contacts), the glycan scan (epitope step)", "settings: vaccine_immunogens, mab_contacts", cap)
    groups, rules = fl
    rows = [[r["label"], sum(1 for g in groups if g["flags"].get(r["id"]) == "yes"), sum(1 for g in groups if g["flags"].get(r["id"]) in ("yes", "no"))] for r in rules]
    chart_rows = [{"label": label, "flagged": flagged, "assessable": assessable} for label, flagged, assessable in rows]
    return ok(pid, title, cap, type="cov_flag_summary", rows=chart_rows, table=table_of(["Rule", "Groups flagged", "Groups assessable"], rows),
              note=f"{sum(1 for g in groups if 'yes' in g['flags'].values())} of {len(groups)} groups raise at least one rule. A flag is a prompt to look in the laboratory, not a finding.")


# ================================================================= tab 2: vaccine inserts
def p_ins_subs(Cv):
    pid, title = "ins_subs", "Substitutions against each insert, by group"
    cap = "Mean number of amino-acid substitutions per genome against each insert you supplied, with standard error."
    if not Cv.matches:
        return _need_tables(pid, title, cap)
    charts = []
    for i in sorted({r["immunogen"] for r in Cv.matches}):
        rows = []
        vals: dict = defaultdict(list)
        for r in Cv.matches:
            g = Cv.groups.get(r["sample_id"])
            if g and r["immunogen"] == i and isinstance(r.get("aa_substitutions"), (int, float)):
                vals[g].append(r["aa_substitutions"])
        for g in Cv.group_order:
            if vals.get(g):
                m, se = C.sd_se(vals[g])
                rows.append({"label": g, "mean": round(m, 2), "se": None if se is None else round(se, 2), "n": len(vals[g])})
        charts.append({"title": i, "rows": rows})
    return ok(pid, title, cap, type="barsgrid", charts=charts, unit="substitutions per genome",
              table=table_of(["Insert", Cv.S.cat_name, "Genomes", "Mean", "SE"], [[c["title"], r["label"], r["n"], r["mean"], r["se"]] for c in charts for r in c["rows"]]))


def p_ins_region(Cv):
    pid, title = "ins_region", "Where along the protein the genomes differ from each insert"
    cap = "Mean substitutions per genome in consecutive windows of the protein, in the insert's own numbering."
    if not Cv.immunogens:
        return _need_tables(pid, title, cap)
    if not Cv.mutpos:
        return not_assessed(pid, title, "needs the insert table readable where the dashboard runs (setting vaccine_immunogens) together with 10_gpc/gpc_proteins.faa; the saved vaccine_match.tsv has no positions", "setting: vaccine_immunogens", cap)
    w = Cv.t["window"]
    ims = sorted(Cv.immunogens)
    n_by = Counter()
    cnt: dict = defaultdict(Counter)
    for (sid, name), pos in Cv.mutpos.items():
        n_by[name] += 1
        for p in pos:
            cnt[name][(p - 1) // w] += 1
    nwin = max(((len(v["seq"]) - 1) // w + 1) for v in Cv.immunogens.values())
    rows = []
    for j in range(nwin):
        rows.append({"label": f"{j * w + 1}-{(j + 1) * w}", "vals": [round(cnt[i][j] / n_by[i], 3) if n_by[i] else None for i in ims]})
    mx = max([v for r in rows for v in r["vals"] if v is not None] or [1])
    return ok(pid, title, cap, type="heat", rows=rows, cols=ims, domain=[0, mx or 1], unit="substitutions per genome", table=table_of(["Window"] + ims, [[r["label"]] + r["vals"] for r in rows]),
              note=f"Windows of {Cv.t['window']} residues (setting coverage_window). Positions are those of the insert; indels are not counted.")


def p_ins_detail(Cv):
    pid, title = "ins_detail", "Comparison detail and provenance"
    cap = "Per group and insert: genomes compared, mean and lowest identity, with the source you recorded for the insert."
    if not Cv.matches:
        return _need_tables(pid, title, cap)
    src = {n: (v.get("source") or "not recorded") for n, v in Cv.immunogens.items()} if Cv.immunogens else {}
    agg: dict = defaultdict(list)
    for r in Cv.matches:
        g = Cv.groups.get(r["sample_id"])
        if g and isinstance(r.get("identity"), (int, float)):
            agg[(g, r["immunogen"])].append(r["identity"])
    rows = []
    for g in Cv.group_order:
        for i in sorted({k[1] for k in agg}):
            v = agg.get((g, i))
            if v:
                rows.append([g, i, len(v), round(sum(v) / len(v), 3), round(min(v), 3), src.get(i) or next((r.get("immunogen_source") for r in Cv.matches if r["immunogen"] == i), "") or "not recorded"])
    return ok(pid, title, cap, type="table", table=table_of([Cv.S.cat_name, "Insert", "Genomes", "Mean identity", "Lowest identity", "Insert source (as you recorded it)"], rows))


# ================================================================= tab 3: antibody contact residues
def p_mab_sites(Cv):
    pid, title = "mab_sites", "Contact positions that changed, by group"
    cap = "Share of each group's genomes whose residue at an antibody contact position differs from the nearest insert (top positions shown)."
    if not Cv.contacts:
        return _need_tables(pid, title, cap, "contacts")
    if not Cv.matches:
        return _need_tables(pid, title, cap)
    best = Cv.best()
    size = Counter(Cv.groups.get(s) for s in best if Cv.groups.get(s))
    hit: dict = defaultdict(Counter)
    for sid, r in best.items():
        g = Cv.groups.get(sid)
        if not g:
            continue
        for c in Cv.changed(r):
            hit[f"{c['antibody']} {c['ref']}{c['pos']}{c['alt']}"][g] += 1
    tops = sorted(hit, key=lambda x: -sum(hit[x].values()))[:30]
    groups = [g for g in Cv.group_order if size.get(g)]
    rows = [{"label": t, "vals": [round(hit[t][g] / size[g], 3) for g in groups]} for t in tops]
    return ok(pid, title, cap, type="heat", rows=rows, cols=groups, domain=[0, 1], unit="share of genomes", empty_text="No contact residue differs from the nearest insert in this data set.",
              table=table_of(["Antibody and change"] + groups, [[r["label"]] + r["vals"] for r in rows]),
              note="A change at a contact residue is a hot-spot to test, not evidence of escape.")


def p_mab_class(Cv):
    pid, title = "mab_class", "By antibody class"
    cap = "Share of genomes with at least one changed contact residue, grouped by the class you gave each antibody."
    if not Cv.contacts:
        return _need_tables(pid, title, cap, "contacts")
    if not Cv.cls:
        return not_assessed(pid, title, "needs a 'class' column in the contact table (or the class column of the epitope table)", "setting: mab_contacts", cap)
    if not Cv.matches:
        return _need_tables(pid, title, cap)
    best = Cv.best()
    classes = sorted(set(Cv.cls.values()))
    rows, n = [], len(best)
    for c in classes:
        abs_ = {a for a, k in Cv.cls.items() if k == c}
        hits = sum(1 for r in best.values() if any(x["antibody"] in abs_ for x in Cv.changed(r)))
        rows.append({"label": f"{c} ({len(abs_)} antibod{'y' if len(abs_) == 1 else 'ies'})", "mean": round(100 * hits / n, 1) if n else None, "se": None, "n": n})
    return ok(pid, title, cap, type="bars", rows=rows, unit="% of genomes", table=table_of(["Class", "% of genomes with a changed contact residue", "Genomes"], [[r["label"], r["mean"], r["n"]] for r in rows]))


def p_mab_examined(Cv):
    pid, title = "mab_examined", "Contact residues examined"
    cap = "The contact residues each antibody has in your table, with their class and the source you recorded, and whether the wild-type residues agree with the insert's numbering."
    if not Cv.contacts:
        return _need_tables(pid, title, cap, "contacts")
    if not Cv.matches:
        return _need_tables(pid, title, cap)
    ab = Counter(c["antibody"] for c in Cv.contacts)
    n = len({r["sample_id"] for r in Cv.matches})
    unc = Counter()
    bad = 0
    for r in Cv.matches:
        bad += 1 if (r.get("wildtype_disagreements") or 0) else 0
    for a, k in ab.items():
        unc[a] = k
    rows = [[a, ab[a], Cv.cls.get(a, ""), ", ".join(sorted({c.get("source", "") for c in Cv.contacts if c["antibody"] == a and c.get("source")}))[:80] or "not recorded"] for a in sorted(ab)]
    warn = f"{bad} comparison(s) found a position whose wild-type residue in your table differs from the insert: check the numbering before trusting any panel on this tab." if bad else ""
    return ok(pid, title, cap, type="table", table=table_of(["Antibody", "Contact residues in your table", "Class", "Source (as you recorded it)"], rows),
              note=(warn or f"Wild-type residues agree with the insert at every compared position ({n} genomes).") if Cv.contact_src.startswith("your contact") else "The epitope table has no wild-type residues, so the numbering check could not run.")


# ================================================================= tab 4: N-glycan sites
def _glyco_events(Cv):
    """[(sample, kind lost|gained, ref position, sequon text)] from the pipeline's glycan scan; falls back to the gene-of-interest summary."""
    g = Cv.glyco()
    if g:
        ev = [(r["sample"], r["state"], int(num(r.get("ref_pos")) or 0), r.get("ref_sequon") or r.get("sample_sequon") or "") for r in g if r.get("state") in ("lost", "gained")]
        return ev, "the glycosylation scan (26_epitopes/glyco_scan.tsv)", True
    summ = Cv.R.tsv("10_gpc/gpc_summary.tsv")
    if not summ:
        return None, "", False
    ev = []
    for r in summ:
        if r["sample"] not in Cv.S.by_sample:
            continue
        for kind, col in (("lost", "glycosites_lost"), ("gained", "glycosites_gained")):
            for p in [x for x in str(r.get(col) or "").split(",") if x.strip().isdigit()]:
                ev.append((r["sample"], kind, int(p), ""))
    return ev, "the gene-of-interest summary (10_gpc/gpc_summary.tsv; positions of gained sites are in the sample's own numbering)", False


def p_gly_events(Cv):
    pid, title = "gly_events", "Glycosylation sites lost or gained, by group"
    cap = "Share of each group's genomes that lose or gain an N-linked glycosylation sequon (N-X-S/T, X not P) at a position, against the reference."
    ev, src, _ = _glyco_events(Cv)
    if ev is None:
        return not_assessed(pid, title, "needs the gene-of-interest step (10_gpc/gpc_summary.tsv) or the epitope step's glycan scan", "step: gene of interest", cap)
    size = Counter(Cv.groups.values())
    hit: dict = defaultdict(Counter)
    for sid, kind, pos, _s in ev:
        g = Cv.groups.get(sid)
        if g:
            hit[f"{kind} N{pos}"][g] += 1
    groups = [g for g in Cv.group_order if size.get(g)]
    tops = sorted(hit, key=lambda x: -sum(hit[x].values()))[:30]
    rows = [{"label": t, "vals": [round(hit[t][g] / size[g], 3) for g in groups]} for t in sorted(tops, key=lambda x: (int(x.split("N")[-1]), x))]
    return ok(pid, title, cap, type="heat", rows=rows, cols=groups, domain=[0, 1], unit="share of genomes", empty_text="No glycosylation site was lost or gained in this data set.",
              table=table_of(["Event"] + groups, [[r["label"]] + r["vals"] for r in rows]),
              note="Source: " + src + ". A sequon that cannot be read because residues are missing is 'uncertain', never 'lost'.")


def p_gly_counts(Cv):
    pid, title = "gly_counts", "Gain and loss events"
    cap = "Number of genomes with at least one glycosylation site lost, gained, or neither, by group."
    ev, src, _ = _glyco_events(Cv)
    if ev is None:
        return not_assessed(pid, title, "needs the gene-of-interest step (10_gpc/gpc_summary.tsv)", "step: gene of interest", cap)
    lost, gained = defaultdict(set), defaultdict(set)
    for sid, kind, _p, _s in ev:
        (lost if kind == "lost" else gained)[Cv.groups.get(sid)].add(sid)
    size = Counter(Cv.groups.values())
    rows = []
    for g in Cv.group_order:
        if size.get(g):
            l, ga = len(lost[g]), len(gained[g])
            rows.append([g, size[g], mask(l, Cv.k), mask(ga, Cv.k), mask(size[g] - len(lost[g] | gained[g]), Cv.k)])
    return ok(pid, title, cap, type="table", table=table_of([Cv.S.cat_name, "Genomes", "With a site lost", "With a site gained", "With neither"], rows))


def p_gly_overlap(Cv):
    pid, title = "gly_overlap", "Glycan changes next to antibody contact residues"
    cap = "Lost or gained sequons whose three residues (N-X-S/T) include an antibody contact position from your table: a glycan can hide or expose an epitope."
    if not Cv.contacts:
        return _need_tables(pid, title, cap, "contacts")
    ev, src, _ = _glyco_events(Cv)
    if ev is None:
        return not_assessed(pid, title, "needs the gene-of-interest step or the epitope step's glycan scan", "step: gene of interest", cap)
    pos_ab: dict = defaultdict(set)
    for c in Cv.contacts:
        pos_ab[c["position"]].add(c["antibody"])
    cnt: dict = defaultdict(set)
    for sid, kind, pos, _s in ev:
        if not pos:
            continue
        abs_ = set().union(*[pos_ab.get(p, set()) for p in (pos, pos + 1, pos + 2)])
        for a in abs_:
            cnt[(kind, pos, a)].add(sid)
    rows = [[k, f"N{p}", a, mask(len(v), Cv.k)] for (k, p, a), v in sorted(cnt.items(), key=lambda t: (t[0][1], t[0][0], t[0][2]))]
    if not rows:
        return ok(pid, title, cap, type="table", table=table_of(["Event", "Sequon", "Antibody", "Genomes"], []), empty_text="No glycan change touches a contact residue.")
    return ok(pid, title, cap, type="table", table=table_of(["Event", "Sequon", "Antibody", "Genomes"], rows),
              note="Numbering: reference numbering for lost sites; the contact table's numbering is used as given. This is positional overlap only; the effect of a glycan change on antibody binding needs experiments.")


# ================================================================= tab 5: T-cell layer
def _pred_status(Cv):
    return Cv.R.text("26_epitopes/epitope_status.txt", 800).strip()


def p_tc_groups(Cv):
    pid, title = "tc_groups", "Predicted binder changes, by group"
    cap = "Share of each group's genomes with at least one predicted loss or gain of an MHC class I binder around a substitution, over the HLA alleles you chose."
    pr = Cv.predictions()
    if not pr:
        st = _pred_status(Cv)
        return not_assessed(pid, title, "needs the epitope step (setting run_epitope) with a predictor installed" + (f" (its status: {st[:140]})" if st else ""), "setting: run_epitope", cap)
    size = Counter(Cv.groups.values())
    seen = defaultdict(lambda: {"loss": set(), "gain": set()})
    for r in pr:
        ch = str(r.get("change", "")).lower()
        kind = "loss" if "loss" in ch else "gain" if "gain" in ch else None
        if kind and Cv.groups.get(r["sample"]):
            seen[Cv.groups[r["sample"]]][kind].add(r["sample"])
    rows = [{"label": g, "vals": [_share(len(seen[g]["loss"]), size[g]), _share(len(seen[g]["gain"]), size[g])]} for g in Cv.group_order if size.get(g)]
    return ok(pid, title, cap, type="heat", rows=rows, cols=["binder loss", "binder gain"], domain=[0, 1], unit="share of genomes", table=table_of([Cv.S.cat_name, "Binder loss", "Binder gain"], [[r["label"]] + r["vals"] for r in rows]),
              note="Backend and thresholds are on the details panel. Predicted binding is not immunogenicity or escape; the HLA list is yours and is not matched to any population.")


def p_tc_variants(Cv):
    pid, title = "tc_variants", "Substitutions with the most predicted binder changes"
    cap = "From the epitope step: for each substitution, the number of genomes carrying it and the predicted binder losses and gains (all windows and alleles)."
    rows = Cv.R.tsv("26_epitopes/epitope_variants.tsv")
    if not rows:
        return not_assessed(pid, title, "needs the epitope step (setting run_epitope)", "setting: run_epitope", cap)
    out = sorted(rows, key=lambda r: -((num(r.get("loss_calls")) or 0) + (num(r.get("gain_calls")) or 0)))[:25]
    t = [[r.get("variant", ""), mask(int(num(r.get("n_samples")) or 0), Cv.k), int(num(r.get("loss_calls")) or 0), int(num(r.get("gain_calls")) or 0)] for r in out]
    return ok(pid, title, cap, type="table", table=table_of(["Substitution", "Genomes", "Binder-loss calls", "Binder-gain calls"], t),
              note="Calls count peptide windows times alleles, not people. A substitution seen in fewer than k genomes shows '<k'.")


def p_tc_allele(Cv):
    pid, title = "tc_allele", "Predicted binder changes by HLA allele"
    cap = "Number of peptide windows whose predicted binder status changes, per allele you chose."
    pr = Cv.predictions()
    if not pr:
        return not_assessed(pid, title, "needs the epitope step (setting run_epitope)", "setting: run_epitope", cap)
    cnt: dict = defaultdict(Counter)
    for r in pr:
        ch = str(r.get("change", "")).lower()
        if "loss" in ch:
            cnt[r.get("allele", "?")]["loss"] += 1
        elif "gain" in ch:
            cnt[r.get("allele", "?")]["gain"] += 1
    alleles = sorted(cnt)
    rows = [{"label": a, "vals": [cnt[a]["loss"], cnt[a]["gain"]]} for a in alleles]
    mx = max([v for r in rows for v in r["vals"]] or [1])
    return ok(pid, title, cap, type="heat", rows=rows, cols=["loss", "gain"], domain=[0, mx], unit="peptide windows", table=table_of(["Allele", "Losses", "Gains"], [[r["label"]] + r["vals"] for r in rows]))


def p_tc_hla(Cv):
    pid, title = "tc_hla", "Population weighting by HLA frequency"
    cap = "Frequency-weighted share of your listed alleles on which a binder loss is predicted, per substitution. Only with allele frequencies you supply."
    p = _path(Cv.R, "hla_frequencies")
    if not p:
        return not_assessed(pid, title, "needs a table of HLA allele frequencies for the population you care about (TSV: allele, frequency) in the setting hla_frequencies; none is bundled and the default allele list is not matched to any population", "setting: hla_frequencies", cap)
    fr = {r.get("allele", ""): num(r.get("frequency")) for r in _read_tsv_plain(p)}
    fr = {a: f for a, f in fr.items() if a and f}
    pr = Cv.predictions()
    if not pr:
        return not_assessed(pid, title, "needs the epitope step (setting run_epitope)", "setting: run_epitope", cap)
    listed = {r.get("allele") for r in pr}
    miss = sorted(a for a in listed if a not in fr)
    tot = sum(fr[a] for a in listed if a in fr)
    if not tot:
        return insufficient(pid, title, 0, 1, "none of the predicted alleles appears in your frequency table", cap)
    lossal: dict = defaultdict(set)
    for r in pr:
        if "loss" in str(r.get("change", "")).lower():
            lossal[r.get("variants") or "?"].add(r.get("allele"))
    rows = sorted(([v, round(sum(fr[a] for a in als if a in fr) / tot, 3)] for v, als in lossal.items()), key=lambda t: -t[1])[:25]
    return ok(pid, title, cap, type="table", table=table_of(["Substitution(s) in the window", "Weighted share of listed alleles with a predicted binder loss"], rows),
              note="Weights are allele frequencies from your table. " + (f"{len(miss)} predicted allele(s) are missing from it and carry no weight: {', '.join(miss[:6])}." if miss else "Every predicted allele has a frequency."))


def p_tc_conservation(Cv):
    pid, title = "tc_conservation", "Conservation along the protein (HLA-agnostic)"
    cap = "Share of genomes with NO substitution in each window of the protein, against the reference. Conserved windows are the safer places for T-cell targets; this ignores HLA."
    muts = Cv.R.tsv("10_gpc/gpc_mutations.tsv")
    summ = Cv.R.tsv("10_gpc/gpc_summary.tsv")
    if not summ:
        return not_assessed(pid, title, "needs the gene-of-interest step (10_gpc)", "step: gene of interest", cap)
    n = len([r for r in summ if r["sample"] in Cv.S.by_sample])
    if n < Cv.k:
        return insufficient(pid, title, n, Cv.k, "too few genomes with a sequence", cap)
    w = Cv.t["window"]
    hit: dict = defaultdict(set)
    top = 0
    for m in muts:
        if m.get("type") != "sub" or m.get("sample") not in Cv.S.by_sample:
            continue
        p = int(num(m.get("pos")) or 0)
        top = max(top, p)
        hit[(p - 1) // w].add(m["sample"])
    nwin = (top - 1) // w + 1 if top else 1
    rows = [{"label": f"{j * w + 1}-{(j + 1) * w}", "mean": round(100 * (1 - len(hit[j]) / n), 1), "se": None, "n": n} for j in range(nwin)]
    return ok(pid, title, cap, type="bars", rows=rows, unit="% of genomes without a substitution", table=table_of(["Window", "% of genomes unchanged", "Genomes"], [[r["label"], r["mean"], n] for r in rows]),
              note=f"Windows of {w} residues (setting coverage_window); the last window with a substitution is the last one drawn.")


def p_tc_details(Cv):
    pid, title = "tc_details", "How the T-cell layer was run"
    cap = "Backend, thresholds and caveats written by the epitope step, verbatim."
    d = Cv.R.path("26_epitopes")
    if not d.is_dir() or not any(d.iterdir()):
        return not_assessed(pid, title, "the optional epitope step was not run", "setting: run_epitope", cap)
    rows = []
    be = Counter(r.get("backend", "") for r in Cv.predictions())
    if be:
        rows.append(["Backend", ", ".join(f"{k} ({v} windows)" for k, v in be.items())])
    alleles = sorted({r.get("allele", "") for r in Cv.predictions()})
    if alleles:
        rows.append(["HLA alleles used", ", ".join(alleles) + " (as you chose; not matched to any population)"])
    st = _pred_status(Cv)
    if st:
        rows.append(["Status", st])
    cav = Cv.R.text("26_epitopes/epitope_caveats.txt", 2500).strip()
    if cav:
        rows.append(["Caveats", cav])
    if not rows:
        return not_assessed(pid, title, "the epitope step wrote no status or predictions", "setting: run_epitope", cap)
    return ok(pid, title, cap, type="table", table=table_of(["Item", "Value"], rows))


# ================================================================= tab 6: lineage and place
def _place(Cv, sid):
    return Cv.R.place_of(Cv.S.by_sample[sid]) if sid in Cv.S.by_sample else "Unknown"


def _places(Cv, samples):
    cnt = Counter(_place(Cv, s) for s in samples)
    kept, pooled, hidden = pool_small(dict(cnt), Cv.k)
    order = [p for p, _ in sorted(kept.items(), key=lambda t: -t[1])]
    other = "Other places (pooled)"
    if pooled >= Cv.k:
        order.append(other)
    return {s: (other if _place(Cv, s) in hidden and pooled >= Cv.k else _place(Cv, s)) for s in samples if (_place(Cv, s) not in hidden or pooled >= Cv.k)}, order


def p_geo_xtab(Cv):
    pid, title = "geo_xtab", "Groups by place"
    cap = "Genomes in each group and place (state level unless geo_level = lga). Cells below k show '<k'; places below k are pooled."
    if not Cv.proteins:
        return not_assessed(pid, title, "needs the gene-of-interest step", "step: gene of interest", cap)
    pm, order = _places(Cv, list(Cv.proteins))
    if not order:
        return insufficient(pid, title, len(Cv.proteins), Cv.k, "no place has enough genomes", cap)
    groups = [g for g in Cv.group_order]
    cnt = Counter((Cv.groups[s], pm[s]) for s in pm if s in Cv.groups)
    cells = [[mask(cnt[(g, p)], Cv.k) if cnt[(g, p)] else 0 for p in order] for g in groups]
    return ok(pid, title, cap, type="matrix", rows=groups, cols=order, cells=cells, col_title="place", row_title=Cv.S.cat_name,
              table=table_of([Cv.S.cat_name] + order, [[g] + c for g, c in zip(groups, cells)]), note="Cell shading uses only the numbers shown; '<k' cells are not drawn with a value.")


def p_geo_contacts(Cv):
    pid, title = "geo_flags", "Where the genomes differ most from the inserts"
    cap = "By place: mean identity to the nearest insert and the share of genomes with at least one changed antibody contact residue. Sequence-based only."
    if not Cv.matches:
        return _need_tables(pid, title, cap)
    best = Cv.best()
    pm, order = _places(Cv, list(best))
    if not order:
        return insufficient(pid, title, len(best), Cv.k, "no place has enough genomes", cap)
    idv, chv, cnt = defaultdict(list), defaultdict(int), Counter()
    for s, r in best.items():
        if s not in pm:
            continue
        p = pm[s]
        cnt[p] += 1
        idv[p].append(r["identity"])
        chv[p] += 1 if (r.get("contact_sites_changed") or 0) else 0
    rows = [{"label": p, "vals": [round(sum(idv[p]) / len(idv[p]), 3), _share(chv[p], cnt[p]) if Cv.contacts else None]} for p in order if cnt[p]]
    return ok(pid, title, cap, type="heat", rows=rows, cols=["mean identity", "share with a changed contact"], domain=[0, 1], unit="", table=table_of(["Place", "Mean identity", "Share with a changed contact residue"], [[r["label"]] + r["vals"] for r in rows]),
              note="Places that sequence more are over-represented: this describes the genomes, not the population.")


# ================================================================= tab 7: rule-based flags
RULE_DEFS = [
    {"id": "contacts", "label": "Contact residues changed in the genome set", "rule": "share of genomes with at least {contact_subs} changed antibody contact residue(s) (nearest insert) is at least {group_share:.0%}"},
    {"id": "identity", "label": "Low identity to the nearest insert", "rule": "share of genomes with identity below {min_identity:.2f} to the nearest insert is at least {group_share:.0%}"},
    {"id": "glycan", "label": "Glycan site change at a contact residue", "rule": "at least {group_share:.0%} of genomes lose or gain a sequon that includes a contact position"},
    {"id": "represented", "label": "Group not represented by any insert", "rule": "no insert in your table lists this lineage (needs a 'lineage' column in the insert table; only for curated lineages)"},
]


def _flags(Cv):
    if not hasattr(Cv, "_flags_cache"):
        Cv._flags_cache = _flags_uncached(Cv)
    return Cv._flags_cache


def _flags_uncached(Cv):
    if not (Cv.matches or Cv.contacts or Cv.glyco()):
        return None
    t = Cv.t
    best = Cv.best()
    ev, _src, _ = _glyco_events(Cv)
    pos_ab = {c["position"] for c in Cv.contacts}
    gly_by: dict = defaultdict(set)
    for sid, kind, pos, _s in ev or []:
        if pos and any(p in pos_ab for p in (pos, pos + 1, pos + 2)):
            gly_by[Cv.groups.get(sid)].add(sid)
    inserts_lin = set(Cv.imm_lineage.values())
    groups = []
    for g in Cv.group_order:
        mem = Cv.members(g)
        if not mem:
            continue
        f, ev_txt = {}, {}
        b = [best[s] for s in mem if s in best]
        if Cv.contacts and b:
            n_hit = sum(1 for r in b if len(Cv.changed(r)) >= t["contact_subs"])
            f["contacts"], ev_txt["contacts"] = ("yes" if n_hit / len(b) >= t["group_share"] else "no"), f"{mask(n_hit, Cv.k)} of {len(b)}"
        else:
            f["contacts"], ev_txt["contacts"] = "not assessed", "needs insert and contact tables"
        if b:
            n_low = sum(1 for r in b if r["identity"] < t["min_identity"])
            f["identity"], ev_txt["identity"] = ("yes" if n_low / len(b) >= t["group_share"] else "no"), f"{mask(n_low, Cv.k)} of {len(b)}"
        else:
            f["identity"], ev_txt["identity"] = "not assessed", "needs the insert table"
        if Cv.contacts and ev is not None:
            n_g = len(gly_by.get(g, ()))
            f["glycan"], ev_txt["glycan"] = ("yes" if n_g / len(mem) >= t["group_share"] else "no"), f"{mask(n_g, Cv.k)} of {len(mem)}"
        else:
            f["glycan"], ev_txt["glycan"] = "not assessed", "needs contact table and the glycan scan"
        if Cv.imm_lineage and Cv.S.curated and g not in (POOLED, "Unassigned"):
            f["represented"], ev_txt["represented"] = ("no" if g in inserts_lin else "yes"), ("listed by an insert" if g in inserts_lin else "no insert lists it")
        else:
            f["represented"], ev_txt["represented"] = "not assessed", "needs curated lineages and a lineage column in the insert table"
        groups.append({"group": g, "n": len(mem), "flags": f, "evidence": ev_txt})
    return groups, RULE_DEFS


def p_flags_table(Cv):
    pid, title = "flags_table", "Rule-based flags by group"
    cap = "Each rule is shown with the number behind it. 'yes' means the rule fired; 'not assessed' means its inputs are missing. Thresholds are operational defaults (settings), not validated."
    fl = _flags(Cv)
    if fl is None:
        return not_assessed(pid, title, "needs at least one of: insert table (vaccine_immunogens), contact table (mab_contacts), the epitope step's glycan scan", "settings: vaccine_immunogens, mab_contacts", cap)
    groups, rules = fl
    cols = [Cv.S.cat_name, "Genomes"] + [r["label"] for r in rules]
    rows = [[g["group"], g["n"]] + [f"{g['flags'][r['id']]} ({g['evidence'][r['id']]})" for r in rules] for g in groups]
    t = Cv.t
    desc = " | ".join(f"{r['label']}: " + r["rule"].format(contact_subs=t["contact_subs"], group_share=t["group_share"], min_identity=t["min_identity"]) for r in rules)
    return ok(pid, title, cap, type="table", table=table_of(cols, rows), table_status_cols=list(range(2, len(cols))),
              note="Rules: " + desc + ". A flag is a prompt to test in the laboratory; it is not a finding about efficacy.")


def p_missing(Cv):
    pid, title = "flags_missing", "What is missing"
    cap = "Inputs that would make this page more complete, and where each comes from."
    items = [
        ("Vaccine insert sequences", bool(Cv.immunogens or Cv.matches), "setting vaccine_immunogens (FASTA, or TSV: name, protein_sequence, source[, lineage])"),
        ("Antibody contact residues", bool(Cv.contacts), "setting mab_contacts (TSV: antibody, position, wildtype, note, source[, class]) or epitopes"),
        ("Gene-of-interest sequences", bool(Cv.proteins), "the gene-of-interest step (10_gpc)"),
        ("Glycosylation scan", bool(Cv.glyco()), "setting run_epitope (the epitope step)"),
        ("T-cell binding predictions", bool(Cv.predictions()), "setting run_epitope with MHCflurry, or your own licensed NetMHCpan"),
        ("HLA allele frequencies", bool(_path(Cv.R, "hla_frequencies")), "setting hla_frequencies (TSV: allele, frequency)"),
        ("Curated lineage labels", bool(Cv.S.curated), "a pathogen profile with curated lineages, or Nextclade calls"),
    ]
    return ok(pid, title, cap, type="table", table=table_of(["Input", "Present", "How to add it"], [[a, "yes" if b else "no", c] for a, b, c in items]))


def p_limits(Cv):
    pid, title = "limits", "What this analysis can and cannot say"
    cap = "Static text; the counts elsewhere on this page are live."
    can = ["Where the sequences circulating now differ from the inserts and contact residues you supplied.", "Which glycosylation sites are lost or gained, and whether they sit next to contact residues.",
           "Which conserved windows exist for T-cell targets, and which substitutions are predicted to change binding for the alleles you chose.", "A baseline to compare with later sequencing."]
    cannot = ["Whether a vaccine or an antibody would work, or whether an antibody neutralises: that needs assays.", "Escape: a changed contact residue is a lead, and an unchanged one is not proof of binding.",
              "Population T-cell coverage without allele frequencies for that population.", "Anything about sequences that were not sampled, or about how the virus will evolve under pressure."]
    n = max(len(can), len(cannot))
    return ok(pid, title, cap, type="table", table=table_of(["Can address", "Cannot address"], [[can[i] if i < len(can) else "", cannot[i] if i < len(cannot) else ""] for i in range(n)]))


# ================================================================= assembly
def build(R, **opts) -> dict:
    Cv = _Cov(R)
    funcs = [
        ("cov_mix", p_mix), ("cov_identity", p_identity_heat), ("cov_contacts", p_contact_heat), ("cov_flags_summary", p_flag_summary),
        ("ins_subs", p_ins_subs), ("ins_region", p_ins_region), ("ins_detail", p_ins_detail),
        ("mab_sites", p_mab_sites), ("mab_class", p_mab_class), ("mab_examined", p_mab_examined),
        ("gly_events", p_gly_events), ("gly_counts", p_gly_counts), ("gly_overlap", p_gly_overlap),
        ("tc_groups", p_tc_groups), ("tc_variants", p_tc_variants), ("tc_allele", p_tc_allele), ("tc_hla", p_tc_hla), ("tc_conservation", p_tc_conservation), ("tc_details", p_tc_details),
        ("geo_xtab", p_geo_xtab), ("geo_flags", p_geo_contacts),
        ("flags_table", p_flags_table), ("flags_missing", p_missing), ("limits", p_limits),
    ]
    panels = {pid: _safe(fn, pid, pid.replace("_", " ").capitalize())(Cv) for pid, fn in funcs}
    n = len(Cv.proteins)
    nb = len({r["sample_id"] for r in Cv.matches})
    tabs = [
        {"id": "summary", "title": "1 · Coverage summary", "kpis": [], "panels": ["cov_mix", "cov_identity", "cov_contacts", "cov_flags_summary"]},
        {"id": "inserts", "title": "2 · Vaccine inserts", "kpis": [], "panels": ["ins_subs", "ins_region", "ins_detail"]},
        {"id": "mabs", "title": "3 · Antibody contact residues", "kpis": [], "panels": ["mab_sites", "mab_class", "mab_examined"]},
        {"id": "glycans", "title": "4 · N-glycan sites", "kpis": [], "panels": ["gly_events", "gly_counts", "gly_overlap"]},
        {"id": "tcell", "title": "5 · T-cell layer", "kpis": [], "panels": ["tc_groups", "tc_conservation", "tc_variants", "tc_allele", "tc_hla", "tc_details"]},
        {"id": "place", "title": "6 · Group & place", "kpis": [], "panels": ["geo_xtab", "geo_flags"]},
        {"id": "flags", "title": "7 · Flags & gaps", "kpis": [], "panels": ["flags_table", "flags_missing", "limits"]},
    ]
    pack = C.pack_payload("coverage", TITLE, tabs, panels, [{"title": a, "text": b} for a, b in RULES])
    fl = _flags(Cv)
    nflag = sum(1 for g in fl[0] if "yes" in g["flags"].values()) if fl else None
    pack["strip"] = [kpi("Genomes with a gene sequence", n), kpi("Compared with an insert", nb or "not assessed"), kpi("Inserts supplied", len(Cv.immunogens) or ("from file" if Cv.matches else 0)),
                     kpi("Antibodies in contact table", len({c["antibody"] for c in Cv.contacts})), kpi("Groups flagged by at least one rule", nflag if nflag is not None else "not assessed")]
    pack["cats"] = Cv.group_order[:7]
    pack["cat_name"] = Cv.S.cat_name
    pack["curated"] = Cv.S.curated
    return pack


PACK = {"kind": "coverage", "build": build, "js": "pack_coverage.js"}
