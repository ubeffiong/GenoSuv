"""Build the DAVT tables from a results folder. Pure functions: they read files and return rows; nothing is written or sent here.

Rules every builder follows
* A table is built only when its inputs exist (`build_public` returns the tables it could build and a list of what it skipped and why).
* Small cells never leave: counts below k are pooled (topped up so a hidden cell cannot be recovered by subtraction, `common.pool_small`) or withheld
  (`Suppressed` true, counts null). A withheld cell is never shown as a small number.
* Dates are month-level at most (week-level for epi-model windows). Sample IDs, lab IDs, free text and coordinates never appear in the public tier.
* A label is a lineage only when the profile's table carries curated designations (`LabelIsLineage`).
"""
from __future__ import annotations

import json
import re
import statistics
from collections import Counter, defaultdict
from pathlib import Path

from ..dashboard import common as D
from .. import disclosure, genomes
from . import contract as C

STATUS_PASS, STATUS_PARTIAL, STATUS_FAIL = ("PASS",), ("PARTIAL", "REGION_ONLY"), ("FAIL", "NO_GENOME")
REASON = {"PARTIAL": "Partial genome (a segment below the completeness cut-off)", "REGION_ONLY": "Only the target region was covered",
          "FAIL": "Genome failed QC", "NO_GENOME": "No genome could be built (too few reads mapped)"}
AGE_BANDS = [(0, 4, "0-4"), (5, 14, "5-14"), (15, 24, "15-24"), (25, 44, "25-44"), (45, 64, "45-64"), (65, 200, "65+")]
FIELD_WHITELIST = ["age", "sex", "state", "lga", "onset_date", "collection_date", "ct_gpc", "ct_l", "result", "outcome", "sequencing_date", "genome_status",
                   "completeness_S", "completeness_L", "lineage", "ref_group", "cluster", "nextclade_clade", "rin", "residual_volume_ul", "library_complexity",
                   "sequencing_lab", "referral_lab", "sequencing_run", "batch", "host_species"]
PARAM_WHITELIST = ["pathogen", "min_depth", "isnv_min_depth", "isnv_min_af", "isnv_min_baseq", "cluster_snps", "k_anonymity", "geo_level", "mafft_mode",
                   "iqtree_model", "iqtree_bootstrap", "run_treetime", "run_beast", "run_epi_models", "complete_cutoff"]
COMPLETE_CUTOFF = 0.9


_NON_HUMAN_OK = {"", "human", "homo sapiens", "patient", "person", "man", "woman", "child", "unknown", "na", "n/a"}


def _is_human(r) -> bool:
    return str(r.get("host_species", "") or "").strip().lower() in _NON_HUMAN_OK


class Ctx:
    """What every builder needs. `report` collects the suppression counts (counts only)."""

    def __init__(self, R: D.Results, k: int | None = None, geo_level: str | None = None):
        self.R = R
        self.k = disclosure.effective_k(k if k is not None else R.k)
        self.geo = (geo_level or R.geo_level or "state").lower()
        R.geo_level = self.geo
        self.run_id = str(R.params.get("run_id") or R.run.name or "run")
        self.label_field, self.curated = R.lineage_field()
        self.report: dict = defaultdict(lambda: [0, 0])      # table -> [cells pooled, cells withheld]
        self.skipped: list = []

    def pooled(self, table, n=1):
        self.report[table][0] += int(n)

    def withheld(self, table, n=1):
        self.report[table][1] += int(n)

    def skip(self, table, why):
        self.skipped.append({"table": table, "reason": why})

    @property
    def table(self) -> list:
        """Human samples only: non-human (One Health) samples never enter a human table; they have their own tables."""
        if getattr(self, "_human", None) is None:
            self._human = [r for r in self.R.table if _is_human(r)]
        return self._human

    @property
    def all_rows(self) -> list:
        return [r for r in self.R.tsv("11_summary/sample_table.tsv") if _is_human(r)]

    def sequenced(self) -> list:
        return [r for r in self.table if str(r.get("genome_status", "")).upper() != "NOT_SEQUENCED"]

    def month(self, r):
        return D.month_of(r.get("collection_date", ""))

    def place(self, r) -> str:
        return self.R.place_of(r)


# ---------------------------------------------------------------- small-cell helpers
def _hide(counts: dict, k: int) -> set:
    """Labels whose counts must not be shown (pooled with top-up)."""
    return set(D.pool_small({a: b for a, b in counts.items() if b}, k)[2])


def _row(**kw) -> dict:
    kw.setdefault("Suppressed", False)
    kw.setdefault("Pooled", False)
    kw.setdefault("Caveat", None)
    return kw


def _withheld_row(**kw) -> dict:
    return _row(Suppressed=True, **kw)


# ---------------------------------------------------------------- tables
def run_summary(c: Ctx):
    allr = c.all_rows
    if not allr:
        return c.skip("GenomicRunSummary", "no sample table (11_summary/sample_table.tsv)")
    seq = c.sequenced()
    st = Counter(str(r.get("genome_status", "")).upper() for r in seq)
    vals = {"NPass": sum(st[s] for s in STATUS_PASS), "NPartial": sum(st[s] for s in STATUS_PARTIAL), "NFail": sum(st[s] for s in STATUS_FAIL)}
    n_all, n_seq = len(allr), len(seq)
    vals["NNotSequenced"] = n_all - n_seq
    row = {"Pathogen": c.R.profile.id if hasattr(c.R.profile, "id") else str(c.R.params.get("pathogen") or "lassa"),
           "NSamples": n_all, "NSequenced": n_seq, "NNotSequenced": vals["NNotSequenced"], "NPass": vals["NPass"], "NPartial": vals["NPartial"],
           "NFail": vals["NFail"], "DepthGate": D.num(c.R.params.get("min_depth")), "DataCutoff": data_cutoff(c),
           "Caveat": "Partial includes target-region-only genomes; Fail includes samples without a genome. Totals describe sequenced samples, not incidence."}
    suppressed = False
    if 0 < n_seq < c.k:
        for f in ("NSamples", "NSequenced", "NNotSequenced", "NPass", "NPartial", "NFail"):
            row[f] = None
        suppressed = True
        c.withheld("GenomicRunSummary", 1)
    else:
        hidden = _hide({k: vals[k] for k in ("NPass", "NPartial", "NFail", "NNotSequenced")}, c.k)
        for f in hidden:
            row[f] = None
            suppressed = True
        if "NNotSequenced" in hidden:                 # NSamples - NSequenced would give it back
            row["NSamples"] = None
        if hidden:
            c.withheld("GenomicRunSummary", len(hidden))
    return [_row(**row, **{"Suppressed": suppressed})] if "Suppressed" not in row else [_row(**row)]


def data_cutoff(c: Ctx):
    months = [m for m in (c.month(r) for r in c.table) if m]
    return max(months) if months else None


def segment_summary(c: Ctx):
    qc = c.R.tsv("05_genome_qc/consensus_qc.tsv")
    if not qc:
        return c.skip("GenomicSegmentSummary", "no consensus_qc.tsv (05_genome_qc)")
    ids = {r["sample_id"] for r in c.table}
    by_seg: dict = defaultdict(list)
    for r in qc:
        g = r.get("genome", "")
        if genomes.is_reference_id(g) or g.split("|")[0] not in ids:
            continue
        by_seg[r.get("segment") or g.split("|")[-1]].append(r)
    rows = []
    for seg in sorted(by_seg):
        rs = by_seg[seg]
        n = len(rs)
        comp = [D.num(r.get("completeness")) for r in rs]
        comp = [x for x in comp if x is not None]
        stt = Counter(str(r.get("status", "")).upper() for r in rs)
        v = {"NPass": sum(stt[s] for s in STATUS_PASS), "NPartial": sum(stt[s] for s in STATUS_PARTIAL), "NFail": n - sum(stt[s] for s in STATUS_PASS + STATUS_PARTIAL)}
        base = {"Segment": seg, "NGenomes": n, **v, "MedianCompleteness": round(statistics.median(comp), 4) if comp else None}
        if n < c.k:
            rows.append(_withheld_row(**{**base, "NGenomes": None, "NPass": None, "NPartial": None, "NFail": None, "MedianCompleteness": None}))
            c.withheld("GenomicSegmentSummary")
            continue
        hidden = _hide(v, c.k)
        sup = bool(hidden)
        for f in hidden:
            base[f] = None
        if hidden:
            c.withheld("GenomicSegmentSummary", len(hidden))
        rows.append(_row(**base, Suppressed=sup))
    return rows


def _period_place_label(c: Ctx, label_of):
    """{period: {place: {label: n}}} over sequenced samples with a collection month."""
    out: dict = defaultdict(lambda: defaultdict(Counter))
    for r in c.sequenced():
        m = c.month(r)
        lab = label_of(r)
        if not m or D.blank(lab):
            continue
        out[m][c.place(r)][str(lab).strip()] += 1
    return out


def lineage_by_period(c: Ctx):
    f = c.label_field
    data = _period_place_label(c, lambda r: r.get(f, ""))
    if not data:
        return c.skip("GenomicLineageByPeriod", "no collection months or no lineage / reference-group column in the sample table")
    rows = []
    for period in sorted(data):
        by_group = {p: dict(v) for p, v in data[period].items()}
        total = sum(sum(v.values()) for v in by_group.values())
        comp, any_hidden = D.compose(by_group, c.k)
        shown = 0
        for g in comp:
            shown += g["total"]
            for lab, n in sorted(g["parts"].items(), key=lambda t: (-t[1], t[0])):
                pooled = bool(g["pooled"]) or lab == "Other"
                rows.append(_row(Period=period, Place=g["group"], Label=lab, LabelIsLineage=c.curated, NGenomes=n, Pooled=pooled,
                                 Caveat="Sequenced samples only, not all cases." + ("" if c.curated else " Labels are nearest-reference groups, NOT lineages.")))
                if pooled:
                    c.pooled("GenomicLineageByPeriod")
        if total - shown > 0:
            rows.append(_withheld_row(Period=period, Place="Withheld", Label=None, LabelIsLineage=c.curated, NGenomes=None, Pooled=False,
                                      Caveat="A small remainder for this month was withheld."))
            c.withheld("GenomicLineageByPeriod")
    return _dedupe(rows, ("Period", "Place", "Label"))


def _dedupe(rows, key):
    """Merge rows that landed on one key (for example a pooled 'Other' next to a real 'Other'): sums counts, keeps the pooled flag."""
    out: dict = {}
    for r in rows:
        k = tuple(r.get(x) for x in key)
        if k in out:
            for f in ("NGenomes", "NSequenced", "NPassQc", "NSamples"):
                if f in r and r[f] is not None and out[k].get(f) is not None:
                    out[k][f] += r[f]
            out[k]["Pooled"] = out[k]["Pooled"] or r["Pooled"]
        else:
            out[k] = dict(r)
    return list(out.values())


def sequencing_by_period_place(c: Ctx):
    data: dict = defaultdict(lambda: defaultdict(lambda: [0, 0]))
    for r in c.sequenced():
        m = c.month(r)
        if not m:
            continue
        cell = data[m][c.place(r)]
        cell[0] += 1
        cell[1] += str(r.get("genome_status", "")).upper() in STATUS_PASS
    if not data:
        return c.skip("GenomicSequencingByPeriodPlace", "no collection months in the sample table")
    rows = []
    for period in sorted(data):
        by_group = {p: {"n": v[0]} for p, v in data[period].items()}
        comp, _ = D.compose(by_group, c.k)
        shown = 0
        kept_places = {g["group"] for g in comp if not g["pooled"]}
        for g in comp:
            shown += g["total"]
            if g["pooled"]:
                members = [p for p in data[period] if p not in kept_places]
                npass = sum(data[period][p][1] for p in members)
            else:
                npass = data[period][g["group"]][1]
            n = g["total"]
            hide_pass = (0 < npass < c.k) or (0 < n - npass < c.k)
            rows.append(_row(Period=period, Place=g["group"], NSequenced=n, NPassQc=None if hide_pass else npass, CasesReported=None,
                             Pooled=bool(g["pooled"]),
                             Caveat="CasesReported is filled by the SORMAS join; it is null in this payload." + (" NPassQc is withheld: the passing or failing genomes are fewer than k." if hide_pass else "")))
            if g["pooled"]:
                c.pooled("GenomicSequencingByPeriodPlace")
            if hide_pass:
                c.withheld("GenomicSequencingByPeriodPlace")
        total = sum(v[0] for v in data[period].values())
        if total - shown > 0:
            rows.append(_withheld_row(Period=period, Place="Withheld", NSequenced=None, NPassQc=None, CasesReported=None, Pooled=False,
                                      Caveat="A small remainder for this month was withheld."))
            c.withheld("GenomicSequencingByPeriodPlace")
    return rows


def completeness_by_period(c: Ctx):
    qc = c.R.tsv("05_genome_qc/consensus_qc.tsv")
    if not qc:
        return c.skip("GenomicCompletenessByPeriod", "no consensus_qc.tsv (05_genome_qc)")
    cut = D.num(c.R.params.get("complete_cutoff")) or COMPLETE_CUTOFF
    month = {r["sample_id"]: c.month(r) for r in c.table}
    data: dict = defaultdict(list)
    for r in qc:
        g = r.get("genome", "")
        s = g.split("|")[0]
        if genomes.is_reference_id(g) or not month.get(s):
            continue
        v = D.num(r.get("completeness"))
        if v is not None:
            data[(month[s], r.get("segment") or g.split("|")[-1])].append(v)
    if not data:
        return c.skip("GenomicCompletenessByPeriod", "no genomes with a collection month")
    rows = []
    for (period, seg), vs in sorted(data.items()):
        n = len(vs)
        done = sum(1 for v in vs if v >= cut)
        base = {"Period": period, "Segment": seg, "CompleteCutoff": cut, "Caveat": "Segments are reported separately. The cut-off is an operational default, not validated."}
        if n < c.k:
            rows.append(_withheld_row(**base, NGenomes=None, MedianCompleteness=None, ShareComplete=None))
            c.withheld("GenomicCompletenessByPeriod")
            continue
        hide = (0 < done < c.k) or (0 < n - done < c.k)
        rows.append(_row(**base, NGenomes=n, MedianCompleteness=round(statistics.median(vs), 4), ShareComplete=None if hide else round(done / n, 4), Suppressed=hide))
        if hide:
            c.withheld("GenomicCompletenessByPeriod")
    return rows


def qc_failure_reasons(c: Ctx):
    cnt = Counter(REASON.get(str(r.get("genome_status", "")).upper()) for r in c.sequenced() if str(r.get("genome_status", "")).upper() in REASON)
    if not cnt:
        return c.skip("GenomicQcFailureReasons", "no sequenced sample without a passing genome")
    kept, pooled, hidden = D.pool_small(dict(cnt), c.k)
    rows = [_row(Reason=k_, NSamples=n) for k_, n in sorted(kept.items(), key=lambda t: (-t[1], t[0]))]
    if pooled >= c.k:
        rows.append(_row(Reason="Other reasons", NSamples=pooled, Pooled=True))
        c.pooled("GenomicQcFailureReasons", len(hidden))
    elif pooled:
        rows.append(_withheld_row(Reason="Withheld", NSamples=None))
        c.withheld("GenomicQcFailureReasons")
    return rows


def _band(n: int) -> str:
    return "1" if n == 1 else "2" if n == 2 else "3-4" if n <= 4 else "5-9" if n <= 9 else "10+"


def cluster_summary(c: Ctx):
    rows_in = c.R.tsv("08_clusters/clusters_all.tsv")
    if not rows_in:
        return c.skip("GenomicClusterSummary", "no clusters_all.tsv (08_clusters)")
    ids = {r["sample_id"] for r in c.table}
    seg_clusters: dict = defaultdict(lambda: defaultdict(set))
    for r in rows_in:
        g = r.get("genome", "")
        if genomes.is_reference_id(g) or g.split("|")[0] not in ids:
            continue
        seg_clusters[g.split("|")[-1]][r.get("cluster", "")].add(g.split("|")[0])
    out = []
    for seg in sorted(seg_clusters):
        bands: dict = defaultdict(lambda: [0, 0])
        for members in seg_clusters[seg].values():
            b = bands[_band(len(members))]
            b[0] += len(members)
            b[1] += 1
        hidden = _hide({b: v[0] for b, v in bands.items()}, c.k)
        for b in ("1", "2", "3-4", "5-9", "10+"):
            if b not in bands:
                continue
            g, nc = bands[b]
            if b in hidden:
                out.append(_withheld_row(Segment=seg, SizeBand=b, NGenomes=None, NClusters=None, Caveat="Withheld: fewer than k genomes in this band (or pooled to protect a smaller one)."))
                c.withheld("GenomicClusterSummary")
            else:
                out.append(_row(Segment=seg, SizeBand=b, NGenomes=g, NClusters=nc, Caveat="A cluster is a SNP-distance group, not proof of a transmission chain."))
    return out


def _quarter(month: str) -> str:
    return D.period_of(month, "quarter")


def diversity_by_group(c: Ctx):
    rows = []
    for seg in c.R.segments:
        for r in c.R.tsv(f"15_evolution/diversity_{seg}/diversity_groups.tsv"):
            n = int(D.num(r.get("n")) or 0)
            base = {"Segment": seg, "GroupLabel": r.get("group", ""), "Caveat": "Exploratory; capture and sampling bias affect diversity."}
            if n < c.k:
                rows.append(_withheld_row(**base, NGenomes=None, PiPerSite=None, TajimasD=None))
                c.withheld("GenomicDiversityByGroup")
            else:
                rows.append(_row(**base, NGenomes=n, PiPerSite=D.num(r.get("pi_per_site")), TajimasD=D.num(r.get("tajima_d"))))
    return rows or c.skip("GenomicDiversityByGroup", "no diversity_groups.tsv (15_evolution)")


def rt_estimates(c: Ctx):
    rs = c.R.tsv("29_epi_models/rt.tsv")
    if not rs:
        return c.skip("GenomicRtEstimates", "no rt.tsv (29_epi_models; switch on --run_epi_models)")
    rows = []
    for r in rs:
        rt = D.num(r.get("rt_median"))
        we = str(r.get("window_end", ""))[:10]
        if rt is None or not re.match(r"^\d{4}-\d{2}-\d{2}$", we):
            continue
        basis = "case_counts" if "case" in str(r.get("basis", "")).lower() else "sample_table"
        rows.append(_row(Place=str(r.get("place") or "All"), WindowEnd=we, Rt=rt, RtLo95=D.num(r.get("rt_lo95")), RtHi95=D.num(r.get("rt_hi95")), Basis=basis,
                         Provisional=str(r.get("provisional", "")).lower() in ("1", "true", "yes"),
                         Caveat=("Rt from sequenced samples only; it is not incidence-based Rt. " if basis == "sample_table" else "") + "Exploratory; the serial interval is a setting, not an estimate."))
    return rows or c.skip("GenomicRtEstimates", "rt.tsv has no usable rows")


def phylogeography_transitions(c: Ctx):
    rows = []
    for seg in c.R.segments:
        tr = c.R.tsv(f"22_phylogeo/{seg}_phylogeo_transitions.tsv")
        sm = c.R.tsv(f"22_phylogeo/{seg}_phylogeo_summary.tsv")
        if not tr:
            continue
        tips: dict = {}
        if sm:
            for part in str(sm[0].get("tips_per_state", "")).split(";"):
                if "=" in part:
                    a, b = part.rsplit("=", 1)
                    tips[a] = int(D.num(b) or 0)
        if not tips:
            c.skip("GenomicPhylogeographyTransitions", f"segment {seg}: tips per place unknown, so small places cannot be checked")
            continue
        small = {p for p, n in tips.items() if n < c.k}
        pooled_tips = sum(tips[p] for p in small)
        merge = bool(small) and pooled_tips >= c.k
        agg: dict = defaultdict(float)
        flag: dict = defaultdict(bool)
        dropped = 0
        for r in tr:
            a, b, v = r.get("from", ""), r.get("to", ""), D.num(r.get("expected_changes"))
            if v is None:
                continue
            fa, fb = ("Other places" if a in small else a), ("Other places" if b in small else b)
            if (a in small or b in small) and not merge:
                dropped += 1
                continue
            agg[(fa, fb)] += v
            flag[(fa, fb)] = flag[(fa, fb)] or a in small or b in small
        for (a, b), v in sorted(agg.items()):
            rows.append(_row(Segment=seg, FromPlace=a, ToPlace=b, ExpectedChanges=round(v, 4), Pooled=flag[(a, b)],
                             Caveat="Describes the sequences sampled, not the route or direction of spread."))
            if flag[(a, b)]:
                c.pooled("GenomicPhylogeographyTransitions")
        if dropped:
            c.withheld("GenomicPhylogeographyTransitions", dropped)
    return rows or c.skip("GenomicPhylogeographyTransitions", "no 22_phylogeo output (switch on --run_phylogeo)")


def early_warning(c: Ctx):
    rs = c.R.tsv("29_epi_models/anomalies.tsv")
    if not rs:
        return c.skip("GenomicEarlyWarningSignals", "no anomalies.tsv (29_epi_models)")
    rows = []
    for r in rs:
        flagged = str(r.get("signal", "")).lower() in ("1", "true", "yes")
        ws = str(r.get("week_start", ""))[:10]
        if not flagged or not re.match(r"^\d{4}-\d{2}-\d{2}$", ws):
            continue
        obs = D.num(r.get("observed"))
        sup = obs is None or 0 < obs < c.k
        rows.append(_row(Place=str(r.get("place") or "All"), WeekStart=ws, Method=str(r.get("method") or ""),
                         Observed=None if sup else int(obs), UpperLimit=None if sup else D.num(r.get("upper_limit")), Signal=True, Suppressed=sup,
                         Caveat="A signal is a prompt to look, not an outbreak."))
        if sup:
            c.withheld("GenomicEarlyWarningSignals")
    return rows or c.skip("GenomicEarlyWarningSignals", "no flagged weeks")


def _age_band(v):
    a = D.num(v)
    if a is None or a < 0:
        return "Unknown"
    for lo, hi, name in AGE_BANDS:
        if lo <= a <= hi:
            return name
    return "Unknown"


def sequenced_demographics(c: Ctx):
    seq = c.sequenced()
    if not seq or not any(not D.blank(r.get("age")) or not D.blank(r.get("sex")) for r in seq):
        return c.skip("GenomicSequencedDemographics", "no age or sex in the sample table")
    by_group: dict = defaultdict(Counter)
    for r in seq:
        sx = str(r.get("sex", "")).strip().capitalize()
        by_group[_age_band(r.get("age"))][sx if sx in ("Male", "Female") else "Unknown"] += 1
    comp, _ = D.compose({a: dict(v) for a, v in by_group.items()}, c.k, other_group="Other age bands", other_cat="Other")
    rows, shown = [], 0
    for g in comp:
        shown += g["total"]
        for sx, n in sorted(g["parts"].items()):
            pooled = bool(g["pooled"]) or sx == "Other"
            rows.append(_row(AgeBand=g["group"], Sex=sx, NSequenced=n, Pooled=pooled, Caveat="Sequenced samples only."))
            if pooled:
                c.pooled("GenomicSequencedDemographics")
    if len(seq) - shown > 0:
        rows.append(_withheld_row(AgeBand="Withheld", Sex="Unknown", NSequenced=None, Caveat="A small remainder was withheld."))
        c.withheld("GenomicSequencedDemographics")
    return _dedupe(rows, ("AgeBand", "Sex"))


def field_coverage(c: Ctx):
    seq = c.sequenced()
    if not seq:
        return c.skip("GenomicMetadataCompleteness", "no sequenced samples")
    cols = set().union(*[set(r) for r in seq])
    if len(seq) < c.k:
        c.withheld("GenomicMetadataCompleteness")
        return [_withheld_row(Field="Withheld", NRecords=None, ShareFilled=None, Caveat="Fewer than k records.")]
    rows = []
    for f in FIELD_WHITELIST:
        if f in cols:
            filled = sum(not D.blank(r.get(f)) for r in seq)
            hide = (0 < filled < c.k) or (0 < len(seq) - filled < c.k)
            rows.append(_row(Field=f, NRecords=len(seq), ShareFilled=None if hide else round(filled / len(seq), 4), Suppressed=hide,
                             Caveat="Share of sequenced records with a value."))
            if hide:
                c.withheld("GenomicMetadataCompleteness")
    return rows


def pipeline_versions(c: Ctx):
    rows = []
    from .. import __version__
    rows.append(_row(Component="genosuv", Version=__version__, Kind="genosuv"))
    for line in c.R.versions():
        m = re.match(r"^genosuv_rev=(\S+)", line)
        if m:
            rows.append(_row(Component="genosuv_rev", Version=m.group(1), Kind="genosuv"))
            continue
        parts = line.split()
        if len(parts) >= 2 and re.match(r"^[A-Za-z0-9_.+-]+$", parts[0]):
            rows.append(_row(Component=parts[0], Version=parts[1], Kind="package"))
    for k_ in PARAM_WHITELIST:
        if k_ in c.R.params and c.R.params[k_] not in (None, ""):
            v = c.R.params[k_]
            if isinstance(v, (str, int, float, bool)) and "/" not in str(v) and "\\" not in str(v):
                rows.append(_row(Component=k_, Version=str(v), Kind="params"))
    return _dedupe(rows, ("Component",))


def catalog_rows(c: Ctx):
    from . import catalog
    cat = catalog.load()
    rows = []
    for r in cat["analytics"]:
        rows.append(_row(CatalogVersion=cat["catalog_version"], AnalyticId=r["id"], Title=r["title"], Domain=r["domain"], Audience=r["audience"],
                         Tier=r["tier"], Status=r["status"], Needs=r.get("needs") or None, FutureSupportNeeds=r.get("future_support_needs") or None, SormasFields=";".join(r.get("sormas_fields") or []) or None,
                         DavtTables=";".join(r.get("davt_tables") or []) or None, RefreshCadence=r["refresh"], Caveat=r.get("caveat") or None,
                         SinceVersion=r.get("since") or None, Family=r.get("family"), Question=r.get("question"), Definition=r.get("definition"), Grain=r.get("grain"),
                         RequiredTables=";".join(r.get("required_tables") or []) or None, RequiredColumns=";".join(r.get("required_columns") or []) or None,
                         MinimumN=r.get("minimum_n"), StatisticalMethod=r.get("statistical_method"), Assumptions=r.get("assumptions"), KnownBiases=r.get("known_biases"),
                         DisclosureRules=r.get("disclosure_rules"), RecommendedVisual=r.get("recommended_visual"), OwnerRole=r.get("owner_role"),
                         QaChecks=" | ".join(r.get("qa_checks") or []) or None, Pitfalls=" | ".join(r.get("pitfalls") or []) or None))
    for r in rows:
        r.pop("Suppressed"), r.pop("Pooled")
    return rows


def link_id_alerts(c: Ctx) -> list:
    """Alert text (never an error) when sequenced samples lack an EPID number or lab number. Counts only; the export carries on either way."""
    from .. import metadata
    seq = c.sequenced()
    if not seq:
        return []
    n = len(seq)
    n_e = sum(1 for r in seq if str(r.get("epid_number", "")).strip() or str(r.get("sormas_key", "")).strip())
    n_l = sum(1 for r in seq if str(r.get("lab_number", "")).strip())
    if n_e == n and n_l == n:
        return []
    return [f"{n_e} of {n} sequenced samples have an EPID number and {n_l} of {n} a lab number. " + metadata.LINK_IDS_WHY]


def _case_key(c: Ctx, r: dict) -> tuple:
    """(CaseKey, CaseKeyKind, Joinable) for one sample row: the EPID number when present (else the older sormas_key), else an anonymous label."""
    kind = str(c.R.params.get("sormas_key_kind") or "EpidNumber")
    kind = kind if kind in ("EpidNumber", "CaseId") else "EpidNumber"
    epid = str(r.get("epid_number", "")).strip()
    key, key_kind = (epid, "EpidNumber") if epid else (str(r.get("sormas_key", "")).strip(), kind)
    if key:
        return key, key_kind, True
    return c.R.labels(r["sample_id"]), "SampleRef", False


def case_results(c: Ctx):
    """RESTRICTED tier. Keyed to the EPID number (sample-table column `epid_number`, from the laboratory's sheet; else the older `sormas_key`) when present;
    otherwise to the anonymous sample label. LabNumber travels beside it, with the repeat-library flag, the Ct values and the sequencing month."""
    seq = c.sequenced()
    if not seq:
        return c.skip("GenomicCaseResults", "no sequenced samples")
    muts: dict = defaultdict(list)
    for m in c.R.tsv("10_gpc/gpc_mutations.tsv"):
        if m.get("type", "sub") == "sub" and m.get("ref") and m.get("alt"):
            muts[m["sample"]].append(f"{m['ref']}{m['pos']}{m['alt']}")
    n_lib = Counter(str(r.get("lab_id", "")).strip() for r in seq if str(r.get("lab_id", "")).strip())
    from . import builders_v15 as V
    tips = V.tree_tip_ids(c)
    rows, used = [], set()
    for r in seq:
        if str(r.get("is_primary_library", "")).strip() in ("0", "False", "false"):
            continue                                   # a repeat library of a case already counted: NLibraries on the primary row says so
        key, key_kind, joinable = _case_key(c, r)
        if joinable and key in used:                   # the same EPID number on two different cases is a typing error: never merge them, never lose one
            key, key_kind, joinable = c.R.labels(r["sample_id"]), "SampleRef", False
        used.add(key)
        lab_no = str(r.get("lab_number", "")).strip() or None
        lab = str(r.get("lab_id", "")).strip()
        prim = str(r.get("is_primary_library", "")).strip()
        rows.append({"CaseKey": key, "CaseKeyKind": key_kind, "Joinable": joinable, "LabNumber": lab_no,
                     "IsPrimaryLibrary": (prim not in ("0", "False", "false")) if prim != "" else None,
                     "NLibraries": n_lib.get(lab) if lab else None,
                     "CtGpc": D.num(r.get("ct_gpc")), "CtL": D.num(r.get("ct_l")),
                     "SequencingMonth": D.month_of(r.get("sequencing_date", "")) or None,
                     "GenomeStatus": str(r.get("genome_status", "")).upper() or "NO_GENOME", "CompletenessS": D.num(r.get("completeness_S")),
                     "CompletenessL": D.num(r.get("completeness_L")), "CompletenessPrimary": D.num(r.get("completeness_primary")),
                     "Lineage": (r.get("lineage") or None) if c.curated and not D.blank(r.get("lineage")) else None,
                     "RefGroup": r.get("ref_group") if not D.blank(r.get("ref_group")) else None,
                     "NextcladeClade": r.get("nextclade_clade") if not D.blank(r.get("nextclade_clade")) else None,
                     "ClusterLabel": r.get("cluster") if not D.blank(r.get("cluster")) else None,
                     "GpcVariants": ";".join(sorted(set(muts.get(r["sample_id"], [])))) or None, "CollectionMonth": c.month(r),
                     "SequencingLab": str(r.get("sequencing_lab", "")).strip() or None, "ReferralLab": str(r.get("referral_lab", "")).strip() or None,
                     "ExtractionBatch": V._opaque(r.get("batch")), "SequencingRun": V._opaque(r.get("sequencing_run")),
                     "TreeTipId": tips.get(str(r["sample_id"]))})
    return rows


def link_coverage(c: Ctx):
    """PUBLIC. Link-identifier coverage by month and place. The gate for case-linked analyses; counts only, never a value."""
    seq = [r for r in c.sequenced() if c.month(r)]
    if not seq:
        return c.skip("GenomicLinkCoverage", "no sequenced samples with a collection month")
    has_cols = any("epid_number" in r or "lab_number" in r or "sormas_key" in r for r in seq)
    if not has_cols:
        return c.skip("GenomicLinkCoverage", "the sample table has no EPID number or lab number column (ask the laboratory to add them)")
    data: dict = defaultdict(lambda: defaultdict(lambda: [0, 0, 0]))
    for r in seq:
        cell = data[c.month(r)][c.place(r)]
        cell[0] += 1
        cell[1] += bool(str(r.get("epid_number", "")).strip() or str(r.get("sormas_key", "")).strip())
        cell[2] += bool(str(r.get("lab_number", "")).strip())
    rows = []
    for period in sorted(data):
        by_group = {p: {"n": v[0]} for p, v in data[period].items()}
        comp, _ = D.compose(by_group, c.k)
        kept = {g["group"] for g in comp if not g["pooled"]}
        shown = 0
        for g in comp:
            shown += g["total"]
            members = [g["group"]] if not g["pooled"] else [p for p in data[period] if p not in kept]
            n = g["total"]
            ne = sum(data[period][p][1] for p in members)
            nl = sum(data[period][p][2] for p in members)

            def hide(x):
                return (0 < x < c.k) or (0 < n - x < c.k)
            he, hl = hide(ne), hide(nl)
            cav = "Share the laboratory supplied, not the share matched to a SORMAS case." + (" A with or without count below k is withheld." if he or hl else "")
            rows.append(_row(Period=period, Place=g["group"], NSequenced=n, NWithEpid=None if he else ne, NWithLabNumber=None if hl else nl,
                             Pooled=bool(g["pooled"]), Caveat=cav))
            if g["pooled"]:
                c.pooled("GenomicLinkCoverage")
            if he or hl:
                c.withheld("GenomicLinkCoverage")
        total = sum(v[0] for v in data[period].values())
        if total - shown > 0:
            rows.append(_withheld_row(Period=period, Place="Withheld", NSequenced=None, NWithEpid=None, NWithLabNumber=None, Pooled=False,
                                      Caveat="A small remainder for this month was withheld."))
            c.withheld("GenomicLinkCoverage")
    return _dedupe(rows, ("Period", "Place"))


def _link_settings(c: Ctx):
    try:
        rate = float(c.R.params.get("link_rate") or 0)
    except (TypeError, ValueError):
        rate = 0.0
    try:
        slack = float(c.R.params.get("link_slack_days") if c.R.params.get("link_slack_days") not in (None, "") else 30.0)
    except (TypeError, ValueError):
        slack = 30.0
    return rate, slack


def _link_assessments(c: Ctx):
    """[(segment, result)] of linkage.assess for each segment alignment, or [] with a skip reason. The substitution rate is pathogen-specific and has
    no default: set `link_rate` (substitutions per site per year) and optionally `link_slack_days` in the run parameters."""
    from .. import genomes, linkage, seqio
    rate, slack = _link_settings(c)
    if rate <= 0:
        return []
    when = {r["sample_id"]: str(r.get("collection_date", "")) for r in c.sequenced()}
    out = []
    for seg in c.R.segments:
        p = c.R.path(f"07_phylo/{seg}.aln.fasta")
        if not p.is_file():
            continue
        aln = {k: v for k, v in seqio.read_fasta(str(p)).items() if not genomes.is_reference_id(k) and k.split("|")[0] in when}
        if len(aln) < 3:
            continue
        keys = sorted(aln)
        if len(keys) > 1500:
            keys = keys[::-(-len(keys) // 1500)]
        res = linkage.assess({k: aln[k] for k in keys}, {k: when[k.split("|")[0]] for k in keys}, rate, slack)
        if res.get("status") == "ok":
            out.append((seg, res))
    return out


def cluster_rule_summary(c: Ctx):
    """PUBLIC. Counts of pairs by verdict. Needs `link_rate` in the run parameters (no default: the rate is pathogen-specific)."""
    rate, slack = _link_settings(c)
    if rate <= 0:
        return c.skip("GenomicClusterRuleSummary", "no link_rate in the run parameters (substitutions per site per year; pathogen-specific, no default)")
    rows = []
    for seg, res in _link_assessments(c):
        s = res["summary"]
        if s["samples"] < c.k:
            rows.append(_withheld_row(Segment=seg, NSamples=None, NPairsTested=None, NRuledOut=None, NSupported=None, NUninformative=None, NCloserThanClock=None,
                                      RatePerSitePerYear=rate, SlackDays=slack, MedianPairSnps=None, Caveat="Fewer than k genomes."))
            c.withheld("GenomicClusterRuleSummary")
            continue
        def pc(x):
            return None if 0 < x < c.k else x
        vals = {"NSupported": pc(s["supported"]), "NCloserThanClock": pc(s["closer_than_clock"]), "NUninformative": pc(s["compatible_uninformative"]),
                "NRuledOut": pc(s["ruled_out"])}
        hidden = sum(1 for v, raw in zip(vals.values(), (s["supported"], s["closer_than_clock"], s["compatible_uninformative"], s["ruled_out"])) if v is None and raw)
        rows.append(_row(Segment=seg, NSamples=s["samples"], NPairsTested=s["pairs_tested"], **vals, RatePerSitePerYear=rate, SlackDays=slack,
                         MedianPairSnps=s["median_pair_snps"],
                         Caveat="The rate and slack are settings, not findings. Supported is not proven." + (" A pair count below k is withheld." if hidden else "")))
        if hidden:
            c.withheld("GenomicClusterRuleSummary", hidden)
    return rows or c.skip("GenomicClusterRuleSummary", "no segment alignment with at least 3 dated genomes")


CONTACT_NOTE = ("not available until a SORMAS contact extract is supplied (catalog status future_support; contact field names in docs/davt_sormas_extract.sql are placeholders)")


def cluster_concordance_summary(c: Ctx):
    """RESERVED (public tier). Needs contact-link data, which SORMAS does not provide yet. Returns no rows and records why."""
    return c.skip("GenomicClusterConcordanceSummary", CONTACT_NOTE)


PAIR_MAX_SNPS, PAIR_MAX_DAYS, PAIR_MAX_ROWS, PAIR_MAX_GENOMES = 10, 180, 20000, 1500


def _num_param(c: Ctx, name: str, default: float) -> float:
    try:
        v = c.R.params.get(name)
        return float(v) if v not in (None, "") else float(default)
    except (TypeError, ValueError):
        return float(default)


def contact_link_concordance(c: Ctx):
    """RESTRICTED. Pairs of cases whose genomes are plausibly close, for DAVT to compare with contact data (ContactLinked stays null until SORMAS contact
    data is supplied). Both cases must carry an EPID number (a SampleRef pair cannot be linked and is not sent). Settings, in the run parameters:
    pair_max_snps (default 10), pair_max_days (default 180). Not every pair: at most 20000, the closest first."""
    from .. import distances, seqio
    max_snps, max_days = _num_param(c, "pair_max_snps", PAIR_MAX_SNPS), _num_param(c, "pair_max_days", PAIR_MAX_DAYS)
    by_sample = {r["sample_id"]: r for r in c.sequenced()}
    keyed = {}
    for sid, r in by_sample.items():
        if str(r.get("is_primary_library", "")).strip() in ("0", "False", "false"):
            continue
        key, kind, joinable = _case_key(c, r)
        if joinable:
            keyed[sid] = (key, kind, r.get("collection_date", ""))
    if len(keyed) < 2:
        return c.skip("GenomicContactLinkConcordance", "fewer than two sequenced cases with an EPID number: nothing to pair (ask the laboratory for EPID numbers)")
    from ..core.dates import iso_date
    rows, seen = [], set()
    for seg in c.R.segments:
        p = c.R.path(f"07_phylo/{seg}.aln.fasta")
        if not p.is_file():
            continue
        aln = {k: v for k, v in seqio.read_fasta(str(p)).items() if not genomes.is_reference_id(k) and k.split("|")[0] in keyed}
        if len(aln) < 2:
            continue
        keys = sorted(aln)
        if len(keys) > PAIR_MAX_GENOMES:
            keys = keys[::-(-len(keys) // PAIR_MAX_GENOMES)]
        ids, diff, compared = distances.matrices(aln, keys)
        when = [iso_date(keyed[i.split("|")[0]][2]) for i in ids]
        n = len(ids)
        found = []
        for a_ in range(n):
            for b_ in range(a_ + 1, n):
                if compared[a_, b_] <= 0 or diff[a_, b_] > max_snps or when[a_] is None or when[b_] is None:
                    continue
                days = abs((when[a_] - when[b_]).days)
                if days > max_days:
                    continue
                ka, kinda, _ = keyed[ids[a_].split("|")[0]]
                kb, kindb, _ = keyed[ids[b_].split("|")[0]]
                if ka == kb or kinda != kindb:
                    continue
                x, y = sorted([ka, kb])
                if (seg, x, y) in seen:
                    continue
                seen.add((seg, x, y))
                found.append((int(diff[a_, b_]), days, seg, x, y, kinda))
        found.sort()
        for snps, days, sg, x, y, kind in found[:PAIR_MAX_ROWS]:
            rows.append({"PairKeyA": x, "PairKeyB": y, "PairKeyKind": kind, "Segment": sg, "SnpDistance": snps, "DaysApart": days,
                         "ContactLinked": None, "ContactCategory": None})
        if len(found) > PAIR_MAX_ROWS:
            c.skip("GenomicContactLinkConcordance (note)", f"segment {seg}: {len(found)} close pairs, the closest {PAIR_MAX_ROWS} were sent")
    if not rows:
        return c.skip("GenomicContactLinkConcordance", f"no pair within {max_snps:g} SNPs and {max_days:g} days")
    return rows


# ---------------------------------------------------------------- assembly
PUBLIC_BUILDERS = [("GenomicRunSummary", run_summary), ("GenomicSegmentSummary", segment_summary), ("GenomicLineageByPeriod", lineage_by_period),
                   ("GenomicSequencingByPeriodPlace", sequencing_by_period_place), ("GenomicCompletenessByPeriod", completeness_by_period),
                   ("GenomicQcFailureReasons", qc_failure_reasons), ("GenomicClusterSummary", cluster_summary),
                   ("GenomicDiversityByGroup", diversity_by_group),
                   ("GenomicRtEstimates", rt_estimates), ("GenomicPhylogeographyTransitions", phylogeography_transitions),
                   ("GenomicEarlyWarningSignals", early_warning), ("GenomicSequencedDemographics", sequenced_demographics),
                   ("GenomicMetadataCompleteness", field_coverage), ("GenomicPipelineVersions", pipeline_versions), ("GenomicCatalog", catalog_rows), ("GenomicClusterConcordanceSummary", cluster_concordance_summary)]


def _ext_builders():
    from . import builders_ext as X
    return [("GenomicDimPlace", X.dim_place), ("GenomicDimDate", X.dim_date), ("GenomicDimLineage", X.dim_lineage), ("GenomicDimSegment", X.dim_segment),
            ("GenomicDimLab", X.dim_lab), ("GenomicDimAssay", X.dim_assay), ("GenomicLineageByWeekPlace", X.lineage_by_week_place), ("GenomicSampleFunnel", X.sample_funnel),
            ("GenomicTurnaroundStages", X.turnaround_stages), ("GenomicCtBandByLineage", X.ct_band_by_lineage), ("GenomicAgeSexBandByLineage", X.age_sex_band_by_lineage),
            ("GenomicOutcomeByLineage", X.outcome_by_lineage), ("GenomicVariantFrequencyByPeriod", X.variant_frequency), ("GenomicSnpDistanceDistribution", X.snp_distance_distribution),
            ("GenomicGrowthRates", X.growth_rates), ("GenomicDivergenceFromReference", X.divergence_from_reference), ("GenomicDepthBands", X.depth_bands),
            ("GenomicAssayMismatchSummary", X.assay_mismatch_summary), ("GenomicNegativesAuditSummary", X.negatives_audit_summary),
            ("GenomicEvolutionScreenSummary", X.evolution_screen_summary), ("GenomicTmrcaSkygrid", X.tmrca_skygrid),
            ("GenomicVariantByLineage", X.variant_by_lineage), ("GenomicResistanceMarkerSummary", X.resistance_marker_summary),
            ("GenomicLinkCoverage", link_coverage), ("GenomicClusterRuleSummary", cluster_rule_summary), ("GenomicLineageNational", X.lineage_national), ("GenomicVariantByLineagePeriod", X.variant_by_lineage_period), ("GenomicLineageDistance", X.lineage_distance)] + _v15()


def _v15():
    from . import builders_v15 as V
    return list(V.BUILDERS)


def build_public(c: Ctx) -> dict:
    """{table: rows} for every public table whose inputs exist; c.skipped lists the others. The quality checks and the suppression report come last."""
    from . import builders_ext as X
    out = {}
    for name, fn in PUBLIC_BUILDERS + _ext_builders():
        try:
            rows = fn(c)
        except Exception as e:                      # one broken input must not take the whole payload down
            c.skip(name, f"could not be built ({type(e).__name__})")
            rows = None
        if rows:
            out[name] = rows
    try:
        out["GenomicDataQualityChecks"] = X.quality_checks(c, out)
    except Exception as e:
        c.skip("GenomicDataQualityChecks", f"could not be built ({type(e).__name__})")
    rep = [{"TableName": t, "Rule": "small cells pooled or withheld (k-anonymity)", "NCellsPooled": a, "NCellsSuppressed": b, "KAnonymity": c.k}
           for t, (a, b) in sorted(c.report.items())]
    if not rep:
        rep = [{"TableName": "(all tables)", "Rule": "no small cells were found", "NCellsPooled": 0, "NCellsSuppressed": 0, "KAnonymity": c.k}]
    out["GenomicSuppressionReport"] = rep
    return out


def build_restricted(c: Ctx) -> dict:
    out = {}
    for name, fn in (("GenomicCaseResults", case_results), ("GenomicContactLinkConcordance", contact_link_concordance)):
        rows = fn(c)
        if rows:
            out[name] = rows
    return out
