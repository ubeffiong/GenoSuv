"""Consensus-genome QC, k-mer lineage screening, SNP distances and clustering."""
from __future__ import annotations

import re
from itertools import combinations

from . import pathogens
from .seqio import kmers

# Lassa defaults, kept for code that imports them. The values used are those of the active pathogen profile
# (genosuv.pathogens), which is Lassa unless another is chosen.
EXPECTED_LEN = {"S": 3400, "L": 7200}
PASS_FRAC, PARTIAL_FRAC = 0.90, 0.70


def detect_segment(gid: str, seq: str) -> str:
    """The segment a genome belongs to, from its id or length, according to the active pathogen profile."""
    return pathogens.active().detect_segment(gid, seq)


def called_span(seq: str) -> tuple:
    """(first, last) index of the called bases (A, C, G, T), or None when nothing is called."""
    first = next((i for i, c in enumerate(seq) if c in "ACGT"), None)
    if first is None:
        return None
    last = len(seq) - 1 - next(i for i, c in enumerate(reversed(seq)) if c in "ACGT")
    return first, last


def region_only(seq: str, prof) -> dict | None:
    """Is this a sample that covers one surveillance target region and little else?

    Some surveillance sequences only a short region (measles N450, poliovirus VP1, the HIV-1 pol region). Mapped to a whole-genome
    reference such a sample is almost all N, so a whole-genome completeness calls it FAIL even when it is exactly what the protocol
    asked for. A sample counts as REGION_ONLY when ALL of these hold: the organism's profile lists target regions; the called
    bases lie inside one window no larger than 1.35 times the largest region; that window is at least 90 percent called;
    and it holds at least 80 percent of the smallest region's length. No coordinates are needed, so it does not depend on which
    reference the sample was mapped to. Returns {'region', 'span', 'completeness', 'start', 'end'} or None."""
    regs = prof.target_regions
    if not regs:
        return None
    sp = called_span(seq)
    if sp is None:
        return None
    first, last = sp
    span = last - first + 1
    called = sum(1 for c in seq[first:last + 1] if c in "ACGT")
    biggest = max(r["approx_length"] for r in regs)
    smallest = min(r["approx_length"] for r in regs)
    if span > 1.35 * biggest or called < 0.8 * smallest or called / span < prof.pass_frac:
        return None
    return {"region": prof.region_for_span(span)["name"], "span": span, "completeness": called / span, "start": first, "end": last}


def _qc_note(reg, expected_length) -> str:
    if reg:
        return (f"covers only the {reg['region']} target region ({reg['span']} bases, {reg['completeness']:.0%} called): "
                "scored as a region, not as a genome")
    if expected_length:
        return ("completeness is called_bases/expected_segment_length; expected lengths are "
                "approximate defaults, override with --expected-length")
    return ("no expected length is known for this pathogen profile: completeness is the called share of "
            "the sequence supplied, not of a full genome")


def consensus_qc(genomes: dict, expected: dict | None = None, pass_frac: float | None = None, partial_frac: float | None = None) -> list:
    """`pass_frac` / `partial_frac` override the pathogen profile's completeness cut-offs (PASS at or above the first, PARTIAL at or above the second,
    FAIL below it). Left out, the profile's own values are used."""
    prof = pathogens.active()
    expected = expected or prof.expected_lengths()
    pass_f = prof.pass_frac if pass_frac is None else float(pass_frac)
    partial_f = prof.partial_frac if partial_frac is None else float(partial_frac)
    if partial_f > pass_f:
        raise ValueError(f"the PARTIAL cut-off ({partial_f:g}) cannot be higher than the PASS cut-off ({pass_f:g})")
    rows = []
    for gid, seq in genomes.items():
        seg = detect_segment(gid, seq)
        n = len(seq)
        called = sum(1 for c in seq if c in "ACGT")
        amb = sum(1 for c in seq if c not in "ACGTN-")
        nn = sum(1 for c in seq if c in "N-")
        exp = expected.get(seg, n) or n
        comp = min(called / exp, 1.0)          # a longer-than-reference assembly is not >100% complete
        status = "PASS" if comp >= pass_f else "PARTIAL" if comp >= partial_f else "FAIL"
        reg = region_only(seq, prof) if status == "FAIL" else None
        if reg:
            status = "REGION_ONLY"
        rows.append({"genome": gid, "segment": seg, "length": n, "called_bases": called, "n_bases": nn,
                     "ambiguous_bases": amb, "completeness": round(comp, 4), "expected_length": exp,
                     "status": status,
                     "region_completeness": round(reg["completeness"], 4) if reg else "", "target_region": reg["region"] if reg else "",
                     "region_span": reg["span"] if reg else "", "region_start": reg["start"] + 1 if reg else "", "region_end": reg["end"] + 1 if reg else "",
                     "note": _qc_note(reg, expected.get(seg))})
    return rows


def segment_presence(qc_rows: list) -> list:
    """Per sample: which segments are present at all.

    An absent segment is a result, not a blank: a sample with an S genome and no L row is
    reported as MISSING_L, so 'completeness_L' being empty cannot be read as 'not assessed'."""
    by: dict = {}
    for r in qc_rows:
        sid = str(r.get("genome", "")).split("|")[0]
        by.setdefault(sid, {})[str(r.get("segment", "")).upper()] = r
    out = []
    for sid, segs in sorted(by.items()):
        ids_ = pathogens.active().segment_ids
        present = [s for s in ids_ if s in segs]
        missing = [s for s in ids_ if s not in segs]
        whole = "BOTH_SEGMENTS" if len(ids_) == 2 else "ALL_SEGMENTS"
        out.append({"sample_id": sid, "segments_present": ",".join(present) or "none",
                    "segments_missing": ",".join(missing),
                    "status": whole if not missing else f"MISSING_{'_'.join(missing)}"})
    return out


# A curated LASV lineage designation looks like a roman numeral I-VII (optionally "lineage II"). Other organisms
# have their own scheme in their profile (or none, in which case nothing counts as curated).
CURATED_LINEAGE = re.compile(r"^(?:LINEAGE[\s_-]*)?(VII|VI|IV|V|III|II|I)$", re.IGNORECASE)


def is_curated_lineage(label: str) -> bool:
    return pathogens.active().is_curated_lineage(label)


def row_completeness(row: dict) -> float:
    """The best per-segment completeness in a sample-table row (0 when none), whatever the pathogen's segments are."""
    best = 0.0
    for k, v in row.items():
        if k.startswith("completeness_") and k != "completeness_primary":
            try:
                best = max(best, float(v))
            except (TypeError, ValueError):
                pass
    return best


def panel_is_curated(refs: dict) -> bool:
    """True only when EVERY reference in the panel carries a curated lineage label (I-VII).

    One rule for the whole toolkit. A panel of group labels (SG3, LG7) is not curated, an empty
    panel is not curated, and a panel whose ids have no label field is not curated: `all([])`
    is True in Python, which once made a label-less panel look curated."""
    if not refs:
        return False
    return all(len(rid.split("|")) > 1 and is_curated_lineage(rid.split("|")[1]) for rid in refs)


LINEAGE_MIN_COMPLETENESS = 0.70   # below this a nearest-reference label is not reported at all


def lineage_screen(genomes: dict, refs: dict, k: int = 13, divergent_below: float = 0.25,
                   completeness: dict | None = None,
                   min_completeness: float = LINEAGE_MIN_COMPLETENESS) -> list:
    """Alignment-free nearest-reference screen.

    refs: id -> sequence, id format 'accession|label|segment'.

    The second field of a reference id is only a *lineage* when it carries a curated designation
    (I-VII). Panels built by clustering carry data-driven group labels (G1, G3, ...), which are
    NOT lineages; those are reported as `ref_group` and `lineage` is left empty, so nothing
    downstream can present a clustering artefact as a lineage assignment. Authoritative calls
    come from Nextclade/CLASV.

    `completeness` maps genome id -> completeness fraction (from consensus_qc). Genomes below
    `min_completeness` get no label: a 11%-complete genome has no meaningful nearest reference."""
    ref_info = {}
    for rid, rs in refs.items():
        parts = rid.split("|")
        ref_info[rid] = {"lineage": parts[1] if len(parts) > 1 else "?",
                         "segment": parts[2].upper() if len(parts) > 2 else "?", "k": kmers(rs, k)}
    curated = panel_is_curated(refs)
    label_source = "curated_lineage_panel" if curated else "panel_group_labels(not_lineages)"
    comp_by = {str(g): v for g, v in (completeness or {}).items()}

    def row(gid, seg, group, **kw):
        base = {"genome": gid, "segment": seg, "ref_group": group,
                "lineage": group if curated else "", "label_source": label_source,
                "best_ref": "", "containment": "", "runner_up_group": "", "margin": "", "flag": ""}
        base.update(kw)
        return base

    out = []
    for gid, seq in genomes.items():
        seg = detect_segment(gid, seq)
        comp = comp_by.get(gid, comp_by.get(gid.split("|")[0]))
        if comp is not None and float(comp) < min_completeness:
            out.append(row(gid, seg, "", lineage="",
                           flag=f"not_called:completeness_{float(comp):.2f}_below_{min_completeness:g}"))
            continue
        gk = kmers(seq, k)
        scores = []
        for rid, info in ref_info.items():
            if info["segment"] not in (seg, "?") or not info["k"] or not gk:
                continue
            inter = len(gk & info["k"])
            scores.append((inter / min(len(gk), len(info["k"])), rid))
        scores.sort(reverse=True)
        if not scores:
            out.append(row(gid, seg, "", lineage="", flag="no_reference"))
            continue
        best = scores[0]
        bl = ref_info[best[1]]["lineage"]
        ru = next((s for s in scores[1:] if ref_info[s[1]]["lineage"] != bl), None)
        flag = []
        if best[0] < divergent_below:
            flag.append("divergent")
        if ru and best[0] - ru[0] < 0.05:
            flag.append("ambiguous_group")
        if not curated:
            flag.append("uncurated_panel_labels:not_a_lineage_call")
        out.append(row(gid, seg, bl, best_ref=best[1], containment=round(best[0], 4),
                       runner_up_group=ref_info[ru[1]]["lineage"] if ru else "",
                       margin=round(best[0] - ru[0], 4) if ru else "",
                       flag=";".join(flag) or "ok"))
    return out


def snp_distance(a: str, b: str) -> tuple:
    """Pairwise differences over positions where both are unambiguous ACGT. Returns (snps, compared)."""
    d = c = 0
    for x, y in zip(a, b):
        if x in "ACGT" and y in "ACGT":
            c += 1
            if x != y:
                d += 1
    return d, c


MIN_OVERLAP_FRACTION = 0.5   # pairs compared over less than this share of the alignment are not usable


def distance_matrix(aln: dict, min_overlap_fraction: float = MIN_OVERLAP_FRACTION) -> list:
    """Pairwise SNP distances with an explicit overlap requirement.

    Two N-heavy genomes can share only a handful of called sites; without a minimum overlap
    they look identical and chain whole clusters together. Such pairs are reported with
    usable=0 and are ignored by `cluster`."""
    ids = list(aln)
    L = {len(s) for s in aln.values()}
    if len(L) != 1:
        raise ValueError("sequences are not aligned (unequal lengths)")
    aln_len = L.pop()
    need = int(min_overlap_fraction * aln_len)
    try:
        from .distances import snp_pairs           # vectorised, identical semantics
        return snp_pairs(aln, ids, min_overlap_fraction)
    except ImportError:
        pass
    rows = []
    for a, b in combinations(ids, 2):
        d, c = snp_distance(aln[a], aln[b])
        rows.append({"a": a, "b": b, "snps": d, "compared": c, "alignment_length": aln_len,
                     "overlap_fraction": round(c / aln_len, 4) if aln_len else "",
                     "usable": int(c >= need and c > 0),
                     "pdist": round(d / c, 6) if c else ""})
    return rows


def cluster(ids: list, pairs: list, max_snps: int, exclude: set | None = None) -> dict:
    """Single-linkage clusters at <= max_snps (union-find). Returns id -> cluster label.

    `exclude` (e.g. reference tips) are kept out of the clustering entirely: a reference in a
    cluster would make an outbreak cluster out of two samples that merely resemble GenBank."""
    exclude = exclude or set()
    ids = [i for i in ids if i not in exclude]
    parent = {i: i for i in ids}

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for p in pairs:
        if p["a"] in exclude or p["b"] in exclude or p["a"] not in parent or p["b"] not in parent:
            continue
        if int(p.get("usable", 1 if p["compared"] else 0)) and p["snps"] <= max_snps:
            parent[find(p["a"])] = find(p["b"])
    groups: dict = {}
    for i in ids:
        groups.setdefault(find(i), []).append(i)
    ordered = sorted(groups.values(), key=lambda g: (-len(g), g[0]))
    label = {}
    for n, g in enumerate(ordered, 1):
        for i in g:
            label[i] = f"C{n:03d}" if len(g) > 1 else "singleton"
    return label


def epi_linked_pairs(pairs: list, meta_by_id: dict, max_snps: int, max_days: int = 60) -> list:
    """Genetically close pairs with temporal/spatial context (hypothesis-generating)."""
    import datetime as dt
    out = []
    for p in pairs:
        if not int(p.get("usable", 1 if p["compared"] else 0)) or p["snps"] > max_snps:
            continue
        ma, mb = meta_by_id.get(p["a"], {}), meta_by_id.get(p["b"], {})

        def d(m):
            s = m.get("onset_date") or m.get("collection_date")
            return dt.date.fromisoformat(s) if s else None

        da, db = d(ma), d(mb)
        days = abs((da - db).days) if da and db else ""
        out.append({"a": p["a"], "b": p["b"], "snps": p["snps"], "days_apart": days,
                    "same_lga": int(bool(ma.get("lga")) and ma.get("lga") == mb.get("lga")),
                    "same_state": int(bool(ma.get("state")) and ma.get("state") == mb.get("state")),
                    "temporally_close": int(days != "" and days <= max_days)})
    return out


def is_reference_id(gid: str) -> bool:
    """True for reference-panel ids ('accession|label|segment'); sample ids are 'sample|segment'."""
    return str(gid).count("|") >= 2


def split_samples_refs(ids) -> tuple:
    """(sample_ids, reference_ids) for an alignment or genome dict."""
    ids = list(ids)
    return [i for i in ids if not is_reference_id(i)], [i for i in ids if is_reference_id(i)]
