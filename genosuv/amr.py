"""Antiviral drug-target screen: which residues of a drug target can be read in each genome, and what is there.

Pure functions, no file reading and no workflow knowledge, so every rule below is unit-testable
(`tests/test_amr.py`). `genosuv/cli_amr.py` does the input and output.

The rules this module exists to enforce:

* **Unknown is not reference.** A residue that could not be read is `uncallable` and leaves the denominator
  altogether. It is never counted as the reference residue. This is the mistake that would turn missing data
  into a reassuring result, so it has its own tests.
* **Nothing is invented.** Markers, positions and regions come from the user's tables
  (`genosuv.amr_inputs`); this module screens for what it was given and reports what it could not read.
* **Variation is not resistance.** The output says `variant`, never "resistant": a phenotype exists only when
  the user supplies a sourced phenotype table, and even then it belongs to the variant, not to a patient.

    result = screen(samples, targets, markers, ref_proteins, regions=regions, min_identity=0.6)
    result["sites"]     # per sample x marker: state, residue, codon, reason
    result["funnel"]    # per target: samples -> segment present -> gene found -> callable, with the reasons
    result["regions"]   # per site inside a region: callable n, substitutions seen, entropy (aggregate, no samples)
    result["tracks"]    # one row per screened residue: how many genomes could read it and how varied it is (aggregate)
"""
from __future__ import annotations

import math
from collections import Counter, defaultdict

from . import gpc
from .seqio import CODON

IUPAC = {"A": "A", "C": "C", "G": "G", "T": "T", "U": "T", "R": "AG", "Y": "CT", "S": "CG", "W": "AT",
         "K": "GT", "M": "AC", "B": "CGT", "D": "AGT", "H": "ACT", "V": "ACG", "N": "ACGT"}
CALLED = ("reference", "variant", "marker_alt", "other_variant", "deletion")
GENE_STATES = ("found", "not_found", "no_sequence", "frameshift")
MIN_REGION_GENOMES = 10


def codon_residues(codon: str, limit: int = 16) -> set:
    """Every amino acid an ambiguous codon can encode. An empty set means it cannot be resolved at all."""
    codon = (codon or "").upper().replace("U", "T")
    if len(codon) != 3:
        return set()
    options = [IUPAC.get(b, "") for b in codon]
    if not all(options):
        return set()
    if options[0] and len(options[0]) * len(options[1]) * len(options[2]) > limit:
        return set()                                              # too ambiguous to resolve: treated as unreadable
    out = set()
    for a in options[0]:
        for b in options[1]:
            for c in options[2]:
                aa = CODON.get(a + b + c)
                if aa is None:
                    return set()
                out.add(aa)
    return out


def _usable(seq: str) -> bool:
    s = (seq or "").upper()
    return bool(s) and any(b in "ACGT" for b in s)


def extract_orf(segment_seq: str, ref_protein: str, min_identity: float = 0.6) -> dict:
    """The drug target's ORF in one genome: {'state', 'protein', 'cds', 'strand', 'identity', 'nt_start', 'nt_end'}.

    `state` is one of GENE_STATES. Identity is measured on the global protein alignment, not on k-mers, so a
    partly assembled gene is judged on what aligned."""
    if not _usable(segment_seq):
        return {"state": "no_sequence", "protein": "", "cds": "", "identity": None}
    hit = gpc.extract_gpc(segment_seq.upper(), ref_protein, min_identity=min_identity, both_strands=True)
    if not hit or not hit.get("protein"):
        return {"state": "not_found", "protein": "", "cds": "", "identity": None}
    a, b = gpc.align_global(ref_protein, hit["protein"])
    same = sum(1 for x, y in zip(a, b) if x == y and x != "-")
    compared = sum(1 for x, y in zip(a, b) if x != "-" and y != "-")
    identity = same / compared if compared else 0.0
    if identity < min_identity:
        return {"state": "not_found", "protein": hit["protein"], "cds": hit.get("cds", ""), "identity": round(identity, 4)}
    protein = hit["protein"]
    cds = hit.get("cds", "")
    state = "found"
    if "*" in protein[:-1] or (cds and len(cds) % 3):
        state = "frameshift"
    return {"state": state, "protein": protein, "cds": cds, "strand": hit.get("strand", "+"), "identity": round(identity, 4),
            "nt_start": hit.get("nt_start"), "nt_end": hit.get("nt_end"), "aln_ref": a, "aln_query": b}


def _ref_index_map(aln_ref: str, aln_query: str) -> dict:
    """reference residue number (1-based) -> query residue index (0-based), or None where the query has a gap."""
    out, ri, qi = {}, 0, 0
    for x, y in zip(aln_ref, aln_query):
        if x != "-":
            ri += 1
            out[ri] = (qi if y != "-" else None)
        if y != "-":
            qi += 1
    return out


def _covered_span(aln_ref: str, aln_query: str) -> tuple:
    """The first and last reference residue numbers the query actually aligns to.

    Outside this span the query stops rather than differs: a gap there is missing sequence, not a deletion.
    Confusing the two would turn an unassembled end into a called variant."""
    first = last = None
    ri = 0
    for x, y in zip(aln_ref, aln_query):
        if x != "-":
            ri += 1
        if x != "-" and y != "-":
            first = ri if first is None else first
            last = ri
    return first, last


def marker_state(orf: dict, ref_protein: str, position: int, alt: list | None = None) -> dict:
    """What this genome shows at one marker position. The order of these rules is the contract; see the module docstring.

    Returns {'state', 'residue', 'codon', 'reason', 'note'}; `state` is 'uncallable' or one of CALLED."""
    alt = [a.upper() for a in (alt or [])]
    if orf.get("state") != "found":
        return {"state": "uncallable", "residue": "", "codon": "", "reason": "gene_" + str(orf.get("state", "not_found")), "note": "", "index": None}
    if position < 1 or position > len(ref_protein):
        return {"state": "uncallable", "residue": "", "codon": "", "reason": "position_out_of_range", "note": "", "index": None}
    ref_aa = ref_protein[position - 1].upper()
    index = _ref_index_map(orf.get("aln_ref", ""), orf.get("aln_query", "")).get(position)
    protein, cds = orf.get("protein", ""), orf.get("cds", "")
    if index is None:
        first, last = _covered_span(orf.get("aln_ref", ""), orf.get("aln_query", ""))
        if first is None or position < first or position > last:
            # The gene stops before this residue (truncated assembly, internal stop): the residue was not read at all.
            return {"state": "uncallable", "residue": "", "codon": "", "reason": "not_covered", "note": "", "index": None}
        return {"state": "deletion", "residue": "-", "codon": "", "reason": "", "note": "class=indel", "index": None}
    if index >= len(protein):
        return {"state": "uncallable", "residue": "", "codon": "", "reason": "position_out_of_range", "note": ""}
    codon = cds[index * 3:index * 3 + 3].upper() if cds else ""
    note = ""
    if codon and set(codon) - set("ACGT"):
        options = codon_residues(codon)
        if len(options) != 1:
            # N means the consensus masked the base (no depth); another ambiguity code means two alleles were seen.
            reason = "masked_codon" if "N" in codon else "ambiguous_codon"
            return {"state": "uncallable", "residue": "", "codon": codon, "reason": reason, "note": "", "index": index}
        aa = options.pop()
        note = "ambiguity_resolved"
    else:
        aa = protein[index].upper()
    if aa == "*":
        return {"state": "variant", "residue": "*", "codon": codon, "reason": "", "note": (note + " class=stop").strip(), "index": index}
    if aa == ref_aa:
        return {"state": "reference", "residue": aa, "codon": codon, "reason": "", "note": note, "index": index}
    if alt:
        return {"state": "marker_alt" if aa in alt else "other_variant", "residue": aa, "codon": codon, "reason": "", "note": note, "index": index}
    return {"state": "variant", "residue": aa, "codon": codon, "reason": "", "note": note, "index": index}


def is_callable(state: str) -> bool:
    return state in CALLED


def entropy_bits(counts) -> float:
    """Shannon entropy of the residues seen at one site, in bits. 0 means every readable genome agrees."""
    total = sum(counts.values())
    if total <= 0:
        return 0.0
    return round(-sum((n / total) * math.log2(n / total) for n in counts.values() if n), 4) + 0.0


def screen(samples: dict, targets: list, markers: list, ref_proteins: dict, regions: list | None = None,
           min_identity: float = 0.6) -> dict:
    """Screen every sample against every target and marker.

    `samples`   {sample_id: {segment_id: nucleotide sequence}}
    `targets`   rows from amr_inputs.read_targets (the numbering offset is applied here)
    `markers`   rows from amr_inputs.read_markers
    `ref_proteins` {target_id: reference protein sequence}
    Nothing in the output names a person: `sites` is per sample and stays inside the run folder; the dashboard
    reads the aggregates, which carry no sample ids.
    """
    regions = regions or []
    by_target = defaultdict(list)
    for m in markers:
        by_target[m["target_id"]].append(m)
    sites, funnel, region_rows, tracks, warnings = [], [], [], [], []
    region_sites = defaultdict(lambda: defaultdict(Counter))       # target -> position -> residue counts
    for t in targets:
        tid = t["target_id"]
        ref = (ref_proteins or {}).get(tid, "")
        if not ref:
            warnings.append({"target_id": tid, "code": "no_reference_protein", "message": f"no reference protein was supplied for target '{tid}'; it was not screened"})
            continue
        offset = int(t.get("offset") or 0)
        counts = Counter({"samples": 0, "segment_present": 0, "gene_found": 0})
        reasons = Counter()
        wt_mismatch = 0
        for sample, segs in sorted(samples.items()):
            counts["samples"] += 1
            seq = (segs or {}).get(t["segment"], "")
            if not _usable(seq):
                reasons["no sequence for the segment"] += 1
                orf = {"state": "no_sequence"}
            else:
                counts["segment_present"] += 1
                orf = extract_orf(seq, ref, min_identity=min_identity)
                if orf["state"] == "found":
                    counts["gene_found"] += 1
                elif orf["state"] == "frameshift":
                    reasons["gene has an internal stop or a broken frame"] += 1
                else:
                    reasons["gene not found at the identity threshold"] += 1
            for m in by_target[tid]:
                position = m["position"] + offset                  # the target states its own numbering
                st = marker_state(orf, ref, position, m.get("alt"))
                if st["state"] != "uncallable" and 1 <= position <= len(ref) and ref[position - 1].upper() != m["wildtype"]:
                    st["note"] = (st["note"] + " wt_mismatch").strip()
                    wt_mismatch += 1
                sites.append({"sample": sample, "target_id": tid, "marker_id": m["marker_id"], "position": m["position"],
                              "ref_aa": ref[position - 1] if 1 <= position <= len(ref) else "", "sample_aa": st["residue"],
                              "codon": st["codon"], "state": st["state"], "reason": st["reason"],
                              "aln_identity": orf.get("identity"), "note": st["note"], "codon_index": st.get("index")})
            if orf.get("state") == "found":
                windows = [(r["start"] + offset, r["end"] + offset) for r in regions if r["target_id"] == tid] or [(1, len(ref))]
                index = _ref_index_map(orf.get("aln_ref", ""), orf.get("aln_query", ""))
                protein = orf.get("protein", "")
                for start, end in windows:
                    for pos in range(max(1, start), min(len(ref), end) + 1):
                        qi = index.get(pos)
                        if qi is None or qi >= len(protein):
                            continue
                        aa = protein[qi].upper()
                        if aa in ("X", "?"):
                            continue
                        region_sites[tid][pos][aa] += 1
        for marker in by_target[tid]:
            callable_n = sum(1 for s in sites if s["target_id"] == tid and s["marker_id"] == marker["marker_id"] and is_callable(s["state"]))
            funnel.append({"target_id": tid, "marker_id": marker["marker_id"], "step": "callable", "n": callable_n, "reason": "", "count": counts["samples"] - callable_n})
        for step, n in (("samples", counts["samples"]), ("segment present", counts["segment_present"]), ("gene found", counts["gene_found"])):
            funnel.append({"target_id": tid, "marker_id": "*", "step": step, "n": n, "reason": "", "count": 0})
        for reason, n in reasons.most_common():
            funnel.append({"target_id": tid, "marker_id": "*", "step": "lost", "n": 0, "reason": reason, "count": n})
        if wt_mismatch:
            warnings.append({"target_id": tid, "code": "wt_mismatch",
                             "message": f"{wt_mismatch} marker reading(s) sit where the reference residue differs from the table's wildtype; check the numbering the table uses"})
        marker_positions = {m["position"] + offset for m in by_target[tid]}
        for pos, residues in sorted(region_sites[tid].items()):
            total = sum(residues.values())
            ref_aa = ref[pos - 1].upper() if 1 <= pos <= len(ref) else ""
            tracks.append({"target_id": tid, "position": pos - offset, "ref_aa": ref_aa, "n_callable": total,
                           "n_variant": total - residues.get(ref_aa, 0), "entropy_bits": entropy_bits(residues),
                           "known_marker": int(pos in marker_positions)})
        for pos, residues in sorted(region_sites[tid].items()):
            total = sum(residues.values())
            ref_aa = ref[pos - 1].upper() if 1 <= pos <= len(ref) else ""
            region_name = next((r["region_name"] for r in regions if r["target_id"] == tid and r["start"] + offset <= pos <= r["end"] + offset), "")
            for alt_aa, n in sorted(residues.items()):
                if alt_aa == ref_aa:
                    continue
                region_rows.append({"target_id": tid, "region": region_name, "position": pos - offset, "ref_aa": ref_aa,
                                    "n_callable": total, "alt_aa": alt_aa, "alt_n": n, "entropy_bits": entropy_bits(residues),
                                    "known_marker": int(pos in marker_positions)})
    status = {"targets": len(targets), "markers": len(markers), "samples": len(samples),
              "min_identity": min_identity, "warnings": warnings,
              "region_minimum_genomes": MIN_REGION_GENOMES}
    return {"sites": sites, "funnel": funnel, "regions": region_rows, "tracks": tracks, "status": status}


def minority_at_markers(isnv_rows: list, sites: list, orfs: dict, min_depth: int = 100, min_af: float = 0.03) -> tuple:
    """Minority variants that fall inside a marker codon.

    `isnv_rows`  rows from the within-host variant table: sample, pos, ref, alt, depth, alt_freq, status
    `orfs`       {(sample, target_id): orf dict from extract_orf}, used to map a genome position to a codon

    **Coordinate frame.** The variant caller reports positions on the reference the reads were mapped to, and
    the consensus this screen reads is built on that same reference, so the two share coordinates. An indel
    shifts them, which is why the count of rows that fell inside no target gene is returned alongside the
    results: if that count is high the frames do not match and the panel says so rather than quietly showing
    nothing.

    A site below `min_depth` is "not assessable", which is not the same as "no minority variant"; both are
    carried in the returned rows.

    Returns (rows, report) where report = {'rows_seen', 'in_target', 'outside_target', 'no_orf'}.
    """
    out = []
    report = {"rows_seen": 0, "in_target": 0, "outside_target": 0, "no_orf": 0}
    by_marker = {(s["sample"], s["target_id"], s["marker_id"]): s for s in sites}
    by_sample: dict = {}
    for key in by_marker:
        by_sample.setdefault(key[0], []).append(key)
    for row in isnv_rows:
        sample = str(row.get("sample") or row.get("sample_id") or "")
        pos = row.get("pos") or row.get("position")
        try:
            pos = int(pos)
        except (TypeError, ValueError):
            continue
        keys = by_sample.get(sample)
        if not keys:
            continue
        report["rows_seen"] += 1
        depth = float(row.get("depth") or 0)
        freq = float(row.get("alt_freq") or 0)
        landed = False
        for (s_id, tid, mid) in keys:
            site = by_marker[(s_id, tid, mid)]
            if not is_callable(site["state"]):
                continue
            orf = orfs.get((sample, tid)) or {}
            start, end = orf.get("nt_start"), orf.get("nt_end")
            if not start or not end:
                report["no_orf"] += 1
                continue
            if not (start <= pos <= end):
                continue
            landed = True
            offset_in_cds = pos - start
            codon_index = offset_in_cds // 3
            codon = (orf.get("cds") or "")[codon_index * 3:codon_index * 3 + 3]
            if len(codon) != 3:
                continue
            if codon_index + 1 != _residue_index(site, orf):
                continue                                   # this base is not inside this marker's codon
            base_in_codon = offset_in_cds % 3
            minor = codon[:base_in_codon] + str(row.get("alt", ""))[:1].upper() + codon[base_in_codon + 1:]
            major_aa = CODON.get(codon.upper(), "")
            minor_aa = CODON.get(minor.upper(), "")
            if not major_aa or not minor_aa:
                continue
            out.append({"sample": sample, "target_id": tid, "marker_id": mid, "position": site["position"],
                        "major_aa": major_aa, "minor_aa": minor_aa, "alt_freq": round(freq, 4), "depth": int(depth),
                        "assessable": int(depth >= min_depth),
                        "passes_gates": int(depth >= min_depth and freq >= min_af and str(row.get("status", "PASS")).upper() == "PASS"),
                        "status": str(row.get("status", "")), "reason": str(row.get("reason", ""))})
        report["in_target" if landed else "outside_target"] += 1
    return out, report


def _residue_index(site, orf) -> int | None:
    """Which codon of the extracted gene holds this marker's residue (1-based), or None when it was not read."""
    idx = site.get("codon_index")
    try:
        return int(idx) + 1 if idx is not None and str(idx) != "" else None
    except (TypeError, ValueError):
        return None


def origins(tree_parents: dict, tips: dict) -> dict:
    """Fewest independent origins of a marker on a tree, by Fitch parsimony, and how many tips carry it.

    `tree_parents` {node: parent node}, `tips` {tip name: True if it carries the variant}. Returns
    {'carriers', 'origins'}: carriers far above origins means one origin spread; carriers close to origins
    means the variant arose repeatedly. It is a count on a tree, not evidence of transmission.
    """
    children = defaultdict(list)
    for node, parent in tree_parents.items():
        if parent is not None:
            children[parent].append(node)
    roots = [n for n in set(list(tree_parents) + list(children)) if tree_parents.get(n) is None]
    if not roots:
        return {"carriers": sum(1 for v in tips.values() if v), "origins": None}

    sets: dict = {}

    def down(node):
        kids = children.get(node, [])
        if not kids:
            sets[node] = {bool(tips.get(node, False))}
            return sets[node]
        got = [down(k) for k in kids]
        inter = set.intersection(*got) if got else set()
        sets[node] = inter if inter else set().union(*got)
        return sets[node]

    for root in roots:
        down(root)
    # Up-pass: resolve each node to one state, preferring the reference residue where the down-pass left a choice,
    # then count the edges where a non-carrier parent has a carrier child. Those edges are the independent origins.
    state: dict = {}

    def up(node, parent_state=None):
        options = sets.get(node, {False})
        if parent_state is not None and parent_state in options:
            state[node] = parent_state
        else:
            state[node] = False if False in options else True
        for kid in children.get(node, []):
            up(kid, state[node])

    for root in roots:
        up(root)
    changes = sum(1 for node, parent in tree_parents.items()
                  if parent is not None and state.get(node) and not state.get(parent))
    carriers = sum(1 for t, v in tips.items() if v)
    if carriers and not changes:
        changes = 1                                   # every tip carries it: one origin at or above the root
    return {"carriers": carriers, "origins": changes}
