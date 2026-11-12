"""GPC protein-level analysis: ORF extraction, mutations vs reference, glycosites, epitope sites.

Epitope/vaccine tables are user-supplied (data/epitopes_template.tsv) and must be curated from
the primary literature; none are hard-coded here."""
from __future__ import annotations

import csv
import re

from .seqio import find_orfs, kmers


def extract_gpc(s_segment: str, ref_protein: str, min_identity: float = 0.5, both_strands: bool = True):
    """Return GPC protein from an S segment by picking the ORF most similar to the reference."""
    best, best_score = None, 0.0
    rk = kmers_aa(ref_protein)
    for start, end, prot in find_orfs(s_segment, min_aa=100):
        sc = len(kmers_aa(prot) & rk) / max(1, len(rk))
        if sc > best_score:
            best, best_score = (start, end, prot), sc
    if best is None or best_score < min_identity * 0.3:
        return None
    return {"nt_start": best[0] + 1, "nt_end": best[1], "protein": best[2], "kmer_similarity": round(best_score, 3)}


def kmers_aa(p: str, k: int = 4) -> set:
    return {p[i:i + k] for i in range(len(p) - k + 1)}


def align_global(a: str, b: str, match=2, mismatch=-1, gap=-4):
    """Needleman-Wunsch (linear gap). Returns aligned strings. Only used when lengths differ."""
    n, m = len(a), len(b)
    score = [[0] * (m + 1) for _ in range(n + 1)]
    tb = [[0] * (m + 1) for _ in range(n + 1)]
    for i in range(1, n + 1):
        score[i][0], tb[i][0] = i * gap, 1
    for j in range(1, m + 1):
        score[0][j], tb[0][j] = j * gap, 2
    for i in range(1, n + 1):
        for j in range(1, m + 1):
            d = score[i - 1][j - 1] + (match if a[i - 1] == b[j - 1] else mismatch)
            u = score[i - 1][j] + gap
            l = score[i][j - 1] + gap
            best = max(d, u, l)
            score[i][j] = best
            tb[i][j] = 0 if best == d else 1 if best == u else 2
    i, j, ra, rb = n, m, [], []
    while i > 0 or j > 0:
        t = tb[i][j]
        if i > 0 and j > 0 and t == 0:
            ra.append(a[i - 1]); rb.append(b[j - 1]); i -= 1; j -= 1
        elif i > 0 and (t == 1 or j == 0):
            ra.append(a[i - 1]); rb.append("-"); i -= 1
        else:
            ra.append("-"); rb.append(b[j - 1]); j -= 1
    return "".join(reversed(ra)), "".join(reversed(rb))


def mutations(ref: str, query: str) -> list:
    """Substitutions/indels of query vs reference using reference numbering (1-based)."""
    if len(ref) == len(query):
        ar, aq = ref, query
    else:
        ar, aq = align_global(ref, query)
    muts, pos = [], 0
    for r, q in zip(ar, aq):
        if r != "-":
            pos += 1
        if r == q or q == "X":
            continue
        if r == "-":
            muts.append({"pos": pos, "ref": "-", "alt": q, "type": "ins"})
        elif q == "-":
            muts.append({"pos": pos, "ref": r, "alt": "-", "type": "del"})
        else:
            muts.append({"pos": pos, "ref": r, "alt": q, "type": "sub"})
    return muts


def glycosites(prot: str) -> tuple:
    """N-X-S/T sequons (X != P, X a real residue), 1-based positions of the Asn.

    Returns (confident, uncertain):
      confident - all three positions are called residues
      uncertain - at least one of the three is X/unknown, so the sequon can neither be
                  confirmed nor ruled out
    The old single-set version matched X as "not P", so unknown residues manufactured
    sequons, and a masked S/T silently removed one, which then appeared as a glycosylation
    site LOST relative to the reference - a biological claim produced by missing data."""
    confident, uncertain = set(), set()
    for i in range(len(prot) - 2):
        a, b, c = prot[i], prot[i + 1], prot[i + 2]
        if a != "N" and a not in "X*-":
            continue
        trio_unknown = any(ch in "X*-" for ch in (a, b, c))
        if a == "N" and b != "P" and b not in "X*-" and c in "ST":
            confident.add(i + 1)
        elif trio_unknown and (a in "NX") and b != "P" and (c in "STX*-" or c in "ST"):
            uncertain.add(i + 1)
    return confident, uncertain


def load_epitopes(path) -> list:
    """TSV columns: name, class, positions (comma/range list e.g. '120,155-160'), source."""
    rows = []
    with open(path, newline="") as fh:
        lines = [l for l in fh if l.strip() and not l.lstrip().startswith("#")]
    for r in csv.DictReader(lines, delimiter="\t"):
        pos = set()
        for tok in (r.get("positions") or "").replace(" ", "").split(","):
            if not tok:
                continue
            if "-" in tok:
                a, b = tok.split("-")
                pos.update(range(int(a), int(b) + 1))
            else:
                pos.add(int(tok))
        r["pos_set"] = pos
        rows.append(r)
    return rows


def analyse(samples: dict, ref_protein: str, epitopes: list | None = None) -> tuple:
    """samples: id -> GPC protein. Returns (mutation_rows, summary_rows, site_table)."""
    ref_gly, ref_gly_unc = glycosites(ref_protein)
    mrows, srows = [], []
    site_counts: dict = {}
    for sid, prot in samples.items():
        muts = mutations(ref_protein, prot)
        gly, gly_unc = glycosites(prot)
        # A sequon that cannot be read because of missing residues is "unknown", not "lost".
        gained = sorted(gly - ref_gly - gly_unc)
        lost = sorted(ref_gly - gly - gly_unc)
        unknown = sorted((ref_gly | gly) & gly_unc)
        hit = []
        for m in muts:
            m_ep = [e["name"] for e in (epitopes or []) if m["pos"] in e["pos_set"]]
            mrows.append({"sample": sid, "pos": m["pos"], "ref": m["ref"], "alt": m["alt"], "type": m["type"],
                          "epitope": ";".join(m_ep)})
            site_counts[m["pos"]] = site_counts.get(m["pos"], 0) + 1
            hit += m_ep
        srows.append({"sample": sid, "length": len(prot), "n_mutations": len(muts),
                      "identity_to_ref": round(1 - len(muts) / max(1, len(ref_protein)), 4),
                      "glycosites_gained": ",".join(map(str, gained)), "glycosites_lost": ",".join(map(str, lost)),
                      "glycosites_uncertain": ",".join(map(str, unknown)),
                      "glycosite_note": ("sequons at uncertain positions are reported separately: "
                                         "missing residues cannot be read as a lost site"),
                      "epitopes_affected": ";".join(sorted(set(hit)))})
    n = max(1, len(samples))
    sites = [{"pos": p, "ref": ref_protein[p - 1] if p - 1 < len(ref_protein) else "?", "n_samples": c,
              "frequency": round(c / n, 4)} for p, c in sorted(site_counts.items())]
    return mrows, srows, sites


def backtranslate(prot_aln: dict, cds: dict) -> dict:
    """Codon alignment from an aligned protein set + unaligned CDS (stop excluded). Raises on frame/protein mismatch."""
    from .seqio import translate
    out = {}
    for sid, aa in prot_aln.items():
        nt = cds[sid]
        if translate(nt) != aa.replace("-", ""):
            raise ValueError(f"{sid}: CDS does not translate to the aligned protein")
        pieces, k = [], 0
        for a in aa:
            if a == "-":
                pieces.append("---")
            else:
                pieces.append(nt[k:k + 3])
                k += 3
        out[sid] = "".join(pieces)
    return out
